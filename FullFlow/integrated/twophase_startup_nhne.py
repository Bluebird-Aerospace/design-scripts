import numpy as np
import CoolProp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from fullflow import *
from thermoprop import *
import fullplot as fplt


"""
Bluebird Aerospace

Dual-propellant dry-line priming, ignition, and startup simulation


Oxidizer injector:
The oxidizer outlet is a two-phase NHNE orifice:

G_SPI  = Cd * sqrt(2 * rho_1 * dP)
G_HEM  = Cd * rho_2 * sqrt(2 * (h_1 - h_2)),  isentropic flash to P2
kappa  = sqrt(dP / (Psat - P2))
G_NHNE = (kappa * G_SPI + G_HEM) / (1 + kappa)

The downstream HEM flash is not phase-imposed to capture two phase stuff

Oxidizer tank blowdown:
The nitrous tank is modelled as a lumped saturated two-phase volume, and VaPaK blowdown happens when valve open

Oxidizer liquid path:
The source, wet line, priming volume, interface balance, and NHNE inlet all use a linearized slightly-compressible liquid referenced to saturated
liquid at the current tank temperature.

Thrust:
F = Cf * Pc * At, the classic (ideal) isentropic flow relationship
If the exit pressure drops below the summerfield criterion the flow is separated and exit pressure held at that value to prevent funky number things from happening TEMPORARY
Thrust is ramped in as Pc rises above ambient so the unlit chamber gives zero

Fuel injector:
Straight SPI. Ethanol is basically an incompressible liquid here for all my intents and purposes

Known limitations:
- Real nitrous below Psat in the line would boil. Two-phase line flow during priming is not resolved by this lumped model. 
- The HEM term is not clamped at its choke point, so G_HEM falls past its peak at large dP.
- Better post-flow separation behavior. Not that it'll ever happen.....

Combustion map:
Set generate_combustion_map = True once to generate the product property map, then set it back to False. Regenerate the map whenever
the propellant temperatures change.
"""

filename = 'NitrousEthanol'

generate_combustion_map = False

mixture_ratio_map_min = 0.2
mixture_ratio_map_max = 8.0

# -----------------------------------------------------------------------------
# Constants and example parameters
# -----------------------------------------------------------------------------

psia_to_pa = 6894.76
in_to_m = 1.0 / 39.37
in3_to_m3 = in_to_m**3

dt = 1e-3
t_final = 0.7

ambient_pressure = 14.67 * psia_to_pa

fuel_temperature = 320.0
ox_temperature = 288.65
air_temperature = 300.0

ox_tank_volume = 0.0268
ox_tank_liquid_fraction = 0.98

line_length = 0.4
line_area = 1e-4
line_diameter = np.sqrt(4.0 * line_area / np.pi)
line_volume = line_area * line_length

manifold_volume = 5.8e-5
total_downstream_volume = line_volume + manifold_volume

fuel_main_cda_open = 5.48e-4
ox_main_cda_open = 5.48e-4

fuel_injector_cda = 2.1e-5
ox_injector_cda = 7.5e-5

# NHNE discharge coefficient for the ox injector. NOTE: if ox_injector_cda is
# already a Cd*A, leave this at 1.0. If it is a geometric area, use the
# cold-flow-validated Cd (e.g. 0.65) instead. Do not double-count.
ox_injector_nhne_cd = 1.0

initial_wet_length = 0.05
initial_liquid_volume = initial_wet_length * line_area

wet_length_smoothing = 1.0e-5

main_valve_start_time = 0.05
main_valve_open_time = 0.55

injector_wet_start = 0.9
injector_wet_end = 0.99

chamber_volume = 1.687e-3
nozzle_throat_area = 1.38e-3
nozzle_expansion_ratio = 5.511

# C* efficiency DO NOT FORGET NEXT TIME
eta_cstar = 0.85

g0 = 9.80665

# Summerfield separation criterion, separated when Pe < ratio * Pa
separation_pressure_ratio = 0.4

minimum_combustion_mass_flow = 1.0e-5
minimum_combustion_residence_time = 1.0e-5



# One-time reference evaluation of saturated nitrous vs temperature. do all the coolprop calls first here instead of in the middle

_sat_ref = CoolProp.AbstractState("HEOS", "NitrousOxide")
_liq_ref = CoolProp.AbstractState("HEOS", "NitrousOxide")
_liq_ref.specify_phase(CoolProp.iphase_liquid)
_dp_fd = 1.0e5

sat_temperature_table = np.arange(230.0, 300.01, 1.0)
_sat_rows = []
for _T in sat_temperature_table:
    _sat_ref.update(CoolProp.QT_INPUTS, 0.0, _T)
    _psat = _sat_ref.p()
    _rho_l = _sat_ref.rhomass()
    _u_l = _sat_ref.umass()
    _h_l = _sat_ref.hmass()
    _s_l = _sat_ref.smass()
    _sat_ref.update(CoolProp.QT_INPUTS, 1.0, _T)
    _rho_v = _sat_ref.rhomass()
    _u_v = _sat_ref.umass()
    _liq_ref.update(CoolProp.PT_INPUTS, _psat + _dp_fd, _T)
    _drho_dp = (_liq_ref.rhomass() - _rho_l) / _dp_fd
    _sat_rows.append([_psat, _rho_l, _rho_v, _u_l, _u_v, _h_l, _s_l, _drho_dp])

sat_spline = CubicSpline(sat_temperature_table, np.array(_sat_rows))

if not sat_temperature_table[0] < ox_temperature < sat_temperature_table[-1]:
    raise ValueError("ox_temperature is outside the saturated nitrous table range.")


def saturation_properties(temperature):
    """[Psat, rho_l, rho_v, u_l, u_v, h_l, s_l, drho/dP] at temperature, clamped to the table range"""
    T = min(max(float(temperature), sat_temperature_table[0]), sat_temperature_table[-1])
    return sat_spline(T)


def ox_tank_inventory(temperature, liquid_mass):
    """(total mass, internal energy, pressure, liquid enthalpy) of the saturated ox tank"""
    psat, rho_l, rho_v, u_l, u_v, h_l, _, _ = saturation_properties(temperature)
    vapor_mass = rho_v * (ox_tank_volume - liquid_mass / rho_l)
    mass = liquid_mass + vapor_mass
    energy = liquid_mass * u_l + vapor_mass * u_v
    return mass, energy, psat, h_l


ox_tank_initial_liquid_mass = (
    ox_tank_liquid_fraction * ox_tank_volume * saturation_properties(ox_temperature)[1]
)
(
    ox_tank_initial_mass,
    ox_tank_initial_energy,
    ox_source_pressure,
    _,
) = ox_tank_inventory(ox_temperature, ox_tank_initial_liquid_mass)

# Fuel source pressure follows the ox tank pressure minus 18psi of piston loss (connected after the ox tank pressure State is created)
fuel_source_pressure = State(ox_source_pressure - 18.0 * psia_to_pa)


def nitrous_line_liquid(pressure, temperature):
    """
        rho(P) = rho_sat(T) + (drho/dP)|T * (P - Psat(T))
    """
    psat, rho_l, _, _, _, h_l, s_l, drho_dp = saturation_properties(temperature)
    dp = pressure - psat
    return {
        "density": rho_l + drho_dp * dp,
        "enthalpy": h_l + dp / rho_l,
        "entropy": s_l,
    }


# -----------------------------------------------------------------------------
# Optional combustion-product map generation
# -----------------------------------------------------------------------------
if generate_combustion_map:
    map_fuel = Propellant("Ethanol", temperature=fuel_temperature)
    map_ox = Propellant("NitrousOxide", temperature=ox_temperature)

    def combustion_products(chamber_pressure, mixture_ratio):
        reactants = Reactants(
            fuels=map_fuel,
            oxidizers=map_ox,
            mixture_ratio=mixture_ratio,
        )

        gas = Equilibrium(
            reactants=reactants,
            pressure=chamber_pressure,
        )

        return {
            "temperature": gas.temperature,
            "gamma": gas.gamma,
            "gas_constant": gas.gas_constant,
            "density": gas.density,
        }

    fplt.generate_map(
        filename,
        group="products",
        axes=[
            fplt.Axis.linear(
                "chamber_pressure",
                start=ambient_pressure,
                stop=600.0 * psia_to_pa,
                count=48,
                units="Pa",
            ),
            fplt.Axis.linear(
                "mixture_ratio",
                start=mixture_ratio_map_min,
                stop=mixture_ratio_map_max,
                count=36,
            ),
        ],
        evaluate=combustion_products,
        overwrite=True,
        raise_errors=True,
    )


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

def command_trace(name, open_value):
    fraction = np.linspace(0.0, 1.0, 21)
    time = main_valve_start_time + main_valve_open_time * fraction
    phi = 0.5 * np.pi * fraction
    area = open_value * (2.0 * phi - np.sin(2.0 * phi)) / np.pi
    return fplt.Trace(
        x=[0.0, *time, t_final],
        y=[0.0, *area, open_value],
        name=f"{name} Main Valve CdA Command",
        role="command",
    )



def smooth_min(a, b, eps):
    return 0.5 * (a + b - ((a - b) ** 2.0 + eps**2.0) ** 0.5)


def smooth_max(a, b, eps):
    return 0.5 * (a + b + ((a - b) ** 2.0 + eps**2.0) ** 0.5)


def smooth_clip01(x, eps=1.0e-6):
    return smooth_min(smooth_max(x, 0.0, eps), 1.0, eps)


def smoothstep_state(x):
    x = smooth_clip01(x)
    return x * x * (3.0 - 2.0 * x)


class FirstOrderProgress(Component):
    """Physical first-order combustion progress model.
    d(progress)/dt = (command - progress) / residence_time TRANSIENT_ONLY so the unlit steady-state solve does not drive this
    derivative to zero before the transient starts
    """

    TRANSIENT_ONLY = True

    def __init__(
        self,
        name,
        network,
        command,
        progress,
        time_constant,
    ):
        self.progress_dot = 0.0
        self.setup()

    def evaluate_states(self):
        command = float(self.command.value)
        progress = float(self.progress.value)
        time_constant = max(
            float(self.time_constant.value),
            minimum_combustion_residence_time,
        )

        command = min(1.0, max(0.0, command))
        progress = min(1.0, max(0.0, progress))

        self.progress_dot = float((command - progress) / time_constant)

    @property
    def dynamics(self):
        return [(self.progress, self.progress_dot)]


class SaturatedNitrousTank(Component):
    """Lumped saturated nitrous tank blowdown.
    d(M)/dt = -mass_flow_out, d(U)/dt = -mass_flow_out * h_liquid. 
    we iterate temperature and liquid mass, again TRANSIENT_ONLY so the unlit steady-state solve doesn't make derivatives zero
    """

    TRANSIENT_ONLY = True

    def __init__(
        self,
        name,
        network,
        temperature,
        liquid_mass,
        total_mass,
        internal_energy,
        mass_flow_out,
        pressure,
    ):
        self.mass_dot = 0.0
        self.energy_dot = 0.0
        self.setup()

    def evaluate_states(self):
        mass, energy, psat, h_l = ox_tank_inventory(
            self.temperature.value,
            self.liquid_mass.value,
        )
        mdot = self.mass_flow_out.value

        self.total_mass.value = mass
        self.internal_energy.value = energy
        self.pressure.value = psat

        self.mass_dot = float(-mdot)
        self.energy_dot = float(-mdot * h_l)

    @property
    def dynamics(self):
        return [
            (self.temperature, self.internal_energy, self.energy_dot),
            (self.liquid_mass, self.total_mass, self.mass_dot),
        ]


class NozzleThrust(Component):
    """Thrust F = Cf * Pc * At with flow separation at Summerfield criterion"""

    def __init__(
        self,
        name,
        network,
        specific_heat_ratio,
        chamber_pressure,
        ambient_pressure,
        throat_area,
        expansion_ratio,
        mass_flow,
        thrust=None,
        thrust_coefficient=None,
        specific_impulse=None,
    ):
        self.setup()

    def evaluate_states(self):
        g = max(float(self.specific_heat_ratio.value), 1.01)
        Pc = max(float(self.chamber_pressure.value), 1.0)
        Pa = float(self.ambient_pressure.value)
        At = float(self.throat_area.value)
        eps = float(self.expansion_ratio.value)
        mdot = float(self.mass_flow.value)

        def area_ratio(M):
            return (1.0 / M) * (
                (2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * M**2)
            ) ** ((g + 1.0) / (2.0 * (g - 1.0))) - eps

        Me = brentq(area_ratio, 1.0, 50.0)
        pe_pc = (1.0 + 0.5 * (g - 1.0) * Me**2) ** (-g / (g - 1.0))

        if pe_pc * Pc < separation_pressure_ratio * Pa:
            pe_pc = min(separation_pressure_ratio * Pa / Pc, 0.99)
            Me = (2.0 / (g - 1.0) * (pe_pc ** (-(g - 1.0) / g) - 1.0)) ** 0.5
            eps = (1.0 / Me) * (
                (2.0 / (g + 1.0)) * (1.0 + 0.5 * (g - 1.0) * Me**2)
            ) ** ((g + 1.0) / (2.0 * (g - 1.0)))

        cf = (
            2.0 * g**2 / (g - 1.0)
            * (2.0 / (g + 1.0)) ** ((g + 1.0) / (g - 1.0))
            * (1.0 - pe_pc ** ((g - 1.0) / g))
        ) ** 0.5 + (pe_pc - Pa / Pc) * eps

        ramp = min(1.0, max(0.0, (Pc / Pa - 1.0) / 0.1))
        thrust = max(cf * Pc * At, 0.0) * ramp

        self.thrust_coefficient.value = cf
        self.thrust.value = thrust
        self.specific_impulse.value = thrust / (max(mdot, minimum_combustion_mass_flow) * g0)


class NHNEOrifice(Component):
    """Two-phase injector orifice using the Dyer NHNE model.

    forward flow blends the single-phase incompressible and homogeneous
    equilibrium mass flow rates w/ Dyer non-equilibrium parameter kappa

    hopefully this works
    """

    def __init__(
        self,
        name,
        network,
        fluid,
        upstream_pressure,
        upstream_temperature,
        downstream_pressure,
        discharge_coefficient,
        cross_sectional_area,
        mass_flow=None,
        kappa=None,
        G_SPI=None,
        G_HEM=None,
        G_NHNE=None,
        upstream_density=None,
    ):
        backend_fluid = fluid
        self._liquid_state = CoolProp.AbstractState("HEOS", backend_fluid)
        self._liquid_state.specify_phase(CoolProp.iphase_liquid)
        self._flash_state = CoolProp.AbstractState("HEOS", backend_fluid)

        self._ref_T = None
        self._ref_psat = 0.0
        self._ref_rho = 0.0
        self._ref_h = 0.0
        self._ref_s = 0.0
        self._ref_drho_dp = 0.0
        self.setup()

    @property
    def ignored_export_attributes(self):
        return super().ignored_export_attributes | {
            "_liquid_state",
            "_flash_state",
            "_ref_T",
            "_ref_psat",
            "_ref_rho",
            "_ref_h",
            "_ref_s",
            "_ref_drho_dp",
        }

    def _refresh_reference(self, T1):
        """here is saturated liquid reference values and the isothermal compressibility slope at init temp"""
        self._flash_state.update(CoolProp.QT_INPUTS, 0.0, T1)
        self._ref_psat = self._flash_state.p()
        self._ref_rho = self._flash_state.rhomass()
        self._ref_h = self._flash_state.hmass()
        self._ref_s = self._flash_state.smass()

        dp_fd = 1.0e5
        self._liquid_state.update(
            CoolProp.PT_INPUTS, self._ref_psat + dp_fd, T1
        )
        self._ref_drho_dp = (
            self._liquid_state.rhomass() - self._ref_rho
        ) / dp_fd
        self._ref_T = T1

    def _upstream_liquid(self, P1, T1):
        if self._ref_T != T1:
            self._refresh_reference(T1)

        if P1 > self._ref_psat:
            self._liquid_state.update(CoolProp.PT_INPUTS, P1, T1)
            return (
                self._liquid_state.rhomass(),
                self._liquid_state.hmass(),
                self._liquid_state.smass(),
            )

        dp = P1 - self._ref_psat
        return (
            self._ref_rho + self._ref_drho_dp * dp,
            self._ref_h + dp / self._ref_rho,
            self._ref_s,
        )

    def evaluate_states(self):
        P1 = self.upstream_pressure.value
        P2 = self.downstream_pressure.value
        T1 = self.upstream_temperature.value
        Cd = self.discharge_coefficient.value
        A = self.cross_sectional_area.value

        dP = P1 - P2

        if dP <= 0.0:
            rho1, _, _ = self._upstream_liquid(max(P2, 1.0), T1)
            self.upstream_density.value = rho1
            self.G_SPI.value = -Cd * (2.0 * rho1 * abs(dP)) ** 0.5
            self.G_HEM.value = 0.0
            self.kappa.value = 0.0
            self.G_NHNE.value = self.G_SPI.value
            self.mass_flow.value = self.G_NHNE.value * A
            return

        if self._ref_T != T1:
            self._refresh_reference(T1)
        Psat = self._ref_psat

        rho1, h1, s1 = self._upstream_liquid(P1, T1)
        self.upstream_density.value = rho1

        self.G_SPI.value = Cd * (2.0 * rho1 * dP) ** 0.5

        if P2 >= Psat:
            self.G_HEM.value = 0.0
            self.kappa.value = 0.0
            self.G_NHNE.value = self.G_SPI.value
        else:
            self._flash_state.update(CoolProp.PSmass_INPUTS, P2, s1)
            h2 = self._flash_state.hmass()
            rho2 = self._flash_state.rhomass()
            self.G_HEM.value = Cd * rho2 * (2.0 * max(h1 - h2, 0.0)) ** 0.5

            kappa = (dP / (Psat - P2)) ** 0.5
            self.kappa.value = kappa
            self.G_NHNE.value = (
                kappa * self.G_SPI.value + self.G_HEM.value
            ) / (1.0 + kappa)

        self.mass_flow.value = self.G_NHNE.value * A


# -----------------------------------------------------------------------------
# Network and sequence
# -----------------------------------------------------------------------------

Priming = Network("Dual Propellant Priming")

Startup = Sequence("Startup Sequence", Priming)

# Chamber pressure exists from the beginning because injector outlets need a downstream pressure boundary
chamber_pressure = State(ambient_pressure)


# -----------------------------------------------------------------------------
# Fuel side
# -----------------------------------------------------------------------------

FuelMainValveCdaCommand = State(0.0)
fuel_main_valve_command = command_trace("Fuel", fuel_main_cda_open)

Startup.command(
    FuelMainValveCdaCommand,
    fuel_main_valve_command,
)

fuel_main_valve_mass_flow = State(0.0)
fuel_wet_line_mass_flow = State(0.0)
fuel_injector_air_mass_flow = State(0.0)
fuel_injector_liquid_mass_flow = State(0.0)

fuel_valve_outlet_pressure = State(ambient_pressure)
fuel_injector_pressure = State(ambient_pressure)
fuel_air_pressure = State(ambient_pressure)

fuel_liquid_volume = State(initial_liquid_volume)
fuel_air_volume = total_downstream_volume - fuel_liquid_volume

fuel_total_fill_fraction = fuel_liquid_volume / total_downstream_volume
fuel_raw_wet_length = fuel_liquid_volume / line_area
fuel_wet_line_length = smooth_min(fuel_raw_wet_length, line_length, wet_length_smoothing)
fuel_wetted_line_fraction = fuel_wet_line_length / line_length

fuel_injector_wet_ramp = (fuel_total_fill_fraction - injector_wet_start) / (injector_wet_end - injector_wet_start)
fuel_injector_liquid_exposure_fraction = smoothstep_state(fuel_injector_wet_ramp)

fuel_injector_air_exposed_cda = fuel_injector_cda * (1.0 - fuel_injector_liquid_exposure_fraction)
fuel_injector_liquid_exposed_cda = fuel_injector_cda * fuel_injector_liquid_exposure_fraction


FuelSourceLiquid = Lookup(
    "Fuel Source Liquid",
    Priming,
    Propellant,
    "Ethanol",
    pressure=fuel_source_pressure,
    temperature=fuel_temperature,
)

FuelPrimingLiquid = Lookup(
    "Fuel Priming Liquid",
    Priming,
    Propellant,
    "Ethanol",
    pressure=fuel_injector_pressure,
    temperature=fuel_temperature,
)

FuelSharedAir = Lookup(
    "Fuel Shared Air",
    Priming,
    Fluid,
    "Air",
    pressure=fuel_air_pressure,
    temperature=air_temperature,
)

FuelMainValve = DischargeCoefficient(
    "Fuel Main Valve",
    Priming,
    upstream_pressure=FuelSourceLiquid.pressure,
    downstream_pressure=fuel_valve_outlet_pressure,
    density=FuelSourceLiquid.density,
    discharge_coefficient=1.0,
    cross_sectional_area=FuelMainValveCdaCommand,
    mass_flow=fuel_main_valve_mass_flow,
)

FuelValveOutletJunction = Volume(
    "Fuel Valve Outlet Junction",
    Priming,
    pressure=fuel_valve_outlet_pressure,
    mass_flow_in=FuelMainValve.mass_flow,
    mass_flow_out=fuel_wet_line_mass_flow,
)

FuelWetLiquidLine = DarcyWeisbach(
    "Fuel Wet Liquid Line",
    Priming,
    mass_flow=fuel_wet_line_mass_flow,
    upstream_pressure=fuel_valve_outlet_pressure,
    downstream_pressure=FuelPrimingLiquid.pressure,
    length=fuel_wet_line_length,
    hydraulic_diameter=line_diameter,
    cross_sectional_area=line_area,
    density=FuelPrimingLiquid.density,
    friction_factor=0.02,
)

FuelInjectorAirOutlet = CompressibleOrifice(
    "Fuel Injector Air Outlet",
    Priming,
    upstream_total_pressure=FuelSharedAir.pressure,
    upstream_total_temperature=FuelSharedAir.temperature,
    downstream_pressure=ambient_pressure,
    discharge_coefficient=1.0,
    cross_sectional_area=fuel_injector_air_exposed_cda,
    gas_constant=FuelSharedAir.gas_constant,
    specific_heat_ratio=FuelSharedAir.gamma,
    upstream_static_enthalpy=FuelSharedAir.enthalpy,
    upstream_static_temperature=FuelSharedAir.temperature,
    mass_flow=fuel_injector_air_mass_flow,
)


FuelInjectorLiquidOutlet = DischargeCoefficient(
    "Fuel Injector Liquid Outlet",
    Priming,
    upstream_pressure=FuelPrimingLiquid.pressure,
    downstream_pressure=chamber_pressure,
    density=FuelPrimingLiquid.density,
    discharge_coefficient=1.0,
    cross_sectional_area=fuel_injector_liquid_exposed_cda,
    mass_flow=fuel_injector_liquid_mass_flow,
)

FuelPrimingLiquidVolume = Volume(
    "Fuel Priming Liquid Volume",
    Priming,
    volume=fuel_liquid_volume,
    pressure=FuelPrimingLiquid.pressure,
    density=FuelPrimingLiquid.density,
    mass_flow_in=FuelWetLiquidLine.mass_flow,
    mass_flow_out=FuelInjectorLiquidOutlet.mass_flow,
)

FuelSharedAirVolume = Volume(
    "Fuel Shared Air Volume",
    Priming,
    volume=fuel_air_volume,
    pressure=FuelSharedAir.pressure,
    density=FuelSharedAir.density,
    mass_flow_in=0.0,
    mass_flow_out=FuelInjectorAirOutlet.mass_flow,
)

FuelInterfacePressureBalance = Balance(
    "Fuel Interface Pressure Balance",
    Priming,
    variable=fuel_liquid_volume,
    function=FuelPrimingLiquid.pressure - FuelSharedAir.pressure,
)


# -----------------------------------------------------------------------------
# Ox side
# -----------------------------------------------------------------------------

OxMainValveCdaCommand = State(0.0)
ox_main_valve_command = command_trace("Ox", ox_main_cda_open)

Startup.command(
    OxMainValveCdaCommand,
    ox_main_valve_command,
)

ox_main_valve_mass_flow = State(0.0)
ox_wet_line_mass_flow = State(0.0)
ox_injector_air_mass_flow = State(0.0)
ox_injector_liquid_mass_flow = State(0.0)

ox_tank_temperature = State(ox_temperature)
ox_tank_liquid_mass = State(ox_tank_initial_liquid_mass)
ox_tank_mass = State(ox_tank_initial_mass)
ox_tank_internal_energy = State(ox_tank_initial_energy)
ox_tank_pressure = State(ox_source_pressure)
fuel_source_pressure <<= ox_tank_pressure - 18.0 * psia_to_pa

ox_valve_outlet_pressure = State(ambient_pressure)
ox_injector_pressure = State(ambient_pressure)
ox_air_pressure = State(ambient_pressure)

ox_liquid_volume = State(initial_liquid_volume)
ox_air_volume = total_downstream_volume - ox_liquid_volume

ox_total_fill_fraction = ox_liquid_volume / total_downstream_volume
ox_raw_wet_length = ox_liquid_volume / line_area
ox_wet_line_length = smooth_min(ox_raw_wet_length, line_length, wet_length_smoothing)
ox_wetted_line_fraction = ox_wet_line_length / line_length

ox_injector_wet_ramp = (ox_total_fill_fraction - injector_wet_start) / (injector_wet_end - injector_wet_start)
ox_injector_liquid_exposure_fraction = smoothstep_state(ox_injector_wet_ramp)

ox_injector_air_exposed_cda = ox_injector_cda * (1.0 - ox_injector_liquid_exposure_fraction)
ox_injector_liquid_exposed_cda = ox_injector_cda * ox_injector_liquid_exposure_fraction

OxTank = SaturatedNitrousTank(
    "Ox Tank",
    Priming,
    temperature=ox_tank_temperature,
    liquid_mass=ox_tank_liquid_mass,
    total_mass=ox_tank_mass,
    internal_energy=ox_tank_internal_energy,
    mass_flow_out=ox_main_valve_mass_flow,
    pressure=ox_tank_pressure,
)

OxSourceLiquid = Lookup(
    "Ox Source Liquid",
    Priming,
    nitrous_line_liquid,
    pressure=ox_tank_pressure,
    temperature=ox_tank_temperature,
    outputs=("density", "enthalpy", "entropy"),
)

OxPrimingLiquid = Lookup(
    "Ox Priming Liquid",
    Priming,
    nitrous_line_liquid,
    pressure=ox_injector_pressure,
    temperature=ox_tank_temperature,
    outputs=("density", "enthalpy", "entropy"),
)

OxSharedAir = Lookup(
    "Ox Shared Air",
    Priming,
    Fluid,
    "Air",
    pressure=ox_air_pressure,
    temperature=air_temperature,
)

OxMainValve = DischargeCoefficient(
    "Ox Main Valve",
    Priming,
    upstream_pressure=OxSourceLiquid.pressure,
    downstream_pressure=ox_valve_outlet_pressure,
    density=OxSourceLiquid.density,
    discharge_coefficient=1.0,
    cross_sectional_area=OxMainValveCdaCommand,
    mass_flow=ox_main_valve_mass_flow,
)

OxValveOutletJunction = Volume(
    "Ox Valve Outlet Junction",
    Priming,
    pressure=ox_valve_outlet_pressure,
    mass_flow_in=OxMainValve.mass_flow,
    mass_flow_out=ox_wet_line_mass_flow,
)

OxWetLiquidLine = DarcyWeisbach(
    "Ox Wet Liquid Line",
    Priming,
    mass_flow=ox_wet_line_mass_flow,
    upstream_pressure=ox_valve_outlet_pressure,
    downstream_pressure=OxPrimingLiquid.pressure,
    length=ox_wet_line_length,
    hydraulic_diameter=line_diameter,
    cross_sectional_area=line_area,
    density=OxPrimingLiquid.density,
    friction_factor=0.02,
)

OxInjectorAirOutlet = CompressibleOrifice(
    "Ox Injector Air Outlet",
    Priming,
    upstream_total_pressure=OxSharedAir.pressure,
    upstream_total_temperature=OxSharedAir.temperature,
    downstream_pressure=ambient_pressure,
    discharge_coefficient=1.0,
    cross_sectional_area=ox_injector_air_exposed_cda,
    gas_constant=OxSharedAir.gas_constant,
    specific_heat_ratio=OxSharedAir.gamma,
    upstream_static_enthalpy=OxSharedAir.enthalpy,
    upstream_static_temperature=OxSharedAir.temperature,
    mass_flow=ox_injector_air_mass_flow,
)

OxInjectorLiquidOutlet = NHNEOrifice(
    "Ox Injector Liquid Outlet",
    Priming,
    fluid="NitrousOxide",
    upstream_pressure=OxPrimingLiquid.pressure,
    upstream_temperature=ox_tank_temperature,
    downstream_pressure=chamber_pressure,
    discharge_coefficient=ox_injector_nhne_cd,
    cross_sectional_area=ox_injector_liquid_exposed_cda,
    mass_flow=ox_injector_liquid_mass_flow,
)

OxPrimingLiquidVolume = Volume(
    "Ox Priming Liquid Volume",
    Priming,
    volume=ox_liquid_volume,
    pressure=OxPrimingLiquid.pressure,
    density=OxPrimingLiquid.density,
    mass_flow_in=OxWetLiquidLine.mass_flow,
    mass_flow_out=OxInjectorLiquidOutlet.mass_flow,
)

OxSharedAirVolume = Volume(
    "Ox Shared Air Volume",
    Priming,
    volume=ox_air_volume,
    pressure=OxSharedAir.pressure,
    density=OxSharedAir.density,
    mass_flow_in=0.0,
    mass_flow_out=OxInjectorAirOutlet.mass_flow,
)

OxInterfacePressureBalance = Balance(
    "Ox Interface Pressure Balance",
    Priming,
    variable=ox_liquid_volume,
    function=OxPrimingLiquid.pressure - OxSharedAir.pressure,
)


# -----------------------------------------------------------------------------
# Ignition permissive sensors and bluelines
# -----------------------------------------------------------------------------

FIPT_blueline = fplt.Trace(
    x=[0.0, t_final],
    y=[150.0, 150.0],
    name="FIPT Ignition Blueline",
    role="blueline",
)

OIPT_blueline = fplt.Trace(
    x=[0.0, t_final],
    y=[150.0, 150.0],
    name="OIPT Ignition Blueline",
    role="blueline",
)

FIPT = Sensor(
    "FIPT",
    Priming,
    reading=FuelPrimingLiquid.pressure / psia_to_pa,
    conditions=FIPT_blueline,
)

OIPT = Sensor(
    "OIPT",
    Priming,
    reading=OxPrimingLiquid.pressure / psia_to_pa,
    conditions=OIPT_blueline,
)


# -----------------------------------------------------------------------------
# Ignition command
# -----------------------------------------------------------------------------

ignition_command = State(0.0)

ignition_command_trace = fplt.Trace.constant(
    "Ignition Command",
    x=fuel_main_valve_command.x,
    y=1.0,
    role="command",
)

Startup.command(
    ignition_command,
    ignition_command_trace,
    condition=[
        (FIPT, "FIPT Ignition Blueline"),
        (OIPT, "OIPT Ignition Blueline"),
    ],
)


# -----------------------------------------------------------------------------
# Steady-state initialization
# -----------------------------------------------------------------------------

SteadyState(Priming).solve(
    verbose=True,
    ignore_balances=[
        "Fuel Interface Pressure Balance",
        "Ox Interface Pressure Balance",
    ],
    filename=filename,
)


# -----------------------------------------------------------------------------
# Chamber, nozzle, and physical combustion progress
# -----------------------------------------------------------------------------

mixture_ratio = State(mixture_ratio_map_min)

ChamberGasMap = Map.from_hdf5(
    "Chamber Gas Map",
    Priming,
    filename,
    group="products",
    inputs={
        "chamber_pressure": chamber_pressure,
        "mixture_ratio": mixture_ratio,
    },
)

injector_total_mass_flow = (
    OxInjectorLiquidOutlet.mass_flow
    + FuelInjectorLiquidOutlet.mass_flow
)

chamber_gas_inventory = ChamberGasMap.density * chamber_volume

combustion_residence_time = chamber_gas_inventory / smooth_max(
    injector_total_mass_flow,
    minimum_combustion_mass_flow,
    1.0e-8,
)

combustion_residence_time = smooth_max(
    combustion_residence_time,
    minimum_combustion_residence_time,
    1.0e-9,
)

combustion_progress = State(0.0)

CombustionProgress = FirstOrderProgress(
    "Combustion Progress",
    Priming,
    command=ignition_command,
    progress=combustion_progress,
    time_constant=combustion_residence_time,
)


def mixture_ratio_update(t, progress, ox_mdot, fuel_mdot):
    """Update the map mixture ratio from injector liquid flows."""
    if progress < 1.0e-3:
        return mixture_ratio_map_min

    if fuel_mdot <= 0.0:
        return mixture_ratio_map_min

    value = ox_mdot / fuel_mdot

    if value < mixture_ratio_map_min:
        return mixture_ratio_map_min

    if value > mixture_ratio_map_max:
        return mixture_ratio_map_max

    return value


MixtureRatioUpdate = Sequence(
    "Mixture Ratio Update",
    Priming,
    target=mixture_ratio,
    function=mixture_ratio_update,
    inputs=[
        combustion_progress,
        OxInjectorLiquidOutlet.mass_flow,
        FuelInjectorLiquidOutlet.mass_flow,
    ],
)

reacted_propellant_mass_flow = combustion_progress * injector_total_mass_flow
unreacted_propellant_mass_flow = (1.0 - combustion_progress) * injector_total_mass_flow

Nozzle = IsentropicNozzle(
    "Nozzle",
    Priming,
    upstream_total_pressure=chamber_pressure,
    upstream_total_temperature=ChamberGasMap.temperature,
    ambient_pressure=ambient_pressure,
    specific_heat_ratio=ChamberGasMap.gamma,
    gas_constant=ChamberGasMap.gas_constant,
    throat_area=nozzle_throat_area / eta_cstar,
    expansion_ratio=nozzle_expansion_ratio,
)

effective_exit_mass_flow = unreacted_propellant_mass_flow + Nozzle.mass_flow

Thrust = NozzleThrust(
    "Thrust",
    Priming,
    specific_heat_ratio=ChamberGasMap.gamma,
    chamber_pressure=chamber_pressure,
    ambient_pressure=ambient_pressure,
    throat_area=nozzle_throat_area,
    expansion_ratio=nozzle_expansion_ratio,
    mass_flow=Nozzle.mass_flow,
)

Chamber = Volume(
    "Combustion Chamber",
    Priming,
    pressure=chamber_pressure,
    volume=chamber_volume,
    density=ChamberGasMap.density,
    mass_flow_in=reacted_propellant_mass_flow,
    mass_flow_out=Nozzle.mass_flow,
)


# -----------------------------------------------------------------------------
# Tracks
# -----------------------------------------------------------------------------

Priming.track("Fuel Main Valve CdA Command [m2]", FuelMainValveCdaCommand)
Priming.track("Ox Main Valve CdA Command [m2]", OxMainValveCdaCommand)

Priming.track("Fuel Valve Outlet Pressure [psia]", fuel_valve_outlet_pressure / psia_to_pa)
Priming.track("Fuel Injector Pressure [psia]", FuelPrimingLiquid.pressure / psia_to_pa)
Priming.track("Ox Valve Outlet Pressure [psia]", ox_valve_outlet_pressure / psia_to_pa)
Priming.track("Ox Injector Pressure [psia]", OxPrimingLiquid.pressure / psia_to_pa)
Priming.track("Chamber Pressure [psia]", chamber_pressure / psia_to_pa)
Priming.track("Ox Tank Pressure [psia]", ox_tank_pressure / psia_to_pa)
Priming.track("Ox Tank Temperature [K]", ox_tank_temperature)
Priming.track("Ox Tank Liquid Mass [kg]", ox_tank_liquid_mass)
Priming.track("Fuel Source Pressure [psia]", fuel_source_pressure / psia_to_pa)

Priming.track("Fuel Inlet Mass Flow [kg/s]", FuelWetLiquidLine.mass_flow)
Priming.track("Fuel Injector Air Outlet Mass Flow [kg/s]", FuelInjectorAirOutlet.mass_flow)
Priming.track("Fuel Injector Liquid Outlet Mass Flow [kg/s]", FuelInjectorLiquidOutlet.mass_flow)

Priming.track("Ox Inlet Mass Flow [kg/s]", OxWetLiquidLine.mass_flow)
Priming.track("Ox Injector Air Outlet Mass Flow [kg/s]", OxInjectorAirOutlet.mass_flow)
Priming.track("Ox Injector Liquid Outlet Mass Flow [kg/s]", OxInjectorLiquidOutlet.mass_flow)

Priming.track("Injector Total Mass Flow [kg/s]", injector_total_mass_flow)
Priming.track("Reacted Propellant Mass Flow [kg/s]", reacted_propellant_mass_flow)
Priming.track("Unreacted Propellant Mass Flow [kg/s]", unreacted_propellant_mass_flow)
Priming.track("Effective Exit Mass Flow [kg/s]", effective_exit_mass_flow)
Priming.track("Nozzle Mass Flow [kg/s]", Nozzle.mass_flow)
Priming.track("Thrust [N]", Thrust.thrust)
Priming.track("Thrust Coefficient [-]", Thrust.thrust_coefficient)
Priming.track("Specific Impulse [s]", Thrust.specific_impulse)

Priming.track("Fuel Filled Volume [in3]", fuel_liquid_volume / in3_to_m3)
Priming.track("Ox Filled Volume [in3]", ox_liquid_volume / in3_to_m3)

Priming.track("Fuel Total Fill Fraction [-]", fuel_total_fill_fraction)
Priming.track("Fuel Wetted Line Fraction [-]", fuel_wetted_line_fraction)
Priming.track("Fuel Injector Liquid Exposure Fraction [-]", fuel_injector_liquid_exposure_fraction)

Priming.track("Ox Total Fill Fraction [-]", ox_total_fill_fraction)
Priming.track("Ox Wetted Line Fraction [-]", ox_wetted_line_fraction)
Priming.track("Ox Injector Liquid Exposure Fraction [-]", ox_injector_liquid_exposure_fraction)

Priming.track("Fuel Injector Air-Exposed CdA [m2]", fuel_injector_air_exposed_cda)
Priming.track("Fuel Injector Liquid-Exposed CdA [m2]", fuel_injector_liquid_exposed_cda)
Priming.track("Ox Injector Air-Exposed CdA [m2]", ox_injector_air_exposed_cda)
Priming.track("Ox Injector Liquid-Exposed CdA [m2]", ox_injector_liquid_exposed_cda)

# NHNE and ox-line liquid diagnostics.
Priming.track("Ox NHNE Kappa [-]", OxInjectorLiquidOutlet.kappa)
Priming.track("Ox NHNE G_SPI [kg/m2/s]", OxInjectorLiquidOutlet.G_SPI)
Priming.track("Ox NHNE G_HEM [kg/m2/s]", OxInjectorLiquidOutlet.G_HEM)
Priming.track("Ox NHNE G_NHNE [kg/m2/s]", OxInjectorLiquidOutlet.G_NHNE)
Priming.track("Ox NHNE Upstream Density [kg/m3]", OxInjectorLiquidOutlet.upstream_density)
Priming.track("Ox Line Liquid Density [kg/m3]", OxPrimingLiquid.density)

Priming.track("Ignition Command [-]", ignition_command)
Priming.track("Combustion Progress [-]", combustion_progress)
Priming.track("Combustion Residence Time [s]", combustion_residence_time)
Priming.track("Mixture Ratio", mixture_ratio)


# -----------------------------------------------------------------------------
# Transient solve
# -----------------------------------------------------------------------------

Transient(Priming).solve(
    dt=dt,
    t_final=t_final,
    verbose=True,
    statistics=True,
    filename=filename,
)


# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------

result = fplt.open(filename).at(
    "Dual_Propellant_Priming/transient/tracks"
)

fuel_valve_cda = result.trace(
    y="Fuel Main Valve CdA Command [m2]",
    x="time",
    name="Fuel Main Valve CdA",
    role="command",
)

ox_valve_cda = result.trace(
    y="Ox Main Valve CdA Command [m2]",
    x="time",
    name="Ox Main Valve CdA",
    role="command",
)

result.plot(
    y=[fuel_valve_cda, ox_valve_cda],
    xlabel="Time [s]",
    ylabel="Main valve CdA [m2]",
    title="Main Valve Commands",
)

fuel_valve_outlet_pressure = result.trace(
    y="Fuel Valve Outlet Pressure [psia]",
    x="time",
    name="Fuel Valve Outlet",
)

fuel_injector_pressure = result.trace(
    y="Fuel Injector Pressure [psia]",
    x="time",
    name="Fuel Injector",
)

ox_valve_outlet_pressure = result.trace(
    y="Ox Valve Outlet Pressure [psia]",
    x="time",
    name="Ox Valve Outlet",
)

ox_injector_pressure = result.trace(
    y="Ox Injector Pressure [psia]",
    x="time",
    name="Ox Injector",
)

chamber_pressure_trace = result.trace(
    y="Chamber Pressure [psia]",
    x="time",
    name="Chamber Pressure",
)

result.plot(
    y=[
        fuel_valve_outlet_pressure,
        fuel_injector_pressure,
        ox_valve_outlet_pressure,
        ox_injector_pressure,
        chamber_pressure_trace,
        FIPT_blueline,
        OIPT_blueline,
    ],
    xlabel="Time [s]",
    ylabel="Pressure [psia]",
    title="Valve Outlet, Injector, and Chamber Pressures",
)

fuel_inlet_mdot = result.trace(
    y="Fuel Inlet Mass Flow [kg/s]",
    x="time",
    name="Fuel Inlet",
)

fuel_liquid_out_mdot = result.trace(
    y="Fuel Injector Liquid Outlet Mass Flow [kg/s]",
    x="time",
    name="Fuel Injector Liquid Outlet",
)

ox_inlet_mdot = result.trace(
    y="Ox Inlet Mass Flow [kg/s]",
    x="time",
    name="Ox Inlet",
)

ox_liquid_out_mdot = result.trace(
    y="Ox Injector Liquid Outlet Mass Flow [kg/s]",
    x="time",
    name="Ox Injector Liquid Outlet (NHNE)",
)

result.plot(
    y=[
        fuel_inlet_mdot,
        fuel_liquid_out_mdot,
        ox_inlet_mdot,
        ox_liquid_out_mdot,
    ],
    xlabel="Time [s]",
    ylabel="Liquid mass flow [kg/s]",
    title="Liquid Inlet and Injector Outlet Mass Flows",
)

fuel_air_out_mdot = result.trace(
    y="Fuel Injector Air Outlet Mass Flow [kg/s]",
    x="time",
    name="Fuel Injector Air Outlet",
)

ox_air_out_mdot = result.trace(
    y="Ox Injector Air Outlet Mass Flow [kg/s]",
    x="time",
    name="Ox Injector Air Outlet",
)

result.plot(
    y=[fuel_air_out_mdot, ox_air_out_mdot],
    xlabel="Time [s]",
    ylabel="Air mass flow [kg/s]",
    title="Injector Air Outlet Mass Flow",
)

injector_total_mdot = result.trace(
    y="Injector Total Mass Flow [kg/s]",
    x="time",
    name="Injector Total",
)

reacted_mdot = result.trace(
    y="Reacted Propellant Mass Flow [kg/s]",
    x="time",
    name="Reacted Propellant",
)

unreacted_mdot = result.trace(
    y="Unreacted Propellant Mass Flow [kg/s]",
    x="time",
    name="Unreacted Propellant",
)

exit_mdot = result.trace(
    y="Effective Exit Mass Flow [kg/s]",
    x="time",
    name="Effective Exit",
)

nozzle_mdot = result.trace(
    y="Nozzle Mass Flow [kg/s]",
    x="time",
    name="Nozzle",
)

result.plot(
    y=[injector_total_mdot, reacted_mdot, unreacted_mdot, exit_mdot, nozzle_mdot],
    xlabel="Time [s]",
    ylabel="Mass flow [kg/s]",
    title="Injector, Combustion, Bypass, and Nozzle Flows",
)

fuel_filled_volume = result.trace(
    y="Fuel Filled Volume [in3]",
    x="time",
    name="Fuel Filled Volume",
)

ox_filled_volume = result.trace(
    y="Ox Filled Volume [in3]",
    x="time",
    name="Ox Filled Volume",
)

result.plot(
    y=[fuel_filled_volume, ox_filled_volume],
    xlabel="Time [s]",
    ylabel="Filled volume [in3]",
    title="Filled Downstream Volume",
)

fuel_total_fill = result.trace(
    y="Fuel Total Fill Fraction [-]",
    x="time",
    name="Fuel Total Fill",
)

ox_total_fill = result.trace(
    y="Ox Total Fill Fraction [-]",
    x="time",
    name="Ox Total Fill",
)

fuel_wetted_line = result.trace(
    y="Fuel Wetted Line Fraction [-]",
    x="time",
    name="Fuel Wetted Line",
)

ox_wetted_line = result.trace(
    y="Ox Wetted Line Fraction [-]",
    x="time",
    name="Ox Wetted Line",
)

fuel_injector_exposure = result.trace(
    y="Fuel Injector Liquid Exposure Fraction [-]",
    x="time",
    name="Fuel Injector Liquid Exposure",
)

ox_injector_exposure = result.trace(
    y="Ox Injector Liquid Exposure Fraction [-]",
    x="time",
    name="Ox Injector Liquid Exposure",
)

result.plot(
    y=[
        fuel_total_fill,
        ox_total_fill,
        fuel_wetted_line,
        ox_wetted_line,
        fuel_injector_exposure,
        ox_injector_exposure,
    ],
    xlabel="Time [s]",
    ylabel="Fraction [-]",
    title="Fill, Line Wetting, and Injector Liquid Exposure",
)

fuel_air_cda = result.trace(
    y="Fuel Injector Air-Exposed CdA [m2]",
    x="time",
    name="Fuel Air-Exposed CdA",
)

fuel_liquid_cda = result.trace(
    y="Fuel Injector Liquid-Exposed CdA [m2]",
    x="time",
    name="Fuel Liquid-Exposed CdA",
)

ox_air_cda = result.trace(
    y="Ox Injector Air-Exposed CdA [m2]",
    x="time",
    name="Ox Air-Exposed CdA",
)

ox_liquid_cda = result.trace(
    y="Ox Injector Liquid-Exposed CdA [m2]",
    x="time",
    name="Ox Liquid-Exposed CdA",
)

result.plot(
    y=[fuel_air_cda, fuel_liquid_cda, ox_air_cda, ox_liquid_cda],
    xlabel="Time [s]",
    ylabel="Injector phase-exposed CdA [m2]",
    title="Injector Phase-Exposed CdA",
)

nhne_g_spi = result.trace(
    y="Ox NHNE G_SPI [kg/m2/s]",
    x="time",
    name="G_SPI",
)

nhne_g_hem = result.trace(
    y="Ox NHNE G_HEM [kg/m2/s]",
    x="time",
    name="G_HEM",
)

nhne_g = result.trace(
    y="Ox NHNE G_NHNE [kg/m2/s]",
    x="time",
    name="G_NHNE",
)

result.plot(
    y=[nhne_g_spi, nhne_g_hem, nhne_g],
    xlabel="Time [s]",
    ylabel="Mass flux [kg/m2/s]",
    title="Ox Injector NHNE Mass Fluxes",
)

nhne_kappa = result.trace(
    y="Ox NHNE Kappa [-]",
    x="time",
    name="Kappa",
)

result.plot(
    y=nhne_kappa,
    xlabel="Time [s]",
    ylabel="Kappa [-]",
    title="Ox Injector NHNE Non-Equilibrium Parameter",
)

nhne_rho = result.trace(
    y="Ox NHNE Upstream Density [kg/m3]",
    x="time",
    name="NHNE Upstream Density",
)

line_rho = result.trace(
    y="Ox Line Liquid Density [kg/m3]",
    x="time",
    name="Ox Line Liquid Density",
)

result.plot(
    y=[nhne_rho, line_rho],
    xlabel="Time [s]",
    ylabel="Density [kg/m3]",
    title="Ox Liquid Density Consistency (Linearized Liquid Model)",
)

mr = result.trace(
    y="Mixture Ratio",
    x="time",
    name="Mixture Ratio",
)

result.plot(
    y=mr,
    xlabel="Time [s]",
    ylabel="Mixture Ratio",
    title="Startup MR",
)

ignition_command_plot = result.trace(
    y="Ignition Command [-]",
    x="time",
    name="Ignition Command",
)

combustion_progress_plot = result.trace(
    y="Combustion Progress [-]",
    x="time",
    name="Combustion Progress",
)

result.plot(
    y=[ignition_command_plot, combustion_progress_plot],
    xlabel="Time [s]",
    ylabel="Fraction [-]",
    title="Ignition Command and Combustion Progress",
)

residence_time_plot = result.trace(
    y="Combustion Residence Time [s]",
    x="time",
    name="Residence Time",
)

result.plot(
    y=residence_time_plot,
    xlabel="Time [s]",
    ylabel="Time [s]",
    title="Combustion Residence Time",
)

ox_tank_pressure_trace = result.trace(
    y="Ox Tank Pressure [psia]",
    x="time",
    name="Ox Tank Pressure",
)

result.plot(
    y=[ox_tank_pressure_trace, ox_injector_pressure],
    xlabel="Time [s]",
    ylabel="Pressure [psia]",
    title="Ox Tank and Injector Pressure",
)

ox_tank_temperature_trace = result.trace(
    y="Ox Tank Temperature [K]",
    x="time",
    name="Ox Tank Temperature",
)

result.plot(
    y=ox_tank_temperature_trace,
    xlabel="Time [s]",
    ylabel="Temperature [K]",
    title="Ox Tank Temperature",
)

ox_tank_liquid_mass_trace = result.trace(
    y="Ox Tank Liquid Mass [kg]",
    x="time",
    name="Ox Tank Liquid Mass",
)

result.plot(
    y=ox_tank_liquid_mass_trace,
    xlabel="Time [s]",
    ylabel="Mass [kg]",
    title="Ox Tank Liquid Mass",
)

thrust_trace = result.trace(
    y="Thrust [N]",
    x="time",
    name="Thrust",
)

result.plot(
    y=thrust_trace,
    xlabel="Time [s]",
    ylabel="Thrust [N]",
    title="Thrust Curve",
)

isp_trace = result.trace(
    y="Specific Impulse [s]",
    x="time",
    name="Isp",
)

result.plot(
    y=isp_trace,
    xlabel="Time [s]",
    ylabel="Specific impulse [s]",
    title="Specific Impulse",
)

fplt.show()
