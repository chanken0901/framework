"""Resolve version-2 scenario choices and construct a solver case."""

import copy
import json

from case_input import DEFAULT_NRBC_DELTA_R, DELGADO_DEJOAN_2008, nested
from case_support.case_placeholders import REQUIRED


GPE_SCENARIOS = ("quantum_taylor_green", "smoothed_random_phase")
SCENARIOS = (
    "taylor_green", "hit", "uniform_flow", "uniform_rest", "imported_turbulence",
    "temporal_planar_jet",
    "shock_turbulence_interaction", "shock_tube_turbulence_interaction",
)
CHOICES = {
    "scenario": SCENARIOS,
    "grid": ("uniform", "sinh", "atanh"),
    "viscosity": ("inviscid", "constant", "sutherland"),
    "convection": ("keep2", "keep6", "weno5z_roe", "hybrid_keep6_weno5z"),
    "forcing": ("none", "petersen_livescu", "watanabe2021"),
}


def validate_simulation(design):
    version = design.get("schema_version")
    if version not in (1, 2):
        raise ValueError("environment design.schema_version must be 1 or 2")
    if version == 1:
        if "simulation" in design:
            raise ValueError("simulation requires schema_version: 2")
        return None
    model = str(design.get("model", {}).get("name") or "").lower()
    if model == "gpe":
        simulation = design.get("simulation", {})
        if not isinstance(simulation, dict) or set(simulation) - {"scenario"}:
            raise ValueError("GPE simulation accepts only simulation.scenario")
        scenario = simulation.get("scenario", "quantum_taylor_green")
        if scenario not in GPE_SCENARIOS:
            raise ValueError(f"GPE simulation.scenario must be one of {', '.join(GPE_SCENARIOS)}")
        return {"scenario": scenario}
    if model != "nse":
        raise ValueError("schema_version: 2 requires model.name: nse or gpe")
    simulation = design.get("simulation")
    if not isinstance(simulation, dict) or "scenario" not in simulation:
        raise ValueError("schema_version: 2 requires simulation.scenario")
    unknown = set(simulation) - set(CHOICES) - {
        "fluctuating_hydrodynamics", "noise_enabled", "hit_spectrum", "nrbc_formulation"
    }
    if unknown:
        raise ValueError("unknown simulation choices: " + ", ".join(sorted(unknown)) + "; numerical parameters belong in case.yaml")
    jet = simulation["scenario"] == "temporal_planar_jet"
    defaults = {"grid": "atanh" if jet else "uniform", "viscosity": "sutherland", "forcing": "none",
                "convection": "hybrid_keep6_weno5z" if "shock" in str(simulation["scenario"]) else "keep6",
                "fluctuating_hydrodynamics": False}
    result = {**defaults, **simulation}
    for key, values in CHOICES.items():
        if result[key] not in values:
            raise ValueError(f"simulation.{key} must be one of {', '.join(values)}")
    if not isinstance(result["fluctuating_hydrodynamics"], bool):
        raise ValueError("simulation.fluctuating_hydrodynamics must be true or false")
    if "noise_enabled" in result:
        if not result["fluctuating_hydrodynamics"]:
            raise ValueError("simulation.noise_enabled requires fluctuating_hydrodynamics: true")
        if not isinstance(result["noise_enabled"], bool):
            raise ValueError("simulation.noise_enabled must be true or false")
    scenario = result["scenario"]
    if jet:
        options = nested(design, "case.settings.boundary.non_reflecting", {})
        if not isinstance(options, dict):
            raise ValueError("case.settings.boundary.non_reflecting must be a mapping")
        configured = options.get("formulation")
        if configured is None and ("relaxation_strength" in options or "length_scale" in options):
            # Preserve standalone designs written before the new formulation.
            configured = "characteristic_relaxation"
        result.setdefault("nrbc_formulation", configured or DELGADO_DEJOAN_2008)
        if result["nrbc_formulation"] not in (DELGADO_DEJOAN_2008, "characteristic_relaxation"):
            raise ValueError("simulation.nrbc_formulation must be delgado_dejoan_2008 or characteristic_relaxation")
        if configured and configured != result["nrbc_formulation"]:
            raise ValueError("simulation.nrbc_formulation and case.settings.boundary.non_reflecting.formulation disagree")
    elif "nrbc_formulation" in result:
        raise ValueError("simulation.nrbc_formulation requires scenario: temporal_planar_jet")
    if "hit_spectrum" in result:
        if scenario != "hit":
            raise ValueError("simulation.hit_spectrum requires scenario: hit")
        if result["hit_spectrum"] not in ("johnsen", "pope"):
            raise ValueError("simulation.hit_spectrum must be johnsen or pope")
    if "shock" in scenario and result["convection"] not in {"weno5z_roe", "hybrid_keep6_weno5z"}:
        raise ValueError("shock scenarios require weno5z_roe or hybrid_keep6_weno5z")
    if jet and (result["grid"] != "atanh" or result["viscosity"] != "sutherland"):
        raise ValueError("temporal_planar_jet requires grid: atanh and viscosity: sutherland")
    if result["grid"] != "uniform" and scenario not in {"taylor_green", "uniform_flow", "uniform_rest", "temporal_planar_jet"}:
        raise ValueError(f"{result['grid']} grids do not support {scenario}")
    if result["forcing"] != "none" and (result["grid"] != "uniform" or "shock" in scenario):
        raise ValueError("spectral forcing requires a uniform periodic scenario")
    if result["forcing"] == "watanabe2021" and result["viscosity"] == "inviscid":
        raise ValueError("watanabe2021 forcing requires viscous transport")
    if result["forcing"] == "watanabe2021" and (
        result["convection"] not in {"keep6", "hybrid_keep6_weno5z"}
        or result["fluctuating_hydrodynamics"]
    ):
        raise ValueError("watanabe2021 generation requires KEEP6/CENTRAL6 without fluctuating hydrodynamics")
    if result["fluctuating_hydrodynamics"]:
        if result["viscosity"] == "inviscid":
            raise ValueError("fluctuating hydrodynamics requires viscous transport")
        if scenario not in {"taylor_green", "hit", "uniform_flow", "uniform_rest", "temporal_planar_jet"}:
            raise ValueError("this scenario is not supported by the fluctuating-hydrodynamics generator")
    return result


def configure_case_source(design, simulation):
    """Select the base template; v2 does not accept competing template selections."""
    if simulation is None:
        return
    case = design.setdefault("case", {})
    case["create"] = True
    prefix = "ScriptLibrary/RunEnvironment/case_templates/"
    if simulation["scenario"] in GPE_SCENARIOS:
        case["template"] = prefix + f"gpe_{simulation['scenario']}.yaml"
        case["extension_templates"] = {}
    elif simulation["fluctuating_hydrodynamics"]:
        case["template"] = prefix + "nse_fluctuating.yaml"
        extension = ("temporal_planar_jet_fh.yaml" if simulation["scenario"] == "temporal_planar_jet"
                     else "fluctuating_hydrodynamics.yaml")
        case["extension_templates"] = {
            "fluctuating_hydrodynamics": prefix + "extensions/" + extension}
    else:
        case["template"] = prefix + "nse.yaml"
        case["extension_templates"] = {}


def scenario_case(base, simulation):
    """Materialize only the selected features, with conspicuous mandatory inputs."""
    case = copy.deepcopy(base)
    scenario = simulation["scenario"]
    if scenario == "smoothed_random_phase":
        # The SRP_a benchmark supplies a complete grid and time integration.
        return case
    for key in ("nx", "ny", "nz", "x_min", "x_max", "y_min", "y_max", "z_min", "z_max"):
        case["grid"][key] = REQUIRED
    if scenario == "quantum_taylor_green":
        for key in ("dt", "t_max", "nsteps"):
            case["time"][key] = REQUIRED
        return case
    branches = {
        "taylor_green": ("taylor_green",), "hit": ("hit",), "uniform_flow": (),
        "uniform_rest": (), "temporal_planar_jet": ("temporal_planar_jet",),
        "imported_turbulence": ("imported_turbulence",),
        "shock_turbulence_interaction": ("imported_turbulence", "planar_shock"),
        "shock_tube_turbulence_interaction": ("imported_turbulence", "shock_tube"),
    }
    flow = {"type": scenario, **{key: case["flow"][key] for key in branches[scenario]}}
    case["flow"] = flow
    if scenario == "taylor_green":
        flow["taylor_green"]["amplitude"] = REQUIRED
    if scenario == "hit":
        for key in ("turbulent_mach_number", "turbulent_reynolds_number"):
            flow["hit"][key] = REQUIRED
        # Keep both parameter blocks so users can switch spectrum in an existing case.
        if "hit_spectrum" in simulation:
            flow["hit"]["spectrum"]["type"] = simulation["hit_spectrum"]
    def state():
        return {"density": REQUIRED, "velocity": [0.0, 0.0, 0.0], "pressure": REQUIRED}
    if scenario == "uniform_flow":
        flow["uniform_state"] = state()
    if scenario == "uniform_rest":
        # Rounded 1/gamma for the default gamma=1.4, editable in case.yaml.
        flow["uniform_state"] = {"density": 1.0, "pressure": 0.714286}
    if "imported_turbulence" in flow:
        imported = flow["imported_turbulence"]
        imported.update(file=REQUIRED, x_start=REQUIRED, blend_cells=0)
        if "shock" in scenario:
            imported.pop("background", None)
            imported.pop("velocity_offset", None)
    if "shock_tube" in flow:
        flow["shock_tube"] = {"diaphragm_position": REQUIRED, "driver": state(), "driven": state()}
    if "planar_shock" in flow:
        flow["planar_shock"].update(position=REQUIRED, mach_number=REQUIRED, upstream=state())
    boundary = case["boundary"]
    if "shock" in scenario:
        boundary["faces"]["x_min"] = {"type": "reflective"} if "shock_tube" in flow else {
            "type": "dirichlet", "reference_state": "downstream"}
        reference = "driven" if "shock_tube" in flow else "upstream"
        boundary["faces"]["x_max"] = {"type": "non_reflecting", "reference_state": reference}
        boundary["reference_states"] = {reference: {"source": f"shock_tube.{reference}" if "shock_tube" in flow else f"planar_shock.{reference}"}}
        if "planar_shock" in flow:
            boundary["reference_states"]["downstream"] = {"source": "planar_shock.downstream"}
    if simulation["grid"] != "uniform":
        case["grid"]["mapping"] = {"type": simulation["grid"], "strength": [REQUIRED, REQUIRED, REQUIRED]}
    for key in ("cfl", "t_max", "nsteps"):
        case["time"][key] = REQUIRED
    case["time"]["dt"] = 0.0
    case["time"]["use_fixed_dt"] = False
    physics = case["physics"]["nse"]
    physics["viscosity_model"] = "constant" if simulation["viscosity"] == "inviscid" else simulation["viscosity"]
    physics["reynolds_number"] = 0.0 if simulation["viscosity"] == "inviscid" else REQUIRED
    physics["mach_number"] = REQUIRED
    if scenario == "temporal_planar_jet":
        # Nagata et al. (2018), Sec. II. A small launch check, not DNS resolution.
        physics.update(mach_number=1.6, reynolds_number=14000.0, prandtl_number=0.71,
                       sutherland_ratio=110.4 / 300.0)
        physics.pop("viscosity_temperature_ref", None)  # p*/rho* depends on M_J
        case["grid"].update(nx=96, ny=128, nz=48, x_min=-6.0, x_max=6.0,
                            y_min=-15.0, y_max=15.0, z_min=-3.0, z_max=3.0)
        case["grid"]["mapping"]["strength"] = [0.0, 4.0, 0.0]
        case["time"].update(cfl=0.1, t_max=0.02, nsteps=100, output_frequency=5)
        if simulation.get("nrbc_formulation", DELGADO_DEJOAN_2008) == DELGADO_DEJOAN_2008:
            boundary["non_reflecting"] = {"formulation": DELGADO_DEJOAN_2008, "delta_r": DEFAULT_NRBC_DELTA_R}
        else:
            flow["temporal_planar_jet"].update(sponge_width=8.0, sponge_strength=0.2)
        boundary["reference_states"] = {"ambient": {"source": "temporal_planar_jet.ambient"}}
        for face in ("y_min", "y_max"):
            boundary["faces"][face] = {"type": "non_reflecting", "reference_state": "ambient"}
    if scenario == "hit" or "imported_turbulence" in flow:
        # These are derived from HIT targets or imported metadata instead.
        physics.pop("mach_number", None)
        physics.pop("reynolds_number", None)
    numerics = case["numerics"]
    convection = simulation["convection"]
    numerics["convective_scheme"] = "hybrid" if convection.startswith("hybrid_") else convection
    if numerics["convective_scheme"] != "hybrid":
        numerics.pop("hybrid", None)
    if simulation["viscosity"] == "inviscid":
        numerics["viscous_scheme"] = "none"
    elif convection in {"keep2", "weno5z_roe"}:
        numerics["viscous_scheme"] = "fv2"
    if simulation["fluctuating_hydrodynamics"]:
        numerics["viscous_scheme"] = "central6"
    forcing = simulation["forcing"]
    case["forcing"] = {"type": forcing}
    if forcing != "none":
        case["forcing"][forcing] = copy.deepcopy(base["forcing"][forcing])
        if forcing == "petersen_livescu":
            case["forcing"][forcing]["target"] = {"type": "direct", "direct": {"dissipation": REQUIRED}}
        else:
            for key in ("turbulent_mach_number", "taylor_reynolds_number"):
                case["forcing"][forcing][key] = REQUIRED
    return case


def dump_case_yaml(document):
    """Small deterministic YAML writer; JSON scalars/flow arrays are valid YAML."""
    lines = ["# Fill every __REQUIRED__ value before --prepare. See docs/README.md."]
    if document.get("flow", {}).get("type") == "temporal_planar_jet":
        lines = ["# 初期設定は短時間の動作確認用です。論文の格子数は nx=2200, ny=1400, nz=1100 です。",
                 "# Mach 数は physics.nse.mach_number で指定します。圧力と温度基準は自動換算されます。"]
    def emit(value, indent):
        for key, child in value.items():
            prefix = " " * indent + str(key) + ":"
            if isinstance(child, dict) and child:
                lines.append(prefix)
                emit(child, indent + 2)
            else:
                lines.append(prefix + " " + json.dumps(child, ensure_ascii=False, default=str, allow_nan=False))
            if indent == 0:
                lines.append("")
    emit(document, 0)
    return "\n".join(lines)
