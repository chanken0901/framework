"""Scenario generation and non-destructive same-number regeneration."""
import copy
import json
import math
import shutil
import sys
import subprocess
import tempfile
import unittest
from argparse import Namespace
from pathlib import Path
from unittest.mock import patch

SCRIPT = Path(__file__).resolve().parents[1]
ROOT = SCRIPT.parents[1]
sys.path.insert(0, str(SCRIPT))
from prepare_environment import prepare, EnvironmentError
from generation.simulation_design import validate_simulation, scenario_case, dump_case_yaml
from case_input import render_case_input, CaseInputError
from case_support.case_placeholders import REQUIRED, required_paths
from generation.environment_replacement import install_environment
from yaml_support import load_yaml


class EnvironmentV2Tests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.design = load_yaml(SCRIPT.parent / "legacy/RunEnvironment/environment.nse.v2.yaml")
        self.design["simulation"]["scenario"] = "taylor_green"
        self.design["simulation"]["convection"] = "keep6"
        self.design["destination"] = {"root": str(self.root / "runs"),
                                      "case_index": str(self.root / "runs/case_index.csv")}
        self.design["source"] = {"framework_root": str(ROOT)}
        self.path = self.root / "design.yaml"

    def generate(self, **changes):
        self.path.write_text(json.dumps(self.design), encoding="utf-8")
        args = Namespace(design=str(self.path), framework_root=None, output=None,
                         model=None, profile=None, case_id=None, overwrite=False,
                         update=False, replace=False, archive=False, archive_format=None, dry_run=False)
        for key, value in changes.items():
            setattr(args, key, value)
        return prepare(args)

    def test_scenario_generates_draft_and_staged_validator_rejects_it(self):
        self.design["simulation"].update(scenario="shock_tube_turbulence_interaction", convection="hybrid_keep6_weno5z")
        output = self.generate()
        case = output / "cases/case0001/case.yaml"
        document = load_yaml(case)
        self.assertEqual(set(document["flow"]), {"type", "shock_tube", "imported_turbulence"})
        self.assertEqual(document["boundary"]["faces"]["x_min"]["type"], "reflective")
        self.assertEqual(document["boundary"]["reference_states"]["driven"]["source"], "shock_tube.driven")
        self.assertFalse((case.parent / "input.dat").exists())
        self.assertTrue((case.parent / "docs/README.md").is_file())
        self.assertTrue((output / "tools/case_support/case_placeholders.py").is_file())
        with self.assertRaisesRegex(CaseInputError, "unset required parameters.*diaphragm_position"):
            render_case_input(case, output / "SolverLibrary/NSE/solver_manifest.yaml", "nse", "cuda_single")
        result = subprocess.run([sys.executable, str(output / "tools/case_input.py"),
            "--case", str(case), "--manifest", str(output / "SolverLibrary/NSE/solver_manifest.yaml"),
            "--model", "nse", "--profile", "cuda_single"], capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("unset required parameters", result.stderr)
        self.assertFalse((case.parent / "input.dat").exists())

    def fill_tgv(self, output):
        path = output / "cases/case0001/case.yaml"
        case = load_yaml(path)
        case["flow"]["taylor_green"]["amplitude"] = 1.0
        case["physics"]["nse"].update(mach_number=0.5, reynolds_number=100.0)
        case["grid"].update(nx=16, ny=16, nz=16, x_min=0.0, x_max=6.283185307179586,
                            y_min=0.0, y_max=6.283185307179586, z_min=0.0, z_max=6.283185307179586)
        case["time"].update(cfl=0.25, t_max=0.1, nsteps=10)
        self.assertEqual(required_paths(case), [])
        path.write_text(dump_case_yaml(case), encoding="utf-8")
        return path

    def test_update_preserves_case_data_and_backups_without_new_number(self):
        output = self.generate()
        case = self.fill_tgv(output)
        original = case.read_bytes()
        (case.parent / "initial_data").mkdir()
        (case.parent / "initial_data/data.bin").write_bytes(b"input-data")
        (output / "results").mkdir()
        (output / "results/result.bin").write_bytes(b"result-data")
        (output / "config/custom.yaml").write_text("user: true", encoding="utf-8")
        (case.parent / "docs/user.md").write_text("notes", encoding="utf-8")
        self.design["simulation"].update(scenario="shock_tube_turbulence_interaction", convection="hybrid_keep6_weno5z")
        updated = self.generate(update=True, case_id="1")
        self.assertEqual(updated, output)
        self.assertEqual(case.read_bytes(), original)
        self.assertEqual((case.parent / "initial_data/data.bin").read_bytes(), b"input-data")
        self.assertEqual((output / "results/result.bin").read_bytes(), b"result-data")
        self.assertEqual((output / "config/custom.yaml").read_text(encoding="utf-8"), "user: true")
        self.assertTrue((case.parent / "input.dat").is_file())
        self.assertTrue(list(case.parent.glob("docs.previous-*/user.md")))
        backups = list((output.parent / ".environment-backups").iterdir())
        self.assertEqual(len(backups), 1)
        self.assertEqual((backups[0] / "cases/case0001/case.yaml").read_bytes(), original)
        self.assertFalse((output.parent / "nse_case0002").exists())

    def test_replace_creates_new_case_and_retains_old_results(self):
        output = self.generate()
        path = self.fill_tgv(output)
        original = path.read_bytes()
        (path.parent / "result.bin").write_bytes(b"old")
        self.design["simulation"].update(scenario="hit")
        self.generate(replace=True, case_id="case0001")
        self.assertEqual(load_yaml(path)["flow"]["type"], "hit")
        self.assertFalse((path.parent / "result.bin").exists())
        backup = next((output.parent / ".environment-backups").iterdir())
        self.assertEqual((backup / "cases/case0001/case.yaml").read_bytes(), original)
        self.assertEqual((backup / "cases/case0001/result.bin").read_bytes(), b"old")

    def test_failed_generation_leaves_old_environment_intact(self):
        output = self.generate()
        case = self.fill_tgv(output)
        original = case.read_bytes()
        with patch("prepare_environment.write_case_documentation", side_effect=RuntimeError("injected generation failure")):
            with self.assertRaisesRegex(RuntimeError, "injected"):
                self.generate(replace=True, case_id="case0001")
        self.assertEqual(case.read_bytes(), original)
        self.assertFalse((output.parent / ".environment-backups").exists())

    def test_dry_run_does_not_change_existing_case(self):
        output = self.generate()
        before = {p.relative_to(output): p.stat().st_mtime_ns for p in output.rglob("*") if p.is_file()}
        self.generate(update=True, case_id="case0001", dry_run=True)
        after = {p.relative_to(output): p.stat().st_mtime_ns for p in output.rglob("*") if p.is_file()}
        self.assertEqual(before, after)
        self.assertFalse((output.parent / ".environment-backups").exists())

    def test_fluctuating_generation_prefills_si_reference_in_sidecar(self):
        self.design["simulation"].update(viscosity="sutherland", fluctuating_hydrodynamics=True)
        output = self.generate()
        extension = output / "cases/case0001/config/fluctuating_hydrodynamics.yaml"
        settings = load_yaml(extension)["config"]
        self.assertNotIn("boltzmann_number", settings)
        self.assertEqual(settings["reference"], {"density": 1.225, "length": 1e-5, "gas_constant": 287.05})
        self.assertEqual(required_paths(settings), [])
        self.assertIn("kg/m^3", extension.read_text(encoding="utf-8"))
        self.assertFalse((extension.parent.parent / "input.dat").exists())
        case = load_yaml(output / "cases/case0001/case.yaml")
        self.assertEqual(case["numerics"]["viscous_scheme"], "central6")
        self.assertEqual(case["physics"]["nse"]["viscosity_model"], "sutherland")
        self.design["simulation"]["viscosity"] = "inviscid"
        with self.assertRaisesRegex(ValueError, "requires viscous transport"):
            self.generate(dry_run=True)

    def use_common_design(self):
        self.design = load_yaml(SCRIPT / "environment.yaml")
        self.design["source"] = {"framework_root": str(ROOT)}
        self.design["destination"].update(
            root=str(self.root / "runs"),
            case_index=str(self.root / "runs/case_index.csv"),
        )

    def test_uniform_rest_fluctuating_case(self):
        self.use_common_design()
        self.design["models"]["nse"]["simulation"].update(
            scenario="uniform_rest", fluctuating_hydrodynamics=True)
        output = self.generate()
        path = output / "cases/case0001/case.yaml"
        case = load_yaml(path)
        self.assertEqual(case["flow"], {"type": "uniform_rest",
                         "uniform_state": {"density": 1.0, "pressure": 0.714286}})
        for axis in "xyz":
            case["grid"].update({f"n{axis}": 12, f"{axis}_min": 0.0, f"{axis}_max": 1.0})
        case["physics"]["nse"].update(mach_number=0.1, reynolds_number=100)
        case["time"].update(dt=0.0001, cfl=0.25, use_fixed_dt=True, nsteps=2, t_max=0.0002)
        ext = path.parent / case["extensions"]["fluctuating_hydrodynamics"]
        settings = load_yaml(ext)
        self.assertNotIn("reference", case["physics"])
        self.assertNotIn("fluctuating_hydrodynamics", case["physics"])
        path.write_text(dump_case_yaml(case), encoding="utf-8")
        manifest = output / "SolverLibrary/NSE/solver_manifest.yaml"
        # Use the unedited sidecar, then enable the optional temperature record.
        _, default_input = render_case_input(path, manifest, "nse", "cpu_mpi")
        state = next(line for line in default_input.splitlines() if line.strip().startswith("uniform_state ="))
        self.assertEqual([float(v) for v in state.split("=")[1].split(",")], [1.0, 0, 0, 0, 0.714286])
        recorded = copy.deepcopy(settings)
        recorded["config"]["reference"]["temperature"] = 300.0
        ext.write_text(dump_case_yaml(recorded), encoding="utf-8")
        _, with_temperature = render_case_input(path, manifest, "nse", "cpu_mpi", write_resolved=True)
        self.assertEqual(default_input, with_temperature)
        snapshot = load_yaml(path.parent / "resolved_case.yaml")
        self.assertEqual(snapshot["physics"]["fluctuating_hydrodynamics"]["reference"]["temperature"], 300.0)
        draft = copy.deepcopy(settings)
        draft["config"]["reference"]["density"] = REQUIRED
        ext.write_text(dump_case_yaml(draft), encoding="utf-8")
        with self.assertRaisesRegex(CaseInputError, "config/fluctuating_hydrodynamics.yaml.*reference.density"):
            render_case_input(path, manifest, "nse", "cpu_mpi")
        legacy = {"config": {"boltzmann_number": REQUIRED}}
        ext.write_text(dump_case_yaml({**settings, **legacy}), encoding="utf-8")
        with self.assertRaisesRegex(CaseInputError, "boltzmann_number is no longer supported"):
            render_case_input(path, manifest, "nse", "cpu_mpi")
        draft["config"]["enabled"] = False
        ext.write_text(dump_case_yaml(draft), encoding="utf-8")
        _, text = render_case_input(path, manifest, "nse", "cpu_mpi")
        self.assertIn("fh_enabled = .false.", text)
        self.assertNotIn("fh_boltzmann_number", text)
        ext.write_text(dump_case_yaml(settings), encoding="utf-8")
        subprocess.run([sys.executable, str(output / "tools/run_case.py"), "--prepare"],
                       cwd=output, check=True)
        resolved = load_yaml(path.parent / "resolved_case.yaml")
        self.assertEqual(resolved["physics"]["fluctuating_hydrodynamics"], settings["config"])
        self.assertIn("fh_boltzmann_number", (path.parent / "input.dat").read_text())
        case["flow"]["uniform_state"].update(density=1.25, pressure=0.75)
        for profile in ("cpu_mpi", "cuda_single", "cuda_mpi"):
            case["solver"]["mpi_processes"] = 1 if profile == "cuda_single" else 4
            path.write_text(dump_case_yaml(case), encoding="utf-8")
            _, text = render_case_input(path, manifest, "nse", profile)
            self.assertIn('initial_condition = "uniform_flow"', text)
            self.assertRegex(text, r"uniform_state = 1\.25,\s*0,\s*0,\s*0,\s*0\.75")
            self.assertIn("fh_enabled = .true.", text)
        case["flow"]["uniform_state"]["velocity"] = [0, 0.1, 0]
        path.write_text(dump_case_yaml(case), encoding="utf-8")
        with self.assertRaisesRegex(CaseInputError, "requires zero velocity"):
            render_case_input(path, manifest, "nse", "cpu_mpi")

    def test_windows_target_by_name(self):
        self.use_common_design()
        self.design.pop("target")
        self.design["select"] = {"target": "windows_gnu_msmpi"}
        output = self.generate()
        profile = ROOT / "ScriptLibrary/BuildSolver/machine_profiles/windows_gnu_msmpi.yaml"
        self.assertEqual((output / "config/machine.yaml").read_bytes(), profile.read_bytes())
        resolved = load_yaml(output / "environment.resolved.yaml")
        self.assertEqual(resolved["destination"]["case_number_width"], 4)
        self.assertTrue(resolved["destination"]["auto_case_number"])

    def generate_nvhpc_cuda(self, model, *, by_name=False):
        self.use_common_design()
        self.design["model"]["name"] = model
        self.design["parallel"].update(use_cuda=True, use_mpi=False, use_openmp=False)
        if by_name:
            self.design.pop("target")
            self.design["select"] = {"target": "linux_nvhpc"}
        else:
            self.design["target"]["machine_profile"] = "ScriptLibrary/BuildSolver/machine_profiles/linux_nvhpc.yaml"
        return self.generate()

    def test_linux_nvhpc_single_gpu_build_plans(self):
        for model, prefix in (("nse", "NSE"), ("gpe", "GP3D")):
            with self.subTest(model=model):
                output = self.generate_nvhpc_cuda(model, by_name=(model == "gpe"))
                profile = "ScriptLibrary/BuildSolver/machine_profiles/linux_nvhpc.yaml"
                self.assertEqual((output / "config/machine.yaml").read_bytes(),
                                 (ROOT / profile).read_bytes())

                # Exercise the staged generator without requiring an SDK on the test host.
                result = subprocess.run(
                    [sys.executable, "-B", "-c",
                     "import build_model; build_model._platform_name = lambda: 'linux'; "
                     "raise SystemExit(build_model.main())",
                     "build.local.yaml", "--generate-only"],
                    cwd=output / "ScriptLibrary/BuildSolver", capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
                generated = output / "build" / f"{model}-cuda_single-release" / "generated"
                plan = json.loads((generated / "resolved_build.json").read_text(encoding="utf-8"))
                self.assertEqual(plan["gpu_backend"], "cuda")
                self.assertFalse(plan["use_mpi"] or plan["use_openmp"])
                cmake = plan["cmake_variables"]
                self.assertEqual(cmake["CMAKE_Fortran_COMPILER"], "nvfortran")
                self.assertEqual(cmake["CMAKE_CUDA_COMPILER"], "nvcc")
                self.assertEqual(cmake[f"{prefix}_DEBUG_FLAGS"], ["-O0", "-g", "-Mbounds", "-traceback"])
                self.assertEqual(cmake[f"{prefix}_RELEASE_FLAGS"], ["-O2"])
                self.assertNotIn(f"{prefix}_CUDA_ARCHITECTURES", cmake)
                cache = (generated / "InitialCache.cmake").read_text(encoding="utf-8")
                for flag in ("-fallow-", "-fcheck=", "-fbacktrace", "-Wall", "-Wextra"):
                    self.assertNotIn(flag, cache)

    @unittest.skipUnless(
        sys.platform.startswith("linux") and
        all(shutil.which(tool) for tool in ("cmake", "ninja", "nvfortran", "nvcc")),
        "requires Linux, CMake, Ninja and the NVIDIA HPC SDK",
    )
    def test_linux_nvhpc_cuda_compiler_probe(self):
        # Run the real CUDA try_compile, including the CMake 3.28 ranlib regression.
        for model in ("nse", "gpe"):
            with self.subTest(model=model):
                output = self.generate_nvhpc_cuda(model)
                result = subprocess.run(
                    [sys.executable, "build_model.py", "build.local.yaml", "--configure"],
                    cwd=output / "ScriptLibrary/BuildSolver", capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_common_template_switches_models_and_generates_numerical_drafts(self):
        self.use_common_design()
        for model, flow, input_file in (("nse", "taylor_green", "input.dat"),
                                         ("gpe", "quantum_taylor_green", "input.nml")):
            with self.subTest(model=model):
                self.design["model"]["name"] = model
                output = self.generate()
                self.assertEqual(output.name, f"{model}_case0001")
                case = output / "cases/case0001"
                document = load_yaml(case / "case.yaml")
                self.assertEqual(document["physics"]["model"], model)
                self.assertEqual(document["flow"]["type"], flow)
                self.assertEqual(document["grid"]["nx"], REQUIRED)
                self.assertFalse((case / input_file).exists())
                self.assertEqual(load_yaml(output / "config/machine.yaml"),
                                 load_yaml(ROOT / "ScriptLibrary/BuildSolver/machine_profiles/linux_gnu_mpi.yaml"))
                if model == "nse":
                    self.assertNotIn("reference", document["physics"])
                    self.assertFalse((case / "config/fluctuating_hydrodynamics.yaml").exists())
                    self.fill_tgv(output)
                    profile = "cpu_mpi"
                else:
                    document["grid"].update(nx=16, ny=16, nz=16,
                                            x_min=-3.14, x_max=3.14,
                                            y_min=-3.14, y_max=3.14,
                                            z_min=-3.14, z_max=3.14)
                    document["time"].update(dt=0.0001, t_max=0.001, nsteps=10)
                    (case / "case.yaml").write_text(json.dumps(document), encoding="utf-8")
                    profile = "cpu_mpi_fftw"
                solver_dir = "NSE" if model == "nse" else "GPE/gp3d"
                input_name, namelist = render_case_input(
                    case / "case.yaml", output / "SolverLibrary" / solver_dir / "solver_manifest.yaml",
                    model, profile)
                self.assertEqual(input_name, input_file)
                self.assertIn("nx = 16", namelist)

    def test_hit_design_selects_pope_and_case_can_switch_spectrum(self):
        self.use_common_design()
        self.design["models"]["nse"]["simulation"].update(scenario="hit", hit_spectrum="pope")
        output = self.generate()
        path = output / "cases/case0001/case.yaml"
        case = load_yaml(path)
        hit = case["flow"]["hit"]
        spectrum = hit["spectrum"]
        self.assertEqual(spectrum["type"], "pope")
        self.assertIn("johnsen", spectrum)
        spectrum["pope"]["integral_length"] = 0.75
        hit.update(turbulent_mach_number=0.3, turbulent_reynolds_number=40.0)
        for axis in "xyz":
            case["grid"].update({f"n{axis}": 32, f"{axis}_min": 0.0, f"{axis}_max": 2 * math.pi})
        case["time"].update(cfl=0.25, t_max=0.1, nsteps=10)
        for selected in ("pope", "johnsen"):
            with self.subTest(selected=selected):
                spectrum["type"] = selected
                path.write_text(dump_case_yaml(case), encoding="utf-8")
                result = subprocess.run([sys.executable, "tools/run_case.py", "--prepare"],
                                        cwd=output, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                namelist = path.with_name("input.dat").read_text(encoding="utf-8")
                self.assertIn(f'hit_spectrum = "{selected}"', namelist)
                if selected == "pope":
                    self.assertIn("hit_integral_length = 0.75", namelist)

    def test_smoothed_random_phase_generates_srp_a_namelist(self):
        self.use_common_design()
        self.design["model"]["name"] = "gpe"
        self.design["models"]["gpe"]["simulation"]["scenario"] = "smoothed_random_phase"
        self.design["models"]["gpe"]["case"]["label"] = "srp_a"
        output = self.generate()
        case_path = output / "cases/case0001/case.yaml"
        initial_input = case_path.with_name("input.nml").read_text(encoding="utf-8")
        self.assertIn('initial_condition = "smoothed_random_phase"', initial_input)
        self.assertIn("argle_enabled = .false.", initial_input)
        case = load_yaml(case_path)
        self.assertEqual(required_paths(case), [])
        self.assertEqual(case["flow"]["type"], "smoothed_random_phase")
        for axis in "xyz":
            self.assertEqual(case["grid"][f"n{axis}"], 128)
            self.assertEqual(case["grid"][f"{axis}_min"], 0.0)
            self.assertAlmostEqual(case["grid"][f"{axis}_max"], 2 * math.pi)
        gpe = case["physics"]["gpe"]
        self.assertAlmostEqual(gpe["norm"], (2 * math.pi) ** 3)
        self.assertEqual((gpe["alpha"], gpe["beta"]), (0.05, 40.0))
        self.assertEqual((gpe["srp_coarse_points"], gpe["srp_phase_amplitude"]), (4, 8 * math.pi))
        self.assertEqual((case["time"]["dt"], case["time"]["nsteps"], case["time"]["t_max"]),
                         (1 / 1024, 8192, 8.0))
        gpe.update(srp_phase_amplitude=13.5, srp_coarse_points=8, random_seed=2468)
        case_path.write_text(json.dumps(case), encoding="utf-8")
        manifest = output / "SolverLibrary/GPE/gp3d/solver_manifest.yaml"
        _, namelist = render_case_input(case_path, manifest, "gpe", "cuda_mpi_cufftmp")
        for expected in ('initial_condition = "smoothed_random_phase"',
                         "srp_phase_amplitude = 13.5", "srp_coarse_points = 8",
                         "argle_enabled = .false.", "imaginary_time = .false.",
                         "random_seed = 2468", "use_cuda = .true.", "use_mpi = .true."):
            self.assertIn(expected, namelist)

    def test_standalone_template_generates_complete_case_without_option_catalog(self):
        self.design = load_yaml(SCRIPT.parent / "legacy/RunEnvironment/environment.nse.linux.yaml")
        self.design["source"]["framework_root"] = str(ROOT)
        self.design["destination"].update(root=str(self.root / "runs"),
                                          case_index=str(self.root / "runs/case_index.csv"))
        self.design["simulation"]["fluctuating_hydrodynamics"] = True
        settings = self.design["case"]["settings"]
        result_dir = (self.root / "saved fields").as_posix()
        settings["output"]["directory"] = result_dir
        settings.setdefault("physics", {})["fluctuating_hydrodynamics"] = {
            "model": "landau_lifshitz", "enabled": True, "seed": 42,
            "reference": {"density": 1.225, "length": 1e-5, "gas_constant": 287.05},
        }
        with patch("prepare_environment.DEFAULT_OPTION_CATALOG", self.root / "missing.yaml"):
            output = self.generate()
        case_dir = output / "cases/case0001"
        case = load_yaml(case_dir / "case.yaml")
        self.assertEqual(required_paths(case), [])
        self.assertNotIn("extensions", case)
        self.assertFalse((case_dir / "config/fluctuating_hydrodynamics.yaml").exists())
        self.assertEqual(case["physics"]["fluctuating_hydrodynamics"]["reference"],
                         settings["physics"]["fluctuating_hydrodynamics"]["reference"])
        self.assertEqual(case["output"]["directory"], result_dir)
        self.assertIn(f'output_dir = "{result_dir}"', (case_dir / "input.dat").read_text())
        self.assertEqual(load_yaml(output / "config/machine.yaml"), self.design["target"]["machine"])

    def test_version_one_overwrite_is_backed_up_and_still_generates_input(self):
        self.design["schema_version"] = 1
        self.design.pop("simulation")
        self.design["select"]["case"] = "nse_case"
        output = self.generate()
        case = output / "cases/case0001/case.yaml"
        (case.parent / "result.bin").write_bytes(b"old result")
        self.generate(overwrite=True, case_id="case0001")
        self.assertTrue((case.parent / "input.dat").is_file())
        backup = next((output.parent / ".environment-backups").iterdir())
        self.assertEqual((backup / "cases/case0001/result.bin").read_bytes(), b"old result")

    def test_rejects_numerical_environment_settings_and_invalid_combinations(self):
        for invalid in ({"flow": {}}, {"case": {"settings": {"case_id": "case9999"}}},
                        {"simulation": {"scenario": "hit", "nx": 128}}):
            with self.subTest(invalid=invalid):
                original = copy.deepcopy(self.design)
                self.design.update(invalid)
                with self.assertRaises((EnvironmentError, ValueError)):
                    self.generate(dry_run=True)
                self.design = original
        self.design["simulation"].update(grid="sinh", scenario="hit")
        with self.assertRaisesRegex(ValueError, "sinh grids"):
            self.generate(dry_run=True)

    def test_swap_failure_restores_previous_environment(self):
        output = self.root / "old"
        output.mkdir()
        (output / ".generated_run_environment.json").write_text("{}")
        (output / "data").write_bytes(b"keep")
        staging = self.root / ".old.tmp-test"
        staging.mkdir()
        original_replace = Path.replace
        def replace(path, target):
            if path == staging:
                raise OSError("injected rename failure")
            return original_replace(path, target)
        with patch.object(Path, "replace", replace):
            with self.assertRaisesRegex(OSError, "injected"):
                install_environment(staging, output)
        self.assertEqual((output / "data").read_bytes(), b"keep")


if __name__ == "__main__":
    unittest.main()
