import copy
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_input import CaseInputError, render_gpe, render_nse, render_nse_multicomponent
from case_support.case_configuration import resolve_case_configuration
import test_case_input


class FluctuatingTests(unittest.TestCase):
    def setUp(self):
        from yaml_support import load_yaml
        root = Path(__file__).resolve().parents[3]
        self.manifest = load_yaml(root / "SolverLibrary/NSE/solver_manifest.yaml")
        self.case = test_case_input.NseCaseInputTests.case()
        self.case["physics"]["nse"]["reynolds_number"] = 100.0
        self.case["physics"]["nse"]["viscosity_model"] = "constant"
        self.case["numerics"]["viscous_scheme"] = "central6"
        self.case["numerics"]["convective_scheme"] = "keep6"
        self.case["time"]["use_fixed_dt"] = True
        self.case["time"]["dt"] = 1.e-4
        self.case["physics"]["fluctuating_hydrodynamics"] = {
            "model": "landau_lifshitz", "seed": 42,
            "reference": {"density": 1.225, "length": 1.e-5, "gas_constant": 287.05}}

    def test_render(self):
        for model in ("constant", "sutherland"):
            self.case["physics"]["nse"]["viscosity_model"] = model
            for profile in ("cpu_mpi", "cuda_single", "cuda_mpi"):
                with self.subTest(model=model, profile=profile):
                    text = render_nse(self.case, self.manifest, profile)
                    self.assertIn(f'viscosity_model = "{model}"', text)
                    self.assertIn("fh_enabled = .true.", text)
                    self.assertIn("fh_seed = 42", text)

    def test_reference_conversion_and_scaling(self):
        def rendered_beta(profile):
            text = render_nse(self.case, self.manifest, profile)
            line, = (line for line in text.splitlines() if line.strip().startswith("fh_boltzmann_number ="))
            return float(line.split("=")[1])

        expected = 1.380649e-23 / (1.225 * 287.05 * 1.e-15)
        ref = self.case["physics"]["fluctuating_hydrodynamics"]["reference"]
        for profile in ("cpu_mpi", "cuda_single", "cuda_mpi"):
            self.assertTrue(math.isclose(rendered_beta(profile), expected, rel_tol=1.e-14))
        self.case["grid"]["nx"] *= 2
        self.case["time"]["dt"] *= 0.5
        ref["temperature"] = 300.0
        self.assertTrue(math.isclose(rendered_beta("cuda_single"), expected, rel_tol=1.e-14))
        ref["length"] *= 2
        self.assertTrue(math.isclose(rendered_beta("cuda_single"), expected / 8, rel_tol=1.e-14))

    def test_reference_validation_and_removed_direct_setting(self):
        config = self.case["physics"]["fluctuating_hydrodynamics"]
        ref = config.pop("reference")
        with self.assertRaisesRegex(CaseInputError, "reference"):
            render_nse(self.case, self.manifest, "cpu_mpi")
        for fields in ({}, {"reference": ref}):
            config.update(fields, boltzmann_number=1.e-6)
            with self.assertRaisesRegex(CaseInputError, "boltzmann_number.*config.reference"):
                render_nse(self.case, self.manifest, "cpu_mpi")
        del config["boltzmann_number"]
        for key in ref:
            config["reference"] = {k: v for k, v in ref.items() if k != key}
            with self.assertRaisesRegex(CaseInputError, "reference." + key):
                render_nse(self.case, self.manifest, "cpu_mpi")
        for key, value in [("density", 0), ("length", -1), ("length", 1.e-200),
                           ("length", 1.e200), ("gas_constant", True), ("gas_constant", float("nan")),
                           ("temperature", float("inf")), ("gas_const", 287.05)]:
            config["reference"] = {**ref, key: value}
            with self.subTest(key=key, value=value), self.assertRaisesRegex(CaseInputError, "reference"):
                render_nse(self.case, self.manifest, "cuda_single")

    def test_mapped_convection_profiles_and_boundary_guard(self):
        for profile in ('cpu_mpi', 'cuda_single', 'cuda_mpi'):
            for scheme in ('keep2', 'keep6', 'weno5z_roe', 'hybrid'):
                case = copy.deepcopy(self.case)
                case['grid']['mapping'] = {'type':'sinh', 'strength':[.4, 1., 1.5]}
                case['numerics']['convective_scheme'] = scheme
                text = render_nse(case, self.manifest, profile)
                self.assertIn('grid_mapping = "sinh"', text)
                self.assertIn('fh_enabled = .true.', text)
        case['numerics'].pop('boundary_condition', None)
        case['physics']['nse'].pop('boundary_condition', None)
        case['boundary'] = {'faces': {'x_min': {'type':'reflective'}, 'x_max': {'type':'reflective'}}}
        for face in ('y_min', 'y_max', 'z_min', 'z_max'):
            case['boundary']['faces'][face] = {'type': 'periodic'}
        with self.assertRaisesRegex(CaseInputError, 'periodic'):
            render_nse(case, self.manifest, 'cpu_mpi')

    def test_disabled_and_legacy(self):
        del self.case["physics"]["fluctuating_hydrodynamics"]
        self.assertNotIn("fh_enabled", render_nse(self.case, self.manifest, "cpu_mpi"))
        self.case["physics"]["fluctuating_hydrodynamics"] = {"enabled": False}
        self.assertIn("fh_enabled = .false.", render_nse(self.case, self.manifest, "cpu_mpi"))

    def test_noise_only_switch(self):
        config = self.case["physics"]["fluctuating_hydrodynamics"]
        default = render_nse(self.case, self.manifest, "cpu_mpi")
        config["noise_enabled"] = True
        self.assertEqual(default, render_nse(self.case, self.manifest, "cpu_mpi"))
        config["noise_enabled"] = False
        matched = render_nse(self.case, self.manifest, "cpu_mpi")
        self.assertIn("fh_enabled = .true.", matched)
        self.assertIn("fh_boltzmann_number = 0\n", matched)
        config["noise_enabled"] = "false"
        with self.assertRaisesRegex(CaseInputError, "noise_enabled"):
            render_nse(self.case, self.manifest, "cpu_mpi")
        config.update(noise_enabled=True, reference="temporal_planar_jet")
        with self.assertRaisesRegex(CaseInputError, "requires flow.type"):
            render_nse(self.case, self.manifest, "cpu_mpi")

    def test_open_boundary_models_all_faces_and_profiles(self):
        faces = ('x_min','x_max','y_min','y_max','z_min','z_max')
        for axis in ('x','y','z'):
            for mode in ('no_external_noise','thermal_reservoir'):
                case = copy.deepcopy(self.case)
                case['numerics'].pop('boundary_condition', None)
                case['physics']['nse'].pop('boundary_condition', None)
                case['grid']['mapping'] = {'type':'sinh','strength':[.4,1.,1.5]}
                case['boundary'] = {'faces':{}, 'reference_states':{'ambient':{
                    'density':1.,'pressure':1.,'velocity':[0.,0.,0.]}}}
                models = {}
                for face in faces:
                    case['boundary']['faces'][face] = {'type':'periodic'}
                    if face.startswith(axis):
                        case['boundary']['faces'][face] = {'type':'non_reflecting','reference_state':'ambient'}
                        models[face] = mode
                case['physics']['fluctuating_hydrodynamics']['boundary_models'] = models
                for profile in ('cpu_mpi','cuda_single','cuda_mpi'):
                    rendered = render_nse(case,self.manifest,profile)
                    self.assertIn('fh_boundary_model = ',rendered)
                    expected = [int(face.startswith(axis) and mode == 'thermal_reservoir') for face in faces]
                    self.assertIn('fh_boundary_model = '+', '.join(map(str,expected)),rendered)
                models[axis+'_min'] = 'typo'
                with self.assertRaises(CaseInputError):
                    render_nse(case,self.manifest,'cpu_mpi')

    def test_reservoir_rejects_periodic_faces(self):
        self.case['physics']['fluctuating_hydrodynamics']['boundary_models'] = {'x_min':'thermal_reservoir'}
        with self.assertRaisesRegex(CaseInputError,'non_reflecting'):
            render_nse(self.case,self.manifest,'cpu_mpi')

    def delgado_case(self):
        case = copy.deepcopy(self.case)
        case["numerics"].pop("boundary_condition")
        boundary = test_case_input.NseCaseInputTests.x_non_reflecting_boundary()
        faces = boundary["faces"]
        for side in ("min", "max"):
            faces["x_" + side], faces["y_" + side] = faces["y_" + side], faces["x_" + side]
        boundary["non_reflecting"] = {"formulation": "delgado_dejoan_2008"}
        case["boundary"] = boundary
        case["physics"]["fluctuating_hydrodynamics"]["boundary_models"] = {
            "y_min": "thermal_reservoir", "y_max": "thermal_reservoir"}
        return case

    def test_delgado_boundary_options(self):
        case = self.delgado_case()
        options = case["boundary"]["non_reflecting"]
        text = render_nse(case, self.manifest, "cpu_mpi")
        self.assertIn('boundary_nrbc_formulation = "delgado_dejoan_2008"', text)
        self.assertIn("boundary_nrbc_delta_r = 0.4", text)
        options["delta_r"] = 0.125
        self.assertIn("boundary_nrbc_delta_r = 0.125\n", render_nse(case, self.manifest, "cpu_mpi"))
        for value in (False, None, 0, -0.1, float("nan"), float("inf"), 10**400):
            options["delta_r"] = value
            with self.subTest(delta_r=value), self.assertRaisesRegex(CaseInputError, "delta_r"):
                render_nse(case, self.manifest, "cpu_mpi")
        del options["delta_r"]
        for key in ("length_scale", "relaxation_strength"):
            options[key] = 0.5
            with self.subTest(key=key), self.assertRaisesRegex(CaseInputError, key):
                render_nse(case, self.manifest, "cpu_mpi")
            del options[key]
        options.clear()
        self.assertNotIn("boundary_nrbc_", render_nse(case, self.manifest, "cpu_mpi"))
        options["delta_r"] = 0.4
        with self.assertRaisesRegex(CaseInputError, "delta_r"):
            render_nse(case, self.manifest, "cpu_mpi")

    def test_delgado_requires_reservoir_even_without_noise(self):
        for noise in (False, True):
            for face in ("y_min", "y_max"):
                case = self.delgado_case()
                config = case["physics"]["fluctuating_hydrodynamics"]
                config["noise_enabled"] = noise
                del config["boundary_models"][face]
                for mode in (None, "no_external_noise"):
                    if mode:
                        config["boundary_models"][face] = mode
                    with self.subTest(noise=noise, face=face, mode=mode), self.assertRaisesRegex(
                            CaseInputError, face + ".*thermal_reservoir"):
                        render_nse(case, self.manifest, "cpu_mpi")
                config["enabled"] = False
                self.assertIn("fh_enabled = .false.", render_nse(case, self.manifest, "cpu_mpi"))

    def test_delgado_requires_open_y_viscous_single_component(self):
        for face in ("y_min", "y_max"):
            case = self.delgado_case()
            del case["boundary"]["faces"][face]["reference_state"]
            with self.subTest(face=face), self.assertRaisesRegex(CaseInputError, face + ".reference_state"):
                render_nse(case, self.manifest, "cpu_mpi")
        for face in ("x_min", "x_max", "y_min", "y_max", "z_min", "z_max"):
            case = self.delgado_case()
            case["boundary"]["faces"][face] = {"type": "reflective"}
            with self.subTest(face=face), self.assertRaisesRegex(CaseInputError, face):
                render_nse(case, self.manifest, "cpu_mpi")
        case = self.delgado_case()
        del case["physics"]["fluctuating_hydrodynamics"]
        for section, key, value, error in (
                (case["physics"]["nse"], "nv", 6, "single-component"),
                (case["physics"]["nse"], "reynolds_number", 0.0, "positive"),
                (case["numerics"], "viscous_scheme", "none", "viscous"),
                (case["physics"]["nse"], "boundary_nrbc_delta_r", 0.1, "boundary.non_reflecting"),
                (case["physics"]["nse"], "boundary_length_scale", -1, "boundary_length_scale")):
            original = section.copy()
            section[key] = value
            with self.subTest(key=key), self.assertRaisesRegex(CaseInputError, error):
                render_nse(case, self.manifest, "cpu_mpi")
            section.clear()
            section.update(original)
        with self.assertRaisesRegex(CaseInputError, "single-component NSE"):
            render_gpe(case, {}, "cpu_mpi")
        with self.assertRaisesRegex(CaseInputError, "single-component NSE"):
            render_nse_multicomponent(case, "cpu_serial_reactive_boundaries")

    def test_standard_controls_are_preserved(self):
        from case_support.profile_selection import select_case_profile
        case = copy.deepcopy(self.case)
        case["forcing"] = {"type": "petersen_livescu", "petersen_livescu": {
            "spectrum": "low_wavenumber", "target_dissipation": 0.1,
            "dilatational_ratio": 0.0, "k_cutoff": 2.5}}
        case["flow"]["type"] = "hit"
        case.get("solver", {}).pop("profile", None)
        profile, _ = select_case_profile(case, self.manifest, {"model":"nse",
            "profile":"cpu_mpi", "available_profiles":["cpu_mpi","cpu_mpi_2decomp_fftw"]})
        self.assertEqual(profile, "cpu_mpi_2decomp_fftw")
        enabled = render_nse(case, self.manifest, profile)
        case["physics"]["fluctuating_hydrodynamics"] = {"enabled":False}
        disabled = render_nse(case, self.manifest, profile)
        del case["physics"]["fluctuating_hydrodynamics"]
        legacy = render_nse(case, self.manifest, profile)
        def without_fh(text):
            return '\n'.join(line for line in text.splitlines() if not line.strip().startswith('fh_'))
        self.assertEqual(without_fh(enabled), legacy.rstrip())
        self.assertEqual(without_fh(disabled), legacy.rstrip())

    def test_reject_ignored_controls(self):
        for key in ('chemistry','geometry','thermodynamics','transport'):
            case=copy.deepcopy(self.case); case[key]={}
            with self.subTest(key=key), self.assertRaisesRegex(CaseInputError,key):
                render_nse(case,self.manifest,'cpu_mpi')
        baseline=test_case_input.MulticomponentFoundationInputTests.reactive_case()
        for section, key, value in [('forcing','type','petersen_livescu'),
                ('time','t_max',1.0),('time','use_fixed_dt',True),
                ('time','output_frequency',5),('output','format','slf'),
                ('output','write_initial',True),('output','directory','output')]:
            case=copy.deepcopy(baseline); case.setdefault(section,{})[key]=value
            with self.subTest(key=key), self.assertRaises(CaseInputError):
                render_nse_multicomponent(case,'cpu_serial_reactive')

    def test_template_overlay_contract(self):
        from generation.case_template_overlay import apply_template_overrides
        text='flow:\n  type: taylor_green # retained\nforcing:\n  type: none\n'
        out=apply_template_overrides(text,{'flow.type':'hit','schema_version':2})
        self.assertIn('# retained',out)
        self.assertIn('forcing:\n  type: none',out)
        for changes in ({'flow.typo':1},{'flow':{}},{'bad/path':1}):
            with self.assertRaises(ValueError): apply_template_overrides(text,changes)

    def test_invalid(self):
        for key, value in [("seed", -1), ("seed", 2**31),
                           ("seed", True), ("enabled", "yes"), ("model", "random_force"),
                           ("typo", 1)]:
            case = copy.deepcopy(self.case)
            case["physics"]["fluctuating_hydrodynamics"][key] = value
            with self.subTest(key=key, value=value), self.assertRaises(CaseInputError):
                render_nse(case, self.manifest, "cpu_mpi")

    def test_unsupported(self):
        with self.assertRaises(CaseInputError):
            render_nse_multicomponent(self.case)
        for section, key, value in [("numerics", "viscous_scheme", "none")]:
            case = copy.deepcopy(self.case)
            case[section][key] = value
            with self.subTest(key=key), self.assertRaises(CaseInputError):
                render_nse(case, self.manifest, "cpu_mpi")

    def test_all_convection_and_time_modes(self):
        for scheme in ("keep2", "keep6", "weno5z_roe", "hybrid"):
            for fixed in (False, True):
                case = copy.deepcopy(self.case)
                case["numerics"]["convective_scheme"] = scheme
                case["time"]["use_fixed_dt"] = fixed
                with self.subTest(scheme=scheme, fixed=fixed):
                    self.assertIn("fh_enabled = .true.", render_nse(case, self.manifest, "cpu_mpi"))

    def test_sidecar(self):
        import json
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            case = copy.deepcopy(self.case)
            config = case["physics"].pop("fluctuating_hydrodynamics")
            case.update(schema_version=2, extensions={"fluctuating_hydrodynamics": "fh.yaml"})
            (root / "case.yaml").write_text(json.dumps(case))
            (root / "fh.yaml").write_text(json.dumps({"schema_version": 1,
                "extension": "fluctuating_hydrodynamics", "config": config}))
            result = resolve_case_configuration(root / "case.yaml")
            self.assertEqual(result.document["physics"]["fluctuating_hydrodynamics"], config)
            self.assertIn("fh_seed = 42", render_nse(result.document, self.manifest, "cpu_mpi"))

    def test_generated_cuda_environments(self):
        from argparse import Namespace
        from unittest.mock import patch
        from prepare_environment import prepare
        from yaml_support import load_yaml
        script = Path(__file__).resolve().parents[1]
        design_path = script.parent / "legacy/RunEnvironment/environment.nse_fluctuating.cuda.yaml"
        for use_mpi in (False, True):
            with self.subTest(use_mpi=use_mpi), tempfile.TemporaryDirectory() as directory:
                design = load_yaml(design_path)
                design["parallel"]["use_mpi"] = use_mpi
                def load_with_design(path):
                    return copy.deepcopy(design) if Path(path).resolve() == design_path.resolve() else load_yaml(path)
                args = Namespace(design=str(design_path), framework_root=str(script.parents[1]),
                    output=str(Path(directory) / "llns"), model=None, profile=None,
                    case_id=None, overwrite=False, archive=False, archive_format=None, dry_run=False)
                with patch("prepare_environment.sync_environment_case"), \
                     patch("prepare_environment.load_yaml", side_effect=load_with_design):
                    generated = prepare(args)
                source = generated / "SolverLibrary/NSE"
                self.assertTrue((source / "src/gpu/nse_cuda_fluctuating.cuh").is_file())
                self.assertTrue((source / "src/gpu/nse_cuda_variable_viscosity.cuh").is_file())
                self.assertTrue((source / "src/extensions/fluctuating/mod_nse_fluctuating.f90").is_file())
                self.assertEqual((source / "tests/test_cuda_fluctuating_mpi.f90").is_file(), use_mpi)
                config = resolve_case_configuration(generated / "cases/case0001/case.yaml")
                self.assertIn("fluctuating_hydrodynamics", config.extension_paths)
                text = (generated / "cases/case0001/input.dat").read_text()
                self.assertIn("fh_enabled = .true.", text)

    def test_generated_environment(self):
        from argparse import Namespace
        from unittest.mock import patch
        from prepare_environment import prepare
        script = Path(__file__).resolve().parents[1]
        design_path = script.parent / "legacy/RunEnvironment/environment.nse_fluctuating.yaml"
        with tempfile.TemporaryDirectory() as directory:
            args = Namespace(design=str(design_path),
                framework_root=str(script.parents[1]), output=str(Path(directory) / "llns"),
                model=None, profile=None, case_id=None, overwrite=False, archive=False,
                archive_format=None, dry_run=False)
            # This integration test must not touch the user's global case index.
            with patch("prepare_environment.sync_environment_case"):
                generated = prepare(args)
            source = generated / "SolverLibrary/NSE"
            self.assertTrue((source / "src/extensions/fluctuating/mod_fh_random.f90").is_file())
            self.assertTrue((source / "src/extensions/fluctuating/mod_nse_fluctuating.f90").is_file())
            config = resolve_case_configuration(generated / "cases/case0001/case.yaml")
            self.assertIn("fluctuating_hydrodynamics", config.extension_paths)
            self.assertNotIn("hit", config.document["flow"])
            self.assertNotIn("imported_turbulence", config.document["flow"])
            self.assertEqual(config.document["forcing"]["type"], "none")
            self.assertNotIn("hybrid", config.document["numerics"])
            template_text=(generated / "templates/case_template.yaml").read_text(encoding="utf-8")
            self.assertIn("Petersen-Livescu",template_text)
            self.assertIn("fh_enabled = .true.",
                (generated / "cases/case0001/input.dat").read_text())
            # Optional toolchain-dependent integration check. All artifacts stay
            # inside this temporary directory; no user ResearchRuns writes.
            import os
            if os.environ.get("NSE_FH_TEST_BUILD") == "1":
                import subprocess
                binary = generated / "build-check"
                command = ["cmake", "-S", str(source), "-B", str(binary), "-G", "Ninja",
                    "-DNSE_USE_MPI=ON", "-DNSE_ENABLE_OPENMP=ON", "-DNSE_GPU_BACKEND=none",
                    "-DNSE_INIT_FFT_BACKEND=none", "-DNSE_FORCING_FFT_BACKEND=none",
                    "-DNSE_VISCOUS_SCHEME=central6", "-DBUILD_TESTING=ON"]
                if os.name == "nt":
                    command.append("-DNSE_MPI_PROVIDER=MSMPI")
                subprocess.run(command, check=True)
                subprocess.run(["cmake", "--build", str(binary), "-j", "4"], check=True)
                subprocess.run(["ctest", "--test-dir", str(binary), "-R", "fluctuating|fh_reject",
                    "--output-on-failure"], check=True)
