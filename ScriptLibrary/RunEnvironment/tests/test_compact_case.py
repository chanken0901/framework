from __future__ import annotations

import re
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT_DIR = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SCRIPT_DIR))

from generation.compact_case import compact_case_text
from generation.case_template_overlay import apply_template_overrides
from case_input import render_nse
from yaml_support import load_yaml


class CompactCaseTests(unittest.TestCase):
    def test_standard_template_preserves_solver_input(self):
        text = (SCRIPT_DIR / "case_templates/nse.yaml").read_text(encoding="utf-8")
        substitutions = {"physics_model": "compressible_navier_stokes", "use_openmp": "false",
                         "mpi_processes": "1", "omp_threads": "1"}
        text = re.sub(r"\{\{(\w+)\}\}", lambda m: substitutions.get(m[1], "example"), text)
        manifest = load_yaml(SCRIPT_DIR.parents[1] / "SolverLibrary/NSE/solver_manifest.yaml")
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "case.yaml"
            source.write_text(text, encoding="utf-8")
            original = load_yaml(source)
            compact = compact_case_text(text, original)
            source.write_text(compact, encoding="utf-8")
            trimmed = load_yaml(source)
            self.assertEqual(set(trimmed["flow"]), {"type", "taylor_green"})
            self.assertEqual(trimmed["forcing"], {"type": "none"})
            self.assertLess(len(compact.splitlines()), len(text.splitlines()) / 2)
            for profile in ("cpu_mpi", "cuda_single", "cuda_mpi"):
                self.assertEqual(render_nse(original, manifest, profile), render_nse(trimmed, manifest, profile))

    def test_preserves_imported_shock_dependencies_and_unknown_settings(self):
        text = """flow:
  type: shock_turbulence_interaction
  hit:
    random_seed: 1
  imported_turbulence:
    file: data.slf
  planar_shock:
    mach_number: 1.5
  custom:
    setting: 42
forcing:
  type: petersen_livescu
  petersen_livescu:
    spectrum: low_wavenumber
  watanabe2021:
    turbulent_mach_number: 0.3
numerics:
  convective_scheme: hybrid
  hybrid:
    smooth_scheme: keep6
"""
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "case.yaml"
            path.write_text(text, encoding="utf-8")
            case = load_yaml(path)
            path.write_text(compact_case_text(text, case), encoding="utf-8")
            trimmed = load_yaml(path)
        self.assertEqual(set(trimmed["flow"]), {"type", "imported_turbulence", "planar_shock", "custom"})
        self.assertEqual(trimmed["numerics"], case["numerics"])
        self.assertEqual(set(trimmed["forcing"]), {"type", "petersen_livescu"})

    def test_active_hit_forcing_and_hybrid_preserve_solver_input(self):
        template = (SCRIPT_DIR / "case_templates/nse.yaml").read_text(encoding="utf-8")
        substitutions = {"physics_model": "compressible_navier_stokes", "use_openmp": "false",
                         "mpi_processes": "1", "omp_threads": "1"}
        template = re.sub(r"\{\{(\w+)\}\}", lambda m: substitutions.get(m[1], "example"), template)
        manifest = load_yaml(SCRIPT_DIR.parents[1] / "SolverLibrary/NSE/solver_manifest.yaml")
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "case.yaml"
            for forcing in ("petersen_livescu", "watanabe2021"):
                with self.subTest(forcing=forcing):
                    text = apply_template_overrides(template, {
                        "flow.type": "hit", "forcing.type": forcing,
                        "numerics.convective_scheme": "hybrid"})
                    path.write_text(text, encoding="utf-8")
                    original = load_yaml(path)
                    path.write_text(compact_case_text(text, original), encoding="utf-8")
                    compact = load_yaml(path)
                    self.assertEqual(set(compact["flow"]), {"type", "hit"})
                    self.assertEqual(set(compact["forcing"]), {"type", forcing})
                    for profile in ("cpu_mpi_2decomp_fftw", "cuda_single", "cuda_mpi_cufftmp"):
                        self.assertEqual(render_nse(original, manifest, profile), render_nse(compact, manifest, profile))

    def test_custom_multiline_template_is_unchanged(self):
        text = "description: |\n  # meaningful text\nflow:\n  type: custom\n"
        self.assertEqual(compact_case_text(text, {"flow": {"type": "custom"}}), text)


if __name__ == "__main__":
    unittest.main()
