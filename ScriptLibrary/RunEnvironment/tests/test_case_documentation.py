import re
import sys
import tempfile
import unittest
from pathlib import Path
from urllib.parse import unquote

SCRIPT_DIR = Path(__file__).resolve().parents[1]
ROOT = SCRIPT_DIR.parents[1]
sys.path.insert(0, str(SCRIPT_DIR))
from case_documentation import LINK, write_case_documentation


class CaseDocumentationTests(unittest.TestCase):
    def test_bundle_is_portable_and_preserves_user_case(self):
        with tempfile.TemporaryDirectory() as temporary:
            case = Path(temporary) / "case0044"
            case.mkdir()
            design = case / "case.yaml"
            design.write_text("flow:\n  type: shock_tube_turbulence_interaction\n", encoding="utf-8")
            original = design.read_bytes()
            docs = write_case_documentation(case, ROOT, ROOT / "SolverLibrary/NSE",
                                            SCRIPT_DIR / "case_templates/nse.yaml")
            self.assertEqual(design.read_bytes(), original)
            self.assertEqual((docs / "case_template.yaml").read_bytes(),
                             (SCRIPT_DIR / "case_templates/nse.yaml").read_bytes())
            self.assertIn("衝撃波管", (docs / "README.md").read_text(encoding="utf-8"))
            for source in docs.rglob("*.md"):
                for _, target in LINK.findall(source.read_text(encoding="utf-8")):
                    if re.match(r"^(?:[a-zA-Z][a-zA-Z0-9+.-]*:|/|#)", target):
                        continue
                    resolved = (source.parent / unquote(target.split("#")[0])).resolve()
                    self.assertTrue(resolved.is_relative_to(docs), (source, target))
                    self.assertTrue(resolved.exists(), (source, target))
            note = docs / "my-notes.md"
            note.write_text("keep", encoding="utf-8")
            with self.assertRaises(FileExistsError):
                write_case_documentation(case, ROOT, ROOT / "SolverLibrary/NSE")
            self.assertEqual(note.read_text(encoding="utf-8"), "keep")

    def test_imported_case_without_template_gets_gpe_guidance(self):
        with tempfile.TemporaryDirectory() as temporary:
            docs = write_case_documentation(Path(temporary), ROOT, ROOT / "SolverLibrary/GPE/gp3d")
            self.assertTrue((docs / "solver/GPE_GP3D仕様書.md").is_file())
            self.assertNotIn("](" + "case_template.yaml)", (docs / "README.md").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
