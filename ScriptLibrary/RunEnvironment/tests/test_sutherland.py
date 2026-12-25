import copy
import struct
import tempfile
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_input import CaseInputError, render_nse, _source_nse_parameters
from yaml_support import load_yaml
import test_case_input as base_tests


class SutherlandInputTests(unittest.TestCase):
    def setUp(self):
        self.case = base_tests.NseCaseInputTests.case()
        self.manifest = load_yaml(base_tests.NSE_MANIFEST)

    def test_default_and_constant_override(self):
        for model in (None, 'constant', 'sutherland'):
            case = copy.deepcopy(self.case)
            if model:
                case['physics']['nse']['viscosity_model'] = model
            result = render_nse(case, self.manifest, 'cpu_mpi')
            self.assertIn(f'viscosity_model = "{model or "sutherland"}"', result)
            self.assertIn('viscosity_temperature_ref = 1', result)
            self.assertIn('sutherland_ratio = ', result)

    def test_invalid_parameters(self):
        for key, value in [('viscosity_model', 'unknown'), ('viscosity_temperature_ref', 0),
                           ('viscosity_temperature_ref', float('nan')), ('sutherland_ratio', -1),
                           ('sutherland_ratio', float('inf')), ('sutherland_ratio', 'bad')]:
            with self.subTest(key=key,value=value):
                case = copy.deepcopy(self.case)
                case['physics']['nse'][key] = value
                with self.assertRaises(CaseInputError):
                    render_nse(case, self.manifest, 'cpu_mpi')

    def test_snapshot_v1_and_v2(self):
        with tempfile.TemporaryDirectory() as folder:
            p = Path(folder) / 'source.slf'
            header = bytearray(128)
            header[:8] = b'SLF1\0\0\0\0'
            struct.pack_into('<3i', header, 8, 1, 2, 4)
            struct.pack_into('<4i', header, 20, 1, 1, 1, 5)
            struct.pack_into('<i', header, 124, 5)
            base = struct.pack('<5d32s', 1.4, 100., .72, 1., .3, b'central6'.ljust(32,b' '))
            case = copy.deepcopy(self.case)
            case['restart'] = {'file': 'source.slf'}
            for version in (1,2):
                trailer = f'NSEPAR{version}\0'.encode()+base
                if version == 2:
                    trailer += struct.pack('<32s2d', b'sutherland'.ljust(32,b' '), .714285714285, .5)
                p.write_bytes(header+b' '*160+b'\0'*40+trailer)
                params = _source_nse_parameters(case, folder)
                self.assertEqual(params['viscosity_model'], 'constant' if version==1 else 'sutherland')
                if version == 2:
                    self.assertEqual(params['viscosity_temperature_ref'], .714285714285)
                    self.assertEqual(params['sutherland_ratio'], .5)

    def test_fh_supports_default_sutherland(self):
        self.case['physics']['nse']['reynolds_number'] = 100.
        self.case['numerics']['viscous_scheme'] = 'central6'
        self.case['physics']['fluctuating_hydrodynamics'] = {
            'model':'landau_lifshitz', 'seed':42,
            'reference': {'density':1.225, 'length':1.e-5, 'gas_constant':287.05}}
        text = render_nse(self.case, self.manifest, 'cpu_mpi')
        self.assertIn('viscosity_model = "sutherland"', text)
        self.assertIn('fh_enabled = .true.', text)

if __name__ == '__main__':
    unittest.main()
