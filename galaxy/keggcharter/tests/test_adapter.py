"""
Offline adapter tests: no Galaxy server and no KEGG requests.
Checks that the Python code connecting Galaxy to KEGGCharter behaves correctly (adapts values correctly between data structures).
Runs locally, without starting Galaxy or contacting KEGG, so we can catch many problems quickly.
"""

import copy
from contextlib import contextmanager
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import galaxy_keggcharter as adapter
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
BASE = {
    'annotations': {'kegg': 1, 'ko': None, 'ec': None, 'cog': None},
    'quantification': {'mode': 'measured', 'columns': [2, 3, 4, 5]},
    'taxonomy': {'mode': 'single', 'label': 'Test community'},
    'maps': '04814',
    'display': {'colormap': 'white_red', 'vmax': 10000, 'distribute': False},
}


@contextmanager
def workspace():
    original = Path.cwd()
    with tempfile.TemporaryDirectory() as folder:
        os.chdir(folder)
        try:
            yield Path(folder)
        finally:
            os.chdir(original)


def products(title='Motor proteins'):
    for path in ('resources/kc_kgmls', 'resources/kc_csvs', 'results/maps', 'results/tsvs'):
        Path(path).mkdir(parents=True, exist_ok=True)
    import xml.etree.ElementTree as ET
    ET.ElementTree(ET.Element('pathway', title=title)).write('resources/kc_kgmls/ko04814.xml')
    Path('resources/kc_csvs/ko04814.csv').write_text('ko:K00001\n')
    for prefix in ('potential', 'differential'):
        Image.new('RGB', (50, 30), 'red').save(f'results/maps/{prefix}_{title}.png')
        Path(f'results/tsvs/{prefix}_ko04814.tsv').write_text('Box\tValue\n1\t22000\n')
    for name in ('KEGGCharter_results.tsv', 'data_for_charting.tsv'):
        Path('results', name).write_text('KO\tValue\nK00001\t22000\n')


class AdapterTests(unittest.TestCase):
    def test_galaxy_single_column_lists(self):
        for value in (1, '1', [1], ['1']):
            self.assertEqual(adapter.column_number(value, 5, 'kegg'), 0)
        for value in (None, [], [None]):
            self.assertIsNone(adapter.column_number(value, 5, 'ko', optional=True))
        with self.assertRaisesRegex(ValueError, 'only one'):
            adapter.column_number([1, 2], 5, 'kegg')
        settings = copy.deepcopy(BASE)
        settings['annotations'] = {'kegg': [1], 'ko': [None], 'ec': [None], 'cog': [None]}
        with workspace():
            _, ids, _, _, _ = adapter.prepare_input(ROOT/'test-data/motor.tsv', 'input.tsv', settings)
            self.assertEqual(ids['kegg'], 0)
        settings['annotations']['kegg'] = [None]
        with workspace(), self.assertRaisesRegex(ValueError, 'at least one annotation'):
            adapter.prepare_input(ROOT/'test-data/motor.tsv', 'input.tsv', settings)

    def test_column_selection_and_ceiling(self):
        with workspace():
            header, ids, samples, taxcol, count = adapter.prepare_input(ROOT/'test-data/motor.tsv', 'input.tsv', BASE)
            cmd, maps = adapter.build_command('keggcharter', BASE, header, ids, samples, taxcol, 2)
            self.assertEqual(count, 2)
            self.assertIn('-keggc=KEGG_IDs', cmd)
            self.assertIn('-qcol=Control_1,Control_2,Treatment_1,Treatment_2', cmd)
            self.assertIn('10000.0', cmd)
            self.assertEqual(maps, ['04814'])
            self.assertIn('-it=Test community', cmd)

    def test_missing_annotations_rejected(self):
        settings = copy.deepcopy(BASE)
        settings['annotations'] = {}
        with workspace(), self.assertRaisesRegex(ValueError, 'at least one annotation'):
            adapter.prepare_input(ROOT/'test-data/motor.tsv', 'input.tsv', settings)

    def test_unsafe_user_text_stays_in_one_argument(self):
        settings = copy.deepcopy(BASE)
        label = "Community'; touch INJECTED; #"
        settings['taxonomy']['label'] = label
        with workspace():
            h, ids, samples, taxcol, _ = adapter.prepare_input(ROOT/'test-data/motor.tsv', 'input.tsv', settings)
            cmd, _ = adapter.build_command('keggcharter', settings, h, ids, samples, taxcol, 1)
            self.assertIn('-it=' + label, cmd)
            self.assertFalse(Path('INJECTED').exists())

    def test_missing_or_negative_expression_rejected(self):
        for value in ('', '-1', 'NaN', 'inf', 'n/a'):
            with self.subTest(value=value), workspace():
                Path('source.tsv').write_text(f'KEGG\tA\n hsa:60\t{value}\n')
                settings = copy.deepcopy(BASE)
                settings['quantification']['columns'] = [2]
                with self.assertRaisesRegex(ValueError, 'expression'):
                    adapter.prepare_input('source.tsv', 'input.tsv', settings)

    def test_duplicate_headers_rejected(self):
        with workspace():
            Path('source.tsv').write_text('KEGG\tA\tA\nhsa:60\t1\t2\n')
            with self.assertRaisesRegex(ValueError, 'unique'):
                adapter.prepare_input('source.tsv', 'input.tsv', BASE)

    def test_multitaxon_and_mock_arguments(self):
        settings = copy.deepcopy(BASE)
        settings['taxonomy'] = {'mode': 'column', 'column': 2, 'number': 2, 'map_all': True, 'include_missing': True}
        settings['quantification'] = {'mode': 'mock'}
        settings['display']['distribute'] = True
        with workspace():
            Path('source.tsv').write_text('KEGG\tTaxonomy\nhsa:60\tHomo sapiens\n')
            h, ids, samples, taxcol, _ = adapter.prepare_input('source.tsv', 'input.tsv', settings)
            cmd, _ = adapter.build_command('keggcharter', settings, h, ids, samples, taxcol, 1)
            for flag in ('-iq', '-tc=Taxonomy', '--map-all', '--include-missing-genomes', '-dq'):
                self.assertIn(flag, cmd)
            self.assertFalse(any(value.startswith('-it=') for value in cmd))

    def test_invalid_ceiling_and_maps(self):
        with workspace():
            h, ids, samples, taxcol, _ = adapter.prepare_input(ROOT/'test-data/motor.tsv', 'input.tsv', BASE)
            for value in (0, -1, float('nan'), float('inf')):
                settings = copy.deepcopy(BASE)
                settings['display']['vmax'] = value
                with self.assertRaises(ValueError):
                    adapter.build_command('keggcharter', settings, h, ids, samples, taxcol, 1)
            settings = copy.deepcopy(BASE)
            settings['maps'] = '04814;echo bad'
            with self.assertRaises(ValueError):
                adapter.build_command('keggcharter', settings, h, ids, samples, taxcol, 1)

    def test_output_collection_and_html_escaping(self):
        with workspace():
            products()
            records = adapter.collect_outputs(['04814'], 'assets')
            # Inject HTML only into the display metadata; Windows filenames
            # cannot contain '<', whereas KEGG normally supplies plain titles.
            records[0]['title'] = 'Motor <img src=x onerror=alert(1)>'
            adapter.write_gallery('gallery.html', records, ['Sample <x>'], 10000)
            report = Path('gallery.html').read_text()
            self.assertIn('&lt;img', report)
            self.assertNotIn('<img src=x onerror', report)
            self.assertTrue(Path('galaxy_maps/expression/map04814.png').is_file())
            self.assertEqual(Path('galaxy_tables/expression/map04814.tsv').read_text(), 'Box\tValue\n1\t22000\n')

    def test_missing_resource_is_not_silent_success(self):
        with workspace(), self.assertRaisesRegex(RuntimeError, 'Missing resources'):
            adapter.collect_outputs(['04814'], 'assets')

    def test_partial_output_rejected(self):
        with workspace():
            products()
            Path('results/maps/differential_Motor proteins.png').unlink()
            with self.assertRaisesRegex(RuntimeError, 'Incomplete expression'):
                adapter.collect_outputs(['04814'], 'assets')

    def test_full_adapter_with_controlled_executable(self):
        with workspace():
            Path('settings.json').write_text(json.dumps(BASE))
            calls = []
            def execute(cmd, **kwargs):
                self.assertNotIn('shell', kwargs)
                calls.append(cmd)
                if '--version' in cmd:
                    return subprocess.CompletedProcess(cmd, 0, stdout='KEGGCharter 1.2.0\n')
                products()
                return subprocess.CompletedProcess(cmd, 0)
            argv = ['adapter', '--input', str(ROOT/'test-data/motor.tsv'), '--settings', 'settings.json',
                    '--gallery', 'report.html', '--gallery-assets', 'assets', '--manifest', 'manifest.json', '--log', 'run.log']
            with patch.object(sys, 'argv', argv), patch.object(adapter.shutil, 'which', return_value='/installed/keggcharter'), patch.object(adapter.subprocess, 'run', side_effect=execute):
                self.assertEqual(adapter.main(), 0)
            manifest = json.loads(Path('manifest.json').read_text())
            self.assertEqual(manifest['input_rows'], 2)
            self.assertEqual(len(manifest['input_sha256']), 64)
            self.assertEqual(len(calls), 2)
            self.assertTrue(Path('report.html').is_file())


if __name__ == '__main__':
    unittest.main(verbosity=2)
