#!/usr/bin/env python3
"""
Galaxy adapter for KEGGCharter 1.2.0. No shell evaluation of input values.
Translates column selections into CLI column names, validates table contents, runs KEGGCharter, and prepares the gallery and outputs.
"""

import argparse
import csv
import hashlib
import html
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from datetime import datetime, timezone
import xml.etree.ElementTree as ET

ANNOTATION_FLAGS = {'kegg': '-keggc', 'ko': '-koc', 'ec': '-ecc', 'cog': '-cogc'}
PALETTES = {'viridis', 'white_red', 'Reds', 'magma', 'cividis'}


def column_number(value, width, label, optional=False):
    """Galaxy data_column values are ONE-based indexes, not header names."""
    # Galaxy's JSON config can wrap even a single selection in a list.
    # An unselected optional column can therefore arrive as [None].
    if isinstance(value, list):
        if len(value) > 1:
            raise ValueError(f'Select only one column for {label}')
        value = value[0] if value else None
    if value in (None, '', 'None'):
        if optional:
            return None
        raise ValueError(f'Select {label}')
    if isinstance(value, bool) or not re.fullmatch(r'[0-9]+', str(value)):
        raise ValueError(f'Invalid column selection for {label}: {value!r}')
    number = int(value)
    if not 1 <= number <= width:
        raise ValueError(f'{label} must refer to a column between 1 and {width}')
    return number - 1


def selected_columns(value):
    # Modern Galaxy JSON uses a list. A comma-separated string is also accepted
    # for direct command-line testing and older serialized test configurations.
    if value in (None, '', 'None'):
        return []
    return value if isinstance(value, list) else str(value).split(',')


def prepare_input(source, destination, settings):
    """Validate tabular input and resolve UI selections without loading it all into RAM."""
    with Path(source).open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        headers = next(reader, None)
        if not headers or any(not name.strip() for name in headers):
            raise ValueError('Input must have a nonempty header for every column')
        if len(set(headers)) != len(headers):
            raise ValueError('Input column names must be unique')
        annotations = settings.get('annotations', {})
        identifiers = {kind: column_number(annotations.get(kind), len(headers), kind, optional=True)
                       for kind in ANNOTATION_FLAGS}
        if not any(value is not None for value in identifiers.values()):
            raise ValueError('Select at least one annotation column')
        quant = settings['quantification']
        if quant['mode'] not in ('mock', 'measured'):
            raise ValueError('Unknown quantification mode')
        samples = []
        if quant['mode'] == 'measured':
            samples = [column_number(value, len(headers), 'expression columns')
                       for value in selected_columns(quant.get('columns'))]
            if not samples or len(set(samples)) != len(samples):
                raise ValueError('Select one or more distinct expression columns')
            if any(',' in headers[index] for index in samples):
                raise ValueError('Expression column headers cannot contain commas (CLI separator)')
        taxonomy = settings['taxonomy']
        taxcol = None
        if taxonomy['mode'] == 'column':
            taxcol = column_number(taxonomy.get('column'), len(headers), 'taxonomy column')
        elif taxonomy['mode'] == 'single':
            label = str(taxonomy.get('label', '')).strip()
            if not label or any(char in label for char in '\r\n\t'):
                raise ValueError('Supply a nonempty single-line community label')
        else:
            raise ValueError('Unknown taxonomy mode')
        nonnumeric = {value for value in identifiers.values() if value is not None}
        if taxcol is not None:
            nonnumeric.add(taxcol)
        if set(samples) & nonnumeric:
            raise ValueError('Expression columns must be separate from annotation and taxonomy columns')
        count = 0
        with Path(destination).open('w', encoding='utf-8', newline='') as output:
            writer = csv.writer(output, delimiter='\t', lineterminator='\n')
            writer.writerow(headers)
            for line_number, row in enumerate(reader, 2):
                if not row:
                    continue
                if len(row) != len(headers):
                    raise ValueError(f'Row {line_number} has {len(row)} columns; expected {len(headers)}')
                for index in samples:
                    try:
                        value = float(row[index])
                    except ValueError:
                        raise ValueError(f'Row {line_number}, {headers[index]}: expression must be numeric') from None
                    if not math.isfinite(value) or value < 0:
                        raise ValueError(f'Row {line_number}, {headers[index]}: expression must be finite and nonnegative')
                if taxcol is not None and not row[taxcol].strip():
                    raise ValueError(f'Row {line_number}: taxonomy is missing')
                writer.writerow(row)
                count += 1
        if count == 0:
            raise ValueError('Input has headers but no observations')
    return headers, identifiers, samples, taxcol, count


def build_command(executable, settings, headers, identifiers, samples, taxcol, threads):
    maps = [part.strip() for part in str(settings.get('maps', '')).split(',')]
    if not maps or any(not re.fullmatch(r'[0-9]{5}', part) for part in maps):
        raise ValueError('Pathways must be comma-separated five-digit numbers')
    maps = list(dict.fromkeys(maps))
    if threads < 1:
        raise ValueError('Galaxy slots must be greater than zero')
    command = [executable, '-f', 'input.tsv', '-o', 'results', '-rd', 'resources',
               '-mm', ','.join(maps), '-t', str(threads), '--step', '40']
    for kind, index in identifiers.items():
        if index is not None:
            # --flag=value also protects valid header names that start with '-'.
            command.append(f'{ANNOTATION_FLAGS[kind]}={headers[index]}')
    if samples:
        command.append('-qcol=' + ','.join(headers[index] for index in samples))
    else:
        command.append('-iq')
    taxonomy = settings['taxonomy']
    if taxcol is None:
        command.append('-it=' + str(taxonomy['label']).strip())
    else:
        number = int(taxonomy.get('number', 9))
        if not 1 <= number <= 9:
            raise ValueError('Select 1 to 9 named taxa; one renderer slot is reserved for Other taxa')
        command.extend(['-tc=' + headers[taxcol], '-not', str(number)])
        if taxonomy.get('map_all', False):
            command.append('--map-all')
        if taxonomy.get('include_missing', False):
            command.append('--include-missing-genomes')
    display = settings.get('display', {})
    palette = display.get('colormap', 'viridis')
    if palette not in PALETTES:
        raise ValueError('Unknown expression palette')
    command.extend(['--differential-colormap', palette])
    ceiling = display.get('vmax')
    if ceiling not in (None, '', 'None'):
        ceiling = float(ceiling)
        if not math.isfinite(ceiling) or ceiling <= 0:
            raise ValueError('Colour-scale ceiling must be finite and greater than zero')
        command.extend(['--differential-vmax', str(ceiling)])
    if display.get('distribute', False):
        command.append('-dq')
    return command, maps


def collect_outputs(maps, assets):
    """Return stable map-number collection names, independent of upstream titles."""
    from PIL import Image

    assets = Path(assets)
    assets.mkdir(parents=True, exist_ok=True)
    for root in ('galaxy_maps', 'galaxy_tables'):
        for kind in ('potential', 'expression'):
            Path(root, kind).mkdir(parents=True, exist_ok=True)
    records = []
    for map_id in maps:
        kgml = Path('resources/kc_kgmls', f'ko{map_id}.xml')
        labels = Path('resources/kc_csvs', f'ko{map_id}.csv')
        if not kgml.is_file() or not labels.is_file():
            raise RuntimeError(f'Missing resources for pathway {map_id}; inspect the KEGG download log')
        title = ET.parse(kgml).getroot().get('title', map_id)
        # Upstream output uses this exact title substitution.
        filename_title = title.replace('/', '|')
        if '\\' in filename_title or '\x00' in filename_title:
            raise ValueError('Unexpected path separator in KEGG pathway title')
        record = {'map': map_id, 'title': title, 'outputs': {}}
        for prefix, kind in [('potential', 'potential'), ('differential', 'expression')]:
            image = Path('results/maps', f'{prefix}_{filename_title}.png')
            table = Path('results/tsvs', f'{prefix}_ko{map_id}.tsv')
            if not image.exists() and not table.exists():
                continue  # Valid pathway with no representable hits for this view.
            if not image.is_file() or not table.is_file():
                raise RuntimeError(f'Incomplete {kind} output for {map_id}')
            with Image.open(image) as rendered:
                rendered.verify()
            with table.open(encoding='utf-8', newline='') as handle:
                rows = csv.reader(handle, delimiter='\t')
                if next(rows, None) is None or next(rows, None) is None:
                    raise RuntimeError(f'Empty box table for {map_id}: {kind}')
            shutil.copyfile(image, Path('galaxy_maps', kind, f'map{map_id}.png'))
            shutil.copyfile(table, Path('galaxy_tables', kind, f'map{map_id}.tsv'))
            image_asset = f'{kind}_{map_id}.png'
            table_asset = f'{kind}_{map_id}.tsv'
            shutil.copyfile(image, assets / image_asset)
            shutil.copyfile(table, assets / table_asset)
            record['outputs'][kind] = {'image': image_asset, 'table': table_asset}
        records.append(record)
    if not any(record['outputs'] for record in records):
        raise RuntimeError('No pathway maps were produced. Check annotations, taxonomy and selected pathways.')
    for name in ('KEGGCharter_results.tsv', 'data_for_charting.tsv'):
        if not Path('results', name).is_file():
            raise RuntimeError(f'Missing expected output {name}')
    return records


def write_gallery(path, records, samples, ceiling):
    escape = html.escape
    parts = ['<!doctype html><html lang="en"><head><meta charset="utf-8">',
             '<title>KEGGCharter pathway gallery</title>',
             '<style>body{font-family:sans-serif;max-width:1400px;margin:2em auto;padding:0 1em}',
             'img{max-width:100%;height:auto}section{margin:2em 0}figure{margin:1em 0}</style>',
             '</head><body><h1>KEGGCharter pathway gallery</h1>',
             '<p>Taxonomy colours indicate presence, not relative abundance. Expression tiles correspond to samples.</p>',
             '<p>Sample order: ' + escape(', '.join(samples)) + '</p>',
             '<p>Expression colour ceiling: ' + escape(str(ceiling) if ceiling not in (None, '', 'None') else 'automatic per pathway') + '</p>']
    for record in records:
        parts.append(f'<section><h2>{escape(record["map"])} — {escape(record["title"])}</h2>')
        if not record['outputs']:
            parts.append('<p>No representable hits for this pathway.</p>')
        for kind, files in record['outputs'].items():
            label = 'Taxonomic potential' if kind == 'potential' else 'Expression'
            parts.append(f'<h3>{label}</h3><figure><a href="{files["image"]}">'
                         f'<img src="{files["image"]}" alt="{label}: {escape(record["title"], quote=True)}"></a>'
                         f'<figcaption><a href="{files["table"]}">Download box values (TSV)</a></figcaption></figure>')
        parts.append('</section>')
    parts.append('</body></html>')
    Path(path).write_text('\n'.join(parts), encoding='utf-8')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--input', required=True)
    parser.add_argument('--settings', required=True)
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--gallery', required=True)
    parser.add_argument('--gallery-assets', required=True)
    parser.add_argument('--manifest', required=True)
    parser.add_argument('--log', required=True)
    args = parser.parse_args()
    with Path(args.log).open('w', encoding='utf-8') as log:
        try:
            settings = json.loads(Path(args.settings).read_text(encoding='utf-8'))
            headers, identifiers, samples, taxcol, count = prepare_input(args.input, 'input.tsv', settings)
            executable = shutil.which('keggcharter')
            if executable is None:
                raise RuntimeError('keggcharter is not on PATH; check the Galaxy Conda dependency installation')
            if identifiers['cog'] is not None:
                # Fail before a missing packaged resource triggers a whole-database scrape.
                cog = Path(executable).resolve().parent / 'cog2ko_keggcharter.tsv'
                if not cog.is_file() or cog.stat().st_size == 0:
                    raise RuntimeError('The installed KEGGCharter COG mapping table is missing; reinstall the package')
            command, maps = build_command(executable, settings, headers, identifiers, samples, taxcol, args.threads)
            env = os.environ.copy()
            env['MPLBACKEND'] = 'Agg'
            env['MPLCONFIGDIR'] = str(Path('mplconfig').resolve())
            version = subprocess.run([executable, '--version'], check=True, capture_output=True, text=True, env=env).stdout.strip()
            if not re.search(r'\b1\.2\.0\b', version):
                raise RuntimeError(f'This wrapper requires KEGGCharter 1.2.0; found {version!r}')
            log.write(version + '\n')
            log.write('Arguments: ' + json.dumps(command[1:]) + '\n')
            log.flush()
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT, env=env)
            records = collect_outputs(maps, args.gallery_assets)
            write_gallery(args.gallery, records, [headers[index] for index in samples] or ['Mock count'], settings.get('display', {}).get('vmax'))
            digest = hashlib.sha256()
            with Path(args.input).open('rb') as handle:
                for block in iter(lambda: handle.read(1024 * 1024), b''):
                    digest.update(block)
            # Avoid embedding Galaxy's server paths or dataset identifiers in the report.
            public_settings = {key: settings[key] for key in ('annotations', 'quantification', 'taxonomy', 'maps', 'display') if key in settings}
            metadata = {'tool': version, 'wrapper': '1.2.0+galaxy0', 'input_sha256': digest.hexdigest(),
                        'input_rows': count, 'headers': headers, 'settings': public_settings,
                        'completed_utc': datetime.now(timezone.utc).isoformat(), 'maps': records,
                        'resources': 'Live KEGG responses, downloaded into the private job directory; not a frozen snapshot'}
            Path(args.manifest).write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
        except Exception as error:
            message = f'KEGGCharter Galaxy wrapper: {error}'
            log.write('\n' + message + '\n')
            print(message + '\nInspect the execution log for details.', file=sys.stderr)
            return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
