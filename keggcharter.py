#!/usr/bin/env python

import argparse
from argparse import ArgumentParser, ArgumentTypeError
from multiprocessing import Pool, cpu_count
from typing import Dict, List, Union
import numpy as np
import os
import pandas as pd
from pathlib import Path
from subprocess import run
import sys
from io import StringIO
from time import time, gmtime, strftime, sleep
from Bio.KEGG.REST import kegg_link, kegg_list, kegg_get
from Bio.KEGG.KGML import KGML_parser
from matplotlib import pyplot as plt
from tqdm import tqdm
import json
import re
import requests
from lxml import html
from keggpathway_map import KEGGPathwayMap, expand_by_list_column
from urllib.error import HTTPError, URLError

__version__ = "1.2.0"


def get_arguments():
    parser = ArgumentParser(
        description="""KEGGCharter - A tool for representing genomic potential and transcriptomic expression into 
        KEGG pathways""", epilog="Input file must be specified.")
    parser.add_argument("-f", "--file", help="TSV or EXCEL table with information to chart")
    parser.add_argument("-o", "--output", help="Output directory", default='KEGGCharter_results')
    parser.add_argument(
        "-rd", "--resources-directory", default=sys.path[0], help="Directory for storing KGML and CSV files.")
    parser.add_argument(
        "-mm", "--metabolic-maps", help="IDs of metabolic maps to output",
        default=None)
    parser.add_argument("-qcol", "--quantification-columns", help="Names of columns with quantification")
    parser.add_argument(
        "-dq", "--distribute-quantification", default=False, action="store_true",
        help="Quantification of each enzyme is divided by all KOs identified for it.")
    parser.add_argument(
        "-tls", "--taxa-list", help="List of taxa to represent in genomic potential charts (comma separated)")  # TODO - must be tested
    parser.add_argument(
        "-not", "--number-of-taxa", type=int, default=10,
        help="Number of taxa to represent in genomic potential charts (comma separated)")
    parser.add_argument("-keggc", "--kegg-column", help="Column with KEGG IDs.")
    parser.add_argument("-koc", "--ko-column", help="Column with KOs.")
    parser.add_argument("-ecc", "--ec-column", help="Column with EC numbers.")
    parser.add_argument("-cogc", "--cog-column", help="Column with COG IDs.")
    parser.add_argument(
        "-tc", "--taxa-column", default=None,
        help="Column with the taxa designations to represent with KEGGCharter."
             " NOTE - for valid taxonomies, check: https://www.genome.jp/kegg/catalog/org_list.html")
    parser.add_argument(
        "-iq", "--input-quantification", action="store_true",
        help="If input table has no quantification, will create a mock quantification column")
    parser.add_argument(
        "-it", "--input-taxonomy", default=None,
        help="If no taxonomy column exists and there is only one taxon in question.")
    parser.add_argument(
        "-t", "--threads", default=cpu_count(), type=int,
        help="Number of threads to run KEGGCharter with [max available]")
    parser.add_argument(
        "--step", default=40, type=int, help="Number of IDs to submit per request through the KEGG API [40]")
    parser.add_argument(
        "--map-all", default=False, action="store_true",
        help="Ignore KEGG taxonomic information. All functions for all KOs will be represented,"
             " even if they aren't attributed by KEGG to the specific species.")
    parser.add_argument(
        "--include-missing-genomes", default=False, action="store_true",
        help="Map the functions for KOs identified for organisms not present in KEGG Genomes.")
    parser.add_argument(
        "--differential-colormap", default='viridis',
        help="Matplotlib color map to use for differential maps [viridis]")
    parser.add_argument('--differential-vmax', type=float, default=None,
                    help='Colour scale maximum, e.g. 10000; larger box totals use the top colour.')
    parser.add_argument(
        "--resume", action="store_true", default=False,
        help="If data inputed has already been analyzed by KEGGCharter.")
    parser.add_argument('-v', '--version', action='version', version='KEGGCharter ' + __version__)

    special_functions = parser.add_argument_group('Special functions')
    special_functions.add_argument(
        "--show-available-maps", action="store_true", default=False,
        help="Outputs KEGG maps IDs and descriptions to the console (so you may pick the ones you want!)")

    args = parser.parse_args()
    if args.differential_vmax is not None and (             # reject invalid scales before downloading resources
            not np.isfinite(args.differential_vmax) or args.differential_vmax <= 0):
        parser.error('--differential-vmax must be a finite number greater than zero')
    if args.step <= 0 or args.threads <= 0:
        parser.error('--step and --threads must be greater than zero')
    if args.show_available_maps:
        print(kegg_metabolic_maps().to_string(index=False))
        sys.exit()
    if not (args.kegg_column or args.ko_column or args.ec_column or args.cog_column):
        sys.exit('Need to specify a column with either KEGG IDs, KOs, EC numbers or COGs!')
    args.output = args.output.rstrip('/')
    if not args.file:
        parser.error('--file is required')
    if not args.quantification_columns and not args.input_quantification:
        parser.error('Specify --quantification-columns or --input-quantification')
    if not args.taxa_column and not args.input_taxonomy:
        parser.error('Specify --taxa-column or --input-taxonomy')
    if not args.metabolic_maps:
        args.metabolic_maps = ','.join(keggcharter_prokaryotic_maps())
    return args


def str2bool(v):
    if v.lower() == 'auto':
        return 'auto'
    if v.lower() in ('yes', 'true', 't', 'y', '1'):
        return True
    if v.lower() in ('no', 'false', 'f', 'n', '0'):
        return False
    raise ArgumentTypeError('Boolean value expected.')


def timed_message(message):
    print(strftime("%Y-%m-%d %H:%M:%S", gmtime()) + ': ' + message)


def run_command(bash_command, print_command=True, stdout=None, stderr=None):
    if print_command:
        print(bash_command)
    run(bash_command.split(), stdout=stdout, stderr=stderr)


def download_organism(directory):
    target = Path(directory) / 'organism'
    if target.is_file() and target.stat().st_size > 0:
        return
    
    try:
        # Prefer the original table when the endpoint works. But it hasn't been working lately
        with kegg_list('organism') as response:
            text = response.read()

        if not text.strip():
            raise ValueError('KEGG returned an empty organism list')

    except (HTTPError, URLError, TimeoutError, ValueError) as error:
        print(f'Could not retrieve organism list: {error}. Trying genome list.')

        # If the fallback also fails, let its exception reach the caller.
        with kegg_list('genome') as response:
            genome_text = response.read()

        rows = []

        for line in genome_text.splitlines():
            if not line.strip():
                continue

            genome_id, tab, description = line.partition('\t')
            prefix, separator, name = description.partition(';')

            if not (
                tab and separator
                and genome_id.strip()
                and prefix.strip()
                and name.strip()
            ):
                raise ValueError(f'Unexpected KEGG genome entry: {line!r}')

            # Match the column positions expected by parse_organism().
            rows.append(
                f'{genome_id.strip()}\t{prefix.strip()}\t{name.strip()}\n'
            )

        if not rows:
            raise ValueError('KEGG returned an empty genome list')

        text = ''.join(rows)

    # Both successful download paths finish here.
    # Filesystem errors propagate instead of triggering the fallback.
    target.write_text(text, encoding='utf-8')


def read_input():
    args = get_arguments()
    args.metabolic_maps = args.metabolic_maps.split(',') if args.metabolic_maps else None
    args.quantification_columns = args.quantification_columns.split(',') if args.quantification_columns else None
    data = read_input_file(args)
    for directory in [
        f'{args.output}/{folder}' for folder in ['maps', 'tsvs']] + [
            f'{args.resources_directory}/{folder}' for folder in ['', 'kc_kgmls', 'kc_csvs']]:
        if not os.path.isdir(directory):
            Path(directory).mkdir(parents=True, exist_ok=True)
            print(f'Created {directory}')
    if args.input_quantification:
        data['Quantification (KEGGCharter)'] = [1] * len(data)
        args.quantification_columns = ['Quantification (KEGGCharter)']
    if args.input_taxonomy:
        data['Taxon (KEGGCharter)'] = [args.input_taxonomy] * len(data)
        args.taxa_column = 'Taxon (KEGGCharter)'
        args.taxa_list = args.input_taxonomy
    timed_message('Arguments valid.')
    return args, data


def bad_value(cell_value, pattern):
    '''
    Checks the patterns on the next function, and validates the values of columns against them
    '''
    if pd.isna(cell_value):
        return False
    return any(re.fullmatch(pattern, value.strip()) is None
               for value in str(cell_value).split(','))


def read_input_file(args: argparse.Namespace) -> pd.DataFrame:
    timed_message('Reading input data.')
    if not os.path.isfile(args.file):
        sys.exit('Input file does not exist. Exiting...')
    try:
        if args.file.endswith('.xlsx'):
            result = pd.read_excel(args.file)
        else:
            result = pd.read_csv(args.file, sep='\t', low_memory=False)
    except Exception as e:          # Something happened reading the file. Could it be CSV?
        sys.exit(f'Failure to read file! Input file can only be Excel (ending in .xlsx) or TSV.\n{e}')
    # check if all columns supposed to be in the input data are in the input data
    for col in [args.taxa_column, args.kegg_column, args.ko_column, args.ec_column, args.cog_column
                ] + (args.quantification_columns or []):
        if col:
            if col not in result.columns:
                sys.exit(f'"{col}" column not in input file! Exiting...')
    patterns = {
        "kegg_column": (r"^[A-Za-z]+:.+$", 'tax_id:KEGG_ID'),
        "ko_column": (r"^K\d{5}$", 'KXXXXX'),
        "ec_column": (r"^(\d+)(\.(\d+|-)){2}(\.(.*))?$", 'X.X.X.X'),
        "cog_column": (r"^COG\d{4}$", 'COGXXXX')
    }
    for col in ["kegg_column", "ko_column", "ec_column", "cog_column"]:
        if getattr(args, col):
            if result[getattr(args, col)].apply(bad_value, pattern=patterns[col][0]).sum() > 0:
                sys.exit(f"Invalid format for '{getattr(args, col)}' column. Use only '{patterns[col][1]}' format, "
                         f"optionally separated by commas.")
    for attr in ['kegg_column', 'ko_column', 'ec_column', 'cog_column']:
        col = getattr(args, attr)
        if col:
            result[col] = result[col].apply(
                lambda value: ','.join(part.strip() for part in str(value).split(','))
                if pd.notna(value) else value)
    for col in args.quantification_columns or []:
        result[col] = pd.to_numeric(result[col], errors='raise').fillna(0)
        if not np.isfinite(result[col].to_numpy(dtype=float)).all() or (result[col] < 0).any():
            raise ValueError(f'{col}: expression must be finite, nonnegative and not missing')
    return result


def pre_mapping(args: argparse.Namespace, data: pd.DataFrame) -> (pd.DataFrame, Dict[str, Dict[str, List[str]]]):
    # Get cross-references
    if args.resume and os.path.isfile(f'{args.output}/data_for_charting.tsv'):
        timed_message('Reading data for charting.')
        data = pd.read_csv(f'{args.output}/data_for_charting.tsv', sep='\t', low_memory=False)
    else:
        data = further_information(
            data,
            f'{args.output}/KEGGCharter_results.tsv',
            kegg_column=args.kegg_column,
            ko_column=args.ko_column,
            ec_column=args.ec_column,
            cog_column=args.cog_column,
            cog2ko_file=f'{sys.path[0]}/cog2ko_keggcharter.tsv',
            threads=args.threads,
            step=args.step)
        data = prepare_data_for_charting(
            data, ko_column='KO (KEGGCharter)', mt_cols=args.quantification_columns,
            distribute_quantification=args.distribute_quantification)
        timed_message('Saving data for charting.')
        data.to_csv(f'{args.output}/data_for_charting.tsv', sep='\t', index=False)
    # Get taxon to mmap to orthologs info
    if args.resume and os.path.isfile(f'{args.output}/taxon_to_mmap_to_orthologs.json'):
        if not args.input_taxonomy:
            timed_message('Reading taxon_to_mmap_to_orthologs.')
            with open(f'{args.output}/taxon_to_mmap_to_orthologs.json') as h:
                taxon_to_mmap_to_orthologs = json.load(h)
        else:
            taxon_to_mmap_to_orthologs = None
    else:
        if not args.input_taxonomy:
            taxon_to_mmap_to_orthologs = get_taxon_to_mmap_to_orthologs(
                data, args.resources_directory, args.output, args.taxa_column, args.metabolic_maps,
                map_all=args.map_all, map_non_kegg_genomes=args.include_missing_genomes)
        else:
            taxon_to_mmap_to_orthologs = None
        timed_message('Saving taxon_to_mmap_to_orthologs.')
        h = open(f"{args.output}/taxon_to_mmap_to_orthologs.json", "w")
        json.dump(taxon_to_mmap_to_orthologs, h)
    return data, taxon_to_mmap_to_orthologs


def further_information(
        data: pd.DataFrame, output: str, kegg_column: str = None, ko_column: str = None, ec_column: str = None,
        cog_column: str = None, cog2ko_file: str = None, threads: int = 15, step: int = 150
        ) -> (pd.DataFrame, str):
    """
    Adds KOs and EC numbers to the input data
    """
    data = get_cross_references(
        data, kegg_column=kegg_column, ko_column=ko_column, ec_column=ec_column, cog_column=cog_column, step=step,
        cog2ko_file=cog2ko_file, threads=threads)
    timed_message(f'Saving new information to: {output}')
    data.to_csv(output, sep='\t', index=False)
    return data


def split_list(a, n):
    k, m = divmod(len(a), n)
    return (a[i * k + min(i, m):(i + 1) * k + min(i + 1, m)] for i in range(n))


def get_ko_html(ko: str, verbose: bool = False) -> Union[str, None]:
    tries, res = 0, None
    max_tries = 3
    while tries < max_tries:
        try:
            response = requests.get(f'https://www.genome.jp/dbget-bin/www_bget?ko:{ko}', timeout=60)            # prevent an unresponsive server from hanging a worker indefinitely
            response.raise_for_status()
            res = response.text
            if '403 Forbidden' not in res:
                sleep(3 * tries)
                return res
            if verbose:
                print(f'Got [403 Forbidden] for KO:{ko}. Tries remaining: {max_tries - tries}.')
        except Exception as e:
            if verbose:
                print(f'Failed getting HTML for KO:{ko}. Tries remaining: {max_tries - tries}.\n{e}')
        tries += 1
        sleep(3 * tries)
    return None


def get_kos_htmls(kos: List[str]) -> Dict[str, str]:
    return {ko: get_ko_html(ko) for ko in tqdm(kos, desc=f'Getting HTMLs for {len(kos)} KOs', ascii=' >=')}


def get_kos_htmls_multiprocess(kos: List[str], threads: int = 15) -> Dict[str, html.HtmlElement]:
    if not kos:
        return {}
    with Pool(processes=min(threads, len(kos))) as pool:
        groups = list(split_list(kos, min(threads, len(kos))))
        results = pool.map(get_kos_htmls, groups)
    ko_strings = {ko: value for group in results for ko, value in group.items()}
    return {ko: html.fromstring(value) for ko, value in ko_strings.items() if value is not None}


def fix_cogs(cog):
    if cog == '':
        return cog
    cog = cog.replace(':', '')
    if len(cog) == 7:
        return cog
    if len(cog) > 7:        # cases were COG00028 and COG00043 for KOs K24393 and K25932,K25933, respectively
        return cog.replace('COG0', 'COG')
    if len(cog) < 7:        # only case was OG3395 for K23247
        return 'C' + cog


def make_cog2ko(output: str, threads: int = 15) -> pd.DataFrame:
    kos = pd.read_csv(StringIO(kegg_list('ko').read()), sep='\t', header=None)[0].tolist()
    ko_htmls = get_kos_htmls_multiprocess(kos, threads=threads)
    for attempt in range(2):
        if len(ko_htmls) == len(kos):
            break
        # Retry only missing pages.
        if len(ko_htmls) < len(kos):     # this should only be required one time, but who knows. Last time, 3 % failed (921 of 26430)
            sleep(600)
            new_kos = [ko for ko in kos if ko not in ko_htmls.keys()]
            new_ko_htmls = get_kos_htmls_multiprocess(new_kos, threads=threads)
            ko_htmls = {**ko_htmls, **new_ko_htmls}
    if len(ko_htmls) < len(kos):
        raise RuntimeError('COG database download incomplete; retry later')
    result = {}
    for ko in tqdm(ko_htmls.keys(), ascii=' >=', desc='Extracting COGs from KOs HTMLs'):    # not tqdm(kos) because some might have not been found, this is safer
        result[ko] = []
        elems = ko_htmls[ko].body.getchildren()[0].getchildren()[0].getchildren()[0].getchildren()[
            0].getchildren()[2].getchildren()[0].getchildren()[0].getchildren()[0].getchildren()
        for elem in elems:
            if elem.getchildren()[0].getchildren()[0].text == 'Other DBs':
                for table in elem.getchildren()[1].getchildren():
                    if table.getchildren()[0].getchildren()[0].getchildren()[0].text.startswith('COG:'):
                        for cog_elem in table.getchildren()[0].getchildren()[1].getchildren():
                            result[ko].append(cog_elem.text)
    for ko, cogs in result.items():
        result[ko] = ','.join(cogs)
    result = pd.DataFrame.from_dict(result, orient='index').reset_index()
    result.columns = ['KO', 'COG']
    # KO2COG to COG2KO
    result['COG'] = result['COG'].str.split(',')
    result = result.explode('COG')
    result = result.pivot_table(index='COG', values='KO', aggfunc=lambda x: ','.join(x)).reset_index()
    # There are some problems with COGs in KEGG. This fixes the ones I found.
    result['COG'] = result['COG'].apply(fix_cogs)
    result.to_csv(output, sep='\t', index=False)
    return result


def cog2ko(input_ids: list, in_col: str, out_col: str, cog2ko_file: str, threads: int = 15) -> pd.DataFrame:

    print(f'Converting {len(input_ids)} COGs to KOs through the COG2KO database.')

    # This is a lookup table: each requested ID needs only one row.
    # ids_xref() preserves the original expression observations.
    result = pd.DataFrame({in_col: list(dict.fromkeys(input_ids))})

    # Return both expected columns even when there are no IDs.
    if result.empty:
        result[out_col] = pd.Series(dtype='str')
        return result

    if os.path.isfile(cog2ko_file):
        cog2ko_df = pd.read_csv(cog2ko_file, sep='\t')
    else:
        cog2ko_df = make_cog2ko(cog2ko_file, threads=threads)

    # Ignore missing or blank mapping keys.
    cog2ko_df = cog2ko_df.dropna(subset=['COG']).copy()
    cog2ko_df['COG'] = cog2ko_df['COG'].str.strip()
    cog2ko_df = cog2ko_df[cog2ko_df['COG'].ne('')]

    def join_kos(values):
        """Combine KO lists, removing blanks and repeated KOs."""
        kos = set()

        for value in values.dropna():
            for ko in value.split(','):
                ko = ko.strip()
                if ko:
                    kos.add(ko)

        return ','.join(sorted(kos))

    # Consolidate duplicate COG keys before looking up annotations.
    mapping = cog2ko_df.groupby('COG')['KO'].agg(join_kos)

    # Assign one annotation string per ID without adding rows.
    # Unmapped IDs receive an empty string.
    result[out_col] = result[in_col].map(mapping).fillna('')

    return result


# Conversion functions
def id2id(input_ids: list, in_col: str, out_col: str, in_type: str, out_type: str, step: int = 150) -> pd.DataFrame:
    """
    Converts KEGG IDs, KOs or EC numbers to KOs and EC numbers through the KEGG API
    :param input_ids: (list) - IDs to convert
    :param in_col: (str) - name of column with IDs to convert (used for merging DFs)
    :param out_col: (str) - name of column to return
    :param in_type: (str) - type of input IDs
    :param out_type: (str) - database to convert IDs to
    :param step: (int) - will convert "step" KEGG IDs at a time
    :return: (pd.DataFrame) - DataFrame with input IDs and converted IDs
    """
    ids = list(dict.fromkeys(value for value in input_ids if value))
    frames = []
    if step <= 0:
        raise ValueError('step must be greater than zero')
    for i in tqdm(range(0, len(ids), step), desc=f'Converting {in_type} to {out_type}', ascii=' >='):
        for attempt in range(3):
            try:
                text = kegg_link(out_type, ids[i:i + step]).read()
                if text.strip():
                    frames.append(pd.read_csv(StringIO(text), sep='\t', names=[in_col, out_col]))
                break
            except Exception:
                if attempt == 2:
                    raise           # fail visibly rather than silently losing a batch of annotations.
                sleep(attempt + 1)
    if not frames:
        return pd.DataFrame(columns=[in_col, out_col])
    result = pd.concat(frames, ignore_index=True)
    if in_type in ('ko', 'ec'):
        result[in_col] = result[in_col].str.split(':', n=1).str[-1]
    if out_type in ('ko', 'enzyme'):
        result[out_col] = result[out_col].str.split(':', n=1).str[-1]
    return result.groupby(in_col, as_index=False)[out_col].agg(
        lambda values: ','.join(sorted(set(values))))


def ids_xref(data: pd.DataFrame, in_col: str, out_col: str, in_type: str,
             cog2ko_file: str = None, step: int = 150, threads: int = 15) -> pd.DataFrame:
    lookup = data[[in_col]].dropna().drop_duplicates().copy()
    lookup['_id'] = lookup[in_col].str.split(',')
    lookup = lookup.explode('_id')
    lookup['_id'] = lookup['_id'].str.strip()
    lookup = lookup[lookup['_id'].ne('')]
    ids = lookup['_id'].unique().tolist()
    if in_type == 'cog':
        if cog2ko_file is None:
            raise ValueError('Must specify cog2ko_file when mapping COGs')
        mapped = cog2ko(ids, '_id', out_col, cog2ko_file, threads=threads)
    elif in_type in ('kegg', 'ko', 'ec'):
        mapped = id2id(ids, '_id', out_col, in_type,
                       'enzyme' if in_type == 'ko' else 'ko', step=step)
    else:
        raise ValueError('in_type must be kegg, ko, ec or cog')
    if mapped.empty:
        result = data.copy()
        result[out_col] = ''
        return result
    lookup = lookup.merge(mapped, on='_id', how='left', validate='many_to_one')
    grouped = lookup.groupby(in_col)[out_col].agg(
        lambda values: ','.join(sorted({item for value in values.dropna()
                                       for item in value.split(',') if item})))
    result = data.copy()
    result[out_col] = result[in_col].map(grouped).fillna('')
    return result


def get_cross_references(
        data: pd.DataFrame, kegg_column: str = None, ko_column: str = None, ec_column: str = None,
        cog_column: str = None, cog2ko_file: str = None, threads: int = 15, step: int = 150) -> pd.DataFrame:
    if not (kegg_column or ko_column or ec_column or cog_column):
        sys.exit('Need to specify a column with either KEGG IDs, KOs, EC numbers or COGs!')
    ko_cols = []    # cols with KOs
    ec_cols = []    # cols with EC numbers
    if kegg_column:
        data = ids_xref(data, in_col=kegg_column, out_col='KO (kegg-column)', in_type='kegg', step=step)
        data = ids_xref(data, in_col='KO (kegg-column)', out_col='EC (kegg-column)', in_type='ko', step=step)
        ko_cols.append('KO (kegg-column)'); ec_cols.append('EC (kegg-column)')
    if ko_column:
        data = ids_xref(data, in_col=ko_column, out_col='EC (ko-column)', in_type='ko', step=step)
        data = ids_xref(data, in_col='EC (ko-column)', out_col='KO (ko-column)', in_type='ec', step=step)
        ko_cols.append(ko_column); ko_cols.append('KO (ko-column)'); ec_cols.append('EC (ko-column)')
    if ec_column:
        data = ids_xref(data, in_col=ec_column, out_col='KO (ec-column)', in_type='ec', step=step)
        data = ids_xref(data, in_col='KO (ec-column)', out_col='EC (ec-column)', in_type='ko', step=step)
        ko_cols.append('KO (ec-column)'); ec_cols.append(ec_column); ec_cols.append('EC (ec-column)')
    if cog_column:
        data = ids_xref(
            data, in_col=cog_column, out_col='KO (cog-column)', in_type='cog', cog2ko_file=cog2ko_file,
            threads=threads)
        ko_cols.append('KO (cog-column)')
    # join all unique KOs in a column
    data['KO (KEGGCharter)'] = data[ko_cols].apply(
        lambda x: ','.join([elem for elem in x if type(elem) != float]), axis=1)
    data['KO (KEGGCharter)'] = data['KO (KEGGCharter)'].apply(
        lambda x: ','.join(sorted(set([val for val in x.split(',') if len(val) > 0]))))
    # join all unique ECs in a column
    data['EC number (KEGGCharter)'] = data[ec_cols].apply(
        lambda x: ','.join([elem for elem in x if type(elem) != float]), axis=1)
    data['EC number (KEGGCharter)'] = data['EC number (KEGGCharter)'].apply(
        lambda x: ','.join(sorted(set([val for val in x.split(',') if len(val) > 0]))))
    return data


def prepare_data_for_charting(data: pd.DataFrame, mt_cols=None,
                              ko_column='KO (KEGGCharter)', distribute_quantification=False):
    timed_message('Preparing data for charting.')
    data = data.copy()
    data[ko_column] = data[ko_column].fillna('').apply(
        lambda value: sorted({ko.strip() for ko in value.split(',') if ko.strip()}))
    lengths = data[ko_column].str.len()
    data = data[lengths.gt(0)].copy()
    if distribute_quantification and mt_cols:
        data[mt_cols] = data[mt_cols].div(lengths.loc[data.index], axis=0)      # div(..., axis=0) divides every sample by its row's KO count in one operation.
    return expand_by_list_column(data, ko_column)


# Get metabolic maps from KEGG Pathway
def keggcharter_prokaryotic_maps(file=None):
    file = Path(file) if file else Path(__file__).with_name('KEGGCharter_prokaryotic_maps.txt')
    return [line.strip() for line in file.read_text().splitlines() if line.strip()]


def kegg_metabolic_maps():
    """
    Creates a dic with all specific kegg pathway maps and their description
    :return: pandas.DataFrame with Map ID as index and maps names as
    sole column
    """
    maps = pd.read_csv(StringIO(kegg_list("pathway").read()), sep='\t', names=['Map ID', 'Description'])
    maps['Map ID'] = [ide.split('map')[-1] for ide in maps['Map ID']]
    return maps


def get_kgml(mmap, output, organism='ko', max_tries=3):
    for attempt in range(max_tries):
        try:
            text = kegg_get(f'{organism}{mmap}', 'kgml').read()
            pathway = KGML_parser.read(StringIO(text))              # validate XML before caching it; a failed/empty response must not poison the cache.
            Path(output).write_text(text, encoding='utf-8')
            return pathway
        except Exception as error:
            print(f'KGML {organism}{mmap}: {error}')
            if attempt + 1 < max_tries:
                sleep(attempt + 1)
    return None


def glob_re(pattern, strings):
    return filter(re.compile(pattern).match, strings)


def get_kgmls(mmaps, out_dir, max_tries=3, org='ko'):
    result = {}
    for mmap in tqdm(mmaps, desc=f'Checking KGMLs for {org}', ascii=' >='):
        target = Path(out_dir) / f'{org}{mmap}.xml'
        parsed = None
        if target.is_file():
            try:
                with target.open() as handle:  # with closes the file even if parsing raises.
                    parsed = KGML_parser.read(handle)
            except Exception:
                pass  # Invalid cached XML is downloaded again below.
        if parsed is None:
            parsed = get_kgml(mmap, target, organism=org, max_tries=max_tries)
        if parsed is None:
            raise RuntimeError(f'Could not obtain {org}{mmap} after {max_tries} attempts')
        result[mmap] = [entry.id for entry in parsed.orthologs + parsed.genes]
    return result


def set_text_boxes_kgml(kgml_filename, out_filename, desc=''):
    with open(kgml_filename) as handle:
        pathway = KGML_parser.read(handle)
    kos = sorted({ko for entry in pathway.orthologs for ko in entry.name.split()})
    links = id2id(kos, 'KO', 'EC', in_type='ko', out_type='enzyme', step=40)
    ko_to_ec = links.set_index('KO')['EC'].to_dict()
    with open(out_filename, 'w') as handle:
        for entry in pathway.orthologs:
            labels = []
            for ko in entry.name.split():
                labels.extend('ec:' + ec for ec in ko_to_ec.get(ko.split(':')[-1], '').split(',') if ec)
            handle.write(','.join(labels or entry.name.split()) + '\n')


def taxon2prefix(taxon_name, organism_df):
    if taxon_name == 'ko':
        return 'ko'
    for candidate in (taxon_name, taxon_name.split(' (')[0]):
        if candidate in organism_df.index:
            return organism_df.loc[[candidate], 'prefix'].iloc[0]
    matches = organism_df[organism_df.index.str.contains(taxon_name, regex=False, na=False)]
    return None if matches.empty else matches['prefix'].iloc[0]


def get_taxon_maps(kegg_prefix, max_tries=3):
    if kegg_prefix is None:
        return []
    tries = 0
    while tries < max_tries:
        try:
            df = pd.read_csv(StringIO(kegg_list("pathway", kegg_prefix).read()), sep='\t', header=None)
            return df[0].apply(lambda x: x.split(kegg_prefix)[1]).tolist()
        except:
            tries += 1
    return []


def parse_organism(file):
    return pd.read_csv(file, sep='\t', usecols=[1, 2], header=None, index_col=1, names=['prefix', 'name'])


def get_taxon_to_mmap_to_orthologs(
        data, resources_dir, out_dir, taxa_column, metabolic_maps, map_all=False, map_non_kegg_genomes=True):
    """
    Download all resources for a given dataframe
    :param data: pandas.DataFrame - dataframe with taxa names in taxa_column
    :param resources_dir: str - directory where to save the resources
    :param out_dir: str - directory where to save the output
    :param taxa_column: str - column name in dataframe with taxa names
    :param metabolic_maps: list - metabolic maps to download
    :param map_all: bool - if True, attribute all maps and all functions to all taxa, only limit by the identifications
    :param map_non_kegg_genomes: bool - if True, map non-KEGG genomes to KEGG orthologs
    :return: taxon_to_mmap_to_orthologs - dic with taxon name as key and dic with metabolic maps as values
    """
    timed_message('Downloading resources')
    download_organism(resources_dir)
    taxa = ['ko'] + data[taxa_column].unique().tolist()
    # remove np.nan from taxa
    taxa = [taxon for taxon in taxa if type(taxon) == str]
    taxa_df = parse_organism(f'{resources_dir}/organism')
    taxon_to_mmap_to_orthologs = {}  # {'Keratinibaculum paraultunense' : {'00190': ['1', '2']}}
    if map_all:     # attribute all maps and all functions to all taxa, only limit by the data
        mmap_to_orthologs = get_kgmls(metabolic_maps, f'{resources_dir}/kc_kgmls', org='ko')
        taxon_to_mmap_to_orthologs = {taxon: mmap_to_orthologs for taxon in taxa}
    else:
        timed_message('Obtaining KEGG prefixes from inputted taxa')
        kegg_prefixes = [(taxon, taxon2prefix(taxon, taxa_df)) for taxon in taxa]
        for taxon, kegg_prefix in tqdm(
                kegg_prefixes, desc=f'Getting information for {len(kegg_prefixes) - 1} taxa'):      # keep ascii bold here
            if kegg_prefix is not None:
                taxon_mmaps = get_taxon_maps(kegg_prefix)
                taxon_mmaps = [mmap for mmap in taxon_mmaps if mmap in metabolic_maps]  # select only inputted maps
                taxon_to_mmap_to_orthologs[taxon] = get_kgmls(
                    taxon_mmaps, f'{resources_dir}/kc_kgmls', org=kegg_prefix)
            else:
                if map_non_kegg_genomes:
                    taxon_to_mmap_to_orthologs[taxon] = get_kgmls(
                        metabolic_maps, f'{resources_dir}/kc_kgmls', org='ko')
                else:
                    taxon_to_mmap_to_orthologs[taxon] = {}
    with open(f'{out_dir}/taxon_to_mmap_to_orthologs.json', 'w') as f:
        json.dump(taxon_to_mmap_to_orthologs, f)
    timed_message('Generated taxon_to_mmap_to_orthologs.json')
    return taxon_to_mmap_to_orthologs


def get_mmaps2taxa(taxon_to_mmap_to_orthologs):
    """
    :param taxon_to_mmap_to_orthologs: dict - {'Keratinibaculum paraultunense' : {'00190': ['1', '2']}}
    :returns dict - {'00190': ['Keratinibaculum paraultunense', 'Keratinibaculum paraultunense']}
    """
    mmaps2taxa = {}
    for org, mmaps2orthologs in taxon_to_mmap_to_orthologs.items():
        for mmap in mmaps2orthologs.keys():
            if mmap in mmaps2taxa.keys():
                mmaps2taxa[mmap].append(org)
            else:
                mmaps2taxa[mmap] = [org]
    return mmaps2taxa


def chart_map(
        kgml_filename, ec_list, data, taxon_to_mmap_to_orthologs, mmaps2taxa, output=None, ko_column=None,
        taxa_column=None, quantification_columns=None, number_of_taxa=10, grey_taxa='Other taxa',
        differential_colormap='viridis', differential_vmax=None):
    mmap = KGML_parser.read(open(kgml_filename))
    kegg_pathway_map = KEGGPathwayMap(pathway=mmap, ec_list=ec_list)
    kegg_pathway_map.genomic_potential_taxa(
        data, quantification_columns, ko_column, taxon_to_mmap_to_orthologs, mmaps2taxa=mmaps2taxa,
        taxa_column=taxa_column, output=output, number_of_taxa=number_of_taxa,
        grey_taxa=grey_taxa)
    mmap = KGML_parser.read(open(kgml_filename))        # need to re-read the file because it's modified by the function
    kegg_pathway_map = KEGGPathwayMap(pathway=mmap, ec_list=ec_list)
    kegg_pathway_map.differential_expression_sample(
        data, quantification_columns, ko_column, mmaps2taxa=mmaps2taxa, taxa_column=taxa_column, output=output,
        colormap_name=differential_colormap, vmax=differential_vmax)
    plt.close()


def get_pathway_and_ec_list(rd, mmap):
    download = True
    pathway = None
    if os.path.isfile(f'{rd}/kc_kgmls/ko{mmap}.xml') and os.path.isfile(f'{rd}/kc_csvs/ko{mmap}.csv'):
        pathway = KGML_parser.read(open(f'{rd}/kc_kgmls/ko{mmap}.xml'))
        with open(f'{rd}/kc_csvs/ko{mmap}.csv') as f:
            ec_list = f.read().split('\n')
        if len(pathway.orthologs) == len(ec_list) - 1:  # -1 because of newline at the end
            download = False
        else:
            print(f'Lengths of orthologs in KGML and labels for corresponding boxes do not match for map [ko{mmap}]!')
    else:
        print(f'Some resources were not found for map [ko{mmap}]! Going to download them')
    if download:
        try:
            get_kgml(mmap, f'{rd}/kc_kgmls/ko{mmap}.xml')
            print(f'Got KGML for map [ko{mmap}]')
            set_text_boxes_kgml(
                f'{rd}/kc_kgmls/ko{mmap}.xml', f'{rd}/kc_csvs/ko{mmap}.csv',
                desc=f"Getting boxes' labels for map [ko{mmap}]")
            pathway = KGML_parser.read(open(f'{rd}/kc_kgmls/ko{mmap}.xml'))
            with open(f'{rd}/kc_csvs/ko{mmap}.csv') as f:
                ec_list = f.read().split('\n')
        except Exception as e:
            print(f'Could not download resources for [ko{mmap}]! Error: {e}')
            return None, None
    return pathway, ec_list


def main():
    args, data = read_input()
    data, taxon_to_mmap_to_orthologs = pre_mapping(args, data)
    mmaps2taxa = get_mmaps2taxa(taxon_to_mmap_to_orthologs) if not args.input_taxonomy else None        # '00190': ['Keratinibaculum paraultunense']
    timed_message(f'Creating KEGG Pathway representations for {len(args.metabolic_maps)} metabolic pathways.')
    for i in range(len(args.metabolic_maps)):
        pathway, ec_list = get_pathway_and_ec_list(args.resources_directory, args.metabolic_maps[i])
        if pathway is not None and ec_list is not None:
            timed_message(f'[{i + 1}/{len(args.metabolic_maps)}] {pathway.title}')
            chart_map(
                f'{args.resources_directory}/kc_kgmls/ko{args.metabolic_maps[i]}.xml',
                ec_list,
                data,
                taxon_to_mmap_to_orthologs,
                mmaps2taxa,
                output=args.output,
                ko_column='KO (KEGGCharter)',
                taxa_column=args.taxa_column,
                quantification_columns=args.quantification_columns,
                number_of_taxa=args.number_of_taxa,
                grey_taxa=('Other taxa' if args.input_taxonomy is None else args.input_taxonomy),
                differential_colormap=args.differential_colormap,
                differential_vmax=args.differential_vmax)
        else:
            print(f'Analysis of map {args.metabolic_maps[i]} failed! Map might have been deleted, '
                  f'for more info raise an issue at https://github.com/iquasere/KEGGCharter/issues')
            i += 1

    # TODO - implement multiprocessing for map generation?
    '''
    with multiprocessing.Pool() as p:
        p.starmap(chart_map, [(handler, data, args.output, ko_column, ec_column, args.taxa_column, dic_colors,
                              args.genomic_columns, args.transcriptomic_columns,
                              f'{args.output}/failed_maps.txt') for handler in pathways])
    '''


if __name__ == '__main__':
    start_time = time()
    main()
    print(f'KEGGCharter analysis finished in {strftime("%Hh%Mm%Ss", gmtime(time() - start_time))}')
