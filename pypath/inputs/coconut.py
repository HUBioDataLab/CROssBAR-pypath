#!/usr/bin/env python
# -*- coding: utf-8 -*-

#
#  This file is part of the `pypath` python module
#
#  Copyright 2014-2023
#  EMBL, EMBL-EBI, Uniklinik RWTH Aachen, Heidelberg University
#
#  Authors: see the file `README.rst`
#  Contact: Dénes Türei (turei.denes@gmail.com)
#
#  Distributed under the GPLv3 License.
#  See accompanying file LICENSE.txt or copy at
#      https://www.gnu.org/licenses/gpl-3.0.html
#
#  Website: https://pypath.omnipathdb.org/
#


"""
Access to the COCONUT (COlleCtion of Open NatUral producTs) database.

COCONUT publishes a monthly Postgres dump containing, among others, natural
product (compound) records and their relationships to the organisms they
were isolated from. This module reads that dump and extracts the few tables
needed, rather than relying on the CSV export (which does not carry the
compound-organism relationships) or the REST API (which requires an auth
token).

The dump is very large (~38 GB). Unless the pypath cache is turned off, it
is downloaded once into the pypath cache directory (resumable) and read from
there afterwards; a new file is only downloaded when COCONUT publishes a new
monthly dump. Each call scans the file once (about a minute or two from
disk). To get both the molecules and their organism relationships from a
single scan, use `coconut_molecules_and_organisms`.

Sample locations and ecosystems: the dump does not contain the
`sample_locations` and `ecosystems` tables, and neither the REST API (which
needs a token and has no endpoint for them) nor the Zenodo copy (the same
dump) provides their names, so the relationships carry them as raw IDs only.
Geographic locations are resolved to names.
"""

from __future__ import annotations

from typing import Any, Callable, Collection, Generator, Iterable, Mapping

import collections
import datetime
import http.client
import json
import os
import re
import shutil
import time
import urllib.error
import urllib.parse
import urllib.request

__all__ = [
    'coconut_molecules',
    'coconut_molecule_organisms',
    'coconut_molecules_and_organisms',
    'CoconutMolecule',
    'CoconutMoleculeOrganism',
    'CoconutData',
]


# -- Field definitions ------------------------------------------------------

# Fields read directly off the `molecules` table.
_MOLECULE_FIELDS = (
    'identifier',
    'name',
    'iupac_name',
    'synonyms',
    'cas',
    'canonical_smiles',
    'standard_inchi',
    'standard_inchi_key',
    'sugar_free_smiles',
    'annotation_level',
    'name_trust_level',
    'has_stereo',
    'parent_id',
    'is_parent',
    'is_placeholder',
)

# Fields read off the `properties` table (joined in by molecule id).
_PROPERTY_FIELDS = (
    'murcko_framework',
    'total_atom_count',
    'heavy_atom_count',
    'molecular_weight',
    'exact_molecular_weight',
    'molecular_formula',
    'alogp',
    'topological_polar_surface_area',
    'rotatable_bond_count',
    'hydrogen_bond_acceptors',
    'hydrogen_bond_donors',
    'hydrogen_bond_acceptors_lipinski',
    'hydrogen_bond_donors_lipinski',
    'lipinski_rule_of_five_violations',
    'aromatic_rings_count',
    'qed_drug_likeliness',
    'formal_charge',
    'fractioncsp3',
    'number_of_minimal_rings',
    'van_der_walls_volume',
    'np_likeness',
    'contains_sugar',
    'contains_ring_sugars',
    'contains_linear_sugars',
    'np_classifier_pathway',
    'np_classifier_superclass',
    'np_classifier_class',
    'np_classifier_is_glycoside',
    'chemical_super_class',
    'chemical_class',
    'chemical_sub_class',
    'direct_parent_classification',
)

# Built from `citations` + `citables`, not a plain column.
_DERIVED_FIELDS = (
    'references',
)

ALL_MOLECULE_PROPERTIES = _MOLECULE_FIELDS + _PROPERTY_FIELDS + _DERIVED_FIELDS

CoconutMolecule = collections.namedtuple(
    'CoconutMolecule',
    ALL_MOLECULE_PROPERTIES,
)

CoconutMoleculeOrganism = collections.namedtuple(
    'CoconutMoleculeOrganism',
    (
        'molecule_identifier',
        'organism_id',
        'organism_name',
        'organism_iri',
        'organism_rank',
        'collection_ids',
        'citation_ids',
        'geo_location_ids',
        'geo_locations',
        'sample_location_ids',
        'ecosystem_ids',
    ),
)

CoconutData = collections.namedtuple(
    'CoconutData',
    ('molecules', 'molecule_organisms'),
)


# -- Dump location discovery -------------------------------------------------

_COCONUT_URL_TEMPLATE = (
    'https://coconut.s3.uni-jena.de/prod/downloads/'
    '{yyyy_mm}/coconut-dump-{mm_yyyy}.sql'
)


def _coconut_url_exists(url: str) -> bool:

    # The S3-backed download server rejects HEAD requests, so existence is
    # checked with a 1-byte ranged GET instead (the server answers 206).
    req = urllib.request.Request(url, headers = {'Range': 'bytes=0-0'})

    try:

        with urllib.request.urlopen(req, timeout = 15) as resp:

            return resp.status in (200, 206)

    except (urllib.error.HTTPError, urllib.error.URLError):

        return False


def _coconut_latest_dump_url(months_back: int = 24) -> str:
    """
    COCONUT's monthly dump file is named after the month it was published
    in, so there is no fixed URL. This checks the current month first and
    steps backward until it finds one that actually exists.
    """

    today = datetime.date.today()
    year, month = today.year, today.month

    for _ in range(months_back):

        yyyy_mm = f'{year:04d}-{month:02d}'
        mm_yyyy = f'{month:02d}-{year:04d}'
        url = _COCONUT_URL_TEMPLATE.format(yyyy_mm = yyyy_mm, mm_yyyy = mm_yyyy)

        if _coconut_url_exists(url):

            return url

        month -= 1

        if month == 0:

            month = 12
            year -= 1

    raise RuntimeError(
        f'Could not find a COCONUT dump in the last {months_back} months.'
    )


# -- Download and cache -----------------------------------------------------

def _coconut_cache_enabled() -> bool:
    """
    Follows the pypath cache switch (`pypath.share.curl.cache_off`): the
    dump is kept on disk unless the cache has been turned off.
    """

    try:

        from pypath.share import curl as curl_mod

    except ImportError:

        return True

    return curl_mod.CACHE is not False


def _coconut_cache_dir() -> str:

    try:

        from pypath.share import cache as cache_mod

        return str(cache_mod.get_cachedir())

    except Exception:

        path = os.path.join(os.path.expanduser('~'), '.cache', 'coconut')
        os.makedirs(path, exist_ok = True)

        return path


def _coconut_download(url: str, dest: str, retries: int = 50) -> None:
    """
    Downloads `url` to `dest` with resume: data goes into `dest + '.part'`
    which is continued after connection drops (a 38 GB download does drop)
    and only renamed to `dest` once complete, so a partial file is never
    mistaken for a finished one.
    """

    part = dest + '.part'
    last_error = None

    for attempt in range(retries):

        pos = os.path.getsize(part) if os.path.exists(part) else 0
        headers = {'Range': f'bytes={pos}-'} if pos else {}

        try:

            with urllib.request.urlopen(
                urllib.request.Request(url, headers = headers),
                timeout = 60,
            ) as resp:

                resumed = pos > 0 and resp.status == 206
                length = resp.headers.get('Content-Length')
                expected = (
                    int(length) + (pos if resumed else 0)
                    if length else None
                )

                with open(part, 'ab' if resumed else 'wb') as fp:

                    shutil.copyfileobj(resp, fp, 1 << 20)

        except urllib.error.HTTPError as exc:

            if exc.code == 416 and pos:

                # range not satisfiable: the part file is already complete
                break

            last_error = exc
            time.sleep(5)
            continue

        except (urllib.error.URLError, OSError, http.client.HTTPException) as exc:

            last_error = exc
            time.sleep(5)
            continue

        if expected is None or os.path.getsize(part) == expected:

            break

        last_error = RuntimeError('incomplete download')

    else:

        raise RuntimeError(
            f'Failed to download the COCONUT dump: {url} ({last_error})'
        )

    os.replace(part, dest)


def _coconut_local_dump(url: str) -> str:
    """
    Path of the dump of `url` in the pypath cache directory, downloading it
    first if it is not there yet.
    """

    dest = os.path.join(_coconut_cache_dir(), os.path.basename(url))

    if not os.path.exists(dest) or os.path.getsize(dest) == 0:

        _coconut_download(url, dest)

    return dest


# -- Dump streaming and parsing ---------------------------------------------

_COCONUT_NULL = '\\N'
_COPY_LINE = re.compile(
    r'^COPY\s+(?:[\w"]+\.)?"?(\w+)"?\s*\(([^)]*)\)\s*FROM\s+stdin;\s*$',
    re.IGNORECASE,
)
_PG_ESCAPES = {'n': '\n', 't': '\t', 'r': '\r', '\\': '\\'}


def _coconut_unescape(value: str) -> str | None:

    if value == _COCONUT_NULL:

        return None

    if '\\' not in value:

        return value

    return re.sub(
        r'\\(.)',
        lambda m: _PG_ESCAPES.get(m.group(1), m.group(1)),
        value,
    )


def _coconut_dump_lines(path: str | None = None) -> Iterable[str]:
    """
    Lines of the COCONUT dump: from `path` if given, otherwise from the
    latest monthly dump, via the pypath cache directory (or streamed
    straight from the server if the pypath cache is off).
    """

    if path is None:

        url = _coconut_latest_dump_url()

        if _coconut_cache_enabled():

            path = _coconut_local_dump(url)

    if path is not None:

        with open(path, 'r', encoding = 'utf-8', errors = 'replace') as fp:

            yield from fp

        return

    try:

        response = urllib.request.urlopen(urllib.request.Request(url))

    except urllib.error.URLError as exc:

        raise RuntimeError(
            f'Failed to download the COCONUT dump: {url} ({exc})'
        ) from exc

    with response:

        for raw_line in response:

            yield raw_line.decode('utf-8', errors = 'replace')


def _coconut_dump_tables(
        tables: Collection[str],
        path: str | None = None,
        columns: Mapping[str, Collection[str]] | None = None,
        transforms: Mapping[str, Callable[[dict], Any]] | None = None,
    ) -> dict[str, list]:
    """
    Reads the COCONUT Postgres dump once, pulling out the
    `COPY ... FROM stdin;` blocks of the requested tables only.

    Args:
        tables:
            Table names to extract (bare or schema-qualified).
        path:
            Optional path to a local copy of the dump. If `None`, the
            latest dump is used (see `_coconut_dump_lines`).
        columns:
            Optional mapping from table name to the columns to keep; tables
            not listed keep all columns.
        transforms:
            Optional mapping from table name to a function applied to each
            row dict as it is read; its return value is stored instead of
            the dict (lets a huge table be stored compactly).

    Returns:
        A dict mapping each requested table to a list of row dicts (SQL
        NULL becomes `None`).

    Note:
        Tables are laid out alphabetically in the dump, so reading stops as
        soon as every requested table has been read (the huge `entries`
        table comes earlier, the `structures` table after the ones we use).
    """

    wanted = {t.rsplit('.', 1)[-1]: t for t in tables}
    keep_columns = {
        t.rsplit('.', 1)[-1]: frozenset(cols)
        for t, cols in (columns or {}).items()
    }
    row_transforms = {
        t.rsplit('.', 1)[-1]: fn for t, fn in (transforms or {}).items()
    }
    pending = set(wanted)
    result: dict[str, list] = {t: [] for t in tables}

    current_table = None
    current_columns: tuple[str, ...] = ()

    lines = _coconut_dump_lines(path)

    try:

        for line in lines:

            if current_table is None:

                # cheap pre-check: nearly all lines (the data of tables we
                # do not need, e.g. `entries`) are not COPY lines
                if not line.startswith('COPY '):

                    continue

                m = _COPY_LINE.match(line)

                if not m or m.group(1) not in wanted:

                    continue

                current_table = m.group(1)
                current_columns = tuple(
                    col.strip().strip('"') for col in m.group(2).split(',')
                )

                continue

            if line.rstrip('\n') == '\\.':

                pending.discard(current_table)
                current_table = None
                current_columns = ()

                if not pending:

                    break

                continue

            values = line.rstrip('\n').split('\t')
            keep = keep_columns.get(current_table)
            row = {
                col: _coconut_unescape(val)
                for col, val in zip(current_columns, values)
                if keep is None or col in keep
            }
            transform = row_transforms.get(current_table)
            result[wanted[current_table]].append(
                transform(row) if transform else row
            )

    finally:

        lines.close()

    return result


# `citables.citable_type` as stored in the dump for a molecule-linked
# citation (a Laravel polymorphic-relation discriminator); this is the form
# after unescaping.
_CITABLE_MOLECULE_TYPE = 'App\\Models\\Molecule'


def _coconut_format_reference(citation: dict) -> str:
    """
    Human-readable string for one `citations` row. Prefers the dump's own
    pre-formatted `citation_text`; falls back to assembling one from
    `authors`, `title` and `doi` if that field is empty.
    """

    text = citation.get('citation_text')

    if text:

        return text

    doi = citation.get('doi')

    parts = (
        citation.get('authors'),
        citation.get('title'),
        f'doi:{doi}' if doi else None,
    )

    return ', '.join(p for p in parts if p)


# -- Type conversion ----------------------------------------------------

# The dump is plain text, so every value arrives as a string; these fields
# are converted to numbers / booleans. Anything that fails to parse is left
# as the original string rather than raising, so an unexpected value in a
# monthly dump cannot break the whole run.
_INT_FIELDS = frozenset((
    'parent_id',
    'annotation_level',
    'name_trust_level',
    'total_atom_count',
    'heavy_atom_count',
    'rotatable_bond_count',
    'hydrogen_bond_acceptors',
    'hydrogen_bond_donors',
    'hydrogen_bond_acceptors_lipinski',
    'hydrogen_bond_donors_lipinski',
    'lipinski_rule_of_five_violations',
    'aromatic_rings_count',
    'formal_charge',
    'number_of_minimal_rings',
))
_FLOAT_FIELDS = frozenset((
    'molecular_weight',
    'exact_molecular_weight',
    'alogp',
    'topological_polar_surface_area',
    'qed_drug_likeliness',
    'fractioncsp3',
    'van_der_walls_volume',
    'np_likeness',
))
# Postgres booleans are dumped as 't' / 'f'.
_BOOL_FIELDS = frozenset((
    'has_stereo',
    'is_parent',
    'is_placeholder',
    'contains_sugar',
    'contains_ring_sugars',
    'contains_linear_sugars',
    'np_classifier_is_glycoside',
))


def _coconut_convert(field: str, value: str | None):
    """
    Empty strings become `None`; numeric and boolean fields are converted
    to `int`, `float` and `bool`. Other fields are returned unchanged.
    """

    if value is None or value == '':

        return None

    try:

        if field in _INT_FIELDS:

            return int(value)

        if field in _FLOAT_FIELDS:

            return float(value)

    except ValueError:

        return value

    if field in _BOOL_FIELDS and value in ('t', 'f'):

        return value == 't'

    return value


# -- Compound-organism helpers ------------------------------------------

def _coconut_merge_ids(*candidates) -> tuple[int, ...]:
    """
    Merges IDs given as lists, scalars or `None` into one tuple of unique
    ints, keeping the order of first appearance. Values that are not
    integers are ignored.
    """

    merged: dict[int, None] = {}

    for candidate in candidates:

        if candidate is None:

            continue

        items = candidate if isinstance(candidate, (list, tuple)) else (candidate,)

        for item in items:

            try:

                merged.setdefault(int(item), None)

            except (TypeError, ValueError):

                continue

    return tuple(merged)


def _coconut_load_json(value: str | None):

    if not value:

        return None

    try:

        return json.loads(value)

    except ValueError:

        return None


def _coconut_compact_molecule_organism(row: dict) -> tuple:
    """
    Turns one `molecule_organism` row into a small tuple right as it is
    read, so the long `metadata` JSON text of 1.4 million rows is not kept
    in memory.

    The dedicated `geo_location_id`, `sample_location_id` and
    `ecosystem_id` columns are mostly empty; the actual values are in the
    `metadata` JSON (`geo_ids`, `smp_ids`, `eco_ids`), so both are merged.
    (`organism_parts` is empty in every row of the dump and is not used.)
    """

    metadata = _coconut_load_json(row.get('metadata'))

    if not isinstance(metadata, dict):

        metadata = {}

    return (
        row.get('molecule_id'),
        row.get('organism_id'),
        _coconut_merge_ids(
            _coconut_load_json(row.get('collection_ids')),
            metadata.get('col_ids'),
        ),
        _coconut_merge_ids(
            _coconut_load_json(row.get('citation_ids')),
            metadata.get('cit_ids'),
        ),
        _coconut_merge_ids(row.get('geo_location_id'), metadata.get('geo_ids')),
        _coconut_merge_ids(
            row.get('sample_location_id'),
            metadata.get('smp_ids'),
        ),
        _coconut_merge_ids(row.get('ecosystem_id'), metadata.get('eco_ids')),
    )


# -- Molecule filters -----------------------------------------------------

def _coconut_molecule_filter(
        parents_only: bool,
        exclude_duplicates: bool,
        exclude_placeholders: bool,
        exclude_with_issues: bool,
        active_only: bool,
    ) -> tuple[set[str], Callable[[dict], bool] | None]:
    """
    Returns the `molecules` columns needed for the requested filters and a
    predicate over a raw (string valued) molecule row; `None` if no filter
    is active. A flag that is NULL is never treated as set, so it does not
    exclude a molecule and does not satisfy `parents_only` / `active_only`.
    """

    require = []   # columns that must be true
    forbid = []    # columns that must not be true

    if parents_only:

        require.append('is_parent')

    if active_only:

        require.append('active')

    if exclude_duplicates:

        forbid.append('is_duplicate')

    if exclude_placeholders:

        forbid.append('is_placeholder')

    if exclude_with_issues:

        forbid.append('has_issues')

    if not (require or forbid):

        return set(), None

    def predicate(row: dict) -> bool:

        return (
            all(row.get(col) == 't' for col in require) and
            not any(row.get(col) == 't' for col in forbid)
        )

    return set(require) | set(forbid), predicate


def _coconut_select_fields(
        selected_properties: Collection[str] | None,
    ) -> tuple[str, ...]:

    if selected_properties is None:

        return ALL_MOLECULE_PROPERTIES

    selected = set(selected_properties) | {'identifier'}
    unknown = selected - set(ALL_MOLECULE_PROPERTIES)

    if unknown:

        raise ValueError(
            'Unknown COCONUT molecule properties: '
            f'{", ".join(sorted(unknown))}.'
        )

    return tuple(f for f in ALL_MOLECULE_PROPERTIES if f in selected)


# -- The single scan ---------------------------------------------------

def _coconut_scan(
        fields: tuple[str, ...],
        with_molecules: bool,
        with_organisms: bool,
        path: str | None,
        filter_columns: set[str],
        relations_to_parent: bool = False,
    ) -> dict[str, list]:
    """
    Reads every table that the requested outputs need in ONE pass over the
    dump.
    """

    field_set = set(fields)
    needed_columns = {
        'molecules': {'id'} | filter_columns,
    }

    if with_molecules:

        needed_columns['molecules'] |= field_set & set(_MOLECULE_FIELDS)

        if field_set & set(_PROPERTY_FIELDS):

            needed_columns['properties'] = (
                {'molecule_id'} | field_set & set(_PROPERTY_FIELDS)
            )

        if 'references' in field_set:

            needed_columns['citations'] = {
                'id', 'citation_text', 'authors', 'title', 'doi', 'active',
            }
            needed_columns['citables'] = {
                'citation_id', 'citable_type', 'citable_id',
            }

    transforms = {}

    if with_organisms:

        needed_columns['molecules'].add('identifier')

        if relations_to_parent:

            needed_columns['molecules'].add('parent_id')

        needed_columns['molecule_organism'] = None
        needed_columns['organisms'] = {'id', 'name', 'iri', 'rank'}
        needed_columns['geo_locations'] = {'id', 'name'}
        transforms['molecule_organism'] = _coconut_compact_molecule_organism

    return _coconut_dump_tables(
        tuple(needed_columns),
        path = path,
        columns = {t: c for t, c in needed_columns.items() if c is not None},
        transforms = transforms,
    )


def _coconut_iter_molecules(
        tables: dict[str, list],
        fields: tuple[str, ...],
        keep_ids: set | None,
    ) -> Generator[tuple]:

    properties_by_molecule = {
        row.get('molecule_id'): row for row in tables.get('properties', ())
    }
    citations_by_id = {
        row.get('id'): row for row in tables.get('citations', ())
    }
    references_by_molecule = collections.defaultdict(list)

    for row in tables.get('citables', ()):

        # `citables` is a polymorphic link table: only molecule-linked rows
        # are relevant, and `citable_id` is then the FK to `molecules.id`.
        if row.get('citable_type') != _CITABLE_MOLECULE_TYPE:

            continue

        citation = citations_by_id.get(row.get('citation_id'))

        if citation is None or citation.get('active') == 'f':

            continue

        reference = _coconut_format_reference(citation)

        if reference:

            references_by_molecule[row.get('citable_id')].append(reference)

    Record = collections.namedtuple('CoconutMolecule', fields)

    for molecule in tables['molecules']:

        mol_id = molecule.get('id')

        if keep_ids is not None and mol_id not in keep_ids:

            continue

        props = properties_by_molecule.get(mol_id, {})
        values = {}

        for field in fields:

            if field == 'references':

                values[field] = tuple(references_by_molecule.get(mol_id, ()))

            elif field in _MOLECULE_FIELDS:

                values[field] = _coconut_convert(field, molecule.get(field))

            else:

                values[field] = _coconut_convert(field, props.get(field))

        yield Record(**values)


def _coconut_iter_organisms(
        tables: dict[str, list],
        keep_ids: set | None,
        relations_to_parent: bool = False,
        taxon_organisms_only: bool = False,
    ) -> Generator[tuple]:

    identifiers = {
        row.get('id'): row.get('identifier') for row in tables['molecules']
    }
    organisms = {row.get('id'): row for row in tables['organisms']}
    geo_names = {
        int(row['id']): row.get('name')
        for row in tables['geo_locations']
        if row.get('id') is not None
    }
    parent_of = {}

    if relations_to_parent:

        parent_of = {
            row.get('id'): row.get('parent_id')
            for row in tables['molecules']
            if row.get('parent_id')
        }

    def resolve(molecule_id):
        # follow parent_id up to the root (bounded, to survive cycles)
        for _ in range(10):

            parent = parent_of.get(molecule_id)

            if parent is None or parent not in identifiers:

                break

            molecule_id = parent

        return molecule_id

    def build(molecule_id, organism_id, ids):

        organism = organisms[organism_id]
        iri = organism.get('iri')
        collection_ids, citation_ids, geo_ids, sample_ids, ecosystem_ids = ids

        return CoconutMoleculeOrganism(
            molecule_identifier = identifiers[molecule_id],
            organism_id = int(organism_id),
            organism_name = organism.get('name') or None,
            organism_iri = urllib.parse.unquote(iri) if iri else None,
            organism_rank = organism.get('rank') or None,
            collection_ids = collection_ids,
            citation_ids = citation_ids,
            geo_location_ids = geo_ids,
            geo_locations = tuple(
                geo_names[i] for i in geo_ids
                if geo_names.get(i)
            ),
            sample_location_ids = sample_ids,
            ecosystem_ids = ecosystem_ids,
        )

    # (parent molecule, organism) -> merged IDs; only used when remapping,
    # as several variants of one parent can point to the same organism
    merged: dict[tuple, tuple] = {}

    for (
        molecule_id, organism_id, collection_ids,
        citation_ids, geo_ids, sample_ids, ecosystem_ids,
    ) in tables['molecule_organism']:

        organism = organisms.get(organism_id)

        if organism is None or molecule_id not in identifiers:

            continue

        if taxon_organisms_only and not organism.get('iri'):

            continue

        if relations_to_parent:

            molecule_id = resolve(molecule_id)

        if keep_ids is not None and molecule_id not in keep_ids:

            continue

        ids = (collection_ids, citation_ids, geo_ids, sample_ids, ecosystem_ids)

        if relations_to_parent:

            key = (molecule_id, organism_id)
            previous = merged.get(key)
            merged[key] = ids if previous is None else tuple(
                _coconut_merge_ids(old, new)
                for old, new in zip(previous, ids)
            )

            continue

        yield build(molecule_id, organism_id, ids)

    for (molecule_id, organism_id), ids in merged.items():

        yield build(molecule_id, organism_id, ids)


def _coconut_run(
        selected_properties,
        path,
        with_molecules,
        with_organisms,
        parents_only,
        exclude_duplicates,
        exclude_placeholders,
        exclude_with_issues,
        active_only,
        relations_to_parent = False,
        taxon_organisms_only = False,
    ) -> CoconutData:

    fields = _coconut_select_fields(selected_properties)
    filter_columns, predicate = _coconut_molecule_filter(
        parents_only,
        exclude_duplicates,
        exclude_placeholders,
        exclude_with_issues,
        active_only,
    )
    tables = _coconut_scan(
        fields,
        with_molecules,
        with_organisms,
        path,
        filter_columns,
        relations_to_parent,
    )
    keep_ids = (
        {row.get('id') for row in tables['molecules'] if predicate(row)}
        if predicate else
        None
    )

    return CoconutData(
        molecules = (
            _coconut_iter_molecules(tables, fields, keep_ids)
            if with_molecules else
            iter(())
        ),
        molecule_organisms = (
            _coconut_iter_organisms(
                tables, keep_ids, relations_to_parent, taxon_organisms_only,
            )
            if with_organisms else
            iter(())
        ),
    )


# -- Public API ---------------------------------------------------------

def coconut_molecules(
        selected_properties: Collection[str] | None = None,
        path: str | None = None,
        parents_only: bool = False,
        exclude_duplicates: bool = False,
        exclude_placeholders: bool = False,
        exclude_with_issues: bool = False,
        active_only: bool = False,
    ) -> Generator[tuple]:
    """
    Natural product (compound) entities from the COCONUT database.

    Joins COCONUT's `molecules` and `properties` tables, and attaches a
    `references` field built from `citations` + `citables`, into one
    record per molecule. Nothing is filtered out unless asked for.

    Args:
        selected_properties:
            Restrict the returned fields to this subset (names as in
            `CoconutMolecule._fields`; `identifier` is always included).
            If `None` (default) every available field is returned.
        path:
            Optional path to a local copy of the dump; by default the
            latest dump is used (downloaded once into the pypath cache).
        parents_only:
            Keep only parent structures (`is_parent`), dropping variants
            such as stereo-isomers or tautomers of another entry.
        exclude_duplicates:
            Drop molecules flagged `is_duplicate` (no molecule has this
            flag in the Dec 2026 dump, so this changes nothing there).
        exclude_placeholders:
            Drop molecules flagged `is_placeholder` (~18k as of Dec 2026).
        exclude_with_issues:
            Drop molecules flagged `has_issues` (none in the Dec 2026
            dump).
        active_only:
            Keep only active (status APPROVED) molecules; revoked ones
            (~39k as of Dec 2026) are dropped.

    Returns:
        `CoconutMolecule` namedtuples (or narrower namedtuples with the
        same field names if `selected_properties` was given).
    """

    return _coconut_run(
        selected_properties, path, True, False,
        parents_only, exclude_duplicates, exclude_placeholders,
        exclude_with_issues, active_only,
    ).molecules


def coconut_molecule_organisms(
        path: str | None = None,
        parents_only: bool = False,
        exclude_duplicates: bool = False,
        exclude_placeholders: bool = False,
        exclude_with_issues: bool = False,
        active_only: bool = False,
        relations_to_parent: bool = False,
        taxon_organisms_only: bool = False,
    ) -> Generator[tuple]:
    """
    Compound-organism relationships from the COCONUT database.

    One record per row of COCONUT's `molecule_organism` table (about 1.4
    million as of Dec 2026): the molecule (by its public COCONUT
    identifier), the organism it was reported from (name, taxon IRI, rank)
    and the context of the report: collection and citation IDs, geographic
    locations (IDs and names), and sample location and ecosystem IDs.

    The dump contains no `sample_locations` / `ecosystems` tables, so those
    two are available as raw IDs only.

    The molecule filters are the same as in `coconut_molecules`; a
    relationship is dropped if its molecule is filtered out, so the two
    functions called with the same filters stay consistent. Relationships
    whose molecule or organism is not in the dump are always skipped.

    Args:
        relations_to_parent:
            Most relationships are attached to variants of a structure
            (identifiers such as `CNP0523576.1`), not to the parent
            itself, so `parents_only` alone would drop most of them. With
            this option each relationship of a variant is moved to its
            parent molecule (`parent_id`, followed up to the root) before
            the filters are applied, and the relationships of the
            variants of one parent to the same organism are merged into
            one record (IDs united). Combine it with `parents_only` to
            get the relationships of parent molecules only, without
            losing the organism information of their variants.
        taxon_organisms_only:
            Skip organisms that have no taxon IRI. Some organism records
            are free-text labels rather than taxa (for example "Marine"),
            with no IRI and no rank.

    Returns:
        `CoconutMoleculeOrganism` namedtuples.
    """

    return _coconut_run(
        None, path, False, True,
        parents_only, exclude_duplicates, exclude_placeholders,
        exclude_with_issues, active_only,
        relations_to_parent, taxon_organisms_only,
    ).molecule_organisms


def coconut_molecules_and_organisms(
        selected_properties: Collection[str] | None = None,
        path: str | None = None,
        parents_only: bool = False,
        exclude_duplicates: bool = False,
        exclude_placeholders: bool = False,
        exclude_with_issues: bool = False,
        active_only: bool = False,
        relations_to_parent: bool = False,
        taxon_organisms_only: bool = False,
    ) -> CoconutData:
    """
    Both outputs from a single scan of the dump.

    Equivalent to calling `coconut_molecules` and
    `coconut_molecule_organisms` with the same arguments, but the dump is
    read once instead of twice.

    Returns:
        A `CoconutData` tuple `(molecules, molecule_organisms)` of two
        generators. The dump is already read when this returns; the tables
        stay in memory until both generators are consumed.
    """

    return _coconut_run(
        selected_properties, path, True, True,
        parents_only, exclude_duplicates, exclude_placeholders,
        exclude_with_issues, active_only,
        relations_to_parent, taxon_organisms_only,
    )
