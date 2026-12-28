#!/usr/bin/env python
# -*- coding: utf-8 -*-

#
#  This file is part of the `pypath` python module
#
#  Copyright 2014-2026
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
Virtual Metabolic Human (VMH, https://www.vmh.life) input module.

Provides VMH metabolites, reactions, reaction-metabolite and reaction-gene
links, IEM biomarkers, gene-disease links, microbes, microbe-metabolite
links and microbe body locations as generators of ``NamedTuple`` records.
The records are kept close to the source: identifiers are passed through
unchanged (only empty strings become ``None``); downstream adapters decide
how to map and filter them.

Data access
-----------
All calls go to ``https://www.vmh.life/api/public/<handler>`` (the legacy
``https://www.vmh.life/_api/...`` endpoints are retired since the 2026
redesign). The public API allows **100 requests per hour per IP across
all endpoints**. This module therefore:

* uses bulk sources wherever possible: the SPARQL endpoint (one request
  returns all ~25k reactions or ~7k metabolites), the Recon3.1 COBRA JSON
  (``getHumanReconstruction``), and paginated handlers with the largest
  allowed page size;
* uses the per-record handlers (``getMetHandler``, ``getRxnHandler``,
  ``getGeneHandler``) only when explicitly requested, since a full crawl
  takes tens of hours at the anonymous rate limit;
* sleeps until the rate-limit window resets when it receives HTTP 429;
* relies on the pypath download cache, so repeated calls are free.

An API key is optional. If the environment variable ``VMH_API_KEY`` is
set, it is sent with the API calls; a ``public_unlimited`` key removes the
hourly limit. Without it the module works the same way, only slower.
"""

from __future__ import annotations

from typing import Iterable, Iterator, NamedTuple

import os
import re
import json
import time
import collections
import urllib.parse

try:

    # current upstream: pypath was renamed to `omnipath_resources`
    import omnipath_resources.share.curl as curl
    import omnipath_resources.share.session as session
    import omnipath_resources.share.settings as settings
    import omnipath_resources.resources.urls as urls

except ImportError:

    # released `pypath-omnipath` package
    import pypath.share.curl as curl
    import pypath.share.session as session
    import pypath.share.settings as settings
    import pypath.resources.urls as urls

_log = session.Logger(name = 'vmh_input')._log


#
# Record types
#

class VmhMetabolite(NamedTuple):
    vmh_id: str
    name: str | None
    formula: str | None
    charge: int | None
    avg_mol_weight: float | None
    monoisotopic_weight: float | None
    inchikey: str | None
    inchi: str | None
    smiles: str | None
    chebi: str | None
    hmdb: str | None
    kegg: str | None
    pubchem: str | None
    chembl: str | None
    metanetx: str | None
    bigg: str | None
    drugbank: str | None
    bindingdb: str | None
    cas: str | None
    rxcui: str | None
    food_db: str | None
    classyfire_kingdom: str | None
    classyfire_superclass: str | None
    classyfire_class: str | None
    classyfire_subclass: str | None
    classyfire_level5: str | None
    synonyms: tuple[str, ...]
    is_human: bool | None
    is_microbe: bool | None


class VmhReaction(NamedTuple):
    vmh_id: str
    name: str | None
    formula: str | None
    reversible: bool | None
    subsystem: str | None
    ec_numbers: tuple[str, ...]
    rhea: str | None
    kegg: str | None
    metanetx: str | None
    seed: str | None
    mass_balanced: bool | None
    is_human: bool | None
    is_microbe: bool | None


class VmhReactionMetabolite(NamedTuple):
    reaction: str
    metabolite: str
    compartment: str
    stoichiometry: float
    role: str  # 'substrate' | 'product'


class VmhReactionGene(NamedTuple):
    reaction: str
    entrez: str | None
    gene_symbol: str | None
    gpr_rule: str | None


class VmhBiomarker(NamedTuple):
    iem_code: str | None
    disease_name: str | None
    omim: str | None
    orpha: str | None
    gene_symbol: str | None
    entrez: str | None
    metabolite: str | None
    hmdb: str | None
    biomarker_name: str | None
    biofluid: str | None
    test_panel: str | None
    age_neonatal: float | None
    age_infancy: float | None
    age_childhood: float | None
    age_adolescence: float | None
    age_adulthood: float | None
    direction: str | None  # 'increased' | 'decreased' | 'variable'
    treatable: str | None


class VmhGeneDisease(NamedTuple):
    entrez: str | None
    gene_symbol: str | None
    omim_gene: str | None
    iem_code: str | None
    disease_abbr: str | None
    disease_name: str | None
    omim: str | None
    orphanet: str | None
    mondo: str | None
    icd10: str | None
    inheritance: str | None


class VmhMicrobe(NamedTuple):
    vmh_id: str
    organism: str
    ncbi_taxid: str | None
    species: str | None
    genus: str | None
    family: str | None
    phylum: str | None
    gram: str | None
    oxygen_status: str | None
    host: str | None


class VmhMicrobeMetabolite(NamedTuple):
    microbe: str
    organism: str | None
    ncbi_taxid: str | None
    metabolite: str
    metabolite_name: str | None
    relation: str  # 'produces' | 'consumes'


class VmhBodyLocation(NamedTuple):
    microbe: str
    organism: str | None
    body_location: str
    evidence_level: str | None
    pmids: tuple[str, ...]
    reference: str | None


#
# Low level access
#

_RATE_STATE = {'remaining': None, 'reset': None}

_SPARQL_PREFIX = 'https://vmh.life/ontology#'

#: Body locations queried by default in ``vmh_body_locations``. The API has
#: no call listing the locations: these are the names found by trial to have
#: data (December 2026), so the list might be incomplete.
BODY_LOCATIONS = (
    'Large Intestine',
    'Small Intestine',
    'Stomach',
    'Oral',
    'Urogenital tract',
    'Skin',
)

#: Age bands of the biomarker scores, as in the API's field names.
_AGE_BANDS = (
    'neonatal',
    'infancy',
    'childhood',
    'adolescence',
    'adulthood',
)

_FERMENTATION_RELATION = {
    'Fermentation': 'produces',
    'Carbon sources': 'consumes',
}


def _url(key: str) -> str:

    return urls.urls['vmh'][key]


def _headers() -> list[str]:

    # VMH sits behind Cloudflare, which answers 403 to pycurl's default
    # User-Agent; send pypath's standard browser-like User-Agent. The
    # setting is empty in `omnipath_resources` 0.17.0.
    return [settings.get('user_agent') or 'User-Agent: Mozilla/5.0']


def _api_headers() -> list[str]:
    """
    Headers of the API calls, with the API key if ``VMH_API_KEY`` is set.

    Only for requests to the VMH API: the key must not be sent to others.
    """

    key = os.environ.get('VMH_API_KEY', '').strip()

    return _headers() + ([f'x-api-key: {key}'] if key else [])


def _read_rate_headers(resp_headers: Iterable) -> None:

    for h in resp_headers or ():

        h = h.decode('utf-8', 'replace') if isinstance(h, bytes) else h
        name, _, value = h.partition(':')
        name = name.strip().lower()

        if name == 'x-ratelimit-remaining':

            _RATE_STATE['remaining'] = int(value.strip())

        elif name == 'x-ratelimit-reset':

            _RATE_STATE['reset'] = int(value.strip())


def _wait_for_reset(max_wait: int = 3700) -> None:

    reset = _RATE_STATE['reset']
    wait = (reset - time.time() + 5) if reset else 60
    wait = min(max(wait, 5), max_wait)
    _log(f'VMH rate limit reached; sleeping {wait:.0f} s.')
    time.sleep(wait)


def _get(
        endpoint: str,
        params: dict | None = None,
        retries: int = 3,
        allow_404: bool = False,
        **kwargs,
    ) -> dict | list | str | None:
    """
    GET ``<api_public>/<endpoint>?<params>`` with rate-limit handling.

    Returns the decoded JSON (or the raw text if ``kwargs['raw']``), or
    ``None`` for a 404 when ``allow_404`` is set.
    """

    raw = kwargs.pop('raw', False)
    params = {k: v for k, v in (params or {}).items() if v is not None}
    url = f'{_url("api")}/{endpoint}'

    if params:

        url = f'{url}?{urllib.parse.urlencode(params)}'

    for attempt in range(retries + 1):

        c = curl.Curl(
            url,
            req_headers = _api_headers(),
            silent = True,
            large = False,
            retries = 1,
            **kwargs,
        )
        _RATE_STATE['reset'] = None
        _read_rate_headers(getattr(c, 'resp_headers', None))

        if c.status == 429:

            if attempt < retries:

                _wait_for_reset()

            continue

        if c.status == 404 and allow_404:

            return None

        if c.result is None:

            _log(f'VMH request failed (status {c.status}): {url}')

            if attempt < retries:

                time.sleep(5 * (attempt + 1))
                continue

            raise RuntimeError(
                f'VMH request failed (HTTP {c.status}): {url}'
            )

        result = c.result

        if isinstance(result, bytes):

            result = result.decode('utf-8')

        return result if raw else json.loads(result)

    raise RuntimeError(f'VMH rate limit still exceeded after waiting: {url}')


def _paginate(
        endpoint: str,
        params: dict,
        list_key: str = 'results',
        page_size: int = 1000,
        page_size_param: str = 'page_size',
        total_key: str = 'count',
        max_pages: int | None = None,
    ) -> Iterator[dict]:
    """
    Iterate over all rows of a paginated VMH handler.
    """

    page = 1

    while True:

        data = _get(
            endpoint,
            {**params, 'page': page, page_size_param: page_size},
        )
        rows = data.get(list_key) or []

        yield from rows

        total = data.get(total_key) or 0

        if (
            not rows or
            page * page_size >= total or
            (max_pages and page >= max_pages)
        ):

            break

        page += 1


def _sparql(query: str) -> list[dict]:
    """
    Run a SPARQL SELECT query; returns rows as dicts of plain strings.

    Uses the JSON result format: the endpoint's CSV/TSV output writes each
    row's values in a varying column order under a single header, so the
    columns cannot be trusted.
    """

    data = _get(
        'sparql',
        {'query': query, 'format': 'json'},
    )

    return [
        {var: cell.get('value') for var, cell in binding.items()}
        for binding in data.get('results', {}).get('bindings', ())
    ]


def _sparql_properties(
        cls: str,
        props: dict[str, str],
    ) -> dict[str, dict[str, str]]:
    """
    All values of selected properties for every entity of a SPARQL class.

    One request: ``VALUES`` binds the predicates, ``DISTINCT`` removes the
    duplicate triples the endpoint materialises. Returns a dict keyed by
    VMH abbreviation, mapping our field names to values.
    """

    values = ' '.join(props.values())
    query = (
        f'SELECT DISTINCT ?abbr ?p ?o WHERE {{ ?s a vmh:{cls} ; '
        f'vmh:abbreviation ?abbr ; ?p ?o . VALUES ?p {{ {values} }} }}'
    )
    by_uri = {
        (
            p.replace('rdfs:', 'http://www.w3.org/2000/01/rdf-schema#')
            .replace('vmh:', _SPARQL_PREFIX)
        ): field
        for field, p in props.items()
    }
    result = {}

    for row in _sparql(query):

        field = by_uri.get(row['p'])

        if field:

            result.setdefault(row['abbr'], {})[field] = row['o']

    return result


def _sparql_table(
        cls: str,
        props: dict[str, str],
    ) -> dict[str, dict[str, list[str]]]:
    """
    Properties of all entities of a class, with one request per property.

    For classes where the abbreviation is not a safe key or a single
    query over all properties is too heavy for the endpoint (HTTP 504).
    Returns a dict keyed by subject URI, mapping our field names to lists
    of values.
    """

    table = collections.defaultdict(dict)

    for field, prop in props.items():

        query = (
            f'SELECT DISTINCT ?s ?o WHERE {{ ?s a vmh:{cls} ; {prop} ?o }}'
        )

        for row in _sparql(query):

            value = _str(row.get('o'))
            values = table[row['s']].setdefault(field, [])

            if value is not None and value not in values:

                values.append(value)

    return dict(table)


def _none(value):

    if value is None:

        return None

    if isinstance(value, str):

        value = value.strip()

        if value in ('', 'None', 'null', 'NULL', 'NaN'):

            return None

    return value


def _str(value) -> str | None:

    value = _none(value)

    return None if value is None else str(value)


def _int(value) -> int | None:

    value = _none(value)

    try:

        return None if value is None else int(float(value))

    except (TypeError, ValueError):

        return None


def _float(value) -> float | None:

    value = _none(value)

    try:

        return None if value is None else float(value)

    except (TypeError, ValueError):

        return None


def _bool(value) -> bool | None:

    value = _none(value)

    if value is None:

        return None

    if isinstance(value, str):

        return value.lower() in ('1', 'true', 'yes')

    return bool(value)


_EC_NUMBER = re.compile(
    r'(?<![\w.])\d+\.(?:\d+|-)\.(?:\d+|-)\.(?:n?\d+|-)(?![\w.])'
)


def _ec_numbers(value) -> tuple[str, ...]:
    """
    EC numbers in a free-text field, in order, without duplicates.

    VMH writes them in many ways: ``2.7.1.1, 2.7.1.2``, ``EC:1.1.1.35;
    EC:1.1.1.211``, ``3.6.3.44 or 3.6.3.1``. The same field holds TCDB
    numbers of transporters (``TCDB:2.A.29.8.3``), these are not included.
    """

    return tuple(dict.fromkeys(_EC_NUMBER.findall(_str(value) or '')))


def _split(value, sep: str = ',') -> tuple[str, ...]:

    value = _none(value)

    if value is None:

        return ()

    return tuple(x.strip() for x in str(value).split(sep) if x.strip())


def _warn_crawl(n: int, what: str) -> None:

    if n > 90 and not os.environ.get('VMH_API_KEY', '').strip():

        _log(
            f'VMH: fetching {n} {what} one by one; at the limit of 100 '
            f'requests/hour this takes about {n / 100:.1f} hours '
            '(cached records are not re-downloaded).'
        )


#
# Metabolites
#

_MET_SPARQL = {
    'name': 'rdfs:label',
    'formula': 'vmh:chargedFormula',
    'charge': 'vmh:charge',
    'inchikey': 'vmh:inchiKey',
    'smiles': 'vmh:smiles',
    'hmdb': 'vmh:hmdb',
    'kegg': 'vmh:keggId',
    'chebi': 'vmh:chebiId',
    'pubchem': 'vmh:pubChemId',
    'metanetx': 'vmh:metanetx',
    'is_human': 'vmh:isHuman',
    'is_microbe': 'vmh:isMicrobe',
}


def _metabolite_from_handler(d: dict) -> VmhMetabolite:

    return VmhMetabolite(
        vmh_id = d['abbreviation'],
        name = _str(d.get('fullName')),
        formula = _str(d.get('chargedFormula')),
        charge = _int(d.get('charge')),
        avg_mol_weight = _float(d.get('avgmolweight')),
        monoisotopic_weight = _float(d.get('monoisotopicweight')),
        inchikey = _str(d.get('inchiKey')),
        inchi = _str(d.get('inchiString')),
        smiles = _str(d.get('smile')),
        chebi = _str(d.get('cheBlId')),
        hmdb = _str(d.get('hmdb')),
        kegg = _str(d.get('keggId')),
        pubchem = _str(d.get('pubChemId')),
        chembl = _str(d.get('chembl')),
        metanetx = _str(d.get('metanetx')),
        bigg = _str(d.get('biggId')),
        drugbank = _str(d.get('drugbank')),
        bindingdb = _str(d.get('bindingdb')),
        cas = _str(d.get('casRegistry')),
        # RxNav is the browser of RxNorm, its ID is the RxCUI
        rxcui = _str(d.get('rxnav')),
        food_db = _str(d.get('food_db')),
        classyfire_kingdom = _str(d.get('classyFire_Kingdom')),
        classyfire_superclass = _str(d.get('classyFire_Superclass')),
        classyfire_class = _str(d.get('classyFire_Class')),
        classyfire_subclass = _str(d.get('classyFire_Subclass')),
        classyfire_level5 = _str(d.get('classyFire_Level5')),
        synonyms = _split(d.get('synonyms'), sep = '***'),
        is_human = _bool(d.get('isHuman')),
        is_microbe = _bool(d.get('isMicrobe')),
    )


def vmh_metabolites(
        ids: Iterable[str] | None = None,
        details: bool = False,
    ) -> Iterator[VmhMetabolite]:
    """
    VMH metabolites.

    Args:
        ids: VMH metabolite abbreviations (e.g. ``glc_D``); ``None`` for
            all.
        details: If ``False`` (default), a single SPARQL request returns
            all metabolites with the fields available there: name,
            formula, charge, InChIKey, SMILES, ChEBI, HMDB, KEGG, PubChem,
            MetaNetX and human/microbe flags; the rest are ``None``. If
            ``True``, each metabolite is fetched from ``getMetHandler``,
            which adds ChEMBL, DrugBank, BindingDB, CAS, RxCUI, BiGG,
            FooDB, InChI, weights, ClassyFire classes and synonyms. One
            response contains all of these, so the time depends only on
            the number of metabolites (~7,000 requests, ~70 hours without
            an API key): use ``ids`` to fetch only those needed.

    Yields:
        ``VmhMetabolite`` records.
    """

    if not details:

        wanted = set(ids) if ids is not None else None
        data = _sparql_properties('Metabolite', _MET_SPARQL)

        for abbr, d in data.items():

            if wanted is not None and abbr not in wanted:

                continue

            yield VmhMetabolite(
                vmh_id = abbr,
                name = _str(d.get('name')),
                formula = _str(d.get('formula')),
                charge = _int(d.get('charge')),
                avg_mol_weight = None,
                monoisotopic_weight = None,
                inchikey = _str(d.get('inchikey')),
                inchi = None,
                smiles = _str(d.get('smiles')),
                chebi = _str(d.get('chebi')),
                hmdb = _str(d.get('hmdb')),
                kegg = _str(d.get('kegg')),
                pubchem = _str(d.get('pubchem')),
                chembl = None,
                metanetx = _str(d.get('metanetx')),
                bigg = None,
                drugbank = None,
                bindingdb = None,
                cas = None,
                rxcui = None,
                food_db = None,
                classyfire_kingdom = None,
                classyfire_superclass = None,
                classyfire_class = None,
                classyfire_subclass = None,
                classyfire_level5 = None,
                synonyms = (),
                is_human = _bool(d.get('is_human')),
                is_microbe = _bool(d.get('is_microbe')),
            )

        return

    ids = (
        list(ids)
        if ids is not None else
        list(_sparql_properties('Metabolite', _MET_SPARQL))
    )
    _warn_crawl(len(ids), 'metabolites')

    for met_id in ids:

        data = _get(
            'getMetHandler',
            {'id': met_id},
            allow_404 = True,
        )

        records = (data or {}).get('metData') or ()

        if not records:

            _log(f'VMH: no record for metabolite `{met_id}`.')

        for d in records:

            yield _metabolite_from_handler(d)


#
# Reactions
#

_RXN_SPARQL = {
    'name': 'rdfs:label',
    'formula': 'vmh:formula',
    'subsystem': 'vmh:subsystem',
    'reversible': 'vmh:reversible',
    'ec': 'vmh:ecNumber',
    'is_human': 'vmh:isHuman',
    'is_microbe': 'vmh:isMicrobe',
}


def _reactions_sparql() -> dict[str, dict]:

    return _sparql_properties('Reaction', _RXN_SPARQL)


def vmh_reactions(
        ids: Iterable[str] | None = None,
        details: bool = False,
    ) -> Iterator[VmhReaction]:
    """
    VMH reactions.

    Args:
        ids: VMH reaction abbreviations (e.g. ``HEX1``); ``None`` for all.
        details: If ``False`` (default), all reactions come from a single
            SPARQL request: name, formula, reversibility, subsystem, EC
            numbers and human/microbe flags; ``rhea``, ``kegg``,
            ``metanetx``, ``seed`` and ``mass_balanced`` are ``None``. If
            ``True``, each reaction is fetched from ``getRxnHandler`` to
            fill these (one request per reaction: ~25k reactions, ~260
            hours without an API key, so use it with ``ids``). The same
            requests, once cached, serve
            ``vmh_reaction_genes(details = True)``.

    Yields:
        ``VmhReaction`` records.
    """

    if not details:

        wanted = set(ids) if ids is not None else None

        for abbr, d in _reactions_sparql().items():

            if wanted is not None and abbr not in wanted:

                continue

            yield VmhReaction(
                vmh_id = abbr,
                name = _str(d.get('name')),
                formula = _str(d.get('formula')),
                reversible = _bool(d.get('reversible')),
                subsystem = _str(d.get('subsystem')),
                ec_numbers = _ec_numbers(d.get('ec')),
                rhea = None,
                kegg = None,
                metanetx = None,
                seed = None,
                mass_balanced = None,
                is_human = _bool(d.get('is_human')),
                is_microbe = _bool(d.get('is_microbe')),
            )

        return

    ids = list(ids) if ids is not None else list(_reactions_sparql())
    _warn_crawl(len(ids), 'reactions')

    for rxn_id in ids:

        data = _get(
            'getRxnHandler',
            {'id': rxn_id},
            allow_404 = True,
        )

        records = (data or {}).get('rxnData') or ()

        if not records:

            _log(f'VMH: no record for reaction `{rxn_id}`.')

        for d in records:

            yield VmhReaction(
                vmh_id = d['abbreviation'],
                name = _str(d.get('description')),
                formula = _str(d.get('formula')),
                reversible = _bool(d.get('reversible')),
                subsystem = _str(d.get('subsystem')),
                ec_numbers = _ec_numbers(d.get('ecnumber')),
                rhea = _str(d.get('rhea')),
                kegg = _str(d.get('keggId')),
                metanetx = _str(d.get('metanetx')),
                seed = _str(d.get('seed')),
                mass_balanced = _bool(d.get('massbalance')),
                is_human = _bool(d.get('isHuman')),
                is_microbe = _bool(d.get('isMicrobe')),
            )


_REACTION_ARROW = re.compile(r'\s(<=>|->|<-|=>)\s')
_REACTION_TERM = re.compile(
    r'^(?:\(?(?P<coef>[0-9.]+(?:[eE][+-]?[0-9]+)?)\)?\s+)?'
    r'(?P<met>[^\s\[]+)\[(?P<comp>[^\]]+)\]$'
)


def parse_formula(
        formula: str,
    ) -> list[tuple[str, str, float, str]]:
    """
    Parse a VMH reaction formula into participants.

    Example: ``'2 atp[c] + glc_D[c] -> adp[c] + g6p[c]'``.

    Returns:
        List of ``(metabolite, compartment, stoichiometry, role)`` tuples;
        ``stoichiometry`` is the absolute coefficient, ``role`` is
        ``'substrate'`` (left side) or ``'product'`` (right side). A
        ``<-`` arrow swaps the sides.
    """

    m = _REACTION_ARROW.search(f' {formula} ')

    if not m:

        return []

    padded = f' {formula} '
    left, right = padded[:m.start()], padded[m.end():]

    if m.group(1) == '<-':

        left, right = right, left

    result = []

    for side, role in ((left, 'substrate'), (right, 'product')):

        for term in side.split(' + '):

            term = term.strip()

            if not term:

                continue

            t = _REACTION_TERM.match(term)

            if not t:

                _log(f'VMH: could not parse reaction term `{term}`.')
                continue

            result.append((
                t.group('met'),
                t.group('comp'),
                float(t.group('coef') or 1),
                role,
            ))

    return result


def vmh_reaction_metabolites(
        ids: Iterable[str] | None = None,
    ) -> Iterator[VmhReactionMetabolite]:
    """
    Reaction participants (metabolite, compartment, coefficient, role).

    Parsed from the reaction formulas returned by the same SPARQL request
    as ``vmh_reactions`` (cached, so no extra request), covering all human
    and microbial VMH reactions. This equals the ``metSubData`` /
    ``metProdData`` lists of ``getRxnHandler`` without one request per
    reaction.

    Args:
        ids: Restrict to these reaction abbreviations.

    Yields:
        ``VmhReactionMetabolite`` records.
    """

    wanted = set(ids) if ids is not None else None

    for abbr, d in _reactions_sparql().items():

        if wanted is not None and abbr not in wanted:

            continue

        for met, comp, coef, role in parse_formula(d.get('formula') or ''):

            yield VmhReactionMetabolite(
                reaction = abbr,
                metabolite = met,
                compartment = comp,
                stoichiometry = coef,
                role = role,
            )


_GPR_TOKEN = re.compile(r'[()]|\band\b|\bor\b', flags = re.IGNORECASE)


def _gpr_genes(rule: str | None) -> list[str]:

    if not rule:

        return []

    genes = _GPR_TOKEN.sub(' ', rule).split()

    return list(dict.fromkeys(genes))


def vmh_reaction_genes(
        ids: Iterable[str] | None = None,
        details: bool = False,
    ) -> Iterator[VmhReactionGene]:
    """
    Reaction-gene links with the gene-protein-reaction (GPR) rule.

    Args:
        ids: Restrict to these reaction abbreviations.
        details: If ``False`` (default), the links come from the Recon3.1
            COBRA JSON (``getHumanReconstruction?type=recon_x``; a single
            request), which covers the human reactions. Genes there are
            HGNC symbols; ``entrez`` comes from the VMH gene table (two
            more requests), which is not complete: it is ``None`` in
            almost half of the records. If ``True``, ``getRxnHandler`` is
            queried per reaction and gives all Entrez IDs (one request per
            reaction; use with ``ids``).

    Yields:
        ``VmhReactionGene`` records, one per (reaction, gene).
    """

    wanted = set(ids) if ids is not None else None

    if not details:

        recon = _get(
            'getHumanReconstruction',
            {'type': 'recon_x'},
        )
        symbol_entrez = {
            symbol: entrez
            for entrez, symbol in _entrez_symbols().items()
        }

        for rxn in recon.get('reactions', ()):

            if wanted is not None and rxn['id'] not in wanted:

                continue

            rule = _str(rxn.get('gene_reaction_rule'))

            for gene in _gpr_genes(rule):

                yield VmhReactionGene(
                    reaction = rxn['id'],
                    entrez = symbol_entrez.get(gene),
                    gene_symbol = gene,
                    gpr_rule = rule,
                )

        return

    ids = list(ids) if ids is not None else list(_reactions_sparql())
    _warn_crawl(len(ids), 'reactions')

    for rxn_id in ids:

        data = _get(
            'getRxnHandler',
            {'id': rxn_id},
            allow_404 = True,
        ) or {}
        gpr = data.get('gprData') or [{}]
        rule = _str(gpr[0].get('gpr'))
        abbr = data.get('finalRxnAbbr') or rxn_id

        for g in data.get('geneData') or ():

            yield VmhReactionGene(
                reaction = abbr,
                entrez = _str(g.get('entrez_id')),
                gene_symbol = _str(g.get('symbol')),
                gpr_rule = rule,
            )


#
# Biomarkers, genes, diseases
#

def _direction(scores: Iterable[float | None]) -> str | None:
    """
    Direction of change of a biomarker from the signs of its scores.

    VMH does not document the scores. The meaning of the sign is inferred
    from IEMbase (Lee et al. 2018, doi:10.1038/gim.2017.108, Table 1),
    which gives the same five age bands with arrows: for the disease shown
    there, up arrows are positive and down arrows are negative in VMH.

    Returns:
        ``'increased'``, ``'decreased'``, ``'variable'`` if the sign
        differs between the age bands, ``None`` if no score is above or
        below zero. Zero is not evidence for a normal level: values given
        as unknown in IEMbase are zero in VMH, too.
    """

    signs = {score > 0 for score in scores if score}

    if not signs:

        return None

    if len(signs) == 2:

        return 'variable'

    return 'increased' if signs.pop() else 'decreased'


def vmh_biomarkers(
        disease: str | None = None,
        metabolite: str | None = None,
        biofluid: str | None = None,
    ) -> Iterator[VmhBiomarker]:
    """
    IEM biomarkers: inherited metabolic disease - metabolite links.

    Without filters the whole table is retrieved (~5,450 records, 6
    requests).

    Args:
        disease: IEM code, OMIM, gene symbol or disease-name substring.
        metabolite: VMH metabolite abbreviation or HMDB ID.
        biofluid: Biofluid code (e.g. ``P``, ``U``, ``CSF``).

    Yields:
        ``VmhBiomarker`` records. The ``age_*`` fields are the scores
        given by the API (from -6 to 3, including 0.5 and -0.5);
        ``direction`` is derived from their signs, see ``_direction``.
    """

    filters = {
        'disease': disease,
        'metabolite': metabolite,
        'biofluid': biofluid,
    }
    filters = {k: v for k, v in filters.items() if v}

    # The handler requires a filter; ``%`` is a wildcard in ``disease``
    # and matches every record.
    filters = filters or {'disease': '%'}

    for r in _paginate('getBiomarkerHandler', filters):

        ages = {
            f'age_{band}': _float(r.get(f'age_{band}'))
            for band in _AGE_BANDS
        }

        yield VmhBiomarker(
            iem_code = _str(r.get('iem_code')),
            disease_name = _str(r.get('disease_name')),
            # raw value from the API, an OMIM URL
            omim = _str(r.get('omim')),
            orpha = _str(r.get('orphacode')),
            gene_symbol = _str(r.get('gene_symbol')),
            entrez = _str(r.get('ncbi_gene')),
            metabolite = _str(r.get('vmh_met')),
            # raw value: old and new HMDB formats, sometimes more than one
            # ID joined together or protein IDs (``HMDBP...``)
            hmdb = _str(r.get('hmdb')),
            biomarker_name = _str(r.get('biomarker_name')),
            biofluid = _str(r.get('biofluid')),
            test_panel = _str(r.get('test_panel')),
            direction = _direction(ages.values()),
            treatable = _str(r.get('treatable')),
            **ages,
        )


_DISEASE_SPARQL = {
    'abbr': 'vmh:abbreviation',
    'name': 'rdfs:label',
    'iem_code': 'vmh:iemCode',
    'omim_gene': 'vmh:omimGene',
    'omim_disease': 'vmh:omimDisease',
    'orphanet': 'vmh:orphanet',
    'mondo': 'vmh:mondo',
}


def _omim_entrez() -> dict[str, list[str]]:
    """
    OMIM gene number -> Entrez Gene IDs, from NCBI ``mim2gene_medgen``.

    Only the rows of type ``gene`` are used: a phenotype number does not
    identify a gene.
    """

    c = curl.Curl(
        _url('mim2gene'),
        req_headers = _headers(),
        silent = True,
        large = False,
    )

    if not c.result:

        raise RuntimeError(
            f'Failed to retrieve mim2gene_medgen from NCBI (HTTP {c.status}).'
        )

    result = collections.defaultdict(list)

    for line in c.result.splitlines():

        if line.startswith('#'):

            continue

        mim, entrez, kind = (line.split('\t') + ['', '', ''])[:3]

        if kind == 'gene' and entrez.isdigit() and entrez not in result[mim]:

            result[mim].append(entrez)

    return {mim: ids for mim, ids in result.items() if ids}


def _entrez_symbols() -> dict[str, str]:
    """
    Entrez Gene ID -> gene symbol, from the VMH gene table (SPARQL).

    Incomplete: the SPARQL graph has 30,000 of the ~44,000 VMH genes.
    """

    table = _sparql_table(
        'Gene',
        {'symbol': 'vmh:symbol', 'entrez': 'vmh:entrezId'},
    )

    return {
        entrez: rec['symbol'][0]
        for rec in table.values()
        if rec.get('symbol')
        for entrez in rec.get('entrez', ())
    }


def _gene_diseases_bulk() -> Iterator[VmhGeneDisease]:

    diseases = _sparql_table('Disease', _DISEASE_SPARQL)
    omim_entrez = _omim_entrez()
    symbols = _entrez_symbols()

    for d in diseases.values():

        single = {
            field: '; '.join(d.get(field, ())) or None
            for field in _DISEASE_SPARQL
        }

        for omim_gene in d.get('omim_gene', ()):

            for entrez in omim_entrez.get(omim_gene, (None,)):

                yield VmhGeneDisease(
                    entrez = entrez,
                    gene_symbol = symbols.get(entrez),
                    omim_gene = omim_gene,
                    iem_code = single['iem_code'],
                    disease_abbr = single['abbr'],
                    disease_name = single['name'],
                    omim = single['omim_disease'],
                    orphanet = single['orphanet'],
                    mondo = single['mondo'],
                    # not in the SPARQL disease table, only in
                    # ``getGeneHandler`` (one request per gene)
                    icd10 = None,
                    inheritance = None,
                )


def vmh_gene_diseases(
        genes: Iterable[str] | None = None,
    ) -> Iterator[VmhGeneDisease]:
    """
    Gene - disease links.

    Without ``genes``, all diseases of VMH which have a gene are retrieved
    from the SPARQL endpoint (9 requests, ~9,080 records). VMH identifies
    these genes only by their OMIM number; the Entrez ID is looked up in
    NCBI's ``mim2gene_medgen`` and the symbol in the VMH gene table. ``icd10``
    and ``inheritance`` are not available this way.

    With ``genes``, the links are retrieved from ``getGeneHandler``
    (``iemData``) with all fields, one request per gene.

    Args:
        genes: HGNC gene symbols (e.g. ``GCK``).

    Yields:
        ``VmhGeneDisease`` records. ``entrez`` and ``gene_symbol`` are
        ``None`` if they can not be mapped. Without ``genes``, a third of
        the symbols are missing, because the SPARQL gene table is not
        complete; use ``entrez`` as the identifier.
    """

    if genes is None:

        yield from _gene_diseases_bulk()

        return

    genes = list(genes)
    _warn_crawl(len(genes), 'genes')

    for symbol in genes:

        data = _get(
            'getGeneHandler',
            {'id': symbol},
            allow_404 = True,
        ) or {}
        gene = (data.get('geneData') or [{}])[0]

        for d in data.get('iemData') or ():

            yield VmhGeneDisease(
                entrez = _str(d.get('gene_id') or gene.get('entrez_id')),
                gene_symbol = _str(gene.get('symbol')) or symbol,
                omim_gene = _str(d.get('omimGene')),
                iem_code = _str(d.get('iemCode')),
                disease_abbr = _str(d.get('diseaseAbbr')),
                disease_name = _str(d.get('diseaseName')),
                omim = _str(d.get('omimDisease')),
                orphanet = _str(d.get('orphanet')),
                mondo = _str(d.get('mondo')),
                icd10 = _str(d.get('ICD-10')),
                inheritance = _str(
                    d.get('modeofInheritance') or d.get('inheritance')
                ),
            )


#
# Microbes
#

def vmh_microbes(
        max_pages: int | None = None,
    ) -> Iterator[VmhMicrobe]:
    """
    VMH microbes (``advancedSearch/microbe``).

    Returns all ~254,000 entries (AGORA2 reconstructions and APOLLO
    metagenome-assembled genomes), ~2,550 requests.

    The API has no field telling which collection an entry belongs to.

    Args:
        max_pages: Stop after this many pages of 100 (for testing).

    Yields:
        ``VmhMicrobe`` records.
    """

    page = 1

    while True:

        data = _get(
            'advancedSearch/microbe',
            {
                'colSort': 'microbe_id',
                'sortOrder': 'asc',
                'pageLength': 100,
                'page': page,
            },
        )
        rows = data.get('microbes') or []

        for r in rows:

            yield VmhMicrobe(
                vmh_id = str(r.get('microbe_id')),
                organism = r.get('organism') or '',
                ncbi_taxid = _str(r.get('ncbiid')),
                species = _str(r.get('species')),
                genus = _str(r.get('genus')),
                family = _str(r.get('family')),
                phylum = _str(r.get('phylum')),
                gram = _str(r.get('gram')),
                oxygen_status = _str(r.get('oxygenstat')),
                host = _str(r.get('host')),
            )

        total = data.get('totalRecords') or 0

        if (
            not rows or
            page * 100 >= total or
            (max_pages and page >= max_pages)
        ):

            break

        page += 1


def _microbe_key(name: str | None) -> str:
    """
    Microbe name reduced to lowercase letters and digits.

    Reconstruction names (``Bacteroides_sp_2_1_22``) and organism names
    (``Bacteroides sp 2 1 22``) differ only in their separators.
    """

    return re.sub(r'[^a-z0-9]', '', (name or '').lower())


def _microbe_taxids() -> dict[str, str]:
    """
    Microbe name (see ``_microbe_key``) -> NCBI taxonomy ID.

    One SPARQL request (~7,300 microbes have a taxid). Names with more
    than one taxid are left out.
    """

    query = (
        'SELECT DISTINCT ?org ?taxid WHERE { ?m a vmh:Microbe ; '
        'vmh:organism ?org ; vmh:ncbiId ?taxid }'
    )
    taxids = collections.defaultdict(set)

    for row in _sparql(query):

        taxid = _str(row.get('taxid'))

        if taxid:

            taxids[_microbe_key(row['org'])].add(taxid)

    return {key: ids.pop() for key, ids in taxids.items() if len(ids) == 1}


def vmh_microbe_metabolites(
        microbe: str | None = None,
        with_taxid: bool = True,
    ) -> Iterator[VmhMicrobeMetabolite]:
    """
    Metabolites produced (fermentation) or consumed (carbon source) by
    microbes (``getFermentationHandler``; ~11 requests for everything).

    Args:
        microbe: Reconstruction name, ``None`` for all microbes (e.g.
            ``Lactobacillus_ruminis_ATCC_25644``).
        with_taxid: Fill ``ncbi_taxid`` by matching the reconstruction
            name with the VMH SPARQL microbe list (one extra request). If
            ``False``, ``ncbi_taxid`` is ``None``.

    Yields:
        ``VmhMicrobeMetabolite`` records.
    """

    taxids = _microbe_taxids() if with_taxid else {}

    for sourcetype, relation in _FERMENTATION_RELATION.items():

        params = {'sourcetype': sourcetype}

        if microbe:

            params['microbe'] = microbe

        for r in _paginate('getFermentationHandler', params):

            # ``sourcetype`` is a substring filter: keep exact matches only
            if r.get('sourcetype') != sourcetype:

                continue

            yield VmhMicrobeMetabolite(
                microbe = r.get('microbe'),
                organism = _str(r.get('organism')),
                # The handler gives no taxid. Joined by ``microbe``, not
                # by ``organism``: in ~8% of the rows the latter names a
                # different strain than ``microbe``.
                ncbi_taxid = taxids.get(_microbe_key(r.get('microbe'))),
                metabolite = r.get('metabolite'),
                metabolite_name = _str(r.get('metaboliteName')),
                relation = relation,
            )


_PMID = re.compile(r'PMID:?\s*(\d+)', flags = re.IGNORECASE)


def _pmids(reference: str | None) -> tuple[str, ...]:
    """
    PubMed IDs from a free-text reference, in order, without duplicates.
    """

    return tuple(dict.fromkeys(_PMID.findall(reference or '')))


def vmh_body_locations(
        locations: Iterable[str] | None = None,
        microbe: str | None = None,
    ) -> Iterator[VmhBodyLocation]:
    """
    Body locations where microbes were found (``getBodyLocationHandler``).

    Args:
        locations: Body location names; default: ``BODY_LOCATIONS``.
        microbe: Query a single reconstruction instead of locations.

    Yields:
        ``VmhBodyLocation`` records. ``evidence_level`` is the API's
        ``comments`` field (taxonomic level of the evidence), ``pmids`` are
        the PubMed IDs found in the reference text, ``reference`` is the
        raw reference text from the API.
    """

    locations = BODY_LOCATIONS if locations is None else locations

    queries = (
        [{'microbe': microbe}]
        if microbe else
        [{'bodyLocation': loc} for loc in locations]
    )
    seen = set()

    for q in queries:

        for r in _paginate('getBodyLocationHandler', q):

            if r.get('id') in seen:

                continue

            seen.add(r.get('id'))
            reference = _str(r.get('references'))

            yield VmhBodyLocation(
                microbe = r.get('microbe'),
                organism = _str(r.get('organism')),
                body_location = r.get('bodyLocation'),
                # The API has no evidence-level field; its ``comments``
                # field holds the taxonomic level of the evidence:
                # "Strain level", "Species level", "Genus level" or empty.
                evidence_level = _str(r.get('comments')),
                # The API has no PMID field; PMIDs are taken from the
                # free-text ``references`` (e.g. "PMID: 20203603,
                # PMID: 24861948"). References without PMIDs (e.g.
                # "The Human Microbiome Project (HMP)") give ``()``.
                pmids = _pmids(reference),
                reference = reference,
            )
