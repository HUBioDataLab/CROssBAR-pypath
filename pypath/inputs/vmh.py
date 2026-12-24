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
Virtual Metabolic Human (VMH, https://www.vmh.life/).

VMH is a manually curated resource of human and gut microbial metabolism,
built around the Recon human reconstruction and the AGORA microbe
reconstructions, and links metabolites and reactions to inherited
metabolic diseases (IEMs), genes, microbes and nutrition.

All data is retrieved from the public API at
`https://www.vmh.life/api/public` (the former `https://www.vmh.life/_api`
has been retired). Without an API key the API allows 100 requests per
hour per IP address, hence the functions of this module rely on the calls
which return whole tables:

    * the SPARQL endpoint (`/sparql`) for the metabolite, reaction,
      disease, gene and microbe tables, one query per property, as the
      endpoint times out on queries joining many properties;
    * the paginated handlers (`/getBiomarkerHandler`,
      `/getFermentationHandler`, `/getBodyLocationHandler`), up to 1000
      records per page;
    * the Recon3.1 COBRA JSON (`/getHumanReconstruction`) for the gene
      rules of the human reactions.

The per record handlers (`/getMetHandler`, `/getRxnHandler`) return many
more cross references, these are used only when a list of IDs is given.
All responses are cached by `pypath.share.curl`, so repeated calls do not
count against the rate limit.

The functions yield named tuples and only clean and normalise the data,
deciding which records and properties to use is left to the caller.
"""

from typing import Generator, Iterable, Optional

import re
import json
import collections

import pypath.resources.urls as urls
import pypath.share.curl as curl
import pypath.share.session as session

_logger = session.Logger(name = 'vmh_input')
_log = _logger._log

# Cloudflare in front of VMH refuses requests without a user agent
# (error 1010), pycurl sends none by default
_REQ_HEADERS = (
    'User-Agent: pypath',
    'Accept: application/json',
)

_PAGE_SIZE = 1000

# body locations of the microbes as of 2026-12; the handler matches only
# whole location names, hence the locations can not be listed by a query
VMH_BODY_LOCATIONS = (
    'Large Intestine',
    'Small intestine',
    'Stomach',
    'Oral',
    'Skin',
    'Urogenital tract',
)

# compartment codes in the reaction formulas: the ones of Recon3.1 and the
# periplasm of the microbe reconstructions
VMH_COMPARTMENTS = {
    'c': 'Cytosol',
    'e': 'Extracellular',
    'g': 'Golgi Apparatus',
    'i': 'Intermembrane space, mitochondrion',
    'l': 'Lysosome',
    'm': 'Mitochondria',
    'n': 'Nucleus',
    'p': 'Periplasm',
    'r': 'Endoplasmic Reticulum',
    'x': 'Peroxisome',
}

# age bands of the biomarker reference values, in the order of the fields
_BIOMARKER_AGES = (
    'neonatal',
    'infancy',
    'childhood',
    'adolescence',
    'adulthood',
)

_FORMULA_ARROW = re.compile(r'\s*(?:<=>|->|<-)\s*')
_FORMULA_ITEM = re.compile(
    r'^(?:\(?(?P<coeff>[0-9]*\.?[0-9]+(?:[eE][+-]?[0-9]+)?)\)?\s+)?'
    r'(?P<met>\S+)\[(?P<comp>[A-Za-z0-9]+)\]$'
)
_EC_NUMBER = re.compile(r'\d+\.(?:\d+|-)\.(?:\d+|-)\.(?:n?\d+|-)')
_HMDB = re.compile(r'^HMDB0*(\d+)$', re.IGNORECASE)
_PMID = re.compile(r'PMID:?\s*(\d+)', re.IGNORECASE)
_GPR_TOKEN = re.compile(r'[()\s]+|\band\b|\bor\b')
_NULLS = {'', 'nan', 'none', 'null', 'n/a', 'na', '-'}


VmhMetabolite = collections.namedtuple(
    'VmhMetabolite',
    (
        'vmh_id',
        'name',
        'formula',
        'charge',
        'avg_mol_weight',
        'monoisotopic_weight',
        'inchikey',
        'inchi',
        'smiles',
        'chebi',
        'hmdb',
        'kegg',
        'pubchem',
        'chembl',
        'metanetx',
        'bigg',
        'drugbank',
        'food_db',
        'classyfire_kingdom',
        'classyfire_superclass',
        'classyfire_class',
        'classyfire_subclass',
        'synonyms',
        'is_human',
        'is_microbe',
    ),
)
VmhMetabolite.__new__.__defaults__ = (None,) * len(VmhMetabolite._fields)


VmhReaction = collections.namedtuple(
    'VmhReaction',
    (
        'vmh_id',
        'name',
        'formula',
        'reversible',
        'subsystem',
        'ec_numbers',
        'rhea',
        'kegg',
        'metanetx',
        'seed',
        'mass_balanced',
        'is_human',
        'is_microbe',
    ),
)
VmhReaction.__new__.__defaults__ = (None,) * len(VmhReaction._fields)


VmhReactionMetabolite = collections.namedtuple(
    'VmhReactionMetabolite',
    (
        'reaction',
        'metabolite',
        'compartment',
        'stoichiometry',
        'role',
    ),
)


VmhReactionGene = collections.namedtuple(
    'VmhReactionGene',
    (
        'reaction',
        'entrez',
        'gene_symbol',
        'gpr_rule',
    ),
)


VmhBiomarker = collections.namedtuple(
    'VmhBiomarker',
    (
        'iem_code',
        'disease_name',
        'omim',
        'orphanet',
        'gene_symbol',
        'entrez',
        'metabolite',
        'hmdb',
        'biomarker_name',
        'biofluid',
        'test_panel',
        'age_neonatal',
        'age_infancy',
        'age_childhood',
        'age_adolescence',
        'age_adulthood',
        'direction',
        'treatable',
    ),
)


VmhGeneDisease = collections.namedtuple(
    'VmhGeneDisease',
    (
        'entrez',
        'gene_symbol',
        'omim_gene',
        'iem_code',
        'disease_abbr',
        'disease_name',
        'omim_disease',
        'orphanet',
        'mondo',
        'disease_type',
    ),
)


VmhMicrobe = collections.namedtuple(
    'VmhMicrobe',
    (
        'organism',
        'ncbi_taxid',
        'kingdom',
        'phylum',
        'taxonomic_class',
        'family',
        'genus',
        'species',
        'gram',
        'oxygen_status',
    ),
)


VmhMicrobeMetabolite = collections.namedtuple(
    'VmhMicrobeMetabolite',
    (
        'microbe',
        'organism',
        'ncbi_taxid',
        'metabolite',
        'metabolite_name',
        'relation',
    ),
)


VmhBodyLocation = collections.namedtuple(
    'VmhBodyLocation',
    (
        'microbe',
        'organism',
        'body_location',
        'evidence',
        'pmids',
        'references',
    ),
)


# ----------------------------------------------------------------------------
# Value normalisation
# ----------------------------------------------------------------------------

def _str(value) -> Optional[str]:
    """
    A stripped string, `None` for missing values and placeholders.
    """

    if value is None:

        return None

    value = str(value).strip()

    return None if value.lower() in _NULLS else value


def _int(value) -> Optional[int]:

    value = _str(value)

    try:

        return None if value is None else int(float(value))

    except ValueError:

        return None


def _float(value) -> Optional[float]:

    value = _str(value)

    try:

        return None if value is None else float(value)

    except ValueError:

        return None


def _bool(value) -> Optional[bool]:

    value = _str(value)

    if value is None:

        return None

    return value.lower() in {'1', 'true', 'yes', 't', 'y'}


def _hmdb(value) -> Optional[str]:
    """
    HMDB ID in the current, 7 digit format (`HMDB00159` -> `HMDB0000159`).
    """

    value = _str(value)

    if value is None:

        return None

    match = _HMDB.match(value)

    return 'HMDB%07u' % int(match.group(1)) if match else value


def _chebi(value) -> Optional[str]:
    """
    ChEBI ID as a CURIE (`4167` -> `CHEBI:4167`).
    """

    value = _str(value)

    if value is None:

        return None

    value = value.upper().replace('CHEBI:', '')

    return 'CHEBI:%s' % value if value.isdigit() else None


def _omim(value) -> Optional[str]:
    """
    Bare OMIM number, also from OMIM URLs.
    """

    value = _str(value)

    if value is None:

        return None

    match = re.search(r'(\d{6})', value)

    return match.group(1) if match else None


def _ec_numbers(value) -> tuple:

    value = _str(value)

    return tuple(sorted(set(_EC_NUMBER.findall(value)))) if value else ()


def _split(value, sep = r'\s*[,;|]\s*') -> tuple:

    value = _str(value)

    return (
        tuple(item for item in re.split(sep, value) if _str(item))
            if value else
        ()
    )


# ----------------------------------------------------------------------------
# API access
# ----------------------------------------------------------------------------

def _vmh_get(handler: str, **params) -> Optional[dict]:
    """
    Calls one handler of the VMH public API.

    Args
        handler: Name of the handler, e.g. `getMetHandler`.
        params: Query parameters.

    Returns
        The decoded JSON response, `None` if the download failed, e.g.
        because the record does not exist (HTTP 404) or the rate limit has
        been exceeded (HTTP 429).
    """

    c = curl.Curl(
        urls.urls['vmh']['api'] % handler,
        get = {key: str(val) for key, val in params.items()},
        req_headers = list(_REQ_HEADERS),
        silent = True,
        large = False,
    )

    if c.result is None:

        _log(
            'Failed to retrieve `%s` with parameters `%s` (HTTP %s). '
            'Note: without an API key VMH allows 100 requests per hour.' % (
                handler,
                params,
                c.status,
            )
        )

        return None

    data = json.loads(c.result)

    if isinstance(data, dict) and 'error' in data:

        _log('VMH `%s` returned an error: `%s`.' % (handler, data['error']))

        return None

    return data


def _vmh_paginated(
        handler: str,
        **params,
    ) -> Generator[dict, None, None]:
    """
    All records of a paginated handler (the ones responding with `count`,
    `page`, `page_size` and `results`).

    Raises
        RuntimeError: If any of the pages could not be retrieved, so an
            incomplete table is never returned silently.
    """

    page = 1

    while True:

        data = _vmh_get(handler, page = page, page_size = _PAGE_SIZE, **params)

        if data is None:

            raise RuntimeError(
                'Failed to retrieve page %u of VMH `%s` (parameters: %s).' % (
                    page,
                    handler,
                    params,
                )
            )

        results = data.get('results') or []

        yield from results

        page_size = data.get('page_size') or _PAGE_SIZE

        if not results or page * page_size >= (data.get('count') or 0):

            break

        page += 1


def _vmh_sparql(query: str) -> list[dict]:
    """
    Runs a SPARQL SELECT query on the VMH endpoint.

    The `vmh:`, `rdf:`, `rdfs:`, `xsd:` and `skos:` prefixes are declared
    by the endpoint. The JSON format is used: in the TSV and CSV output the
    unbound variables are left out, which shifts the columns.

    Returns
        A list of dicts with the values of the variables, unbound
        variables are missing from the dicts.
    """

    c = curl.Curl(
        urls.urls['vmh']['sparql'],
        get = {'query': query, 'format': 'json'},
        req_headers = list(_REQ_HEADERS),
        silent = True,
        large = False,
        slow = True,
    )

    if c.result is None:

        msg = 'VMH SPARQL query failed (HTTP %s): `%s`' % (c.status, query)
        _log(msg)
        raise RuntimeError(msg)

    data = json.loads(c.result)

    return [
        {var: binding['value'] for var, binding in row.items()}
        for row in data['results']['bindings']
    ]


def _vmh_sparql_table(cls: str, properties: dict) -> dict:
    """
    Properties of all instances of a class, one SPARQL query per property.

    The endpoint evaluates the queries in memory and times out on the ones
    joining more than a few properties over the larger classes, while
    single property queries take a few seconds. The rows of the endpoint
    are often duplicated, these are merged here.

    Args
        cls: Name of the class in the `vmh:` namespace, e.g. `Reaction`.
        properties: Field names mapped to properties, e.g.
            `{'name': 'rdfs:label', 'ec': 'vmh:ecNumber'}`.

    Returns
        Dict of dicts: subject URIs mapped to field names, mapped to the
        set of values of the field.
    """

    table = collections.defaultdict(lambda: collections.defaultdict(set))

    for field, prop in properties.items():

        query = 'SELECT ?s ?v WHERE { ?s a vmh:%s ; %s ?v . }' % (cls, prop)

        for row in _vmh_sparql(query):

            value = _str(row.get('v'))

            if value is not None:

                table[row['s']][field].add(value)

    _log(
        'Retrieved %u `%s` records from the VMH SPARQL endpoint.' % (
            len(table),
            cls,
        )
    )

    return table


def _one(values: Optional[set]) -> Optional[str]:
    """
    One value from the set of values of a field: properties are single
    valued in VMH, if a few have more values, the first in order is used.
    """

    return sorted(values)[0] if values else None


# ----------------------------------------------------------------------------
# Metabolites
# ----------------------------------------------------------------------------

_METABOLITE_PROPERTIES = {
    'vmh_id': 'vmh:abbreviation',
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


def _vmh_metabolite_from_record(rec: dict) -> VmhMetabolite:
    """
    Metabolite from a `/getMetHandler` record.
    """

    return VmhMetabolite(
        vmh_id = _str(rec.get('abbreviation')),
        name = _str(rec.get('fullName')),
        formula = _str(rec.get('chargedFormula')),
        charge = _int(rec.get('charge')),
        avg_mol_weight = _float(rec.get('avgmolweight')),
        monoisotopic_weight = _float(rec.get('monoisotopicweight')),
        inchikey = _str(rec.get('inchiKey')),
        inchi = _str(rec.get('inchiString')),
        smiles = _str(rec.get('smile')),
        chebi = _chebi(rec.get('cheBlId')),
        hmdb = _hmdb(rec.get('hmdb')),
        kegg = _str(rec.get('keggId')),
        pubchem = _str(rec.get('pubChemId')),
        chembl = (
            'CHEMBL%s' % chembl.upper().replace('CHEMBL', '')
                if (chembl := _str(rec.get('chembl'))) else
            None
        ),
        metanetx = _str(rec.get('metanetx')),
        bigg = _str(rec.get('biggId')),
        drugbank = _str(rec.get('drugbank')),
        food_db = _str(rec.get('food_db')),
        classyfire_kingdom = _str(rec.get('classyFire_Kingdom')),
        classyfire_superclass = _str(rec.get('classyFire_Superclass')),
        classyfire_class = _str(rec.get('classyFire_Class')),
        classyfire_subclass = _str(rec.get('classyFire_Subclass')),
        synonyms = _split(rec.get('synonyms'), sep = r'\s*\*\*\*\s*'),
        is_human = _bool(rec.get('isHuman')),
        is_microbe = _bool(rec.get('isMicrobe')),
    )


def vmh_metabolites(
        ids: Optional[Iterable[str]] = None,
    ) -> Generator[VmhMetabolite, None, None]:
    """
    Metabolites from VMH.

    Without `ids`, all metabolites (about 7,000) are retrieved from the
    SPARQL endpoint, in a dozen requests. The endpoint does not provide
    the molecular weights, InChI, ChEMBL, BiGG, DrugBank, FooDB,
    ClassyFire and synonym fields, these are `None` (`()` for synonyms).

    With `ids`, the metabolites are retrieved one by one from
    `/getMetHandler`, with all the fields. This takes one request per
    metabolite, mind the rate limit of 100 requests per hour.

    Args
        ids: VMH metabolite abbreviations, e.g. `glc_D`. Former
            abbreviations resolve to the current metabolite.

    Yields
        Named tuples of metabolites, see `VmhMetabolite`. The ChEBI IDs are
        CURIEs (`CHEBI:4167`), the HMDB IDs are in the 7 digit format.
    """

    if ids is not None:

        for vmh_id in ids:

            data = _vmh_get('getMetHandler', id = vmh_id)

            for rec in (data or {}).get('metData') or ():

                yield _vmh_metabolite_from_record(rec)

        return

    table = _vmh_sparql_table('Metabolite', _METABOLITE_PROPERTIES)

    for rec in table.values():

        vmh_id = _one(rec.get('vmh_id'))

        if not vmh_id:

            continue

        yield VmhMetabolite(
            vmh_id = vmh_id,
            name = _one(rec.get('name')),
            formula = _one(rec.get('formula')),
            charge = _int(_one(rec.get('charge'))),
            inchikey = _one(rec.get('inchikey')),
            smiles = _one(rec.get('smiles')),
            chebi = _chebi(_one(rec.get('chebi'))),
            hmdb = _hmdb(_one(rec.get('hmdb'))),
            kegg = _one(rec.get('kegg')),
            pubchem = _one(rec.get('pubchem')),
            metanetx = _one(rec.get('metanetx')),
            synonyms = (),
            is_human = _bool(_one(rec.get('is_human'))),
            is_microbe = _bool(_one(rec.get('is_microbe'))),
        )


# ----------------------------------------------------------------------------
# Reactions
# ----------------------------------------------------------------------------

_REACTION_PROPERTIES = {
    'vmh_id': 'vmh:abbreviation',
    'name': 'rdfs:label',
    'formula': 'vmh:formula',
    'reversible': 'vmh:reversible',
    'subsystem': 'vmh:subsystem',
    'ec_numbers': 'vmh:ecNumber',
    'is_human': 'vmh:isHuman',
    'is_microbe': 'vmh:isMicrobe',
}


def _vmh_reaction_from_record(rec: dict) -> VmhReaction:
    """
    Reaction from a `/getRxnHandler` record.
    """

    return VmhReaction(
        vmh_id = _str(rec.get('abbreviation')),
        name = _str(rec.get('description')),
        formula = _str(rec.get('formula')),
        reversible = _bool(rec.get('reversible')),
        subsystem = _str(rec.get('subsystem')),
        ec_numbers = _ec_numbers(rec.get('ecnumber')),
        rhea = _split(rec.get('rhea')),
        kegg = _str(rec.get('keggId')),
        metanetx = _str(rec.get('metanetx')),
        seed = _str(rec.get('seed')),
        mass_balanced = _bool(rec.get('massbalance')),
        is_human = _bool(rec.get('isHuman')),
        is_microbe = _bool(rec.get('isMicrobe')),
    )


def _vmh_reaction_table(properties: dict) -> dict:
    """
    Reaction properties from the SPARQL endpoint, keyed by abbreviation.
    """

    table = _vmh_sparql_table('Reaction', properties)

    return {
        vmh_id: rec
        for rec in table.values()
        if (vmh_id := _one(rec.get('vmh_id')))
    }


def vmh_reactions(
        ids: Optional[Iterable[str]] = None,
    ) -> Generator[VmhReaction, None, None]:
    """
    Reactions from VMH, human and microbial.

    Without `ids`, all reactions (about 25,700) are retrieved from the
    SPARQL endpoint. The endpoint does not provide the Rhea, KEGG,
    MetaNetX and SEED cross references and the mass balance status, these
    are `None` (`()` for Rhea).

    With `ids`, the reactions are retrieved one by one from
    `/getRxnHandler`, with all the fields. This takes one request per
    reaction, mind the rate limit of 100 requests per hour.

    Args
        ids: VMH reaction abbreviations, e.g. `HEX1`.

    Yields
        Named tuples of reactions, see `VmhReaction`. The EC numbers and
        the Rhea IDs are tuples.
    """

    if ids is not None:

        for vmh_id in ids:

            data = _vmh_get('getRxnHandler', id = vmh_id)

            for rec in (data or {}).get('rxnData') or ():

                yield _vmh_reaction_from_record(rec)

        return

    for vmh_id, rec in _vmh_reaction_table(_REACTION_PROPERTIES).items():

        yield VmhReaction(
            vmh_id = vmh_id,
            name = _one(rec.get('name')),
            formula = _one(rec.get('formula')),
            reversible = _bool(_one(rec.get('reversible'))),
            subsystem = _one(rec.get('subsystem')),
            ec_numbers = _ec_numbers(' '.join(rec.get('ec_numbers', ()))),
            rhea = (),
            is_human = _bool(_one(rec.get('is_human'))),
            is_microbe = _bool(_one(rec.get('is_microbe'))),
        )


def _parse_formula(
        reaction: str,
        formula: str,
    ) -> Generator[VmhReactionMetabolite, None, None]:
    """
    Participants of a reaction from its formula.

    The formulas are like `atp[c] + glc_D[c] -> adp[c] + g6p[c] + h[c]`,
    the coefficients are optional (`2 h[c]`, `0.0030965 ala_L[c]`), the
    arrow is `->` or `<=>`. One side is empty for the exchange and sink
    reactions.
    """

    sides = _FORMULA_ARROW.split(formula.strip(), maxsplit = 1)

    if len(sides) != 2:

        _log('Could not parse the formula of `%s`: `%s`' % (reaction, formula))
        return

    for role, side in zip(('substrate', 'product'), sides):

        for item in side.split(' + '):

            item = item.strip()

            if not item:

                continue

            match = _FORMULA_ITEM.match(item)

            if not match:

                _log(
                    'Could not parse the item `%s` in the formula of `%s`.' % (
                        item,
                        reaction,
                    )
                )
                continue

            yield VmhReactionMetabolite(
                reaction = reaction,
                metabolite = match.group('met'),
                compartment = match.group('comp'),
                stoichiometry = float(match.group('coeff') or 1),
                role = role,
            )


def vmh_reaction_metabolites(
        ids: Optional[Iterable[str]] = None,
    ) -> Generator[VmhReactionMetabolite, None, None]:
    """
    Metabolites participating in VMH reactions, with stoichiometry.

    The participants are parsed from the reaction formulas, which are
    retrieved for all reactions in one SPARQL query. This is the same
    information as the rows of the stoichiometric matrix
    (`/getSmatrixHandler`), which can only be queried by reaction or
    metabolite.

    Args
        ids: VMH reaction abbreviations, if provided, only these
            reactions are processed.

    Yields
        Named tuples of reaction participants, see
        `VmhReactionMetabolite`. The `stoichiometry` is the absolute
        value of the coefficient, the `role` (`substrate` or `product`)
        gives its sign. The `compartment` is a code, see
        `VMH_COMPARTMENTS`.
    """

    ids = None if ids is None else set(ids)

    table = _vmh_reaction_table({
        'vmh_id': 'vmh:abbreviation',
        'formula': 'vmh:formula',
    })

    for vmh_id, rec in table.items():

        if ids is not None and vmh_id not in ids:

            continue

        formula = _one(rec.get('formula'))

        if formula:

            yield from _parse_formula(vmh_id, formula)


# ----------------------------------------------------------------------------
# Genes
# ----------------------------------------------------------------------------

def _vmh_gene_entrez() -> dict:
    """
    HGNC symbols mapped to Entrez Gene IDs, from the VMH gene table.
    """

    table = _vmh_sparql_table(
        'Gene',
        {'symbol': 'vmh:symbol', 'entrez': 'vmh:entrezId'},
    )

    return {
        symbol: entrez
        for rec in table.values()
        if (symbol := _one(rec.get('symbol')))
        and (entrez := _one(rec.get('entrez')))
    }


def _gpr_genes(rule: str) -> list:
    """
    Gene identifiers in a gene-protein-reaction rule, in order.
    """

    genes = []

    for token in _GPR_TOKEN.split(rule):

        token = token.strip()

        if token and token not in genes:

            genes.append(token)

    return genes


def vmh_reaction_genes() -> Generator[VmhReactionGene, None, None]:
    """
    Genes of the human reactions in VMH.

    The gene-protein-reaction (GPR) rules are taken from Recon3.1, the
    current human reconstruction, retrieved in one request
    (`/getHumanReconstruction?type=recon_x`). The rules use HGNC symbols,
    these are mapped to Entrez Gene IDs by the VMH gene table. Microbial
    reactions are not covered: the microbe genes are only available per
    reconstruction and have PATRIC IDs.

    Yields
        Named tuples, one for each gene of each reaction, see
        `VmhReactionGene`. The `gpr_rule` is the whole rule of the
        reaction, it tells if the gene products act as isozymes (`or`) or
        as subunits of a complex (`and`). `entrez` is `None` if the symbol
        is not in the VMH gene table.
    """

    data = _vmh_get('getHumanReconstruction', type = 'recon_x')

    if data is None:

        raise RuntimeError('Failed to retrieve Recon3.1 from VMH.')

    entrez = _vmh_gene_entrez()

    for reaction in data.get('reactions') or ():

        rule = _str(reaction.get('gene_reaction_rule'))

        if not rule:

            continue

        for symbol in _gpr_genes(rule):

            yield VmhReactionGene(
                reaction = reaction['id'],
                entrez = entrez.get(symbol),
                gene_symbol = symbol,
                gpr_rule = rule,
            )


# ----------------------------------------------------------------------------
# Diseases
# ----------------------------------------------------------------------------

def _biomarker_direction(scores: Iterable[Optional[float]]) -> Optional[str]:
    """
    Direction of change of a biomarker from its scores in the age bands.

    The scores are positive for increased and negative for decreased
    levels (from -4 to 3, 0.5 and -0.5 for slight changes), 0 for normal
    levels.

    Returns
        `increased` or `decreased` if all the non zero scores agree,
        `variable` if they do not, `None` if all scores are 0 or missing.
    """

    signs = {score > 0 for score in scores if score}

    if not signs:

        return None

    if len(signs) > 1:

        return 'variable'

    return 'increased' if signs.pop() else 'decreased'


def vmh_biomarkers(
        disease: Optional[str] = None,
        metabolite: Optional[str] = None,
        biofluid: Optional[str] = None,
    ) -> Generator[VmhBiomarker, None, None]:
    """
    Biomarkers of inherited metabolic diseases (IEMs).

    Each record links an IEM (and its gene) to a biomarker measured in a
    biofluid, with its level in five age bands. Many biomarkers are not
    metabolites (e.g. enzyme activities, routine tests), these have no
    VMH metabolite (`metabolite` is `None`).

    By default all biomarkers are retrieved (about 5,500 records, 6
    requests).

    Args
        disease: IEM code (e.g. `IEM0082`), OMIM ID, gene symbol or a
            part of the disease name.
        metabolite: VMH metabolite abbreviation or HMDB ID.
        biofluid: Biofluid code, e.g. `P` (plasma), `U` (urine), `CSF`.

    Yields
        Named tuples of biomarkers, see `VmhBiomarker`. The age band
        fields hold the scores of the biomarker level: positive for
        increased, negative for decreased, 0 for normal (from -4 to 3);
        `direction` summarises them, see `_biomarker_direction`.
    """

    params = {
        key: val
        for key, val in (
            ('disease', disease),
            ('metabolite', metabolite),
            ('biofluid', biofluid),
        )
        if val
    }

    # the handler requires a filter; `%` matches all diseases
    params = params or {'disease': '%'}

    for rec in _vmh_paginated('getBiomarkerHandler', **params):

        ages = tuple(_float(rec.get('age_%s' % age)) for age in _BIOMARKER_AGES)

        yield VmhBiomarker(
            iem_code = _str(rec.get('iem_code')),
            disease_name = _str(rec.get('disease_name')),
            omim = _omim(rec.get('omim')),
            orphanet = _str(rec.get('orphacode')),
            gene_symbol = _str(rec.get('gene_symbol')),
            entrez = _str(rec.get('ncbi_gene')),
            metabolite = _str(rec.get('vmh_met')),
            hmdb = _hmdb(rec.get('hmdb_norm') or rec.get('hmdb')),
            biomarker_name = _str(rec.get('biomarker_name')),
            biofluid = _str(rec.get('biofluid')),
            test_panel = _str(rec.get('test_panel')),
            age_neonatal = ages[0],
            age_infancy = ages[1],
            age_childhood = ages[2],
            age_adolescence = ages[3],
            age_adulthood = ages[4],
            direction = _biomarker_direction(ages),
            treatable = (_str(rec.get('treatable')) or '').lower() or None,
        )


_DISEASE_PROPERTIES = {
    'abbr': 'vmh:abbreviation',
    'name': 'rdfs:label',
    'type': 'vmh:diseaseType',
    'omim_disease': 'vmh:omimDisease',
    'omim_gene': 'vmh:omimGene',
    'orphanet': 'vmh:orphanet',
    'iem_code': 'vmh:iemCode',
    'mondo': 'vmh:mondo',
}


def vmh_gene_diseases(
        iem_only: bool = False,
    ) -> Generator[VmhGeneDisease, None, None]:
    """
    Gene-disease associations from VMH.

    The disease table of VMH (about 17,700 diseases: the inherited
    metabolic diseases (IEMs) curated by VMH and OMIM phenotypes) is
    retrieved from the SPARQL endpoint. The genes are identified by their
    OMIM gene IDs; the bulk sources of VMH do not give the Entrez IDs of
    the disease genes, these and the gene symbols are added from the
    biomarker table where it has the disease, which covers part of the
    IEMs. The Entrez IDs of all IEM genes are available per gene, from
    `/getGeneHandler`, which takes one request per gene.

    Args
        iem_only: Only the inherited metabolic diseases curated by VMH,
            i.e. the ones with an IEM code.

    Yields
        Named tuples of gene-disease pairs, see `VmhGeneDisease`. Only the
        diseases with an OMIM gene ID are included, one record for each
        of their genes. `orphanet` is a tuple of Orphanet IDs.
    """

    table = _vmh_sparql_table('Disease', _DISEASE_PROPERTIES)

    iem_genes = {
        rec.iem_code: (rec.entrez, rec.gene_symbol)
        for rec in vmh_biomarkers()
        if rec.iem_code and rec.entrez
    }

    for rec in table.values():

        iem_code = _one(rec.get('iem_code'))

        if iem_only and not iem_code:

            continue

        omim_genes = sorted({
            omim
            for value in rec.get('omim_gene', ())
            for omim in re.findall(r'\d{6}', value)
        })
        entrez, symbol = iem_genes.get(iem_code, (None, None))

        for omim_gene in omim_genes:

            yield VmhGeneDisease(
                entrez = entrez,
                gene_symbol = symbol,
                omim_gene = omim_gene,
                iem_code = iem_code,
                disease_abbr = _one(rec.get('abbr')),
                disease_name = _one(rec.get('name')),
                omim_disease = _omim(_one(rec.get('omim_disease'))),
                orphanet = tuple(sorted({
                    orpha
                    for value in rec.get('orphanet', ())
                    for orpha in re.findall(r'\d+', value)
                })),
                mondo = _one(rec.get('mondo')),
                disease_type = _one(rec.get('type')),
            )


# ----------------------------------------------------------------------------
# Microbes
# ----------------------------------------------------------------------------

_MICROBE_PROPERTIES = {
    'organism': 'vmh:organism',
    'ncbi_taxid': 'vmh:ncbiId',
    'kingdom': 'vmh:kingdom',
    'phylum': 'vmh:phylum',
    'taxonomic_class': 'vmh:mclass',
    'family': 'vmh:family',
    'genus': 'vmh:genus',
    'species': 'vmh:species',
    'gram': 'vmh:gramStain',
    'oxygen_status': 'vmh:oxygenStat',
}


def vmh_microbes() -> Generator[VmhMicrobe, None, None]:
    """
    Microbes from VMH, with their taxonomy.

    Retrieved from the SPARQL endpoint, which serves 10,000 microbes: the
    AGORA reconstructions and part of the other microbes (VMH lists more
    than 250,000 in total, mostly metagenome assembled genomes, which are
    only available page by page, 100 per request).

    Yields
        Named tuples of microbes, see `VmhMicrobe`. The microbes are
        identified by their organism name, which is the reconstruction
        name with spaces instead of underscores in most cases.
    """

    table = _vmh_sparql_table('Microbe', _MICROBE_PROPERTIES)

    for rec in table.values():

        organism = _one(rec.get('organism'))

        if not organism:

            continue

        yield VmhMicrobe(
            organism = organism,
            ncbi_taxid = _int(_one(rec.get('ncbi_taxid'))),
            kingdom = _one(rec.get('kingdom')),
            phylum = _one(rec.get('phylum')),
            taxonomic_class = _one(rec.get('taxonomic_class')),
            family = _one(rec.get('family')),
            genus = _one(rec.get('genus')),
            species = _one(rec.get('species')),
            gram = _one(rec.get('gram')),
            oxygen_status = _one(rec.get('oxygen_status')),
        )


def _vmh_microbe_taxids() -> dict:
    """
    Organism names mapped to NCBI Taxonomy IDs.
    """

    table = _vmh_sparql_table(
        'Microbe',
        {'organism': 'vmh:organism', 'ncbi_taxid': 'vmh:ncbiId'},
    )

    return {
        organism: taxid
        for rec in table.values()
        if (organism := _one(rec.get('organism')))
        and (taxid := _int(_one(rec.get('ncbi_taxid'))))
    }


def vmh_microbe_metabolites(
        taxids: bool = True,
    ) -> Generator[VmhMicrobeMetabolite, None, None]:
    """
    Carbon sources and fermentation products of microbes.

    From the experimental evidence curated for the AGORA reconstructions
    (`/getFermentationHandler`, about 10,000 records, 11 requests).

    Args
        taxids: Look up the NCBI Taxonomy IDs of the microbes by their
            organism names (2 more requests).

    Yields
        Named tuples, see `VmhMicrobeMetabolite`. `microbe` is the name of
        the reconstruction (e.g. `Lactobacillus_ruminis_ATCC_25644`),
        `relation` is `produces` for fermentation products and `consumes`
        for carbon sources.
    """

    relations = {
        'fermentation': 'produces',
        'carbon sources': 'consumes',
    }

    organism_taxids = _vmh_microbe_taxids() if taxids else {}

    # the handler requires a filter, `sourcetype` is a substring match,
    # and `o` is in both source types
    for rec in _vmh_paginated('getFermentationHandler', sourcetype = 'o'):

        sourcetype = (_str(rec.get('sourcetype')) or '').lower()
        organism = _str(rec.get('organism'))

        yield VmhMicrobeMetabolite(
            microbe = _str(rec.get('microbe')),
            organism = organism,
            ncbi_taxid = organism_taxids.get(organism),
            metabolite = _str(rec.get('metabolite')),
            metabolite_name = _str(rec.get('metaboliteName')),
            relation = relations.get(sourcetype, sourcetype or None),
        )


def vmh_body_locations(
        body_locations: Optional[Iterable[str]] = None,
    ) -> Generator[VmhBodyLocation, None, None]:
    """
    Body locations where the microbes are found.

    Args
        body_locations: Names of body locations, by default the ones in
            `VMH_BODY_LOCATIONS` (all known as of 2026-12), one or more
            requests each.

    Yields
        Named tuples, see `VmhBodyLocation`. `microbe` is the name of the
        reconstruction, `evidence` is the comment of the curators (e.g.
        `Species level`), `pmids` the PubMed IDs among the `references`.
    """

    for location in body_locations or VMH_BODY_LOCATIONS:

        for rec in _vmh_paginated(
            'getBodyLocationHandler',
            bodyLocation = location,
        ):

            references = _str(rec.get('references'))

            yield VmhBodyLocation(
                microbe = _str(rec.get('microbe')),
                organism = _str(rec.get('organism')),
                body_location = _str(rec.get('bodyLocation')),
                evidence = _str(rec.get('comments')),
                pmids = tuple(_PMID.findall(references or '')),
                references = references,
            )
