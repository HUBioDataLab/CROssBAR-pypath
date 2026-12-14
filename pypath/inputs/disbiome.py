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
Disbiome host-microbiome interaction database input module.
"""

from typing import Any, NamedTuple, Optional
import json
import re
import time
import urllib.parse

import pypath.inputs.pubmed as pubmed
import pypath.resources.urls as urls
import pypath.share.curl as curl
import pypath.share.session as session

_logger = session.Logger(name='disbiome_input')
_log = _logger._log

_REPORTING_QUALITY_FIELDS = (
    'age_of_subjects_given',
    'geographical_origin_study_participants_given',
    'microbiome_influencing_factors_reported',
    'conflict_of_interest_statement_given',
    'research_hypothesis_stated',
    'sample_size_justified',
    'controls_matched_for_possible_confounding_factors',
    'type_of_control_group_reported',
    'inclusion_exclusion_criteria_stated',
    'sample_traceability_stated',
    'samples_blinded_at_analysis_of_outcome',
    'specific_test_statistics_reported',
    'measure_of_variance_reported',
    'numerical_microbiome_changes_given',
    'unit_of_analysis_specified',
)


class DisbiomeExperiment(NamedTuple):
    """
    Record representing a single host-microbiome experiment from Disbiome.
    """

    experiment_id: Optional[int]
    disease_id: Optional[int]
    organism_id: Optional[int]
    location_id: Optional[int]
    host_id: Optional[int]
    publication_id: Optional[int]
    methodological_detail_id: Optional[int]
    organism_name: Optional[str]
    organism_scientific_name: Optional[str]
    organism_ncbi_id: Optional[int]
    disease_name: Optional[str]
    meddra_id: Optional[int]
    meddra_level: Optional[str]
    qualitative_outcome: Optional[str]
    subject_value: Optional[float]
    control_value: Optional[float]
    ratio: Optional[float]
    response_name: Optional[str]
    response_unit: Optional[str]
    method_name: Optional[str]
    sample_name: Optional[str]
    control_name: Optional[str]
    host_type: Optional[str]
    host_n_total: Optional[int]
    host_country: Optional[str]
    location_name: Optional[str]
    location_level: Optional[str]
    pubmed_id: Optional[str]
    doi: Optional[str]
    age_of_subjects_given: Optional[str]
    geographical_origin_study_participants_given: Optional[str]
    microbiome_influencing_factors_reported: Optional[str]
    conflict_of_interest_statement_given: Optional[str]
    research_hypothesis_stated: Optional[str]
    sample_size_justified: Optional[str]
    controls_matched_for_possible_confounding_factors: Optional[str]
    type_of_control_group_reported: Optional[str]
    inclusion_exclusion_criteria_stated: Optional[str]
    sample_traceability_stated: Optional[str]
    samples_blinded_at_analysis_of_outcome: Optional[str]
    specific_test_statistics_reported: Optional[str]
    measure_of_variance_reported: Optional[str]
    numerical_microbiome_changes_given: Optional[str]
    unit_of_analysis_specified: Optional[str]


def _clean_str(val: Any) -> Any:
    """
    Strip leading and trailing whitespace if the value is a string.
    """
    return val.strip() if isinstance(val, str) else val


def _to_float(val: Any) -> Optional[float]:
    """
    Convert numeric strings or numbers to float, returning None if empty.
    """
    if val is None:
        return None
    if isinstance(val, str):
        val = val.strip()
        if not val:
            return None
    return float(val)


def _fetch_json_from_url(url: str) -> Any:
    """
    Download and parse JSON data from a URL using `pypath.share.curl.Curl`.

    Args:
        url: Endpoint URL to retrieve.

    Returns:
        Parsed JSON payload.

    Raises:
        RuntimeError: If the server returns an empty response.
    """
    c = curl.Curl(url, silent=False, large=False)
    if not c.result:
        raise RuntimeError(f'Failed to fetch data from {url}')
    return json.loads(c.result)


def get_disbiome_organisms() -> dict[int, Optional[str]]:
    """
    Retrieve mapping from `organism_id` to current taxonomic `scientific_name`.

    Returns:
        Dictionary mapping organism IDs to cleaned scientific names.
    """
    data = _fetch_json_from_url(urls.urls['disbiome']['organism'])
    organisms: dict[int, Optional[str]] = {}
    for item in data:
        if not item:
            continue
        org_id = item.get('organism_id') or item.get('id')
        if org_id is not None:
            organisms[org_id] = _clean_str(item.get('scientific_name'))
    return organisms


def get_disbiome_hosts() -> dict[int, dict[str, Any]]:
    """
    Retrieve host metadata keyed by `host_id`.

    Returns:
        Dictionary mapping host IDs to `host_n_total` and `host_country`.
    """
    data = _fetch_json_from_url(urls.urls['disbiome']['host'])
    hosts: dict[int, dict[str, Any]] = {}
    for item in data:
        if not item:
            continue
        host_id = item.get('host_id') or item.get('id')
        if host_id is not None:
            hosts[host_id] = {
                'host_n_total': item.get('n_total'),
                'host_country': _clean_str(item.get('geography_country')),
            }
    return hosts


def get_disbiome_publications() -> dict[int, dict[str, Optional[str]]]:
    """
    Retrieve publication metadata keyed by `publication_id`.

    Resolves `pubmed_id` from direct PubMed URLs, PMC IDs via
    `pubmed.pmids_dict()`, and DOIs via `pubmed.pmids_dict()` with fallback
    to NCBI E-utilities `esearch`. Also extracts `doi` and the 15 raw
    reporting-quality fields.

    Returns:
        Dictionary mapping publication IDs to metadata dictionaries.
    """
    data = _fetch_json_from_url(urls.urls['disbiome']['publication'])
    pub_meta: dict[int, dict[str, Optional[str]]] = {}
    pub_to_pmc: dict[int, str] = {}
    pub_to_doi: dict[int, str] = {}

    for item in data:
        if not item:
            continue
        pub_id = item.get('publication_id') or item.get('id')
        if pub_id is None:
            continue

        pubmed_url = (item.get('pubmed_url') or '').strip()
        doi = _clean_str(item.get('doi'))

        record: dict[str, Optional[str]] = {
            'pubmed_id': None,
            'doi': doi,
        }
        for field in _REPORTING_QUALITY_FIELDS:
            record[field] = item.get(field)
        pub_meta[pub_id] = record

        # 1. Direct PubMed URL or raw PMID
        pmid_match = (
            re.search(
                r'(?:pubmed(?:\.ncbi\.nlm\.nih\.gov)?|ncbi\.nlm\.nih\.gov/labs/articles)/(\d+)',
                pubmed_url,
            )
            or re.fullmatch(r'\d+', pubmed_url)
        )
        if pmid_match:
            record['pubmed_id'] = (
                pmid_match.group(1)
                if pmid_match.lastindex
                else pmid_match.group(0)
            )
            continue

        # 2. PMC link containing PMC ID
        pmc_match = re.search(r'(PMC\d+)', pubmed_url, re.IGNORECASE)
        if pmc_match:
            pub_to_pmc[pub_id] = pmc_match.group(1).upper()
            continue

        # 3. Remaining publications with a DOI field
        if doi:
            pub_to_doi[pub_id] = doi

    # Resolve PMC IDs in a separate batch call
    if pub_to_pmc:
        pmc_ids = list(set(pub_to_pmc.values()))
        pmc_res = pubmed.pmids_dict(pmc_ids)
        pmc_to_pmid = {
            v.upper(): str(k)
            for k, v in pmc_res.get('pmc', {}).items()
            if v
        }
        for pub_id, pmc_id in pub_to_pmc.items():
            pub_meta[pub_id]['pubmed_id'] = pmc_to_pmid.get(pmc_id)

    # Resolve DOIs in a separate batch call via pubmed.pmids_dict()
    unresolved_dois: dict[int, str] = {}
    if pub_to_doi:
        dois = list(set(pub_to_doi.values()))
        doi_res = pubmed.pmids_dict(dois)
        doi_to_pmid = {
            v.lower(): str(k)
            for k, v in doi_res.get('doi', {}).items()
            if v
        }
        for pub_id, doi in pub_to_doi.items():
            pmid = doi_to_pmid.get(doi.lower())
            if pmid:
                pub_meta[pub_id]['pubmed_id'] = pmid
            else:
                unresolved_dois[pub_id] = doi

    # 4. Resolve remaining DOIs via NCBI E-utilities search
    for pub_id, doi in unresolved_dois.items():
        search_url = urls.urls['pubmed-eutils']['esearch'] % urllib.parse.quote(doi)
        res = _fetch_json_from_url(search_url)
        idlist = res.get('esearchresult', {}).get('idlist', [])
        pub_meta[pub_id]['pubmed_id'] = str(idlist[0]) if idlist else None
        time.sleep(0.35)

    return pub_meta


def disbiome_experiments() -> list[DisbiomeExperiment]:
    """
    Download and parse all host-microbiome interaction experiments from Disbiome.

    Joins experiment records with publication, organism, and host metadata,
    strips string fields, converts numeric values to float, and returns records
    deterministically sorted by `experiment_id`.

    Returns:
        List of `DisbiomeExperiment` records sorted by `experiment_id`.
    """
    _log('Starting Disbiome experiments data retrieval...')

    organisms_map = get_disbiome_organisms()
    hosts_map = get_disbiome_hosts()
    publications_map = get_disbiome_publications()

    data = _fetch_json_from_url(urls.urls['disbiome']['experiment'])
    if not data:
        return []

    experiments: list[DisbiomeExperiment] = []

    for item in data:
        try:
            pub_info = publications_map.get(item.get('publication_id'), {})
            host_info = hosts_map.get(item.get('host_id'), {})

            exp = DisbiomeExperiment(
                experiment_id=item.get('experiment_id'),
                disease_id=item.get('disease_id'),
                organism_id=item.get('organism_id'),
                location_id=item.get('location_id'),
                host_id=item.get('host_id'),
                publication_id=item.get('publication_id'),
                methodological_detail_id=item.get('methodological_detail_id'),
                organism_name=_clean_str(item.get('organism_name')),
                organism_scientific_name=organisms_map.get(item.get('organism_id')),
                organism_ncbi_id=item.get('organism_ncbi_id'),
                disease_name=_clean_str(item.get('disease_name')),
                meddra_id=item.get('meddra_id'),
                meddra_level=_clean_str(item.get('meddra_level')),
                qualitative_outcome=_clean_str(item.get('qualitative_outcome')),
                subject_value=_to_float(item.get('subject_value')),
                control_value=_to_float(item.get('control_value')),
                ratio=_to_float(item.get('ratio')),
                response_name=_clean_str(item.get('response_name')),
                response_unit=_clean_str(item.get('response_unit')),
                method_name=_clean_str(item.get('method_name')),
                sample_name=_clean_str(item.get('sample_name')),
                control_name=_clean_str(item.get('control_name')),
                host_type=_clean_str(item.get('host_type')),
                host_n_total=host_info.get('host_n_total'),
                host_country=host_info.get('host_country'),
                location_name=_clean_str(item.get('location_name')),
                location_level=_clean_str(item.get('location_level')),
                pubmed_id=pub_info.get('pubmed_id'),
                doi=pub_info.get('doi'),
                **{
                    field: pub_info.get(field)
                    for field in _REPORTING_QUALITY_FIELDS
                },
            )
            experiments.append(exp)
        except Exception as e:
            _log(f'Error parsing item: {e}')

    experiments.sort(key=lambda x: x.experiment_id or 0)
    _log(f'Successfully loaded {len(experiments)} Disbiome experiments.')
    return experiments