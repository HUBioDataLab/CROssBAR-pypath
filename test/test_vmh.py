"""
Offline tests of the parsing and normalisation helpers of the VMH input
module; the functions retrieving the data need the VMH API.
"""

import pypath.inputs.vmh as vmh


def test_parse_formula():

    items = list(vmh._parse_formula(
        'TEST',
        '2 h[c] + 0.0030965 ala_L[c]  <=> 1.5e-3 h2o[e] + 10fthf5glu[m] ',
    ))

    assert [(i.metabolite, i.compartment, i.stoichiometry, i.role) for i in items] == [
        ('h', 'c', 2.0, 'substrate'),
        ('ala_L', 'c', 0.0030965, 'substrate'),
        ('h2o', 'e', 0.0015, 'product'),
        ('10fthf5glu', 'm', 1.0, 'product'),
    ]


def test_parse_formula_exchange():

    items = list(vmh._parse_formula('EX_glc_D(e)', 'glc_D[e] <=> '))

    assert len(items) == 1
    assert items[0].role == 'substrate'


def test_gpr_genes():

    assert vmh._gpr_genes('(HK1 and HK2) or GCK or HK1') == ['HK1', 'HK2', 'GCK']


def test_biomarker_direction():

    assert vmh._biomarker_direction((3, 3, 0.5, 0, None)) == 'increased'
    assert vmh._biomarker_direction((-1, -0.5, 0, 0, 0)) == 'decreased'
    assert vmh._biomarker_direction((1, -1, 0, 0, 0)) == 'variable'
    assert vmh._biomarker_direction((0, 0, 0, None, 0)) is None


def test_identifiers():

    assert vmh._hmdb('HMDB00159') == 'HMDB0000159'
    assert vmh._hmdb('HMDB0304632') == 'HMDB0304632'
    assert vmh._chebi('4167') == 'CHEBI:4167'
    assert vmh._chebi('CHEBI:4167') == 'CHEBI:4167'
    assert vmh._omim('https://www.omim.org/entry/261600') == '261600'
    assert vmh._ec_numbers('2.7.1.1, 2.7.1.2') == ('2.7.1.1', '2.7.1.2')
    assert vmh._str('  ') is None
    assert vmh._bool('true') is True
    assert vmh._bool(0) is False
