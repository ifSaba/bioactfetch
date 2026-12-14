from bioactfetch.standardize import standardize_smiles


def test_salt_and_free_base_share_key():
    free = standardize_smiles("CCN")
    salt = standardize_smiles("CCN.Cl")
    assert free.inchikey == salt.inchikey
    assert "fragments_removed" in salt.note


def test_tfa_salt_removed():
    r = standardize_smiles("NC(CC(=O)N1CCCC1)Cc1ccccc1.OC(=O)C(F)(F)F")
    assert "F" not in r.smiles


def test_carboxylate_neutralised():
    r = standardize_smiles("CC(=O)[O-].[Na+]")
    assert r.smiles == "CC(=O)O"
    assert "neutralised" in r.note


def test_parse_failure_is_reported():
    r = standardize_smiles("C1CC(")
    assert r.inchikey is None and r.note == "parse_failed"
    assert standardize_smiles("").note == "no_structure"


def test_solvate_keeps_the_drug_component():
    r = standardize_smiles("CCO.O=C(Nc1ccccc1C(=O)O)c1ccccc1")
    assert "mixture" not in r.note and r.inchikey is not None
    assert "CCO" not in r.smiles


def test_two_drug_sized_components_are_a_mixture():
    r = standardize_smiles("O=C(Nc1ccccc1C(=O)O)c1ccccc1.CC(=O)Oc1ccccc1C(=O)O")
    assert "mixture" in r.note
    assert r.inchikey is None and not r.ok
