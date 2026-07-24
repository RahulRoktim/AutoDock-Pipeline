"""
druglikeness.py

Drug-likeness / lead-likeness rule sets, as pure functions of a descriptor
dict. No RDKit dependency, fully deterministic and unit-testable; the RDKit
descriptor computation lives in ``admet_filter.py``.

Each rule returns ``{"pass": bool, "violations": int, "detail": [...]}`` so a
report can show not just pass/fail but which specific criterion failed.

Required descriptor keys (floats/ints):
    mw, logp, hbd, hba, tpsa, rotatable_bonds, molar_refractivity,
    atom_count (total incl. H), num_rings, num_carbons, num_heteroatoms

References: Lipinski 2001; Veber 2002; Egan 2000; Ghose 1999; Muegge 2001;
Congreve 2003 (Rule of 3).
"""

from __future__ import annotations


def _violations(checks):
    """checks: list of (name, failed_bool). Returns (n_failed, failed_names)."""
    failed = [name for name, failed in checks if failed]
    return len(failed), failed


def lipinski(d):
    """Lipinski Rule of Five (oral bioavailability). <=1 violation passes."""
    checks = [
        ("MW>500", d["mw"] > 500),
        ("LogP>5", d["logp"] > 5),
        ("HBD>5", d["hbd"] > 5),
        ("HBA>10", d["hba"] > 10),
    ]
    n, names = _violations(checks)
    return {"pass": n <= 1, "violations": n, "detail": names}


def veber(d):
    """Veber (oral bioavailability): rotatable bonds <=10 and TPSA <=140."""
    checks = [
        ("RotB>10", d["rotatable_bonds"] > 10),
        ("TPSA>140", d["tpsa"] > 140),
    ]
    n, names = _violations(checks)
    return {"pass": n == 0, "violations": n, "detail": names}


def egan(d):
    """Egan egg (passive absorption): TPSA <=131.6 and LogP <=5.88."""
    checks = [
        ("TPSA>131.6", d["tpsa"] > 131.6),
        ("LogP>5.88", d["logp"] > 5.88),
    ]
    n, names = _violations(checks)
    return {"pass": n == 0, "violations": n, "detail": names}


def ghose(d):
    """Ghose drug-likeness ranges."""
    checks = [
        ("MW<160 or >480", not (160 <= d["mw"] <= 480)),
        ("LogP<-0.4 or >5.6", not (-0.4 <= d["logp"] <= 5.6)),
        ("MR<40 or >130", not (40 <= d["molar_refractivity"] <= 130)),
        ("atoms<20 or >70", not (20 <= d["atom_count"] <= 70)),
    ]
    n, names = _violations(checks)
    return {"pass": n == 0, "violations": n, "detail": names}


def muegge(d):
    """Muegge pharmacophore-based drug-likeness."""
    checks = [
        ("MW<200 or >600", not (200 <= d["mw"] <= 600)),
        ("LogP<-2 or >5", not (-2 <= d["logp"] <= 5)),
        ("TPSA>150", d["tpsa"] > 150),
        ("rings>7", d["num_rings"] > 7),
        ("carbons<=4", d["num_carbons"] <= 4),
        ("heteroatoms<=1", d["num_heteroatoms"] <= 1),
        ("RotB>15", d["rotatable_bonds"] > 15),
        ("HBA>10", d["hba"] > 10),
        ("HBD>5", d["hbd"] > 5),
    ]
    n, names = _violations(checks)
    return {"pass": n == 0, "violations": n, "detail": names}


def rule_of_three(d):
    """Astex Rule of 3 (fragment-likeness)."""
    checks = [
        ("MW>300", d["mw"] > 300),
        ("LogP>3", d["logp"] > 3),
        ("HBD>3", d["hbd"] > 3),
        ("HBA>3", d["hba"] > 3),
        ("RotB>3", d["rotatable_bonds"] > 3),
        ("TPSA>60", d["tpsa"] > 60),
    ]
    n, names = _violations(checks)
    return {"pass": n == 0, "violations": n, "detail": names}


RULES = {
    "lipinski": lipinski,
    "veber": veber,
    "egan": egan,
    "ghose": ghose,
    "muegge": muegge,
    "rule_of_three": rule_of_three,
}


def evaluate(descriptors, rule_names=None):
    """Run the requested rules over a descriptor dict.

    Returns {rule_name: {"pass","violations","detail"}, "rules_passed": int,
    "druglike": bool}. ``druglike`` is a conservative overall flag: passes
    Lipinski AND Veber (the two most-used oral-druglikeness rules).
    """
    if rule_names is None:
        rule_names = ["lipinski", "veber", "egan", "ghose", "muegge"]

    result = {}
    passed = 0
    for name in rule_names:
        rule = RULES.get(name)
        if rule is None:
            continue
        verdict = rule(descriptors)
        result[name] = verdict
        if verdict["pass"]:
            passed += 1

    result["rules_passed"] = passed
    result["rules_evaluated"] = len(
        [n for n in rule_names if n in RULES]
    )
    result["druglike"] = bool(
        result.get("lipinski", {}).get("pass")
        and result.get("veber", {}).get("pass")
    )
    return result
