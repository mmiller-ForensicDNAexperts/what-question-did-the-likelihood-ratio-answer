#!/usr/bin/env python3
"""
Compare selected calculated outputs with printed manuscript values.

Run verify_scope.py first, then:
    python check_printed.py

These are transcription/rounding checks, not a second
independent implementation of the mathematical models.
"""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "outputs" / "results.json"

if not RESULTS.exists():
    raise SystemExit("No results.json found. Run verify_scope.py first.")

r = json.loads(RESULTS.read_text(encoding="utf-8"))
b = r["binary"]
checks = []


def check(label, actual, printed, places=None, sig=None):
    if places is not None:
        tolerance = .500001 * 10**(-places)
    elif sig is not None:
        tolerance = .500001 * 10**(
            math.floor(math.log10(abs(printed))) - sig + 1
        )
    else:
        tolerance = 1e-12

    passed = abs(actual-printed) <= tolerance
    checks.append({
        "claim": label,
        "calculated": actual,
        "printed": printed,
        "tolerance": tolerance,
        "pass": passed,
    })
    assert passed, (label, actual, printed, tolerance)


expected_profiles = {
    "Joint": 1.01e34,
    "Sub-U": 5.65e11,
    "Sub-HS": 2.08e8,
    "Sub-HB": 7.51e5,
    "Sub-C": 1.,
    "Add-U": 5.65e11,
    "Add-HB": 7.51e5,
    "Add-C": 1.,
    "2P-U": 3.24e17,
    "2P-K": 7.10e33,
    "2P-B": 5.58e6,
}

for key, value in expected_profiles.items():
    check("profile " + key, b["profiles"][key], value, sig=3)

expected_s6 = [
    [.9742, 86.98, 3.998, 1.971, 1.339, 6.547, 13.29, 1., 3.998],
    [.3830, 34.20, 3.545, 1.622, 1.136, 4.361, 7.841, 1., 3.545],
    [.0198, 1.769, 1.350, 1.546, 1.347, 1.257, 1.407, 1., 1.350],
    [.1143, 10.20, 2.848, 1.964, 1.446, 2.268, 4.499, 1., 2.848],
]

keys = [
    "posterior_V", "Sub-U-ph", "Sub-C-ph", "Add-C-ph",
    "Add-C-ph-restricted", "pattern_U", "height_factor_U",
    "pattern_C", "height_factor_C",
]

for case, expected in zip(r["continuous"], expected_s6):
    places = [
        4, 2 if expected[1] > 10 else 3, 3, 3, 3, 3,
        2 if expected[6] > 10 else 3, 3, 3,
    ]
    actual = {**case, **case["quadrature"][-1]}

    for key, value, digits in zip(keys, expected, places):
        check(case["case"] + " " + key, actual[key], value, places=digits)

    assert math.isclose(case["pattern_C"], 1., abs_tol=1e-13)

    for key in ["Add-C-ph", "Add-C-ph-restricted"]:
        values = [q[key] for q in case["quadrature"]]
        assert max(values)-min(values) < 5e-7, (case["case"], key, values)

for name, expected, places in [
    ("child_present", [.7128, 63.64, 3.811, 6.55, 9.72], [4, 2, 3, 2, 2]),
    ("low_level", [.0011, .098, 2.80, 6.55, .015], [4, 3, 2, 2, 3]),
]:
    case = next(c for c in r["continuous"] if c["case"] == name)["panel_C"]

    for key, value, digits in zip(
        ["posterior_V", "Sub-U-ph", "Sub-C-ph", "pattern_U", "height_factor_U"],
        expected,
        places,
    ):
        check("Panel C " + name + " " + key, case[key], value, places=digits)

check("sum s", b["s_sum"], 11.185, places=3)
check("product s", b["s_product"], 1.331e-6, sig=4)
check("CPI", b["CPI"], 1.771e-12, sig=4)
check("reciprocal CPI", 1/b["CPI"], 5.647e11, sig=4)

assert b["masking"]["central_interval"] == [7, 16]
assert b["unmasked_HB_above_U_count"] == 13

(ROOT/"outputs"/"printed_checks.json").write_text(
    json.dumps(checks, indent=2) + "\n",
    encoding="utf-8",
)

print(f"{len(checks)} numerical transcription/rounding checks passed.")
print("Quadrature convergence checks passed.")
print("Sub-C detection-pattern identity checked.")
print("Figure 1 is in the outputs folder.")
