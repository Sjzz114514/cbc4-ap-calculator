"""Open-Source Research Implementation of First-24-Hour CBC4 and Joint Score + CBC4 Equations
for Adult Acute Pancreatitis (MIMIC-IV Full-Development Fixed Parameters).

IMPORTANT NOTICE:
- Provided strictly for academic reproduction, external benchmarking, and methodological research.
- Unupdated MIMIC-IV probabilities exhibit calibration drift across external hospitals. Before
  evaluating absolute risk in another hospital, fit 2-parameter local logistic updating:
      logit(p_local) = b0 + b1 * lp_fixed
- Not a certified medical device and not intended for standalone clinical decision making.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent

STANDALONE_PARAMETERS: dict[str, Any] = {
  "d14_adverse_course": {
    "endpoint": "d14_adverse_course",
    "endpoint_label": "Day-14 adverse hospital course",
    "legacy_alias": "adverse14",
    "model_family": "3-knot RCS ridge logistic",
    "template": "RCS",
    "n_train": 4195,
    "event_train": 831,
    "intercept": -1.6312265791042821,
    "raw_fields": {
      "WBC": {
        "unit": "10^9/L",
        "median": 9.0,
        "knots": [
          4.6,
          9.0,
          18.2
        ]
      },
      "RBC": {
        "unit": "10^12/L",
        "median": 3.89,
        "knots": [
          2.9880000000000004,
          3.89,
          4.73
        ]
      },
      "PLT": {
        "unit": "10^9/L",
        "median": 209.0,
        "knots": [
          107.70000000000005,
          209.0,
          358.0
        ]
      },
      "RDW": {
        "unit": "%",
        "median": 14.0,
        "knots": [
          12.6,
          14.0,
          17.2
        ]
      }
    },
    "terms": [
      {
        "term": "WBC",
        "center": 10.44083432657926,
        "scale": 6.244693290942292,
        "beta": 1.2397826778071832
      },
      {
        "term": "RBC",
        "center": 3.880972586412396,
        "scale": 0.7037602107893082,
        "beta": -0.739523655677785
      },
      {
        "term": "PLT",
        "center": 225.83146603098928,
        "scale": 113.14186970757484,
        "beta": -0.9038804906660324
      },
      {
        "term": "RDW",
        "center": 14.509606674612634,
        "scale": 2.0769214204331132,
        "beta": 0.7369915237241258
      },
      {
        "term": "WBC_RCS",
        "center": 2.3719141756284436,
        "scale": 4.535910052929413,
        "beta": -0.6895032934860658
      },
      {
        "term": "RBC_RCS",
        "center": 0.49221139854810214,
        "scale": 0.6288961818866826,
        "beta": 0.5639174853474302
      },
      {
        "term": "PLT_RCS",
        "center": 56.50788119075966,
        "scale": 98.37158778907744,
        "beta": 0.7722015532474094
      },
      {
        "term": "RDW_RCS",
        "center": 0.7364586267070127,
        "scale": 1.4053311081334452,
        "beta": -0.36217849945573743
      }
    ]
  },
  "d28_mortality": {
    "endpoint": "d28_mortality",
    "endpoint_label": "28-day all-cause mortality",
    "legacy_alias": "death28_allcause",
    "model_family": "3-knot RCS ridge logistic",
    "template": "RCS",
    "n_train": 4256,
    "event_train": 180,
    "intercept": -3.876652990443233,
    "raw_fields": {
      "WBC": {
        "unit": "10^9/L",
        "median": 9.0,
        "knots": [
          4.6,
          9.0,
          18.180000000000017
        ]
      },
      "RBC": {
        "unit": "10^12/L",
        "median": 3.9,
        "knots": [
          2.99,
          3.9,
          4.73
        ]
      },
      "PLT": {
        "unit": "10^9/L",
        "median": 209.0,
        "knots": [
          108.0,
          209.0,
          358.0
        ]
      },
      "RDW": {
        "unit": "%",
        "median": 14.0,
        "knots": [
          12.6,
          14.0,
          17.2
        ]
      }
    },
    "terms": [
      {
        "term": "WBC",
        "center": 10.418209586466165,
        "scale": 6.213754653058354,
        "beta": 1.668203152269694
      },
      {
        "term": "RBC",
        "center": 3.884936560150376,
        "scale": 0.7026328344951749,
        "beta": -0.496528513940142
      },
      {
        "term": "PLT",
        "center": 226.06156015037595,
        "scale": 113.01651256610037,
        "beta": -1.1056677399651234
      },
      {
        "term": "RDW",
        "center": 14.494149436090225,
        "scale": 2.0709867159566366,
        "beta": 1.8531648758903714
      },
      {
        "term": "WBC_RCS",
        "center": 2.356621329169182,
        "scale": 4.517453285562535,
        "beta": -1.0639969071598308
      },
      {
        "term": "RBC_RCS",
        "center": 0.49636631757570926,
        "scale": 0.6337630915155398,
        "beta": 0.44390714663948105
      },
      {
        "term": "PLT_RCS",
        "center": 56.43354474256951,
        "scale": 98.08486579538638,
        "beta": 0.8628882510996829
      },
      {
        "term": "RDW_RCS",
        "center": 0.7288039834733487,
        "scale": 1.3977205487580435,
        "beta": -1.1530121533863353
      }
    ]
  },
  "inhospital_mortality": {
    "endpoint": "inhospital_mortality",
    "endpoint_label": "In-hospital mortality",
    "legacy_alias": "hospital_death",
    "model_family": "3-knot RCS ridge logistic",
    "template": "RCS",
    "n_train": 4256,
    "event_train": 183,
    "intercept": -3.7258136518305096,
    "raw_fields": {
      "WBC": {
        "unit": "10^9/L",
        "median": 9.0,
        "knots": [
          4.6,
          9.0,
          18.180000000000017
        ]
      },
      "RBC": {
        "unit": "10^12/L",
        "median": 3.9,
        "knots": [
          2.99,
          3.9,
          4.73
        ]
      },
      "PLT": {
        "unit": "10^9/L",
        "median": 209.0,
        "knots": [
          108.0,
          209.0,
          358.0
        ]
      },
      "RDW": {
        "unit": "%",
        "median": 14.0,
        "knots": [
          12.6,
          14.0,
          17.2
        ]
      }
    },
    "terms": [
      {
        "term": "WBC",
        "center": 10.418209586466165,
        "scale": 6.213754653058354,
        "beta": 1.0873207474308144
      },
      {
        "term": "RBC",
        "center": 3.884936560150376,
        "scale": 0.7026328344951749,
        "beta": -0.5401091531150795
      },
      {
        "term": "PLT",
        "center": 226.06156015037595,
        "scale": 113.01651256610037,
        "beta": -0.9339368362658639
      },
      {
        "term": "RDW",
        "center": 14.494149436090225,
        "scale": 2.0709867159566366,
        "beta": 1.4418606616364105
      },
      {
        "term": "WBC_RCS",
        "center": 2.356621329169182,
        "scale": 4.517453285562535,
        "beta": -0.5748918885925756
      },
      {
        "term": "RBC_RCS",
        "center": 0.49636631757570926,
        "scale": 0.6337630915155398,
        "beta": 0.47751483101261716
      },
      {
        "term": "PLT_RCS",
        "center": 56.43354474256951,
        "scale": 98.08486579538638,
        "beta": 0.7312251674964578
      },
      {
        "term": "RDW_RCS",
        "center": 0.7288039834733487,
        "scale": 1.3977205487580435,
        "beta": -0.7996734010572958
      }
    ]
  },
  "organ_deterioration_d1_7": {
    "endpoint": "organ_deterioration_d1_7",
    "endpoint_label": "Days 1\u20137 new-onset organ deterioration composite",
    "legacy_alias": "organ_composite",
    "model_family": "linear ridge logistic",
    "template": "linear",
    "n_train": 3580,
    "event_train": 144,
    "intercept": -3.3405459466223446,
    "raw_fields": {
      "WBC": {
        "unit": "10^9/L",
        "median": 8.7,
        "knots": [
          4.5,
          8.7,
          17.0
        ]
      },
      "RBC": {
        "unit": "10^12/L",
        "median": 3.93,
        "knots": [
          3.0840000000000005,
          3.93,
          4.72
        ]
      },
      "PLT": {
        "unit": "10^9/L",
        "median": 215.0,
        "knots": [
          113.0,
          215.0,
          359.0
        ]
      },
      "RDW": {
        "unit": "%",
        "median": 13.8,
        "knots": [
          12.5,
          13.8,
          16.9
        ]
      }
    },
    "terms": [
      {
        "term": "WBC",
        "center": 9.896983240223463,
        "scale": 5.579344072974466,
        "beta": 0.37053116336557407
      },
      {
        "term": "RBC",
        "center": 3.9256871508379887,
        "scale": 0.6641618420270253,
        "beta": -0.1941517892380723
      },
      {
        "term": "PLT",
        "center": 230.75111731843575,
        "scale": 111.07740675784473,
        "beta": -0.023303679769476532
      },
      {
        "term": "RDW",
        "center": 14.324078212290503,
        "scale": 1.9112153887093055,
        "beta": 0.3270919152481171
      }
    ]
  }
}

ENDPOINT_ALIASES = {
    "d14_adverse_course": "d14_adverse_course",
    "adverse14": "d14_adverse_course",
    "d28_mortality": "d28_mortality",
    "death28_allcause": "d28_mortality",
    "inhospital_mortality": "inhospital_mortality",
    "hospital_death": "inhospital_mortality",
    "organ_deterioration_d1_7": "organ_deterioration_d1_7",
    "organ_composite": "organ_deterioration_d1_7",
}

# Broad physiological plausibility limits (prevents silent calculation on negative/unit-mismatched inputs)
VALID_BOUNDS = {
    "WBC": (0.0, 300.0, True),     # inclusive lower bound >= 0
    "RBC": (0.0, 10.0, False),     # strictly > 0
    "PLT": (0.0, 2500.0, True),    # inclusive >= 0
    "RDW": (5.0, 50.0, True),      # %
}


def _is_bool_like(value: Any) -> bool:
    """Reject Python bool and NumPy bool_ scalars (which otherwise coerce silently to 0/1)."""
    if isinstance(value, bool):
        return True
    dtype = getattr(value, "dtype", None)
    return getattr(dtype, "kind", None) == "b"


def _coerce_cbc_value(name: str, value: Any, median: float) -> tuple[float, bool]:
    """Convert any scalar (including numpy floats) safely; impute None/NaN; reject bool, inf, and invalid values."""
    if value is None:
        return float(median), True
    if _is_bool_like(value):
        raise ValueError(f"Invalid boolean input for {name}: {value!r}")
    try:
        x = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"Invalid non-numeric input for {name}: {value!r}") from exc
    if math.isnan(x):
        return float(median), True
    if not math.isfinite(x):
        raise ValueError(f"Non-finite input for {name}: {value!r}")
    lo, hi, inclusive_lo = VALID_BOUNDS[name]
    if (x < lo if inclusive_lo else x <= lo) or x > hi:
        raise ValueError(
            f"{name}={x} is outside physiologically plausible bounds ({lo} to {hi}). "
            "Check units (WBC x10^9/L, RBC x10^12/L, PLT x10^9/L, RDW-CV %)."
        )
    return x, False


def _rcs3_basis(x: float, a: float, b: float, c: float) -> float:
    da = max(x - a, 0.0)
    db = max(x - b, 0.0)
    dc = max(x - c, 0.0)
    return (da**3 - ((c - a) / (c - b)) * (db**3) + ((b - a) / (c - b)) * (dc**3)) / ((c - a) ** 2)


def _expit(eta: float) -> float:
    if not math.isfinite(eta):
        raise ValueError(f"Non-finite linear predictor: {eta!r}")
    eta_c = max(-25.0, min(25.0, eta))
    return 1.0 / (1.0 + math.exp(-eta_c))


def _evaluate_model_spec(
    spec: dict[str, Any],
    wbc: Any,
    rbc: Any,
    plt: Any,
    rdw: Any,
    score: Any = None,
    local_b0: float = 0.0,
    local_b1: float = 1.0,
) -> dict[str, Any]:
    for pname, pval in (("local_b0", local_b0), ("local_b1", local_b1)):
        if _is_bool_like(pval):
            raise ValueError(f"Invalid boolean recalibration parameter {pname}: {pval!r}")
        pv = float(pval)
        if not math.isfinite(pv):
            raise ValueError(f"Non-finite recalibration parameter {pname}: {pval!r}")

    raw_in = {"WBC": wbc, "RBC": rbc, "PLT": plt, "RDW": rdw}
    vals: dict[str, float] = {}
    imputed: list[str] = []

    if "SCORE" in spec["raw_fields"]:
        smeta = spec["raw_fields"]["SCORE"]
        if score is None:
            raise ValueError(f"Bedside score ({smeta['name']}) is required for joint model evaluation.")
        if _is_bool_like(score):
            raise ValueError(f"Invalid boolean score input: {score!r}")
        try:
            sx = float(score)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid non-numeric score input: {score!r}") from exc
        lo_s, hi_s = smeta["valid_range"]
        if not math.isfinite(sx) or not sx.is_integer():
            raise ValueError(f"{smeta['name']}={score!r} must be an integer within [{lo_s}, {hi_s}].")
        if sx < lo_s or sx > hi_s:
            raise ValueError(f"{smeta['name']}={int(sx)} outside valid range [{lo_s}, {hi_s}].")
        vals["SCORE"] = sx

    for k in ("WBC", "RBC", "PLT", "RDW"):
        meta = spec["raw_fields"][k]
        x, was_imp = _coerce_cbc_value(k, raw_in[k], meta["median"])
        if was_imp:
            imputed.append(k)
        vals[k] = x
        if spec["template"] == "RCS" and meta.get("knots") is not None:
            a, b, c = meta["knots"]
            vals[f"{k}_RCS"] = _rcs3_basis(x, a, b, c)

    eta_fixed = float(spec["intercept"])
    for t in spec["terms"]:
        z = (vals[t["term"]] - float(t["center"])) / float(t["scale"])
        eta_fixed += float(t["beta"]) * z

    p_fixed = _expit(eta_fixed)
    eta_local = float(local_b0) + float(local_b1) * eta_fixed
    p_local = _expit(eta_local)
    return {
        "endpoint": spec["endpoint"],
        "score_name": spec.get("score_name"),
        "imputed_fields": imputed,
        "lp_fixed": eta_fixed,
        "prob_fixed": p_fixed,
        "lp_local": eta_local,
        "prob_local": p_local,
        # Backward-compatible keys
        "lp_frozen": eta_fixed,
        "prob_frozen": p_fixed,
    }


def predict_cbc4(
    wbc: Any,
    rbc: Any,
    plt: Any,
    rdw: Any,
    endpoint: str = "d14_adverse_course",
    local_b0: float = 0.0,
    local_b1: float = 1.0,
) -> dict[str, Any]:
    """Compute standalone CBC4 linear predictor and (optionally updated) risk.

    Units: wbc (x10^9/L), rbc (x10^12/L), plt (x10^9/L), rdw (%).
    """
    if endpoint not in ENDPOINT_ALIASES:
        raise ValueError(f"Unknown endpoint {endpoint!r}. Valid: {sorted(ENDPOINT_ALIASES)}")
    spec = STANDALONE_PARAMETERS[ENDPOINT_ALIASES[endpoint]]
    return _evaluate_model_spec(spec, wbc, rbc, plt, rdw, local_b0=local_b0, local_b1=local_b1)


def load_joint_parameters(json_path: str | Path | None = None) -> dict[str, Any]:
    """Load full-development joint Score + CBC4 parameters from cbc4_joint_model_parameters.json."""
    path = Path(json_path) if json_path is not None else (HERE / "cbc4_joint_model_parameters.json")
    return json.loads(path.read_text(encoding="utf-8"))


def predict_joint_cbc4(
    score: Any,
    wbc: Any,
    rbc: Any,
    plt: Any,
    rdw: Any,
    model_key: str = "d14_adverse_course__BISAP5",
    local_b0: float = 0.0,
    local_b1: float = 1.0,
    joint_parameters: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compute joint Score + CBC4 linear predictor and (optionally updated) risk."""
    params = joint_parameters if joint_parameters is not None else load_joint_parameters()
    if model_key not in params:
        raise ValueError(f"Unknown joint model_key {model_key!r}. Valid: {sorted(params)}")
    return _evaluate_model_spec(params[model_key], wbc, rbc, plt, rdw, score=score, local_b0=local_b0, local_b1=local_b1)


def _run_self_test() -> None:
    ref_standalone = [
        [
                "d14_adverse_course",
                {
                        "wbc": 9.0,
                        "rbc": 3.89,
                        "plt": 209.0,
                        "rdw": 14.0
                },
                -2.0640473026805046,
                0.11264065642166843
        ],
        [
                "d14_adverse_course",
                {
                        "wbc": 16.0,
                        "rbc": 3.1,
                        "plt": 110.0,
                        "rdw": 17.5
                },
                0.46216703111525137,
                0.6135281300835113
        ],
        [
                "d28_mortality",
                {
                        "wbc": 9.0,
                        "rbc": 3.9,
                        "plt": 209.0,
                        "rdw": 14.0
                },
                -4.127584529735751,
                0.01586598566652775
        ],
        [
                "inhospital_mortality",
                {
                        "wbc": 9.0,
                        "rbc": 3.9,
                        "plt": 209.0,
                        "rdw": 14.0
                },
                -4.088981635381667,
                0.016480142850115485
        ],
        [
                "organ_deterioration_d1_7",
                {
                        "wbc": 9.0,
                        "rbc": 3.9,
                        "plt": 209.0,
                        "rdw": 14.0
                },
                -3.443507229921606,
                0.030963078661834825
        ]
]
    ref_joint = [
        [
                "d14_adverse_course__BISAP5",
                {
                        "score": 2,
                        "wbc": 14.0,
                        "rbc": 3.4,
                        "plt": 130.0,
                        "rdw": 16.5
                },
                -0.3165296763229448,
                0.4215217243566091
        ],
        [
                "d14_adverse_course__BISAP4",
                {
                        "score": 2,
                        "wbc": 14.0,
                        "rbc": 3.4,
                        "plt": 130.0,
                        "rdw": 16.5
                },
                -0.17095905813251583,
                0.4573640283784761
        ],
        [
                "d28_mortality__BISAP5",
                {
                        "score": 2,
                        "wbc": 14.0,
                        "rbc": 3.4,
                        "plt": 130.0,
                        "rdw": 16.5
                },
                -2.0267978063898373,
                0.11641791063338858
        ],
        [
                "inhospital_mortality__SIRS_RR",
                {
                        "score": 2,
                        "wbc": 14.0,
                        "rbc": 3.4,
                        "plt": 130.0,
                        "rdw": 16.5
                },
                -2.051585962564176,
                0.11389222665157744
        ],
        [
                "organ_deterioration_d1_7__BISAP5",
                {
                        "score": 2,
                        "wbc": 14.0,
                        "rbc": 3.4,
                        "plt": 130.0,
                        "rdw": 16.5
                },
                -2.27769826971031,
                0.09298690004246185
        ]
]

    print("Running deterministic standalone & joint reference verification...")
    for ep, inp, exp_lp, exp_p in ref_standalone:
        out = predict_cbc4(inp["wbc"], inp["rbc"], inp["plt"], inp["rdw"], endpoint=ep)
        assert abs(out["lp_fixed"] - exp_lp) < 1e-12 and abs(out["prob_fixed"] - exp_p) < 1e-12
        print(f"  [PASS] standalone {ep:26s} | LP={out['lp_fixed']:+.6f} | risk={out['prob_fixed']*100:6.2f}%")

    jparams = load_joint_parameters()
    for jk, inp, exp_lp, exp_p in ref_joint:
        out = predict_joint_cbc4(inp["score"], inp["wbc"], inp["rbc"], inp["plt"], inp["rdw"], model_key=jk, joint_parameters=jparams)
        assert abs(out["lp_fixed"] - exp_lp) < 1e-12 and abs(out["prob_fixed"] - exp_p) < 1e-12
        print(f"  [PASS] joint      {jk:34s} | LP={out['lp_fixed']:+.6f} | risk={out['prob_fixed']*100:6.2f}%")

    # Edge-case regression tests: float('nan'), inf, negative inputs, non-integer/out-of-range scores
    # Extreme real cohort values (MIMIC-IV PLT=1503.0; CareVue WBC=229.0) must pass cleanly
    ext_ok = predict_cbc4(229.0, 3.9, 1503.0, 14.0, endpoint="d14_adverse_course")
    assert math.isfinite(ext_ok["prob_fixed"])
    nan_out = predict_cbc4(float("nan"), 3.9, 209.0, 14.0, endpoint="d14_adverse_course")
    assert nan_out["imputed_fields"] == ["WBC"] and math.isfinite(nan_out["prob_fixed"])
    for bad_call in [
        lambda: predict_cbc4(math.inf, 3.9, 209.0, 14.0),
        lambda: predict_cbc4(-1.0, 3.9, 209.0, 14.0),
        lambda: predict_cbc4(301.0, 3.9, 209.0, 14.0),
        lambda: predict_cbc4(9.0, 3.9, 2501.0, 14.0),
        lambda: predict_cbc4(9.0, 0.0, 209.0, 14.0),
        lambda: predict_cbc4(9.0, 3.9, 209.0, 2.0),
        lambda: predict_joint_cbc4(1.5, 9.0, 3.9, 209.0, 14.0, model_key="d14_adverse_course__BISAP5", joint_parameters=jparams),
        lambda: predict_joint_cbc4(6, 9.0, 3.9, 209.0, 14.0, model_key="d14_adverse_course__BISAP5", joint_parameters=jparams),
        lambda: predict_joint_cbc4(True, 9.0, 3.9, 209.0, 14.0, model_key="d14_adverse_course__BISAP5", joint_parameters=jparams),
    ]:
        try:
            bad_call()
            raise AssertionError("Expected ValueError for invalid input")
        except ValueError:
            pass
    print("  [PASS] NaN imputation, integer score validation, and non-finite/out-of-bounds guards verified.")


if __name__ == "__main__":
    _run_self_test()
