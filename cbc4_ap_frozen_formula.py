"""Open-Source Research Implementation of Frozen First-24-Hour CBC4 Equations
for Adult Acute Pancreatitis (MIMIC-IV Full-Development Locked Parameters).

IMPORTANT DISCLAIMER:
- For academic reproduction and secondary research ONLY.
- Completely frozen probabilities do NOT generalize without miscalibration across external
  hospitals. Before any local hospital evaluation, perform 2-parameter local logistic
  recalibration: logit(p_local) = b0 + b1 * lp_frozen.
- Not a regulated medical device or stand-alone clinical decision rule.
"""
import math
import json
from pathlib import Path

FROZEN_FORMULAS = {
  "adverse14": {
    "model_key": "W62_adverse14_CBC4",
    "endpoint": "adverse14",
    "template": "RCS",
    "n_train": 4187,
    "event_train": 823,
    "intercept": -1.639441313878357,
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
          2.99,
          3.89,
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
        "center": 10.434845951755433,
        "scale": 6.241060020770588,
        "beta": 1.2241873904120364
      },
      {
        "term": "RBC",
        "center": 3.8808645808454743,
        "scale": 0.7028699687923607,
        "beta": -0.7423202454993181
      },
      {
        "term": "PLT",
        "center": 226.0026271793647,
        "scale": 113.14444478621414,
        "beta": -0.8921120370902728
      },
      {
        "term": "RDW",
        "center": 14.504227370432291,
        "scale": 2.0732476134022177,
        "beta": 0.7306747025098635
      },
      {
        "term": "WBC_RCS",
        "center": 2.3686231958690005,
        "scale": 4.531212725234322,
        "beta": -0.6757851267814736
      },
      {
        "term": "RBC_RCS",
        "center": 0.49044097916937973,
        "scale": 0.6275501701581868,
        "beta": 0.5614829764213989
      },
      {
        "term": "PLT_RCS",
        "center": 56.42934921168269,
        "scale": 98.23984050312589,
        "beta": 0.7658643963173861
      },
      {
        "term": "RDW_RCS",
        "center": 0.7327550925303049,
        "scale": 1.4024750099379037,
        "beta": -0.3632422916548067
      }
    ]
  },
  "death28_allcause": {
    "model_key": "W62_death28_allcause_CBC4",
    "endpoint": "death28_allcause",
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
  "hospital_death": {
    "model_key": "W62_hospital_death_CBC4",
    "endpoint": "hospital_death",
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
  "Ob_composite2": {
    "model_key": "W62_Ob_composite2_CBC4",
    "endpoint": "Ob_composite2",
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


def _rcs3_basis(x: float, a: float, b: float, c: float) -> float:
    da = max(x - a, 0.0)
    db = max(x - b, 0.0)
    dc = max(x - c, 0.0)
    return (da**3 - ((c - a) / (c - b)) * (db**3) + ((b - a) / (c - b)) * (dc**3)) / ((c - a) ** 2)


def _expit(eta: float) -> float:
    eta = max(-25.0, min(25.0, eta))
    return 1.0 / (1.0 + math.exp(-eta))


def predict_cbc4(
    wbc: float | None,
    rbc: float | None,
    plt: float | None,
    rdw: float | None,
    endpoint: str = "adverse14",
    local_b0: float = 0.0,
    local_b1: float = 1.0,
) -> dict:
    """Compute frozen MIMIC-IV analytical linear predictor and (optionally recalibrated) risk.

    Units:
        wbc: x10^9/L   | rbc: x10^12/L   | plt: x10^9/L   | rdw: %

    Note:
        Evaluates the exact analytical frozen linear predictor directly (equivalent to
        probability-clipped logit back-transformation across clinical input ranges).
        The companion browser UI restricts optional local (b0, b1) updating to the
        externally audited primary 'adverse14' endpoint; this helper accepts optional
        (local_b0, local_b1) overrides across endpoints for research sensitivity replay.
    """
    spec = FROZEN_FORMULAS[endpoint]
    raw_in = {"WBC": wbc, "RBC": rbc, "PLT": plt, "RDW": rdw}
    vals = {}
    for k, meta in spec["raw_fields"].items():
        v = raw_in[k]
        x = meta["median"] if (v is None or (isinstance(v, float) and math.isnan(v))) else float(v)
        vals[k] = x
        if spec["template"] == "RCS" and meta["knots"] is not None:
            a, b, c = meta["knots"]
            vals[f"{k}_RCS"] = _rcs3_basis(x, a, b, c)

    eta_frozen = spec["intercept"]
    for t in spec["terms"]:
        z = (vals[t["term"]] - t["center"]) / t["scale"]
        eta_frozen += t["beta"] * z

    p_frozen = _expit(eta_frozen)
    eta_local = local_b0 + local_b1 * eta_frozen
    p_local = _expit(eta_local)
    return {
        "endpoint": endpoint,
        "lp_frozen": eta_frozen,
        "prob_frozen": p_frozen,
        "lp_local": eta_local,
        "prob_local": p_local,
    }


if __name__ == "__main__":
    print("Self-test at MIMIC-IV median admission CBC4 (WBC=9.0, RBC=3.90, PLT=209, RDW=14.0):")
    for ep in ("adverse14", "death28_allcause", "hospital_death", "Ob_composite2"):
        out = predict_cbc4(9.0, 3.90, 209.0, 14.0, endpoint=ep)
        print(f"  {ep:18s} | LP={out['lp_frozen']:+.4f} | Frozen risk={out['prob_frozen']*100:5.2f}%")
