"""Apply the descriptive screen symmetrically and decide whether E is justified."""
from .locked import CONFIG, FACTOR, require

LOW, HIGH = 100*(1/FACTOR-1), 100*(FACTOR-1)


def reverse(p):
    return 100*(1/(1+p/100)-1)


def screen(rows, swap):
    j = rows["Jt"]
    if j["splits"] < CONFIG["screen_min_splits"]:
        return False
    if j["hits"]*2 < j["attempts"] or j["base_stop" if swap else "first_stop"]:
        return False
    for name in ["Jt","V","X", *CONFIG["axis_order"]]:
        r = rows[name]
        if r["undefined"] or r["fits"] != j["splits"]:
            return False
        point, lo, hi = r["point"], r["lo"], r["hi"]
        if swap:
            point, lo, hi = reverse(point), reverse(hi), reverse(lo)
        if name in ("V","X"):
            if lo < LOW or hi > HIGH:
                return False
        elif name == "Jt":
            if point > -CONFIG["screen_threshold_pct"] or hi >= 0:
                return False
        elif point > CONFIG["screen_threshold_pct"]:
            return False
    return True
