#!/usr/bin/env python3
"""Consistency check of the counterterms of the double real (testRR).
"""
import argparse
import os
import re
import sys
from collections import OrderedDict

def sector_type(tag):
    """ijjk, ijkj or ijkl from the tag isec_jsec_c3p_d3p."""
    isec, jsec, c3p, d3p = [int(x) for x in tag.split("_")]
    if jsec == c3p and jsec != d3p:
        return "ijjk"
    if jsec != c3p and jsec == d3p:
        return "ijkj"
    return "ijkl"


def sector_k(tag):
    """The particle k of the sector: d3p for ijjk, c3p for ijkj and ijkl."""
    isec, jsec, c3p, d3p = [int(x) for x in tag.split("_")]
    return d3p if sector_type(tag) == "ijjk" else c3p


def piece_name(label, lead, stype, k):
    """Name of a piece in the relations. ct_log writes the label and the """
    if lead is None or stype == "ijjk" or lead != k:
        return label
    ops = label[1:].split("_")
    if "SC" not in ops:
        return label
    return "K" + "_".join("SCk" if op == "SC" else op for op in ops)


def operators(label):
    """ takes the limit """
    return frozenset(label[1:].split("_"))

def by_set(labels):
    d = {}
    for lab in labels:
        d.setdefault(operators(lab), []).append(lab)
    return d

def set_rule(target_of, strict=True):
    """Under the limit, the piece with operators t tends to the piece with
    operators target_of(t). strict: a missing target piece is a failure"""
    def relations(labels, flav=None):
        sets = by_set(labels)
        pairs = []
        for lab in labels:
            t = operators(lab)
            target = frozenset(target_of(t))
            if target == t:
                continue
            if target not in sets and not strict:
                continue
            for partner in sets.get(target, [None]):
                pairs.append((lab, partner))
        return pairs
    return relations


def coincide_rule(added, having):
    """Spurious limits: the pieces with operators t and t | added coincide,
    for the t that do not contain `added` and contain one of `having`
    (only the pairs with both pieces in the log)."""
    added = frozenset(added)
    def relations(labels, flav=None):
        sets = by_set(labels)
        pairs = []
        for lab in labels:
            t = operators(lab)
            if t & added or not t & set(having):
                continue
            for partner in sets.get(t | added, []):
                pairs.append((lab, partner))
        return pairs
    return relations

def pair_rule(table):
    """Explicit relations: table = [(A, B), ...], those with both pieces
    in the log."""
    def relations(labels, flav=None):
        have = set(labels)
        return [(a, b) for a, b in table if a in have and b in have]
    return relations


def only_if(cond, rule):
    def relations(labels, flav=None):
        return rule(labels, flav) if flav is None or cond(flav) else []
    return relations


def rules(*rs):
    """All the relations of several rules."""
    def relations(labels, flav=None):
        return [p for r in rs for p in r(labels, flav)]
    return relations


def gluon(leg):
    return lambda flav: flav[leg] == 21


IJJK = {
    # K1 soft limit of i
    "Si": set_rule(lambda t: t | {"S"}),
    # soft limit of the pair
    "Sij": set_rule(lambda t: t | {"SS"}),
    # collinear limit of ij: the SC piece becomes CC
    "Cij": set_rule(lambda t: t | ({"CC"} if "SC" in t else {"C"})),
    # soft-collinear limit of ijk: S where there is already a C
    "SCijk": set_rule(lambda t: t | ({"S"} if "C" in t else {"SC"})),
    # triple collinear limit
    "Cijk": set_rule(lambda t: t | {"CC"}),
    # spurious limits: pieces that coincide
    "Cir": pair_rule([
        ("KC", "KS_C"), ("KCC", "KS_CC"), ("KC_CC", "KS_C_CC"),
        ("KC_SS", "KS_C_SS"), ("KC_SS_CC", "KS_C_SS_CC"),
        ("KSC", "KS_SC"), ("KSC_CC", "KS_SC_CC"),
        ("KSS_CC", "KS_SS_CC"), ("KSS_SC", "KS_SS_SC"),
        ("KSS_SC_CC", "KS_SS_CC_SC")]),
    "Cjr": rules(
        # only for a gluon j: e.g. in 3_5_5_4 (j a quark) the C_ij pieces
        only_if(gluon("j"), pair_rule([
            ("KC", "KS_C"), ("KC_CC", "KS_C_CC"), ("KC_SS", "KS_C_SS"),
            ("KC_SS_CC", "KS_C_SS_CC")])),
        pair_rule([
            ("KSC", "KSS_SC"), ("KSC_CC", "KSS_SC_CC"), ("KS_CC", "KS_SS_CC")])),
    "Cijr": pair_rule([
        ("KCC", "KSS_CC"), ("KC_CC", "KC_SS_CC"), ("KSC", "KSS_SC"),
        ("KSC_CC", "KSS_SC_CC"), ("KS_CC", "KS_SS_CC"),
        ("KS_C_CC", "KS_C_SS_CC"), ("KS_SC", "KS_SS_SC"),
        ("KS_SC_CC", "KS_SS_CC_SC")]),
}

IJKJ = {
    # soft limit of i; with k already soft in SC_kij, i and k are both soft:
    # SC_kij -> SS_ik SC_kij (but C_ij SC_kij -> S_i C_ij SC_kij)
    "Si": set_rule(lambda t: t | ({"SS"} if "SCk" in t and "C" not in t else {"S"}),
                   strict=False),
    # collinear limit of ij:
    "Cij": set_rule(lambda t: t | ({"CC"} if "SC" in t else {"C"}), strict=False),
    # soft limit of the pair ik
    "Sik": set_rule(lambda t: t | {"SS"}, strict=False),
    # i soft, jk collinear:
    "SCijk": set_rule(lambda t: t | ({"S"} if "C" in t else {"SC"}), strict=False),
    # k soft, ij collinear: SC_kij
    # soft (S_i or SC_ijk), k soft makes it the double soft SS_ik
    "SCkij": set_rule(lambda t: t | ({"SCk"} if "C" in t or not t & {"S", "SC"} else {"SS"}),
                      strict=False),
    # triple collinear limit
    "Cijk": set_rule(lambda t: t | {"CC"}, strict=False),
    # spurious limits
    "Cir": coincide_rule({"S"}, {"C", "SC", "SCk", "CC"}),
    "Cikr": coincide_rule({"SS"}, {"SC", "SCk", "CC"}),
    # from --discover on 3_5_4_5; the first three are the ijjk Cjr ones
    "Ckr": pair_rule([
        ("KSC", "KSS_SC"), ("KSC_CC", "KSS_SC_CC"), ("KS_CC", "KS_SS_CC"),
        ("KC_CC", "KC_SCk_CC"), ("KS_C_CC", "KS_C_SCk_CC")]),
}

# spurious limits of ijkl (2 jets), i || kbar and k || jbar: the soft poles of
# the splitting of ij (z -> 0) and of kl (z' -> 0)
IJKL_IKBAR = [
    ("KC", "KS_C"), ("KCC", "KSC_CC"), ("KSCk_CC", "KSS_CC"),
    ("KC_CC", "KS_C_CC"), ("KC_SCk_CC", "KS_C_SCk_CC")]
IJKL_KJBAR_CC = [
    ("KCC", "KSCk_CC"), ("KSC_CC", "KSS_CC"),
    ("KC_CC", "KC_SCk_CC"), ("KS_C_CC", "KS_C_SCk_CC")]

# ijkl with exactly 2 jets (mutual-recoil map). SC is SC_ikl, SCk is SC_kij,
# CC is CC_ijkl. The pieces depend on the flavours (e.g. no SS, SCk if k is a
# quark): only the pairs with both pieces in the log are checked.
IJKL = {
    # soft limit of i: SC_kij -> SS_ik SC_kij, CC -> SC_ikl CC
    "Si": pair_rule([
        ("KC", "KS_C"), ("KSS", "KS_SS"), ("KSC", "KS_SC"),
        ("KSCk", "KSS_SCk"), ("KSS_SC", "KS_SS_SC"), ("KCC", "KSC_CC"),
        ("KSCk_CC", "KSS_CC"), ("KC_SCk", "KS_C_SCk"),
        ("KC_CC", "KS_C_CC"), ("KC_SCk_CC", "KS_C_SCk_CC")]),
    # collinear limit of ij: i is already soft in SS and SC, where the limit
    # gives S_i SS, S_i SC (C_ij S_i when there is also SC_kij or CC)
    "Cij": pair_rule([
        ("KS", "KS_C"), ("KSS", "KS_SS"), ("KSC", "KS_SC"),
        ("KSCk", "KC_SCk"), ("KSS_SC", "KS_SS_SC"),
        ("KSS_SCk", "KS_C_SCk"), ("KCC", "KC_CC"), ("KSS_CC", "KS_C_SCk_CC"),
        ("KSC_CC", "KS_C_CC"), ("KSCk_CC", "KC_SCk_CC")]),
    # soft limit of the pair ik. KC and KC_SCk do not coincide here (different
    # recoilers in z of ij), they cancel against KS_C and KS_C_SCk
    "Sik": pair_rule([
        ("KS", "KS_SS"), ("KC", "KS_C"), ("KSC", "KSS_SC"),
        ("KSCk", "KSS_SCk"), ("KCC", "KSS_CC"), ("KSC_CC", "KSS_CC"),
        ("KSCk_CC", "KSS_CC"), ("KS_SC", "KS_SS_SC"),
        ("KC_SCk", "KS_C_SCk"), ("KC_CC", "KS_C_CC"),
        ("KC_SCk_CC", "KS_C_SCk_CC")]),
    # i soft, kl collinear
    "SCikl": pair_rule([
        ("KS", "KS_SC"), ("KC", "KS_C"), ("KC", "KC_CC"), ("KS_C", "KS_C_CC"),
        ("KSS", "KSS_SC"), ("KSCk", "KSS_SCk"), ("KCC", "KSC_CC"),
        ("KSCk_CC", "KSS_CC"), ("KS_SS", "KS_SS_SC"),
        ("KC_SCk", "KS_C_SCk"), ("KC_CC", "KS_C_CC"),
        ("KC_SCk_CC", "KS_C_SCk_CC")]),
    # k soft, ij collinear
    "SCkij": pair_rule([
        ("KS", "KS_SS"), ("KC", "KC_SCk"), ("KS_C", "KS_C_SCk"),
        ("KSS", "KSS_SCk"), ("KSC", "KSS_SC"), ("KCC", "KSCk_CC"),
        ("KSC_CC", "KSS_CC"), ("KS_SC", "KS_SS_SC"),
        ("KC_CC", "KC_SCk_CC"), ("KS_C_CC", "KS_C_SCk_CC")]),
    # double collinear limit: adds CC (and C_ij where there is only S_i)
    "Cijkl": pair_rule([
        ("KS", "KS_C"), ("KC", "KC_CC"), ("KS_C", "KS_C_CC"),
        ("KSS", "KSS_CC"), ("KSC", "KSC_CC"), ("KSCk", "KSCk_CC"),
        ("KSS_SC", "KSS_CC"), ("KSS_SCk", "KSS_CC"),
        ("KS_SS", "KS_C_SCk_CC"), ("KS_SC", "KS_C_CC"),
        ("KS_SS_SC", "KS_C_SCk_CC"), ("KC_SCk", "KC_SCk_CC"),
        ("KS_C_SCk", "KS_C_SCk_CC")]),
    # spurious limits: the pieces that are singular cancel in pairs
    "Cikbar": pair_rule(IJKL_IKBAR),
    "Ckjbar": pair_rule(IJKL_KJBAR_CC + [("KS_SC", "KS_SS_SC")]),
    "Cljbar": pair_rule([("KS_SC", "KS_SS_SC")]),
    "CikbarCkjbar": pair_rule(IJKL_IKBAR + IJKL_KJBAR_CC),
    "CikbarCljbar": pair_rule(IJKL_IKBAR),
    "CjkbarCkjbar": pair_rule(IJKL_KJBAR_CC),
    # no singular piece, nothing to cancel
    "Cjkbar": pair_rule([]),
    "CjkbarCljbar": pair_rule([]),
}

RELATIONS = {"ijjk": IJJK, "ijkj": IJKJ, "ijkl": IJKL}



def read_testrr(path, stype, k, duplicates):
    """read from testRR_<sector>.log: for each lambda, the pieces logged by ct_log"""
    events = OrderedDict()
    event = limit = None
    cur = OrderedDict()
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t or t[0].startswith("---") or t[0] == "lambda":
                continue
            if t[0] == "EVENT":
                event = events.setdefault(int(t[2]), OrderedDict())
                limit = None
                continue
            if t[0] == "LIM":
                limit, cur = t[2], OrderedDict()
                if event is not None:
                    event[limit] = OrderedDict()
                continue
            if limit is None or event is None:
                continue
            if t[0].startswith("K") and len(t) in (2, 3):
                lead = int(t[1]) if len(t) == 3 else None
                name = piece_name(t[0], lead, stype, k)
                if name in cur:
                    duplicates.setdefault(limit, set()).add(name)
                cur[name] = float(t[-1].replace("D", "E"))
                continue
            try:
                lam = float(t[0])
            except ValueError:
                continue
            if len(t) >= 4 and cur:
                event[limit][lam] = cur
                cur = OrderedDict()
    return events



TINY = 1e-8      # converged: best |A-B|/|B| below this
DROP = 0.5       # else: it must be this factor below the one at 1e3 times larger lambda
LOOSE = 1e-2     # and below this
PLATEAU = 1e-5   # or: below this and 1e3 times below the difference at the largest lambda
                 # (the difference can stop dropping at a precision floor of the pieces)


def reldiff(a, b):
    return abs(a - b) / abs(b) if b != 0 else (0.0 if a == 0 else float("inf"))


def judge(lams, diffs):
    if not diffs:
        return None, None
    k = min(range(len(diffs)), key=lambda i: diffs[i])
    best = diffs[k]
    if best < TINY:
        return True, best
    if best < PLATEAU and diffs[0] > 1e3 * best:
        return True, best
    ref = [i for i in range(len(lams)) if lams[i] >= 300 * lams[k]]
    if not ref or best >= LOOSE:
        return False, best
    r = min(ref, key=lambda i: abs(lams[i] / lams[k] / 1e3 - 1))
    return best <= DROP * diffs[r], best


def full_lambdas(points):
    labels = OrderedDict()
    for vals in points.values():
        for lab in vals:
            labels[lab] = None
    lams = sorted([lam for lam, vals in points.items() if len(vals) == len(labels)],
                  reverse=True)
    return list(labels), lams


def write_summary(f, limit, rels):
    f.write("\n\n SUMMARY %s (events ok / events; best |A-B|/|B| over lambda, worst event;\n"
            " ok: below %g; or below %g and 1e3 times below the one at the largest lambda;\n"
            " or below %g and %g times smaller than at 1e3 times larger lambda)\n"
            % (limit, TINY, PLATEAU, LOOSE, DROP))
    nbad = 0
    for (a, b), res in rels.items():
        nok = sum(1 for _, ok, _ in res if ok)
        ds = [d for _, _, d in res if d is not None]
        bad = [str(i) for i, ok, _ in res if not ok]
        flag = "ok" if nok == len(res) else "FAIL"
        nbad += flag == "FAIL"
        f.write(" %-14s -> %-14s %-5s %3d/%-3d  worst %-10s %s\n"
                % (a, b or "-", flag, nok, len(res), "%.2e" % max(ds) if ds else "-",
                   ("events " + ",".join(bad)) if bad else ""))
    return nbad


def discover(f, events, known):
    """Pairs (A, B) of pieces with A -> B ok in every event, per limit,
    that are not among the relations checked: candidates for the tables."""
    found = OrderedDict()
    for evno, limits in events.items():
        for limit, points in limits.items():
            labels, lams = full_lambdas(points)
            if not lams:
                continue
            res = found.setdefault(limit, OrderedDict())
            for ia, a in enumerate(labels):
                for b in labels[ia + 1:]:
                    if (limit, a, b) in known or (limit, b, a) in known:
                        continue
                    diffs = [reldiff(points[lam][a], points[lam][b]) for lam in lams]
                    ok, best = judge(lams, diffs)
                    r = res.setdefault((a, b), [0, 0, 0.0])
                    r[0] += 1
                    r[1] += bool(ok)
                    r[2] = max(r[2], best)
    f.write("\n\n DISCOVERED (--discover): pairs A -> B ok in every event,"
            " not among the relations checked\n")
    for limit, res in found.items():
        pairs = [(a, b, r) for (a, b), r in res.items() if r[1] == r[0]]
        f.write("\n LIM = %s: %d pairs\n" % (limit, len(pairs)))
        for a, b, r in pairs:
            f.write(" %-14s -> %-14s %3d/%-3d  worst %.2e\n" % (a, b, r[1], r[0], r[2]))


def read_flavours(path, tag):
    """{'i': pdg, 'j': pdg, 'k': pdg(, 'l': pdg)} from leg_PDGs.inc in the
    P* directory (the log is in its sector folder) or next to the log, None
    if it is not there."""
    here = os.path.dirname(os.path.abspath(path))
    incs = [os.path.join(d, "leg_PDGs.inc") for d in (here, os.path.dirname(here))]
    inc = next((p for p in incs if os.path.exists(p)), None)
    if inc is None:
        return None
    m = re.search(r"DATA\s+LEG_PDGS\s*/([^/]*)/", open(inc).read(), re.I)
    if not m:
        return None
    pdgs = [int(x) for x in m.group(1).replace("\n", " ").split(",")]
    isec, jsec, c3p, d3p = [int(x) for x in tag.split("_")]
    flav = {"i": pdgs[isec - 1], "j": pdgs[jsec - 1], "k": pdgs[sector_k(tag) - 1]}
    if sector_type(tag) == "ijkl":
        flav["l"] = pdgs[d3p - 1]
    return flav


def check(path, find_pairs=False):
    name = os.path.basename(path)
    m = re.match(r"testRR_(\d+_\d+_\d+_\d+)\.log$", name)
    if not m:
        sys.exit("%s: expected testRR_<isec>_<jsec>_<c3p>_<d3p>.log" % name)
    tag = m.group(1)
    stype = sector_type(tag)
    duplicates = OrderedDict()
    events = read_testrr(path, stype, sector_k(tag), duplicates)
    flav = read_flavours(path, tag)
    known = set()
    out = os.path.join(os.path.dirname(path), "consistencyRR_%s.log" % tag)
    summary = OrderedDict()      # limit -> {(A, B): [(event, ok, best)]}
    skipped = OrderedDict()
    empty = OrderedDict()        # limits with relations defined, none for these pieces
    dash = "-" * 40
    with open(out, "w") as f:
        f.write(" consistency of the counterterms, sector %s (type %s), from %s\n" % (tag, stype, name))
        f.write(" relation REL = A -> B: under the limit, piece A tends to piece B\n")
        f.write(" flavours: %s\n" % (" ".join("%s=%d" % kv for kv in sorted(flav.items()))
                                     if flav else "unknown (no leg_PDGs.inc), all relations checked"))
        for evno, limits in events.items():
            f.write("\n %s\n %s\n  EVENT NUMBER %12d\n %s\n %s\n" % (dash, dash, evno, dash, dash))
            for limit, points in limits.items():
                if limit not in RELATIONS.get(stype, {}):
                    skipped[limit] = None
                    continue
                labels, lams = full_lambdas(points)
                if not lams:
                    continue
                f.write("\n\n LIM = %s\n" % limit)
                rels = RELATIONS[stype][limit](labels, flav)
                if not rels and limit not in summary:
                    empty[limit] = None
                for a, b in rels:
                    known.add((limit, a, b))
                    res = summary.setdefault(limit, OrderedDict()).setdefault((a, b), [])
                    if b is None:
                        f.write(" REL = %s -> ?   *** no piece to compare with\n" % a)
                        res.append((evno, False, None))
                        continue
                    f.write(" REL = %s -> %s\n" % (a, b))
                    f.write("%24s%24s%24s%24s\n" % ("lambda", a, b, "|A-B|/|B|"))
                    diffs = []
                    for lam in lams:
                        x, y = points[lam][a], points[lam][b]
                        diffs.append(reldiff(x, y))
                        f.write("%24.15E%24.15E%24.15E%24.15E\n" % (lam, x, y, diffs[-1]))
                    ok, best = judge(lams, diffs)
                    res.append((evno, bool(ok), best))
                    f.write(" %s (best |A-B|/|B| = %.3e)\n\n" % ("ok" if ok else "*** FAIL", best))
        nbad = 0
        for limit, rels in summary.items():
            nbad += write_summary(f, limit, rels)
        for limit in skipped:
            f.write("\n\n LIM = %s: no relations defined for sectors of type %s, not checked\n"
                    % (limit, stype))
        for limit in empty:
            if limit not in summary:
                f.write("\n\n LIM = %s: no relation for the pieces of this sector"
                        " (flavours, or no singular piece), not checked\n" % limit)
        for limit, names in duplicates.items():
            f.write("\n\n *** LIM = %s: pieces logged more than once at the same lambda"
                    " (only the last value used): %s\n" % (limit, ", ".join(sorted(names))))
        if find_pairs:
            discover(f, events, known)
    if duplicates:
        nbad += 1
    nrel = sum(len(rels) for rels in summary.values())
    if nrel == 0:
        print("%s -> %s: NOTHING CHECKED (no relations for these limits/pieces,"
              " or no pieces in the log: is consistency_check on?)"
              % (name, os.path.basename(out)))
        return nbad + 1
    if nbad:
        print("%s -> %s: %d of %d relations FAILED" % (name, os.path.basename(out), nbad, nrel))
    else:
        print("%s -> %s: all good (%d relations)" % (name, os.path.basename(out), nrel))
    return nbad


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("logs", nargs="+", help="testRR_<sector>.log")
    parser.add_argument("--discover", action="store_true",
                        help="also list the pairs of pieces that tend to each other in every "
                             "event but are not among the relations checked")
    args = parser.parse_args()
    sys.exit(1 if sum(check(p, args.discover) for p in args.logs) else 0)
