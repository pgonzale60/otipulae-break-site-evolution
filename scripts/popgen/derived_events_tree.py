#!/usr/bin/env python3
"""Derived chromosome-end states on the 9 core tree: minimum changes, origins, monophyly (#98, derived_events).

Per end (I-L, III-L, IV-L, V-L) every isolate gets one state from the calibrated somatic-end table plus the
arrangement tests; isolates without data are missing (wildcard).  Per end: minimum number of changes for the
multistate character (unordered, unit cost; Sankoff = Fitch on a multifurcating tree; root free and root=canonical).
Per derived state: carriers are 1, every other known isolate 0, missing is a wildcard; root fixed to 0
(canonical = ancestral, the CEW1 state); minimise total changes, break ties by fewest 0->1 origins; origins are
the 0->1 edges of one optimal traceback.  [INFERENCE] ties between equally parsimonious reconstructions are
broken deterministically, not enumerated.

usage: derived_events_tree.py SITE_HISTORY_DIR SOMATIC_END_CALLS OUT_DIR
"""
import csv
import re
import sys
from collections import defaultdict

HIST, CALLS, OUT = sys.argv[1:4]
INF = float("inf")

# ---------------------------------------------------------------- tree
def parse_newick(s):
    s = s.strip().rstrip(";")
    pos = 0
    def node():
        nonlocal pos
        if s[pos] == "(":
            pos += 1
            kids = [node()]
            while s[pos] == ",":
                pos += 1
                kids.append(node())
            assert s[pos] == ")"
            pos += 1
            name = re.match(r"[^:,()]*", s[pos:]).group(0)
            pos += len(name)
            n = {"name": name, "kids": kids}
        else:
            name = re.match(r"[^:,()]*", s[pos:]).group(0)
            pos += len(name)
            n = {"name": name, "kids": []}
        if pos < len(s) and s[pos] == ":":
            m = re.match(r":[-0-9.eE+]+", s[pos:])
            pos += len(m.group(0))
        return n
    return node()

root = parse_newick(open(f"{HIST}/analysis9/core.nwk").read())
def leaves(n):
    n["tips"] = [n["name"]] if not n["kids"] else [t for k in n["kids"] for t in leaves(k)]
    return n["tips"]
leaves(root)
TIPS = sorted(root["tips"])
assert len(TIPS) == 44, len(TIPS)

lineage = {r["isolate"]: r["lineage"] for r in csv.DictReader(open(f"{HIST}/isolates.tsv"), delimiter="\t")}
# [INFERENCE] isolates.tsv has no lineage for CEZ-138 (NA) or JU993 (excluded): taken from tree sisters
lineage["CEZ-138"] = "NML"   # sister of CEZ-144 (NML) inside the CEZ clade
lineage["JU993"] = "LL"      # sister of JU170 / PS320 (LL)
lineage_inferred = {"CEZ-138", "JU993"}

# ---------------------------------------------------------------- states
calls = defaultdict(dict)
for r in csv.DictReader(open(CALLS), delimiter="\t"):
    calls[r["end"]][r["isolate"]] = r

def build(end, derived, cls_map, extra=None, missing_extra=()):
    st = {}
    for iso in TIPS:
        if iso == "JU75":
            continue
        r = calls[end].get(iso)
        if iso in derived:
            st[iso] = derived[iso]
        elif r is None:
            continue
        elif r["somatic_end_class"] == "canonical":
            st[iso] = "canonical"
        elif r["somatic_end_class"] in cls_map:
            st[iso] = cls_map[r["somatic_end_class"]]
        # else: not located -> missing
    for iso in missing_extra:
        st.pop(iso, None)
    return st

def assign(state, isos):
    return {i: state for i in isos}

I_L = {}
I_L.update(assign("FAM10 arr.1 (I:32,199)", ["CEZ-047", "CEZ-138", "CEZ-156", "CEZ-263", "DF5111", "DF5123", "CEZ-144"]))
I_L.update(assign("FAM10 arr.2 (I:31,293)", ["DF5062", "JU495"]))
I_L.update(assign("FAM10 arr.3 (I:28,205)", ["DF5103"]))
I_L.update(assign("other-unplaced", ["JU1355", "JU1094", "JU1796"]))
III_L = {}
III_L.update(assign("type A (FAM10 copy)", ["CEZ-107", "JU495"]))
III_L.update(assign("type B (FAM03 X-L)", ["DF5062"]))
III_L.update(assign("type C (X-L block)", ["DF5111"]))
III_L.update(assign("no-site telomere (JU1094)", ["JU1094"]))
III_L.update(assign("unresolved", ["JU1881", "JU1355", "PS320", "BC4783"]))
V_L = {}
V_L.update(assign("shared CEZ arrangement", ["CEZ-083", "CEZ-138", "CEZ-144", "CEZ-224"]))
V_L.update(assign("CEZ-061 V-L.1 deletion", ["CEZ-061"]))

STATES = {
    "I-L": build("I-L", I_L, {}),
    "III-L": build("III-L", III_L, {}),
    "IV-L": build("IV-L", {}, {"canonical_site_rearranged_retained_side": "IV-L.1 rearranged allele",
                               "non_canonical_known_site": "IV-L.1 deletion (DF5123)"}),
    "V-L": build("V-L", V_L, {"non_canonical_DF5110_V-L_type_segment": "DF5110 I-L segment"}),
}
CLASS = {
    "FAM10 arr.1 (I:32,199)": "copy/relocation", "FAM10 arr.2 (I:31,293)": "copy/relocation",
    "FAM10 arr.3 (I:28,205)": "copy/relocation", "other-unplaced": "unresolved",
    "type A (FAM10 copy)": "copy/relocation", "type B (FAM03 X-L)": "copy/relocation",
    "type C (X-L block)": "copy/relocation", "no-site telomere (JU1094)": "unresolved",
    "unresolved": "unresolved", "IV-L.1 deletion (DF5123)": "site loss",
    "IV-L.1 rearranged allele": "rearranged-unmoved", "shared CEZ arrangement": "copy/relocation",
    "DF5110 I-L segment": "copy/relocation", "CEZ-061 V-L.1 deletion": "site loss",
}
ORDER = {
    "I-L": ["canonical", "FAM10 arr.1 (I:32,199)", "FAM10 arr.2 (I:31,293)", "FAM10 arr.3 (I:28,205)", "other-unplaced"],
    "III-L": ["canonical", "type A (FAM10 copy)", "type B (FAM03 X-L)", "type C (X-L block)", "no-site telomere (JU1094)", "unresolved"],
    "IV-L": ["canonical", "IV-L.1 deletion (DF5123)", "IV-L.1 rearranged allele"],
    "V-L": ["canonical", "shared CEZ arrangement", "DF5110 I-L segment", "CEZ-061 V-L.1 deletion"],
}

# ---------------------------------------------------------------- parsimony
def sankoff(n, st, states):
    """cost[state] with unit change cost; missing tips allow every state."""
    if not n["kids"]:
        s = st.get(n["name"])
        n["cost"] = {x: (0 if s is None or s == x else INF) for x in states}
        return
    for k in n["kids"]:
        sankoff(k, st, states)
    n["cost"] = {x: sum(min(k["cost"][y] + (x != y) for y in states) for k in n["kids"]) for x in states}

def min_changes(st, states, root_state=None):
    sankoff(root, st, states)
    return min(root["cost"].values()) if root_state is None else root["cost"][root_state]

def binary_origins(carriers, known):
    """0/1 character, root fixed 0, cost = (changes, gains) lexicographic.  Returns (changes, [gain child nodes])."""
    def cost(n):
        if not n["kids"]:
            s = (1 if n["name"] in carriers else 0) if n["name"] in known else None
            n["bc"] = {x: ((0, 0) if s is None or s == x else (INF, INF)) for x in (0, 1)}
            return
        for k in n["kids"]:
            cost(k)
        n["bc"] = {}
        for x in (0, 1):
            tot = (0, 0)
            for k in n["kids"]:
                best = min(((k["bc"][y][0] + (x != y), k["bc"][y][1] + (x == 0 and y == 1)) for y in (0, 1)))
                tot = (tot[0] + best[0], tot[1] + best[1])
            n["bc"][x] = tot
    cost(root)
    gains = []
    def trace(n, x):
        for k in n["kids"]:
            best = min(((k["bc"][y][0] + (x != y), k["bc"][y][1] + (x == 0 and y == 1), 0 if y == x else 1, y) for y in (0, 1)))
            y = best[3]
            if x == 0 and y == 1:
                gains.append(k)
            trace(k, y)
    trace(root, 0)
    return root["bc"][0][0], gains

def origins_no_reversal(carriers, known):
    """Fewest 0->1 origins when 1->0 is forbidden (every carrier lineage is a distinct gain unless nested under one)."""
    def cost(n):
        if not n["kids"]:
            s = (1 if n["name"] in carriers else 0) if n["name"] in known else None
            n["nr"] = {x: (0 if s is None or s == x else INF) for x in (0, 1)}
            return
        for k in n["kids"]:
            cost(k)
        n["nr"] = {x: sum(min(k["nr"][y] + (x == 0 and y == 1) for y in ((0, 1) if x == 0 else (1,))) for k in n["kids"]) for x in (0, 1)}
    cost(root)
    return int(root["nr"][0])

def monophyletic(carriers, known):
    car = set(carriers)
    if len(car) == 1:
        return True
    def walk(n):
        kn = [t for t in n["tips"] if t in known]
        if set(kn) == car:
            return True
        return any(walk(k) for k in n["kids"])
    return walk(root)

# ---------------------------------------------------------------- outputs
arr_rows, sum_rows, iso_rows = [], [], []
by_class = defaultdict(lambda: defaultdict(int))
for end in ["I-L", "III-L", "IV-L", "V-L"]:
    st = STATES[end]
    states = ORDER[end]
    used = [s for s in states if any(v == s for v in st.values())]
    mc_free = min_changes(st, states)
    mc_can = min_changes(st, states, "canonical")
    sum_rows.append([end, int(mc_free), len(used), int(mc_can), len(st), len(TIPS) - 1 - len(st)])
    for iso in TIPS:
        iso_rows.append([end, iso, lineage.get(iso, "outgroup"), st.get(iso, "missing")])
    for s in states:
        car = sorted(i for i, v in st.items() if v == s)
        if s == "canonical":
            arr_rows.append([end, s, ",".join(car), len(car), "yes" if monophyletic(car, set(st)) else "no", "NA", "NA", "ancestral", "", "NA", "NA"])
            continue
        ch, gains = binary_origins(set(car), set(st))
        details, lins = [], []
        for g in gains:
            under = sorted(t for t in g["tips"] if t in car)
            ls = defaultdict(int)
            for t in under:
                ls[lineage[t] + ("*" if t in lineage_inferred else "")] += 1
            lins.append("+".join(sorted(ls)))
            details.append("{" + ",".join(under) + "}")
        arr_rows.append([end, s, ",".join(car), len(car), "yes" if monophyletic(car, set(st)) else "no", len(gains),
                         "; ".join(lins), CLASS[s], " ".join(details),
                         int(ch) - len(gains), origins_no_reversal(set(car), set(st))])
        by_class[CLASS[s]][(end, s)] = (len(gains), len(car))

def w(path, hdr, rows):
    with open(path, "w") as f:
        f.write("\t".join(hdr) + "\n")
        for r in rows:
            f.write("\t".join(str(x) for x in r) + "\n")

w(f"{OUT}/derived_events_by_arrangement.tsv",
  ["end", "state", "carriers", "n_carriers", "monophyletic", "min_origins", "lineages", "class", "origin_clades", "reversals_in_min_solution", "origins_if_no_reversal"], arr_rows)
w(f"{OUT}/derived_events_summary.tsv",
  ["end", "min_changes", "n_states", "min_changes_root_canonical", "n_isolates_with_data", "n_missing_ingroup"], sum_rows)
w(f"{OUT}/derived_events_states_by_isolate.tsv", ["end", "isolate", "lineage", "state"], iso_rows)
tot = []
for cls in ["site loss", "rearranged-unmoved", "copy/relocation", "unresolved"]:
    items = by_class[cls]
    tot.append([cls, sum(v[0] for v in items.values()), sum(v[1] for v in items.values()),
                "; ".join(f"{e} {s}={v[0]}" for (e, s), v in items.items())])
w(f"{OUT}/derived_events_by_class.tsv", ["class", "min_origins", "n_isolate_ends", "by_state"], tot)
print(open(f"{OUT}/derived_events_by_arrangement.tsv").read())
print(open(f"{OUT}/derived_events_summary.tsv").read())
print(open(f"{OUT}/derived_events_by_class.tsv").read())
