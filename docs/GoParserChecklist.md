# GO Challenge 1 reader checklist

The roadmap for long-term goal 4 in [`LongTermGoals.md`](LongTermGoals.md): reading the input files
of ARPA-E's Grid Optimization (GO) Competition Challenge 1, the SC-ACOPF challenge, into the case
model, so its public datasets can drive goal 3. Each unchecked item in phases G1 to G5 is sized to
be one commit. Phase G0's decisions were made with the maintainer on 2026-11-24.

**Complete (2026-12-24):** every phase is done, and the survey of all 240 scenarios met its
bar ([`go-c1-reader-2026-12-24.md`](benchmarks/go-c1-reader-2026-12-24.md)). What's left for
later is under goal 4 in `LongTermGoals.md`.

## Goals

1. **A faithful reader of one instance:** `case.raw`, `case.rop`, `case.inl` and `case.con`,
   with errors that name the file and the line, in the style of the MATPOWER reader.
2. **A validated `Case`** converted from it, which the existing power flows and OPFs solve
   unchanged, plus the data a security-constrained OPF needs that `Case` doesn't hold:
   contingency ratings and voltage limits, switched-shunt ranges, participation factors, and a
   contingency list that maps onto `OpfOutage`.
3. **Out of scope at first:** the later challenges' formats (Challenge 3's single JSON file, with
   multi-period and unit-commitment data), the full PSS/E format beyond what Challenge 1 uses,
   and writing any of these files.

**Conventions carried over from the earlier roadmaps:**
- one commit per checklist item, on `dev/` branches, with the PR's description as its report
- a survey's bar written down before the survey runs
- dataset files fetched by a script, never committed; small results derived from them committed
  with attribution

## What there is to build on

- **The case model.** `Case` (`ybus_powerflow/src/case.rs`) is a faithful copy of a MATPOWER
  file: one load and one shunt per bus, branches as π-models with a tap and phase shift on the
  from side, buses identified by labels. `Case::validate` checks it, and `Case::from_bytes`
  decodes UTF-8 or Latin-1.
- **The MATPOWER reader** (`case/matpower.rs`) reports `PowerflowError::Parse { line, message }`.
  It names no file, since a MATPOWER case is one file.
- **The admittances.** `branch_stamps` and `pi_stamps` in `ac.rs` build each branch's stamps for
  the AC power flow, `Admittances` (shared with the AC OPF) and the OPF derivatives, from the
  same Yf and Yt. The fast-decoupled B′ and B″ are built separately.
- **Outages.** `OpfOutage::branch(row)` and `OpfOutage::generator(row)` (`opf/batch.rs`), and
  `ac_opf_outages` and `dc_opf_outages` over them, take outages by case row.
- **MATPOWER's PSS/E tools.** MATPOWER 8.1, which `scripts/fetch-matpower.sh` fetches, includes
  `psse2mpc`, and Octave runs it. `psse2mpc` folds loads, fixed shunts, switched shunts (at
  their initial value) and branch-level shunts into the buses. (Corrected 2026-12-22, from
  `psse_convert.m` and `psse_convert_xfmr.m`: it doesn't read the transformers' MAG1 and MAG2
  at all, it adds BINIT for out-of-service switched shunts too, it takes VG from VS, and it
  sorts the buses by number.)

## The format

From the Challenge 1 problem formulation (Appendix A for the files and Appendix C for how they're
read), which OEDI hosts with the datasets (see "The data" below).

- **Syntax (A.1.2, A.1.3).** Fields are separated by commas and strings are in single quotes.
  Each section ends with a line whose first character is `0`, commonly `0 / END OF … DATA`.
  Empty sections are still present, and the multi-section files end with `Q`. Challenge 1
  leaves no field to its default: unused strings are `''` and unused numbers are `0`. `case.con`
  is different: its tokens are separated by spaces, with no quotes.
- **`case.raw` (A.2, C.2 to C.9).** PSS/E revision 33, with two-winding transformers only. The
  sections used, and the fields of each:
  - **case identification:** SBASE
  - **bus:** I, AREA, VM, VA, NVHI, NVLO, EVHI, EVLO
  - **load:** I, ID, STATUS, PL, QL
  - **fixed shunt:** I, ID, STATUS, GL, BL
  - **generator:** I, ID, PG, QG, QT, QB, STAT, PT, PB
  - **non-transformer branch:** I, J, CKT, R, X, B, RATEA, RATEC, ST
  - **transformer**, in four lines: I, J, CKT, MAG1, MAG2, STAT, R12, X12, WINDV1, ANG1, RATA1,
    RATC1, WINDV2
  - **switched shunt:** I, STAT, BINIT, N1 to N8, B1 to B8

  The sections between the transformer and switched shunt sections, such as area interchange
  and the DC lines, aren't used.
- **The transformer model (C.8, equations 42 to 45, and 68 to 71 in contingencies).** The
  series admittance is g + jb = 1/(R12 + jX12), the ratio τ = WINDV1/WINDV2 and the shift
  θ = ANG1, with no charging. The magnetizing admittance MAG1 + jMAG2 is to ground at bus I and
  isn't divided by τ², so it adds to Yff alone. RATA1 is the base case rating and RATC1 the
  contingency one.
- **Lines (C.7).** RATEA is the base case rating and RATEC the contingency one. The line-end
  shunts GI, BI, GJ and BJ aren't used.
- **Ratings (3.6, 3.7, 3.12, 3.13).** A line's rating limits its current: √(p² + q²) ≤ R·v at
  each end (equations 52 and 54), so it's in MVA only at 1 p.u. A transformer's limits its
  apparent power, √(p² + q²) ≤ s. Noted 2026-12-22, for goal 3: `Case`'s MVA ratings carry the
  numbers, but an SCOPF scoring lines as Challenge 1 does has to apply the factor v.
- **Voltage limits (C.3).** NVHI and NVLO apply in the base case, and EVHI and EVLO in
  contingencies.
- **Switched shunts (C.9).** The susceptance is continuous. Its initial value is BINIT, and its
  bounds are the sums of the negative and of the positive block totals N·B, over the leading
  blocks up to the first zero.
- **Costs, `case.rop` (A.3, C.10).** A generator's (BUS, GENID) record in the generator dispatch
  units gives a DSPTBL. The active power dispatch table with that TBL gives a CTBL, and the
  piecewise linear cost table with that LTBL gives the points: X in MW, Y in $/h.
- **Participation factors, `case.inl` (A.4, C.11).** Field R of each (I, ID) record. It's the
  governor droop in the standard format but a dimensionless participation factor here.
- **Contingencies, `case.con` (A.5, C.12).** Each record is `CONTINGENCY <label>`, then exactly
  one event line, then `END`. The event is either `OPEN BRANCH FROM BUS <i> TO BUS <j> CIRCUIT
  <ckt>`, for a line or a transformer, or `REMOVE UNIT <id> FROM BUS <i>`. A final `END` ends
  the file.

## The data

The datasets are on the Open Energy Data Initiative: Elbert, S., et al. (2024), *ARPA-E Grid
Optimization (GO) Competition Challenge 1* [Data set], OEDI, Pacific Northwest National
Laboratory, <https://doi.org/10.25984/2437761>, under CC BY 4.0. The competition's own site,
gocompetition.energy.gov, was unreachable on 2026-11-24 because of an expired certificate.

- **Layout.** Each bundle has Real-Time ("R") and Offline ("O") parts with the same networks. A
  network folder holds `case.rop`, usually `case.inl`, an `inputfiles.ini` saying where each
  file is, a `readme.txt` and the scenario folders. A scenario folder holds `case.raw` and
  `case.con`, and sometimes its own `case.inl`.
- **The starting point.** Every `case.raw` carries a base case starting point: VM, VA, PG, QG
  and BINIT (formulation D.4). D.4 says that "in general we make no assertion of feasibility or
  optimality for this point". The dataset format document, `Challenge_1_Dataset_Format.pdf` on
  the same OEDI page, makes no assertion for the Offline points, "but the Real-Time version,
  which is derived from an economical unconstrained solution, should be feasible but not
  optimal".
  - **Feasible means within the hard bounds,** equations 32 to 37, which the evaluator checks
    to 1e-4 (F.1). Power balance (46 to 51) is a soft constraint, priced by slack variables,
    so a feasible point needn't balance. The authors' own worst-case solution (D.3) sets each
    variable to the middle of its bounds.
  - **Corrected 2026-12-22.** G2 quoted only "should be feasible but not optimal", and G4's
    first bar read it as a balanced operating point. See G4's bar.
- **The bundles used here** are the two smallest, `Challenge_1_Original_Dataset_1_Scenarios.zip`
  (14 MB) and `Challenge_1_Original_Dataset_2_Scenarios.zip` (10 MB).

### What the data holds (2026-11-26)

Counted over every scenario of both bundles (240 scenarios, 245,702 contingencies) by throwaway
read-only commands, listed at the end of this section. Where the data departs from the spec, the
departure is in bold.

- **Layout.**
  - **Parts and networks:** each bundle has an Offline and a Real-Time part with the same
    networks. Bundle 1 has Networks 01, 03, 05, 07 and 10, with 10 scenarios each. Bundle 2 has
    Networks 01, 03 and 07 with 20 scenarios each, and Network 05 with 10.
  - **`inputfiles.ini`** is an INI file whose one `[INPUTS]` section maps `ROP`, `RAW`, `CON` and
    `INL` to `.` (the network folder) or `x` (each scenario folder). `RAW` and `CON` are always
    `x`. **Network 10 also has `ROP=x`**, so each of its scenarios has its own `case.rop` and
    `case.inl`. Every other network shares both at network level.
  - **A stray `case.raw3`** sits in bundle 2's Real-Time Network_01R-020/scenario_1, beside
    its `case.raw` and differing from it. `inputfiles.ini` doesn't name it, so a reader that
    follows `inputfiles.ini` never sees it.
  - **`readme.txt` (added 2026-12-22)** describes the format and lists the network's record
    counts. **They're not all right:** Network 10's give 610 generators where its files have
    560 or 570, and bundle 1's Network 03 gives 96 scenarios where it has 10. The other
    networks' scenario, generator and `case.inl` counts agree with the files, but the counts
    aren't used as a check.
  - **No solutions (added 2026-12-22):** the bundles hold no solution files and no reference
    objective values.
- **Sizes,** over every scenario of each network, in both parts and both bundles:

  | Network | Scenarios | Buses | Loads | Fixed shunts | Generators | Lines | Transformers | Switched shunts | Contingencies per scenario |
  |---|---|---|---|---|---|---|---|---|---|
  | 01 | 60 | 500 | 200 | 0 | 90 | 468 | 131 | 17 to 19 | 371 to 409 |
  | 03 | 60 | 793 | 568 | 49 | 210 | 769 | 143 | 50 | 86 to 100 |
  | 05 | 40 | 2,000 | 1,125 | 0 to 3 | 544 | 2,359 | 847 | 153 to 160 | 3,143 to 3,187 |
  | 07 | 60 | 2,312 | 1,529 | 121 | 617 | 2,156 | 857 | 201 | 979 to 1,014 |
  | 10 | 20 | 7,977 | 6,671 | 0 to 4,587 | 560 to 570 | 8,896 to 8,900 | 2,548 to 2,693 | 6 to 5,082 | 629 to 2,402 |

  **A network's scenarios aren't all the same network.** Network 10's differ most: 10
  different sets of these counts in its 20 scenarios, matching its per-scenario `case.rop` and
  `case.inl`. Networks 01 and 05 vary only in their shunts, and 03 and 07 not at all.
  (Corrected 2026-11-26: this table first gave one scenario's sizes per network, mislabeled
  as scenario 1's. G3's reader, read over every file, caught it.)
- **Text.**
  - **Encoding:** every file is ASCII, with no byte order mark and no non-ASCII bytes.
  - **Line endings:** CRLF, except that **60 `case.raw` files end lines 2 and 3 (the case
    identification's comment lines) with LF alone**. There are no bare CRs. (`file` reports CR
    endings in 3 files, a false positive of its sampling.)
  - **File endings:** every `case.raw` and `case.rop` ends with a `Q` line. `case.inl` ends with
    a terminator line: `0` without a final newline (8 files), `0 / END OF DATA` (20), or `0`
    followed by a `Q` line without a final newline (8). `case.con` ends with `END`, with or
    without a final newline.
- **`case.raw`'s structure.**
  - **Case identification:** every file is REV 33, with SBASE 100. The comment lines are
    free text.
  - **Sections:**
    - **Terminators:** every terminator starts `0 /` or `0 /` followed directly by text, in
      several wordings, upper or lower case.
    - **Count:** 180 files terminate all 19 sections. **60 end the last, induction machines,
      with `Q` instead of a terminator**, which the spec allows.
    - **Unused sections:** area data is never empty, and zone and owner data sometimes aren't,
      so the skipped sections can hold records.
  - **No data record has a `/` comment.**
  - **Record lengths are uniform:**
    - 13 fields per bus, 14 per load, 5 per fixed shunt, 28 per generator, 24 per line and 26
      per switched shunt
    - transformers in four lines of 21, 3, 17 and 2 fields
  - **Strings:** single-quoted, and IDs and circuits are padded to two characters inside the
    quotes (`'1 '`), so they must be trimmed. Names are empty or blank. Circuits are digits, or
    `TL`.
- **`case.raw`'s values.**
  - **Bus types:**
    - IDE is always filled, and only 1, 2 or 3 occur.
    - Each file has exactly one IDE 3 bus, which always has an in-service generator.
    - **28,344 IDE 2 buses have no in-service generator.** `bustypes` treats them as PQ.
    - BASKV is always positive.
  - **Lines:** GI, BI, GJ and BJ are always 0. RATEA is never 0. R is 0 on 180 lines, and X is
    never 0.
  - **Transformers:**
    - K is always 0, so every transformer is two-winding.
    - **CW, CZ and CM are 1, 1 and 1, except for 5,700 with CZ 2, all in Network 07.** Each of
      those has SBASE12 equal to SBASE (100 MVA), and NOMV1 and NOMV2 equal to their buses'
      BASKV. So R12 and X12 mean the same on either base, and C.8's reading of them is exact.
    - **MAG1 is always 0, and MAG2 is nonzero on 15,180,** which G1 now models.
    - WINDV2 is always 1. WINDV1 is off nominal on 71,048, and ANG1 nonzero on 46.
  - **Generators:** 35,720 of 88,160 are out of service, and MBASE is 0 on 27,160.
  - **Switched shunts:**
    - The blocks have no gaps: no nonzero block follows a zero one.
    - 8 shunts have no blocks, so their range is [0, 0]. (Clarified 2026-11-27, by G4's
      ranges: 4 have N1 = 0, and 4 have steps of 0 MVAr in their first block.)
    - **690 BINIT values lie outside the C.9 range,** all in the Real-Time parts of Networks 05
      and 07. Of those, 630 are within 0.04 MVAr of the range, 7 are between 0.04 and 1 MVAr
    outside it, and 53 are 1 to 19.9 MVAr outside. (Clarified 2026-12-22: the 630 are the
    in-service ones. The 60 further out are all on out-of-service shunts, which C.9 doesn't
    read.)
  - **Keys:** no (I, ID) or (I, J, CKT) repeats within a table. No (I, J, CKT) is shared by a
    line and a transformer, and none also appears as (J, I, CKT).
- **Real-Time against Offline.** Matched by key, **the used fields of 50 of the 120 pairs differ
  only in the operating point** (VM, VA, PG, QG and BINIT).
  - **Switched-shunt blocks:** in the other 70, the blocks are split differently (9 × 6 against
    1 × 54 MVAr, for example), usually with the same total. In Network 03, the C.9 ranges of 270
    shunt records, counted over its scenarios, differ slightly (−10 against −9.99 MVAr).
  - **The reference bus:** Network 03's reference bus is a different generator bus in each part
    (29 pairs).

  So each file is consistent on its own, but the parts aren't interchangeable apart from the
  operating point, as the format document implies.
- **`case.rop`.**
  - **Line 1 is data:** its `0` is the modification code record, and the same line is that
    section's terminator. 16 terminated sections follow, then `Q`.
  - **Cost-point lines begin with `0`,** so points must be read by NPAIRS, never tested as
    terminators. That's the spec's warning about `0` lines that are data. In the 36 files,
    5,248 point lines begin with `0`, 4,376 of them an X of 0 MW. (Corrected 2026-12-22: this
    said 56,980 with an X of 0. That counted each file once per scenario using it, and every
    point line beginning with `0`, such as `0.5`; per scenario, 54,760 have an X of 0.)
  - **Coverage:** every generator, in service or not, has exactly one dispatch unit and a full
    chain (dispatch unit to dispatch table to cost table), and no record refers to a missing
    one.
  - **Curves:** 2 to 6 points each, with X strictly increasing and Y never decreasing.
  - **Sections used (added 2026-12-22):** in all 36 files, exactly three of the 16 sections
    hold records: the generator dispatch units, the active power dispatch tables and the
    piecewise linear cost tables, 17,224 records each. The other 13 are empty.
  - **Convex (added 2026-12-22):** all 17,224 curves have slopes that never decrease, which
    the OPF's piecewise linear costs (`opf/cost.rs`, as MATPOWER's `makeAy`) need.
- **`case.inl`.** 7 fields per record. Every generator has exactly one record, and none refers to
  a generator that doesn't exist. R is never negative, and it's 0 on 72 in-service generators.
  **ID is written without quotes** in all 17,224 records, as `case.rop`'s GENID is (found
  2026-12-22), though A.4 quotes it.
- **`case.con`.**
  - **Events:** each record has at most one event, as the spec says.
    - 207,902 branch outages: 184,506 lines and 23,396 transformers
    - 37,788 generator outages
  - **References:** every event refers to an existing element in the file's own bus order. No
    label repeats within a file. Labels are free-form tokens of letters, digits and punctuation,
    in patterns such as `LINE-n-n-n`, `L_n~n` and `GEN-n-n`, where n stands for a number.
  - **Line shapes (counted 2026-12-22):** every line is one of `CONTINGENCY <label>`, `END`
    and the two events, with tokens separated by runs of spaces (no tabs, no blank lines).
    Every CKT is digits, and every unit ID one or two digits. Labels use upper case letters,
    digits, `-`, `.`, `_` and `~`, and a few lower case `a` and `y`.
  - **12 records have no event,** all in Network 10's scenario 1 (6 per part).
  - **2 outages name a transformer that's already out of service:** the transformer from bus
    259 to bus 6855, circuit 1, in one Network 10 scenario per part.

<details>
<summary>The commands behind these counts (throwaway, read-only)</summary>

Run from `testdata/go-c1/` after `scripts/fetch-go-c1.sh`, with each script saved outside the data
directories and run as `python3 -I <script> …`, the data passed only as arguments. `raw_values.py`
holds the rough `case.raw` reader the others reuse: they load its `records` function, everything
before its counting. It's a throwaway, not a reference for the Rust reader.

```sh
# Layout: networks and scenarios per part, and inputfiles.ini
for p in */Original_Dataset_*; do echo "$p"; for n in $p/Network_*; do echo "  $(basename $n) $(ls -d $n/scenario_* | wc -l)"; done; done
find . -name inputfiles.ini -exec md5sum {} + | awk '{print $1}' | sort | uniq -c
unzip -Z1 <bundle>.zip | grep -vE '/scenario_[0-9]+/(case\.raw|case\.con)?$' | grep -v '/$'
# Text: encodings, line endings, BOMs, non-ASCII bytes, and how each file type ends
for t in case.raw case.rop case.inl case.con; do find . -name $t -exec file -b {} + | sort | uniq -c; done
find . -name 'case.*' -print0 | xargs -0 python3 -I eol.py
find . -name 'case.*' -print0 | xargs -0 python3 -I bare_cr.py
find . -type f -name 'case.*' -exec grep -lP '[^\x00-\x7F]' {} + | wc -l
for t in case.raw case.rop case.con; do find . -name $t -exec sh -c 'tail -c 12 "$1" | od -An -c' _ {} \; | sort | uniq -c; done
find . -name case.inl -exec sh -c 'tail -n 2 "$1" | tr -d "\r" | tr "\n" "|"; echo' _ {} \; | sort | uniq -c
# case.raw: sections, values, CZ 2, BINIT, Real-Time against Offline
find . -name case.raw -print0 | xargs -0 python3 -I raw_sections.py
find . -name case.raw -path '*scenario_*' -print0 | xargs -0 python3 -I raw_values.py
python3 -I sizes.py raw_values.py   # the size table, over every scenario
find . -name case.raw -path '*scenario_*' -print0 | xargs -0 python3 -I raw_details.py raw_values.py
python3 -I nomv.py raw_values.py $(find . -name case.raw -path '*Network_07*scenario_1/*')
find . -name case.raw -path '*scenario_*' -print0 | xargs -0 python3 -I binit.py raw_values.py
python3 -I ro_compare.py raw_values.py
python3 -I ro_swsh_ide.py raw_values.py
# case.rop and case.inl coverage, then case.con
find . -name case.rop -exec awk '/^ *0 *($|\/)/' {} + | tr -d '\r' | sort | uniq -c
python3 -I rop_inl.py raw_values.py
python3 -I con.py raw_values.py
python3 -I oos_outage.py raw_values.py
for f in $(find . -name case.con); do awk -v f="$f" 'prev ~ /^CONTINGENCY/ && $0 ~ /^ *END *\r?$/ {n++} {prev=$0} END {if (n) print n, f}' "$f"; done
```

`raw_values.py`:

```python
# Rough, throwaway reader of GO Challenge 1 case.raw files (rev 33, two-winding transformers),
#   for counting what the data holds. Not a reference for the Rust reader.
import sys, csv, collections, io, json
SECTIONS = ['bus','load','fshunt','gen','line','xfmr','area','tdc','vsc','icorr','mtdc','msl',
            'zone','iat','owner','facts','swsh','gne','induction']
def records(path):
    lines = open(path, encoding='ascii').read().splitlines()
    out = {s: [] for s in SECTIONS}; sec = 0; i = 3
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith('Q'): break
        if s.startswith('0') and (len(s) == 1 or s[1] in ' /'):
            sec += 1; i += 1; continue
        n = 4 if SECTIONS[sec] == 'xfmr' else 1
        rec = []
        for line in lines[i:i+n]:
            rec.append([f.strip() for f in next(csv.reader([line], quotechar="'", skipinitialspace=True))])
        out[SECTIONS[sec]].append((i+1, rec)); i += n
    return lines[0], out
C = collections.defaultdict(collections.Counter)
sizes = {}
for path in sys.argv[1:]:
    head, r = records(path)
    net = path.split('/')[-3] if 'scenario_' in path else path
    sizes.setdefault(net.replace('O-','?-').replace('R-','?-')[:10], {k: len(v) for k, v in r.items() if k in ('bus','load','fshunt','gen','line','xfmr','swsh')})
    for k in ('bus','load','fshunt','gen','line','swsh'):
        for _, rec in r[k]: C[k+' nfields'][len(rec[0])] += 1
    for _, rec in r['xfmr']: C['xfmr nfields per line'][tuple(len(l) for l in rec)] += 1
    for _, (b,) in r['bus']:
        C['bus IDE'][b[3]] += 1; C['bus BASKV>0'][float(b[2]) > 0] += 1
        C['bus NVHI/NVLO/EVHI/EVLO'][tuple(b[9:13])] += 1
    for _, (l,) in r['load']: C['load STATUS'][l[2]] += 1; C['load ID len/quoted'][(len(l[1]), l[1] != l[1].strip())] += 1
    for _, (f,) in r['fshunt']: C['fshunt STATUS'][f[2]] += 1
    gbus = collections.Counter(); gkeys = collections.Counter()
    for _, (g,) in r['gen']:
        C['gen STAT'][g[14]] += 1; C['gen MBASE==0'][float(g[8]) == 0] += 1
        gkeys[(g[0], g[1])] += 1; gbus[g[0]] += 1
        C['gen ID'][g[1]] += 1
    C['dup gen keys'][sum(1 for v in gkeys.values() if v > 1)] += 1
    ide = {b[0]: b[3] for _, (b,) in r['bus']}
    for bus, ty in ide.items():
        ing = any(g[0] == bus and g[14] == '1' for _, (g,) in r['gen'])
        C['IDE vs in-service gen'][(ty, ing)] += 1
    bkeys = collections.Counter()
    for _, (l,) in r['line']:
        C['line ST'][l[13]] += 1
        C['line GI/BI/GJ/BJ nonzero'][any(float(x) != 0 for x in l[9:13])] += 1
        C['line RATEA==0'][float(l[6]) == 0] += 1; C['line R,X zero'][(float(l[3]) == 0, float(l[4]) == 0)] += 1
        bkeys[(l[0], l[1], l[2])] += 1; C['CKT'][l[2]] += 1
    for _, (a, b, c, d) in r['xfmr']:
        C['xfmr K'][a[2]] += 1; C['xfmr CW,CZ,CM'][(a[4], a[5], a[6])] += 1; C['xfmr STAT'][a[11]] += 1
        C['xfmr MAG1!=0, MAG2!=0'][(float(a[7]) != 0, float(a[8]) != 0)] += 1
        C['xfmr WINDV1!=1, WINDV2!=1, ANG1!=0'][(float(c[0]) != 1, float(d[0]) != 1, float(c[2]) != 0)] += 1
        C['xfmr R12==0, X12==0'][(float(b[0]) == 0, float(b[1]) == 0)] += 1
        C['xfmr NOMV1, NOMV2 nonzero'][(float(c[1]) != 0, float(d[1]) != 0)] += 1
        C['xfmr COD1'][c[6]] += 1
        bkeys[(a[0], a[1], a[3])] += 1; C['CKT'][a[3]] += 1
    lk = {(l[0], l[1], l[2]) for _, (l,) in r['line']}; tk = {(a[0], a[1], a[3]) for _, (a, *_) in r['xfmr']}
    C['dup branch keys within tables'][sum(1 for v in bkeys.values() if v > 1) - len(lk & tk)] += 1
    C['keys shared by a line and a transformer'][len(lk & tk)] += 1
    rev = {(j, i, c) for (i, j, c) in lk | tk}
    C['keys also present reversed'][len(rev & (lk | tk))] += 1
    for _, (s,) in r['swsh']:
        C['swsh STAT'][s[3]] += 1
        blocks = [(int(float(s[10+2*k])), float(s[11+2*k])) for k in range(8)]
        nz = [n * b != 0 for n, b in blocks]
        lead = next((k for k, v in enumerate(nz) if not v), 8)
        C['swsh leading nonzero blocks'][lead] += 1
        C['swsh nonzero block after a zero one'][any(nz[lead:])] += 1
        tot = [n * b for n, b in blocks[:lead]]
        lo = sum(min(0, t) for t in tot); hi = sum(max(0, t) for t in tot); binit = float(s[9])
        C['swsh BINIT within [lo, hi] (1e-6)'][lo - 1e-6 <= binit <= hi + 1e-6] += 1
        C['swsh signs (neg, pos)'][(any(t < 0 for t in tot), any(t > 0 for t in tot))] += 1
    C['unused sections nonempty'][tuple(k for k in ('area','tdc','vsc','icorr','mtdc','msl','zone','iat','owner','facts','gne','induction') if r[k])] += 1
for k, v in C.items():
    items = v.most_common(12)
    print(f'{k}: {items}{" ..." if len(v) > 12 else ""}')
print('sizes:'); [print(' ', k, v) for k, v in sorted(sizes.items())]
```

`sizes.py`:

```python
import sys, collections, glob
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
KEYS = ('bus', 'load', 'fshunt', 'gen', 'line', 'xfmr', 'swsh')
per = collections.defaultdict(list)
for path in sorted(glob.glob('*/Original_Dataset_*/Network_*/scenario_*/case.raw')):
    _, r = ns['records'](path)
    net = [p for p in path.split('/') if p.startswith('Network_')][0]
    scen = path.split('/')[-2]
    per[net[:10]].append((net, scen, tuple(len(r[k]) for k in KEYS)))
for net, rows in sorted(per.items()):
    distinct = sorted(set(sizes for _, _, sizes in rows))
    print(net, len(rows), 'scenarios,', len(distinct), 'distinct size tuples')
    for k, key in enumerate(KEYS):
        vals = [s[k] for _, _, s in rows]
        print(f'   {key:7} {min(vals):>6} to {max(vals):>6}')
    print('   scenario_1 sizes by part:', sorted({(n, s) for n, sc, s in rows if sc == 'scenario_1'}))
```

`eol.py`:

```python
import sys, re, collections
for path in sys.argv[1:]:
    b = open(path, 'rb').read()
    crlf = b.count(b'\r\n'); lf = b.count(b'\n') - crlf; cr = b.count(b'\r') - crlf
    if lf == 0 and cr == 0: continue
    # where: line numbers (by LF) of bare CRs and LF-only lines, and their text
    lines = b.split(b'\n')
    bare_cr = [(i+1, l[:60]) for i, l in enumerate(lines) if b'\r' in l.rstrip(b'\r')]
    lf_only = [i+1 for i, l in enumerate(lines[:-1]) if not l.endswith(b'\r')]
    print(path, f'crlf={crlf} lf_only={lf} bare_cr={cr}', 'lf_only_lines', lf_only[:5], '...' if len(lf_only)>5 else '', 'bare_cr', bare_cr[:3])
```

`bare_cr.py`:

```python
import sys, re
for path in sys.argv[1:]:
    b = open(path, 'rb').read()
    print(path, 'bare CR:', len(re.findall(rb'\r(?!\n)', b)), 'CRCRLF:', b.count(b'\r\r\n'))
```

`raw_sections.py`:

```python
import sys, collections, re
# For each case.raw: the case-ID line, the terminator lines (first char '0' after the 3 ID lines),
#   how many sections, and data lines with '/' outside single quotes.
terms = collections.Counter(); nsec = collections.Counter(); rev = collections.Counter()
slash_data = collections.Counter(); qline = collections.Counter(); first = collections.Counter()
def outside_quotes_slash(line):
    q = False
    for c in line:
        if c == "'": q = not q
        elif c == '/' and not q: return True
    return False
for path in sys.argv[1:]:
    lines = open(path, encoding='ascii').read().splitlines()
    idf = [f.strip() for f in lines[0].split('/')[0].split(',')]
    rev[(len(idf), idf[2] if len(idf) > 2 else None)] += 1
    first[lines[0].split('/')[1].strip()[:30] if '/' in lines[0] else '(no comment)'] += 1
    k = 0; sec = 0
    for line in lines[3:]:
        s = line.strip()
        if s == 'Q' or s.startswith('Q'):
            qline[s[:20]] += 1; break
        if s.startswith('0') and (len(s) == 1 or s[1] in ' /,'):
            # a '0' alone or '0 /...' ends a section (data records start with a bus number > 0)
            terms[re.sub(r'\s+', ' ', s)[:70]] += 1; sec += 1; continue
        if outside_quotes_slash(line): slash_data[sec] += 1
    nsec[sec] += 1
print('case-ID fields, REV:', dict(rev)); print('case-ID comment starts:', dict(first))
print('sections per file:', dict(nsec)); print('Q lines:', dict(qline))
print('data lines with / outside quotes, by section index:', dict(slash_data))
print('terminator lines:'); [print(f'  {n:4} {t}') for t, n in terms.most_common()]
```

`raw_details.py`:

```python
import sys, collections, importlib.util
spec = importlib.util.spec_from_file_location('rv', sys.argv[1]); 
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
records = ns['records']
C = collections.defaultdict(collections.Counter)
for path in sys.argv[2:]:
    head, r = records(path)
    net = [p for p in path.split('/') if p.startswith('Network_')][0]
    sbase = float(head.split('/')[0].split(',')[1])
    C['SBASE'][sbase] += 1
    for _, (a, b, c, d) in r['xfmr']:
        if a[5] == '2':
            C['CZ=2 by network'][net] += 1
            C['CZ=2: SBASE12 vs SBASE'][(float(b[2]), sbase)] += 1
    worst = 0
    for _, (s,) in r['swsh']:
        blocks = [(int(float(s[10+2*k])), float(s[11+2*k])) for k in range(8)]
        lead = next((k for k, (n, bb) in enumerate(blocks) if n * bb == 0), 8)
        tot = [n * bb for n, bb in blocks[:lead]]
        lo = sum(min(0, t) for t in tot); hi = sum(max(0, t) for t in tot); binit = float(s[9])
        if not (lo - 1e-6 <= binit <= hi + 1e-6):
            out = max(lo - binit, binit - hi)
            C['BINIT outside by network'][net] += 1
            C['BINIT outside: STAT'][s[3]] += 1
            worst = max(worst, out); C['BINIT outside, MVAr beyond the range (rounded up)'][int(out) + 1 if out >= 1 else round(out, 3)] += 1
    for _, (l,) in r['load']: pass
for k, v in C.items(): print(f'{k}: {v.most_common(15)}')
```

`nomv.py`:

```python
import sys, collections
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
C = collections.Counter()
for path in sys.argv[2:]:
    _, r = ns['records'](path); kv = {b[0]: float(b[2]) for _, (b,) in r['bus']}
    for _, (a, b, c, d) in r['xfmr']:
        if a[5] == '2':
            n1, n2 = float(c[1]), float(d[1])
            C[('NOMV1==0' if n1 == 0 else 'NOMV1==BASKV_I' if abs(n1 - kv[a[0]]) < 1e-9 else 'NOMV1!=BASKV_I',
               'NOMV2==0' if n2 == 0 else 'NOMV2==BASKV_J' if abs(n2 - kv[a[1]]) < 1e-9 else 'NOMV2!=BASKV_J')] += 1
print(C)
```

`binit.py`:

```python
import sys, collections
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
b = collections.Counter(); worst = 0
for path in sys.argv[2:]:
    _, r = ns['records'](path)
    for _, (s,) in r['swsh']:
        blocks = [(int(float(s[10+2*k])), float(s[11+2*k])) for k in range(8)]
        lead = next((k for k, (n, bb) in enumerate(blocks) if n * bb == 0), 8)
        tot = [n * bb for n, bb in blocks[:lead]]
        lo, hi, x = sum(min(0, t) for t in tot), sum(max(0, t) for t in tot), float(s[9])
        out = max(lo - x, x - hi)
        if out > 1e-6:
            worst = max(worst, out)
            b['<= 0.04 MVAr' if out <= 0.04 + 1e-9 else '0.04 to 1 MVAr' if out < 1 else '>= 1 MVAr'] += 1
print(dict(b), 'total', sum(b.values()), 'worst', round(worst, 3))
```

`ro_compare.py`:

```python
import sys, collections, glob, os
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
# Each table's key, and the fields the operating point may change (bus VM, VA; gen PG, QG; BINIT)
KEYS = {'bus': lambda r: (r[0][0],), 'load': lambda r: (r[0][0], r[0][1]), 'fshunt': lambda r: (r[0][0], r[0][1]),
        'gen': lambda r: (r[0][0], r[0][1]), 'line': lambda r: (r[0][0], r[0][1], r[0][2]),
        'xfmr': lambda r: (r[0][0], r[0][1], r[0][3]), 'swsh': lambda r: (r[0][0],)}
ALLOWED = {('bus', 0): {7, 8}, ('gen', 0): {2, 3}, ('swsh', 0): {9}}
USED = {('bus', 0): {0, 4, 7, 8, 9, 10, 11, 12}, ('load', 0): {0, 1, 2, 5, 6}, ('fshunt', 0): {0, 1, 2, 3, 4},
        ('gen', 0): {0, 1, 2, 3, 4, 5, 14, 16, 17}, ('line', 0): {0, 1, 2, 3, 4, 5, 6, 8, 13},
        ('xfmr', 0): {0, 1, 3, 7, 8, 11}, ('xfmr', 1): {0, 1}, ('xfmr', 2): {0, 2, 3, 5}, ('xfmr', 3): {0},
        ('swsh', 0): {0, 3, 9} | set(range(10, 26))}
def norm(x):
    try: return float(x)
    except ValueError: return x.strip()
C = collections.Counter(); used_diff = collections.Counter(); unused_diff = collections.Counter()
for rpath in sorted(glob.glob('*/Original_Dataset_Real-Time_*/Network_*/scenario_*/case.raw')):
    opath = rpath.replace('Real-Time', 'Offline').replace('R-0', 'O-0').replace('R-1', 'O-1')
    (_, r), (_, o) = ns['records'](rpath), ns['records'](opath)
    clean = True
    for sec, key in KEYS.items():
        rk = {key(rec): rec for _, rec in r[sec]}; ok = {key(rec): rec for _, rec in o[sec]}
        if rk.keys() != ok.keys(): C[f'{sec}: different keys'] += 1; clean = False; continue
        for k, ra in rk.items():
            for li, (la, lb) in enumerate(zip(ra, ok[k])):
                for fi, (x, y) in enumerate(zip(la, lb)):
                    if norm(x) == norm(y): continue
                    if fi in ALLOWED.get((sec, li), set()): C['operating-point field differs'] += 1
                    elif fi in USED.get((sec, li), set()): used_diff[(sec, li, fi)] += 1; clean = False
                    else: unused_diff[(sec, li, fi)] += 1
    C['pairs'] += 1; C['pairs whose used fields differ only in the operating point'] += clean
print(dict(C)); print('used fields differing:', dict(used_diff)); print('unused fields differing:', dict(unused_diff))
```

`ro_swsh_ide.py`:

```python
import sys, collections, glob
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
def rng(s):
    blocks = [(int(float(s[10+2*k])), float(s[11+2*k])) for k in range(8)]
    lead = next((k for k, (n, b) in enumerate(blocks) if n * b == 0), 8)
    tot = [n * b for n, b in blocks[:lead]]
    return round(sum(min(0, t) for t in tot), 6), round(sum(max(0, t) for t in tot), 6), sorted(round(t, 6) for t in tot), blocks[:lead]
C = collections.Counter(); ide = collections.Counter()
for rpath in sorted(glob.glob('*/Original_Dataset_Real-Time_*/Network_*/scenario_*/case.raw')):
    opath = rpath.replace('Real-Time', 'Offline').replace('R-0', 'O-0').replace('R-1', 'O-1')
    (_, r), (_, o) = ns['records'](rpath), ns['records'](opath)
    net = [p for p in rpath.split('/') if p.startswith('Network_')][0]
    ok = {rec[0][0]: rec[0] for _, rec in o['swsh']}
    for _, rec in r['swsh']:
        a, b = rng(rec[0]), rng(ok[rec[0][0]])
        if a[3] != b[3]:
            C[(net, 'same range' if a[:2] == b[:2] else 'different range', 'same block totals' if a[2] == b[2] else 'different totals')] += 1
    ob = {rec[0][0]: rec[0] for _, rec in o['bus']}
    for _, (bus,) in r['bus']:
        if bus[3] != ob[bus[0]][3]: ide[(net, 'R IDE ' + bus[3], 'O IDE ' + ob[bus[0]][3])] += 1
for k, v in sorted(C.items()): print(v, k)
for k, v in ide.items(): print(v, k)
```

`rop_inl.py`:

```python
import sys, csv, collections, glob, os, configparser
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
def fields(line): return [f.strip() for f in next(csv.reader([line], quotechar="'", skipinitialspace=True))]
def rop(path):
    lines = open(path, encoding='ascii').read().splitlines()
    sec = 0; i = 1; out = collections.defaultdict(list); zero_x = 0  # line 1: the modification code
    while i < len(lines):
        s = lines[i].strip()
        if s.startswith('Q'): break
        if s.startswith('0') and (len(s) == 1 or s[1] in ' /'): sec += 1; i += 1; continue
        f = fields(lines[i])
        if sec == 9:  # piecewise linear cost tables: LTBL, LABEL, NPAIRS, then NPAIRS points
            n = int(f[2]); pts = [fields(l) for l in lines[i+1:i+1+n]]
            zero_x += sum(1 for l in lines[i+1:i+1+n] if l.strip().startswith('0'))
            out[sec].append((f, pts)); i += 1 + n; continue
        out[sec].append(f); i += 1
    return out, sec, zero_x
def files(scen):
    net = os.path.dirname(scen); ini = configparser.ConfigParser(); ini.read(os.path.join(net, 'inputfiles.ini'))
    return {t: os.path.join(scen if ini['INPUTS'][t] == 'x' else net, 'case.' + t.lower()) for t in ('RAW', 'ROP', 'INL', 'CON')}
C = collections.Counter(); X = collections.Counter()
for scen in sorted(glob.glob('*/Original_Dataset_*/Network_*/scenario_*')):
    f = files(scen); _, raw = ns['records'](f['RAW']); out, nsec, zx = rop(f['ROP'])
    C[f'rop sections after the code: {nsec}'] += 1; X['PWL point lines starting with 0'] += zx
    gens = {(g[0], g[1]) for _, (g,) in raw['gen']}; ins = {(g[0], g[1]) for _, (g,) in raw['gen'] if g[14] == '1'}
    disp = {(d[0], d[1]): d[3] for d in out[4]}; apd = {a[0]: a[6] for a in out[5]}; pwl = {p[0][0]: p for p in out[9]}
    C['dispatch units == generators'] += set(disp) == gens
    chain = {g: pwl.get(apd.get(disp.get(g))) for g in gens}
    X['generators without a full chain'] += sum(1 for v in chain.values() if v is None)
    X['in-service generators without a full chain'] += sum(1 for g in ins if chain[g] is None)
    X['dispatch units for unknown generators'] += len(set(disp) - gens)
    for g, p in chain.items():
        if p is None: continue
        xs = [float(a) for a, _ in p[1]]; ys = [float(b) for _, b in p[1]]
        X['cost curves'] += 1; X['NPAIRS'] += 0
        C[f'NPAIRS {len(xs)}'] += 1
        X['X not increasing'] += any(b <= a for a, b in zip(xs, xs[1:]))
        X['Y decreasing'] += any(b < a for a, b in zip(ys, ys[1:]))
    # INL: I, ID, H, PMAX, PMIN, R, D, ended by 0
    inl = {}
    for line in open(f['INL'], encoding='ascii').read().splitlines():
        s = line.strip()
        if not s or s.startswith('0') or s.startswith('Q'): break
        v = fields(line); inl[(v[0], v[1])] = float(v[5]); C[f'inl fields {len(v)}'] += 1
    X['generators without an inl record'] += len(gens - set(inl)); X['in-service without inl'] += len(ins - set(inl))
    X['inl records for unknown generators'] += len(set(inl) - gens)
    X['inl R == 0 (in service)'] += sum(1 for g in ins if inl.get(g) == 0.0); X['inl R < 0'] += sum(1 for v in inl.values() if v < 0)
    C['scenarios'] += 1
print(dict(C)); print(dict(X))
```

`con.py`:

```python
import sys, collections, glob, os, configparser, re
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
def files(scen):
    net = os.path.dirname(scen); ini = configparser.ConfigParser(); ini.read(os.path.join(net, 'inputfiles.ini'))
    return {t: os.path.join(scen if ini['INPUTS'][t] == 'x' else net, 'case.' + t.lower()) for t in ('RAW', 'CON')}
C = collections.Counter(); shapes = collections.Counter(); labels = collections.Counter(); per = {}
for scen in sorted(glob.glob('*/Original_Dataset_*/Network_*/scenario_*')):
    f = files(scen); _, raw = ns['records'](f['RAW'])
    lines = {(l[0], l[1], l[2]): l[13] for _, (l,) in raw['line']}
    xf = {(a[0], a[1], a[3]): a[11] for _, (a, *_) in raw['xfmr']}
    gens = {(g[1], g[0]): g[14] for _, (g,) in raw['gen']}
    toks = [l.split() for l in open(f['CON'], encoding='ascii').read().splitlines()]
    toks = [t for t in toks if t]
    i = 0; n = 0; seen = collections.Counter()
    while i < len(toks):
        t = toks[i]
        if t == ['END']:
            C['final END'] += 1; i += 1; C['lines after final END'] += len(toks) - i; break
        assert t[0] == 'CONTINGENCY', (scen, t)
        label = t[1]; seen[label] += 1; labels[re.sub(r'\d+', 'N', label)] += 1; C[f'start line tokens {len(t)}'] += 1
        body = []; i += 1
        while toks[i] != ['END']: body.append(toks[i]); i += 1
        i += 1; n += 1; C[f'events per record {len(body)}'] += 1
        for e in body:
            shapes[' '.join(w if w.isalpha() and w.isupper() else 'x' for w in e)] += 1
            if e[:2] == ['OPEN', 'BRANCH']:
                k = (e[4], e[7], e[9])
                if k in lines: C['branch event -> line'] += 1; C[f'  line in service {lines[k]}'] += 1
                elif k in xf: C['branch event -> transformer'] += 1; C[f'  xfmr in service {xf[k]}'] += 1
                elif (e[7], e[4], e[9]) in lines or (e[7], e[4], e[9]) in xf: C['branch event reversed'] += 1
                else: C['branch event -> unknown'] += 1
            elif e[:2] == ['REMOVE', 'UNIT']:
                k = (e[2], e[5])
                C['generator event' if k in gens else 'generator event -> unknown'] += 1
                if k in gens: C[f'  gen in service {gens[k]}'] += 1
    C['duplicate labels'] += sum(1 for v in seen.values() if v > 1)
    net = [p for p in scen.split('/') if p.startswith('Network_')][0][:10]; per.setdefault(net, set()).add(n)
print(dict(C)); print('event shapes:', dict(shapes)); print('label shapes:', labels.most_common(8)); print('contingencies per scenario, by network:', {k: (min(v), max(v)) for k, v in sorted(per.items())})
```

`oos_outage.py`:

```python
import sys, glob, os, configparser, collections
src = open(sys.argv[1]).read().split('C = collections.defaultdict')[0]; ns = {}; exec(src, ns)
for scen in sorted(glob.glob('*/Original_Dataset_*/Network_*/scenario_*')):
    net = os.path.dirname(scen); ini = configparser.ConfigParser(); ini.read(os.path.join(net, 'inputfiles.ini'))
    con = os.path.join(scen if ini['INPUTS']['CON'] == 'x' else net, 'case.con')
    _, raw = ns['records'](os.path.join(scen, 'case.raw'))
    off = {(a[0], a[1], a[3]) for _, (a, *_) in raw['xfmr'] if a[11] == '0'} | {(l[0], l[1], l[2]) for _, (l,) in raw['line'] if l[13] == '0'}
    offg = {(g[1], g[0]) for _, (g,) in raw['gen'] if g[14] == '0'}
    for line in open(con, encoding='ascii'):
        t = line.split()
        if t[:2] == ['OPEN', 'BRANCH'] and (t[4], t[7], t[9]) in off: print('out-of-service branch outage:', scen, t[4], t[7], t[9])
        if t[:2] == ['REMOVE', 'UNIT'] and (t[2], t[5]) in offg: print('out-of-service generator outage:', scen)
```

</details>

## Phase G0: Decisions

- [x] **Decide** how the files map onto the case model. Decided (2026-11-24): grow `Case` now.
      `Branch` gains a magnetizing admittance, so a transformer outage through
      `OpfOutage::branch(row)` takes it out exactly. Folding it into the from bus's shunt was
      the alternative: `Case` would stay unchanged, but an outage would leave the shunt behind.
      (Corrected 2026-12-22: this said `psse2mpc` folds it so, but `psse2mpc` drops it.) This
      is a breaking change, released as 0.3.0. Everything else `Case` can't hold (contingency
      limits, switched-shunt ranges, element IDs, participation factors and contingencies)
      stays in the reader's own types.
- [x] **Decide** where the reader lives. Decided (2026-11-24): a module of `ybus_powerflow`,
      `case::go`, beside `case::matpower`, which reuses `Case` and `PowerflowError`. A crate of
      its own was the alternative: a leaner power flow crate, but another one to version and
      publish.
- [x] **Decide** how tests get the data. Decided (2026-11-24): fetch it, as MATPOWER's cases
      are fetched. CC BY 4.0 allows committing it with attribution, but fetching keeps the
      repository small and follows the precedent. Hand-written fixtures and small results
      derived from the data are committed, the latter with attribution.

## Phase G1: Magnetizing admittance in `Branch`

- [x] `Branch` gains `g_mag` and `b_mag`, in p.u. on the system base, to ground at the from bus
      and not divided by the tap. The MATPOWER reader sets both to 0, and their docs say
      they're not part of MATPOWER's format. `Case::validate` doesn't check them for NaN, as it
      checks no other value: the readers reject NaN where it's read, and G3's will too. (The
      `Branch` in `tests/data_model_test.rs` is built by struct update, so it needed no change.)
- [x] `branch_stamps` adds `g_mag + j·b_mag` to Yff, after `pi_stamps`'s division by τ², so the
      AC power flow, the AC OPF and the derivatives all include it, from-end flows too. B″ gains
      `-b_mag` at (f, f). The DC models ignore it, as they ignore line charging, and say so.
      Tests:
      - Ybus entries match hand-computed ones.
      - An AC power flow with a magnetizing branch equals the same case with an equal shunt at
        the from bus instead.
      - That transformer's `OpfOutage::branch` equals the case with the branch removed and no
        shunt.

      The MATPOWER reference results are unchanged, since the fields are 0 there
      (`ybus_powerflow/tests/magnetizing_test.rs`).
- [x] `ybus_ffi` reads and writes the new columns, `YBUS_BRANCH_G_MAG` (101) and
      `YBUS_BRANCH_B_MAG` (102), with `ybus.h` regenerated and a C test. Field codes are
      MATPOWER's column numbers, so fields beyond its format take codes from 101 up, clear of
      any column MATPOWER might add. They're constants, not symbols, so `symbols.txt` is
      unchanged. `CHANGELOG.md` records the breaking change under [Unreleased].

## Phase G2: The data

- [x] `scripts/fetch-go-c1.sh` downloads the two bundles into the gitignored `testdata/go-c1/`,
      one directory per bundle, SHA-256 checked, reusing a verified extraction and honoring a
      `GO_C1_DIR` override, as `scripts/fetch-matpower.sh` does. OEDI publishes no checksums,
      so the pins are from the first download (2026-11-26), which a second, separate download
      matched. The README credits the data with the citation above. CI's cached fetch step
      comes with the first tests that read the data, as decided with the maintainer
      (2026-11-26). Those turned out to be G3's, which added it.
- [x] **Inspect** the data and record it, before G3 and G4 rely on it: "What the data holds",
      under "The data" above. Decided with the maintainer (2026-11-26), from those findings:
      - **Bus types: copy IDE.** It's always filled, with one reference bus per file that has
        an in-service generator. `bustypes` (`topology.rs`) already treats a PV bus with no
        in-service generator as PQ, as MATPOWER does, so no rule of the reader's own is needed.
        Deriving types from the generators was the alternative, but it would ignore data every
        file has.
      - **A generator without a `case.inl` record is an error,** naming the file and the
        generator. It never happens in the data, so a missing record means a broken or
        mismatched file. Reading it as a participation factor of 0 was the alternative.
        (Revised in G5, 2026-12-22: it's read as 0, as the formulation's A.4 lists only the
        nonzero factors.)
      - **CZ other than 1 is read only where it's equivalent to 1:** CZ 2 with SBASE12 equal to
        SBASE and NOMV1 and NOMV2 each 0 or their bus's BASKV, as all 5,700 in the data are.
        Anything else is an error naming the line, rather than a misreading. Converting by
        PSS/E's rules would go beyond the formulation, with nothing in the data to test it.
      - **BINIT is kept as given,** outside its C.9 range or not, and the range is recorded
        beside it. The operating point is a starting point (D.4), and G4's checks take BINIT as
        the file gives it. Clamping it into the range was the alternative.

## Phase G3: The `.raw` reader

- [x] `PowerflowError::GoParse { file, line, message }`, where `file` is a new `GoFile` (Raw,
      Rop, Inl or Con), displayed as `case.raw line {line}: …`. The UTF-8 and Latin-1 decoding
      moves out of `Case::from_bytes` into `decode`, a helper both readers share. `ybus_ffi` is
      unchanged, as decided with the maintainer (2026-11-26). The C library can't read GO files
      yet, so `GoParse` falls to `YBUS_ERROR_OTHER`, as `status.rs`'s test expects of a variant
      added later, until the C library gains GO entry points. Mapping it to `YBUS_ERROR_PARSE`,
      as first planned, would break that test's rule of one code per variant.
- [x] A tokenizer for the comma format (single quotes, `/` starting a comment outside quotes,
      `0` ending a section, `Q` ending the file), whose records keep their line numbers
      (`case/go/text.rs`, with unit tests). Strict, as decided with the maintainer (2026-11-26):
      what A.1.3 rules out, such as fields separated by blanks, double quotes and empty fields
      left to defaults, is an error. From G2's findings:
      - Lines end with CRLF or LF, mixed within a file.
      - The case identification's lines 2 and 3 are free text.
      - A terminator is `0` alone or followed by a `/` comment, with or without a space.
      - `Q` may stand in for the terminators still owed, as when the induction machine section
        isn't terminated.
- [x] `RawCase`, with the used fields of each section in file order and the IDs and circuits
      unquoted and trimmed (the data pads them, as in `'1 '`). Unused fields are checked for
      count but not kept, and unused sections are skipped by counting their terminators.
      They can hold records: area data always does.
      - **The types:** `RawCase` and its record types are `#[non_exhaustive]`, as decided with
        the maintainer (2026-11-26), and each record keeps the line it came from, for G4's
        errors (`case/go/raw.rs`).
      - **Two checks moved here from G4,** since they're about single fields: IDE must be 1 to
        4, and K must be 0, because a three-winding record is five lines.
      - **The rest stays for G4:** the CW, CZ and CM rules, and what a nonzero line-end shunt
        means (the data has none). So do all cross-record checks, such as duplicate keys and
        unknown buses.

      Tests:
      - hand-written fixtures in `ybus_powerflow/tests/data/go/` covering every section:
        several loads and shunts on one bus, elements out of service, a transformer with
        magnetizing admittance and an off-nominal ratio and shift, switched-shunt blocks, and
        skipped sections with records in them. They also cover the text G2 found: mixed line
        endings, padded IDs, both terminator spellings, and `Q` in place of the last
        terminators. The fixture is committed with LF endings, and `tests/go_raw_test.rs` builds
        the CRLF and mixed variants in code, so git's line-ending handling can't change it.
      - malformed input, checking the file and line named (`tests/go_raw_syntax_test.rs`, 23
        edits of the fixture)
      - a `catch_unwind` fuzz test, as `tests/matpower_fuzz_test.rs` does
        (`tests/go_raw_fuzz_test.rs`, renamed `go_fuzz_test.rs` in G5 as it took the other
        files)
- [x] **The real data,** in the tests and in CI, as decided with the maintainer (2026-11-26).
      - **The test:** `tests/go_raw_data_test.rs` reads every fetched `case.raw`, through
        `common::go_c1_dir`, which skips when the data isn't fetched unless
        `YBUS_REQUIRE_CASES=1`. The totals and each network's size ranges must match what G2's
        throwaway reader counted, so each reader checks the other. It took this to find that
        G2's size table had one scenario's sizes per network, mislabeled as scenario 1's; that
        table is now corrected.
      - **CI** caches the 24 MB of archives, not the 194 MB extracted, keyed on the fetch
        script's hash, and runs the script before `./check.sh`.

## Phase G4: Conversion to `Case`

- [x] `RawCase::to_case` returns a validated `Case` and `GoKeys` (`case/go/convert.rs`).
      `GoKeys` maps each bus I to its row, each generator's (I, ID) to its row, and each
      branch's (I, J, CKT) to its row, with lines before transformers. Case rows follow
      `RawCase`'s, so what `Case` doesn't hold lines up with them.
      - **Errors,** each naming `case.raw` and the record's line:
        - a bus number used twice
        - a record at a bus that doesn't exist
        - two loads, fixed shunts or generators with one (I, ID)
        - two branches with one (I, J, CKT), lines and transformers together, since
          `case.con` names either the same way, and in either direction, since PSS/E names
          one branch by both (added 2026-12-22, from G4's review)
        - a second switched shunt at a bus
        - the CW, CZ and CM rules below
        - a WINDV1 or WINDV2 that isn't positive (added 2026-12-22, from G4's review): a
          WINDV1 of 0 gave a tap of 0, which `Case` reads as a line's ratio of 1, and a WINDV2
          of 0 no ratio at all. The data's smallest are 0.9 and 1.0.
      - **Buses:**
        - In-service loads sum into the demand and in-service fixed shunts into the shunt.
        - In-service switched shunts add BINIT to the susceptance, as given, even outside its
          C.9 range (decided in G2).
        - NVHI and NVLO become the voltage limits, and VM and VA are copied.
        - The bus type is IDE's, copied (decided in G2). G3's reader already refuses an IDE
          other than 1 to 4.
      - **Generators:**
        - Copied: PG, QG, QT and QB for the reactive limits, PT and PB for the real limits,
          MBASE and STAT.
        - `vg_pu` is the bus's VM, since VS isn't used.
        - The capability curve and ramp columns are 0.
      - **Lines:** R, X and B, with RATEA as `rate_a` and RATEC as `rate_c` (and RATEB as
        `rate_b`, unused). GI, BI, GJ and BJ are ignored, as C.7 says; the data has none.
      - **Transformers:** R12 and X12, no charging, WINDV1/WINDV2 as the tap, ANG1 as the
        shift, MAG1 and MAG2 as `g_mag` and `b_mag`, and RATA1 and RATC1 as the ratings.
        CW and CM must be 1, and CZ 1, or 2 where that's equivalent (SBASE12 equal to SBASE,
        and NOMV1 and NOMV2 each 0 or their bus's BASKV, decided in G2). Anything else is an
        error naming the line. G3's reader already refuses a nonzero K.
      - **Angle limits:** ±360.

      Tests: the fixture converts to values worked out by hand, with its keys, and each
      error is checked for its line (`tests/go_case_test.rs`). Every fetched scenario
      converts (`tests/go_raw_data_test.rs`), and the fuzz test converts what reads.
- [x] Switched-shunt ranges by C.9's rule, and contingency voltage limits, on `RawCase`.
      `RawSwitchedShunt::susceptance_range_mvar` sums the negative and the positive block
      totals N·B over the leading blocks, up to the first whose total is 0. The contingency
      voltage limits need nothing new: they're `RawBus::evhi_pu` and `evlo_pu`, in `Case`'s
      bus order. Tests: the fixture's range, with a block after an empty one, one after a
      0 MVAr block, and none at all (`tests/go_raw_test.rs`). Over the data, the ranges give
      G2's counts (`tests/go_raw_data_test.rs`): 8 shunts with range [0, 0], and 690 BINIT
      values outside their range, of which 630 are within 0.04 MVAr, 7 are 0.04 to 1 MVAr out
      and 53 are 1 to 19.9 MVAr out. G2's 8 includes 4 shunts whose first block has steps of
      0 MVAr, as well as the 4 with N1 = 0.
- [x] **Write the bar** for the base case checks here, before running them on the data: the
      largest bus mismatch, in p.u., allowed at the Real-Time operating point, and how closely
      the AC power flow must reproduce the file's VM and VA. Decided with the maintainer
      (2026-11-27), before any mismatch was computed. It applies to every Real-Time scenario
      in the two bundles (120). **Revised with the maintainer on 2026-12-22,** after the first
      run missed it; the revision follows the first bar.
      - **The mismatch** is `V ∘ conj(Ybus V) − Sbus` over the connected buses, in p.u. on
        SBASE. V is the file's VM and VA. Sbus is the in-service generators' PG + jQG less the
        loads. Ybus is built by `AcModel` from the converted case, with the shunts and BINIT.
      - **Why two parts:** the files round VM to about 5 decimals and VA to about 4. On a
        low-impedance branch, that alone can leave a mismatch near 0.01 p.u. The median
        nonzero MAG2 is 0.0036 p.u., below that noise, so an absolute limit can't show the
        magnetizing model is right; only a comparison can.

      The first bar (2026-11-27):
      1. **The absolute limit:** the largest |ΔP| or |ΔQ| at any bus is at most 0.01 p.u.
         (1 MW or MVAr on 100 MVA).
      2. **The model comparison:** the 2-norm of the mismatch over the buses at either end of
         an in-service transformer must be smaller with our model than with each wrong one,
         in every scenario where the wrong one changes anything. Elsewhere the models' mismatches
         are identical. The wrong models:
         - **the magnetizing admittance dropped,** where any in-service transformer has one
         - **the magnetizing admittance divided by τ²,** as if it were on the far side of the
           ratio, where one also has τ ≠ 1
         - **the series impedance on winding 1's side of the ratio:** the branch reversed, with
           tap 1/τ and shift −θ, and the magnetizing admittance kept at bus I. This applies
           where any in-service transformer has τ ≠ 1 or θ ≠ 0.
      3. **The AC power flow:** Newton's method with the default options (reactive limits not
         enforced), started from the file's point, converges. Its VM is within 1e-3 p.u. of
         the file's and its VA within 0.1° on every connected bus. The reference bus keeps
         the file's angle, so the angles compare directly.

      A miss is recorded and investigated, and the bar changes only with the maintainer.

      **The first run (2026-12-22) missed it** in 110 of the 120 scenarios. Only Network 10
      met the absolute limit. Each network's worst values:

      ```
      network  mismatch_pu  ratio: no_mag  mag/τ²   reversed  iterations  vm_pu    va_deg
      01R      2.265        –              –        –         3           4.5e-2   7.7e-1
      03R      1.637e-1     1.002          1.000    0.847     2           8.9e-6   1.8e-4
      05R      9.157        –              –        –         5           2.8e-1   23.0
      07R      9.263e-2     0.819          1.000    0.239     2           2.0e-5   3.6e-4
      10R      5.1e-4       –              –        1.000     1           9.0e-5   2.9e-3
      ```

      Each ratio is our model's mismatch norm over a wrong model's, at its largest (a dash: the
      wrong model changes nothing in that network). What the investigation found:
      - **Networks 01 and 05: QG and BINIT are starting values, not a balance.**
        - **Real power balances:** |ΔP| ≤ 1.8e-4 p.u. at every bus.
        - **Reactive power doesn't, but only where it can vary:** |ΔQ| exceeds 0.01 p.u. only
          at buses with an in-service generator or switched shunt. In scenario 1 of each, the
          reactive power the voltages imply is within the bus's summed [QB, QT] at every such
          generator bus but one (in Network 05), and within the C.9 range at every such shunt.
          For example, generator 144 in Network 01 has QG = QB = −49.41 MVAr, while its
          voltages imply +141 MVAr.
        - **The power flow:** it holds BINIT fixed at load buses, so it lands up to 0.28 p.u.
          and 23° from the file.
      - **Networks 03 and 07: rounding.** The mismatches come in equal and opposite pairs across
        branches as small as x = 6e-5. There, VM's rounding to 1e-5 alone moves about
        0.17 p.u. The power flow reproduces the file to 2e-5 p.u. and 4e-4°.
      - **The comparison: rounding hides the magnetizing terms.** The rounding gives a norm near
        0.2 p.u. at the transformer ends, against magnetizing terms near 0.004 p.u. So our
        model and the magnetizing admittance over τ² differed only in the fourth digit, either
        way. That accounts for 32 of the comparison's 33 misses. The 33rd, in Network 10, is a
        tie to four digits with the reversed model (1.574e-3 p.u. each).
      - **The premise:** the first bar read "should be feasible" as a balanced point. The
        authors claim only bounds, and D.4 makes no claim at all (see "The starting point"
        under "The data").

      **The revised bar (2026-12-22).** It checks the model against the formulation's
      equations directly, checks the authors' actual claim on its own, and records the rest:
      1. **Our admittances against the formulation,** on every scenario of both parts (240),
         at the file's VM and VA, Offline included.
         - **What's compared:** at every bus, our mismatch `V ∘ conj(Ybus V) − Sbus` against
           the formulation's bus imbalance, the left sides of equations 46 and 49 with the sign
           changed.
         - **How the imbalance is computed:** from `RawCase` alone, with each line's and
           transformer's flows as equations 38 to 45 write them, and the loads, fixed shunts,
           switched shunts and generators as C.4 to C.9 read them.
         - **The limit:** they agree to 1e-9 p.u. in P and in Q at every bus, and every bus is
           in the model. The largest series admittance in the data is 1.6e4 p.u., so the
           rounding of double precision is near 1e-11. The smallest nonzero MAG2 is 8e-4 p.u.,
           so any misplaced element would differ by far more.
         - **Why this works:** it's an identity at any voltages, so it holds whether or not the
           file's point balances. It replaces the absolute limit and the comparison.
      2. **The authors' claim,** on the 120 Real-Time scenarios: the starting point is within
         the hard bounds 32 to 37, to the evaluator's 1e-4 p.u. (F.1).
         - **The bounds:** VM within [NVLO, NVHI]. An in-service generator's PG within
           [PB, PT] and QG within [QB, QT]. An in-service switched shunt's BINIT within its C.9
           range. An out-of-service generator's PG and QG at 0 (34, 36).
         - **The exceptions:** these were found while investigating the first bar, on
           2026-12-22. The test asserts exactly these, per network, so a change in the reader
           or the data shows. They're findings about the data, not misses of the conversion:
           - Network 10: 8 in-service PG values outside [PB, PT], by up to 2.7 p.u.
           - Network 07: 360 in-service BINIT values outside their range, by at most 4e-4 p.u.
             (0.04 MVAr)
           - **Out-of-service generators with a nonzero PG or QG:** 417 in Network 01, 720 in
             03, 2,100 in 05 and 1,860 in 07, counted over each network's scenarios. The
             conversion leaves these generators out, so nothing reads those values.

           Everything else is within its bounds, including every VM and every in-service QG.
      3. **Recorded, not judged,** on the 120 Real-Time scenarios. These describe the data; the
         authors make no claim that the point balances. For each network:
         - the largest |ΔP| and |ΔQ| of the mismatch
         - the largest |ΔQ| at buses whose reactive power is fixed, meaning no in-service
           generator or switched shunt
         - an AC power flow from the file's point (Newton's method, default options): whether
           it converges, its iterations, and its largest distance from the file's VM and VA

      A miss of 1 or 2 is recorded and investigated, and the bar changes only with the
      maintainer.
- [x] **The base case checks** (`tests/go_base_case_test.rs`), judged by the revised bar:
      - our admittances against the formulation's flow and balance equations, on every scenario
      - the Real-Time starting points against the hard bounds, with the recorded exceptions
      - the Real-Time mismatch and AC power flow, recorded

      **Results (2026-12-22):** the revised bar is met.
      1. **Our admittances:** they differ from the formulation's equations by at most
         1.0e-11 p.u., in Network 03's Real-Time part, against the limit of 1e-9. Each part's
         largest difference is between 2.4e-13 and 1.0e-11.
      2. **The bounds:** the Real-Time starting points break exactly the recorded ones. The
         largest violations:
         - out-of-service generators' outputs: 1.9 to 12.6 p.u.
         - Network 07's BINIT: 4.0e-4 p.u.
         - Network 10's PG: 2.7 p.u.
      3. **The record:** every power flow converges.

         ```
         network  max |ΔP|  max |ΔQ|  max |ΔQ|, fixed Q  iterations  vm_pu    va_deg
         01R      9.6e-5    2.265     7.9e-5             3           4.5e-2   7.7e-1
         03R      4.4e-2    1.637e-1  1.632e-1           2           8.9e-6   1.8e-4
         05R      1.8e-4    9.157     2.1e-4             5           2.8e-1   23.0
         07R      2.1e-2    9.3e-2    9.3e-2             2           2.0e-5   3.6e-4
         10R      5.1e-4    5.1e-4    4.4e-4             1           9.0e-5   2.9e-3
         ```

         In Networks 01 and 05, the buses whose reactive power is fixed balance to 2.1e-4 p.u.,
         while |ΔQ| reaches 9.2 p.u. where a generator or switched shunt can vary it. That
         confirms the investigation: there, QG and BINIT are starting values. Networks 03 and
         07's mismatches are rounding, and their fixed buses show it as much as the rest.
- [x] **A cross-check against MATPOWER.** `scripts/generate-go-reference.sh` and
      `scripts/generate_go_reference.m` convert scenario 1 of each of the 18 networks with
      `psse2mpc` under Octave. `tests/go_matpower_test.rs` compares the result with `to_case`'s:
      buses by number, and generators and branches by row.
      - **Where the results go:** decided with the maintainer (2026-11-27), they're generated,
        not committed. They're written into the gitignored `testdata/go-c1-reference/` and
        cached in CI, as the normalized MATPOWER cases are. This item first said they'd be
        committed.
      - **The magnetizing admittance:** this item first said `psse2mpc` folds it into the
        buses, to be compared on its own. It doesn't read it at all (corrected 2026-12-22). The
        base case checks test it against the formulation's equations instead.
      - **The known differences,** each modelled or left out with its reason in the test's
        docs:
        - the magnetizing admittance, which `psse2mpc` drops
        - BINIT of out-of-service switched shunts, which `psse2mpc` adds to BS but C.9 doesn't
          read
        - VG, which `psse2mpc` takes from VS
        - the bus order, which `psse2mpc` sorts
      - **`psse2mpc`'s warnings** are checked against the kinds it gives for these files. All
        are about sections Challenge 1 doesn't use: four section labels spelled differently
        from its own (FACTS, GNE, VSC DC lines and the misspelled multi-section lines), and
        skipped zone and owner names.

      **Results (2026-12-22):** apart from the known differences, every compared value agrees
      in all 18 scenarios:
      - **Buses:** type, PD, QD, GS, BS, area, VM, VA, BASKV, zone and the voltage limits
      - **Generators:** bus, PG, QG, the reactive and real limits, MBASE and status
      - **Branches:** ends, R, X, B, the three ratings, tap, shift, status and the angle limits

      The out-of-service BINIT difference shows on 6 buses, 3 in Network 05 of each bundle,
      by up to 63.3 MVAr. With it left out, the test reports exactly those. Generating takes
      about 100 s locally, and a rerun reuses the output.

## Phase G5: Costs, participation factors, contingencies and the instance

Planned with the maintainer on 2026-12-22. Each file is read faithfully into records that keep
their lines, as `RawCase` is, then resolved through `GoKeys` (`case/go/convert.rs`) into
generator order or onto `OpfOutage`. Errors name the file and the line, as
`PowerflowError::GoParse`. The data facts these items rely on are under "What the data holds".

**Decisions (2026-12-22):**
- **The survey's OPF bar:** every base case's DC OPF must converge. The AC OPF's outcome is
  recorded, and each failure is diagnosed before the survey closes, since MATPOWER's model
  isn't Challenge 1's: it has hard power balance, switched shunts fixed at BINIT, line
  ratings in MVA and no contingency limits. Requiring every AC OPF to converge was the
  alternative, but a miss could be a correct reading of a case MATPOWER's model can't solve.
- **Contingency limits:** `GoInstance::contingency_case()` gives the `Case` with Challenge 1's
  contingency limits, RATC and EVHI/EVLO, for outages to run on. Leaving them to goal 3 was the
  alternative, but goal 2 of this checklist lists them as data the reader provides. The
  generators' response by participation factor is the SCOPF's model, so it stays in goal 3.
- **The reference:** the competition's own reader, `data.py` in
  [GOCompetition/Evaluation](https://github.com/GOCompetition/Evaluation) (Python, stdlib only,
  `Data.read(raw, rop, inl, con)`), compared once, locally, with the results recorded here.
  The repository has no license file, so none of it is committed, and CI doesn't fetch it.
  What's committed checks against hand-written fixtures and G2's counts, which were computed
  independently. MATPOWER has no reader for these three files, and `readme.txt`'s counts
  aren't all right.

- [x] **`.rop`** (`case/go/rop.rs`): `RawCosts::parse` (and `from_bytes`, `from_path`) reads
      the three sections used, each record with its line: the generator dispatch units (BUS,
      GENID, DSPTBL), the active power dispatch tables (TBL, CTBL) and the piecewise linear cost
      tables (LTBL, NPAIRS and the points). `RawCosts::to_gencost(&GoKeys)` resolves them by
      C.10 into one `GenCost::PiecewiseLinear` per generator, in generator order, X in MW and
      Y in $/h, with startup and shutdown 0, for `Case.gencost`.
      - **Line 1 is data:** the modification code record, and also its section's terminator.
        It must read `0`: other codes change data, and Challenge 1 gives it in full.
      - **Points are read by NPAIRS,** never tested as terminators, since 5,248 point lines in
        the 36 files begin with `0`, 4,376 of them an X of 0. NPAIRS must be at least 1, as
        A.3.3 says, and X must increase strictly.
      - **GENID is read with or without quotes** (found 2026-12-22): A.3.1 quotes it, but every
        one of the 17,224 in the data is bare, as in `1`. Either way it's a short ID once
        trimmed, so `1` matches `case.raw`'s `'1 '`. Every `case.raw` generator ID in the data
        is digits without a leading zero, so reading the bare text needs no number rules.
      - **The other 13 sections must be empty,** as in all 36 files. A record in one is an
        error. That's stricter than `case.raw`, whose unused sections are skipped whatever
        they hold, because here a record would be a cost given another way, such as a
        quadratic or polynomial cost table, which skipping would drop without a word.
        (Corrected 2026-12-22: the plan said G3 refuses unused sections' records, but it skips
        them.)
      - **Errors naming the line:** a record in an unused section, a repeated TBL or LTBL, a
        dispatch unit at a generator `case.raw` doesn't have or a second one at a generator, a
        DSPTBL or CTBL naming no table, and X not strictly increasing. A generator without a
        dispatch unit is an error naming the file and the generator, at the line of the
        section's terminator. (G2 decided the same for `case.inl`, since revised there by A.4;
        A.3 gives a cost no such default.) Tables no dispatch unit reaches
        are ignored, as C.10 never reads them.
      - **Convexity isn't required** by the reader: the OPF's piecewise linear costs need it,
        and that's the OPF's to check. The data's curves are all convex.

      Tests: the fixture (`tests/data/go/small/case.rop`, matching `case.raw`'s three
      generators) reads record by record and resolves to costs worked out by hand, with CRLF
      and an early `Q` reading the same, and an empty file and 24 edits each refused at
      their line
      (`tests/go_rop_test.rs`). Over the data (`tests/go_files_data_test.rs`): every scenario's
      costs resolve, 88,160 in all; the 36 distinct files hold 17,224 dispatch units, dispatch
      tables and cost tables; the curves have 2 points (2,076), 3 (144), 4 (908), 5 (11,828)
      and 6 (2,268), with 4,376 points at X = 0; and every curve is convex with Y never
      decreasing. The fuzz test, renamed `tests/go_fuzz_test.rs`, reads and resolves truncated,
      mutated and oversized `case.rop` input without a panic, including an NPAIRS far beyond
      the points given.
- [x] **`.inl`** (`case/go/inl.rs`): `RawParticipation::parse` (and `from_bytes`,
      `from_path`) reads the one section's records, each with its line: I, ID and R, as
      `RawParticipationFactor`s. `RawParticipation::to_factors(&GoKeys)` resolves them by C.11
      into participation factors in generator order. Decided with the maintainer (2026-12-22):
      - **A generator without a record has a factor of 0,** as A.4 says: "Each nonzero
        generator participation factor is listed". This replaces G2's decision that it's an
        error, which didn't cite A.4. Every generator is listed in the data, which the
        whole-data test checks.
      - **A negative R is an error** naming the line, as A.4 and C.11 have it nonnegative. The
        data has none.

      And as read:
      - **ID is read with or without quotes,** as `case.rop`'s GENID is: A.4 quotes it, and
        all 17,224 in the data are bare.
      - **Errors naming the line:** a record for a generator `case.raw` doesn't have, a second
        record for a generator, and the field rules (7 fields, I from 1, R finite and from 0).
      - **The file must end with its terminator,** `0` with or without a comment and a final
        newline. Lines after it, such as `Q`, end the file. A `Q` or the end of the file before
        it is an error.

      Tests: the fixture (`tests/data/go/small/case.inl`) reads record by record, with one ID
      quoted and one bare, and resolves with the unlisted generator at 0. The data's three
      endings and CRLF read the same, and an empty file, 2 early endings and 8 edits are each
      refused at their line (`tests/go_inl_test.rs`). Over the data
      (`tests/go_files_data_test.rs`): every scenario's factors resolve, 88,160 in all, with
      every generator listed once, and 72 factors of 0, all on in-service generators, both
      per scenario and in the 36 distinct files' 17,224 records. `tests/go_fuzz_test.rs`
      fuzzes `case.inl` too.
- [x] **`.con`** (`case/go/contingency.rs`, since `con.rs` is a name Windows reserves, which
      `cargo package` warns of): `Contingencies::parse` (and `from_bytes`, `from_path`)
      reads the file into `Contingency { source_line, label, event }`, where `event` is an
      `Option<ContingencyEvent>`: `Branch { from, to, circuit }` or `Generator { bus, id }`.
      `Contingency::to_outage(&GoKeys)` gives the matching `OpfOutage` by C.12, and
      `Contingencies::to_outages` gives them all, in file order. From G2's findings:
      - **A record can have no event** (12 in the data). `to_outage` of one gives
        `OpfOutage::default()`, an outage of nothing: the base case.
      - **An outage can name an element already out of service** (2 in the data). It's kept as
        written, and maps to the element's row like any other: `OpfOutage` already says "a row
        already out of service stays out".
      - **A label** is any token without blanks. A repeated label in one file is an error.

      And as read, by A.5:
      - **Tokens are separated by blanks,** runs of them in the data, with no quotes. The
        comma files' field rules read the bus numbers, CKT and ID, through a `Record` built
        from the tokens. Keywords are upper case, and the event lines must be exactly
        `OPEN BRANCH FROM BUS <I> TO BUS <J> CIRCUIT <CKT>` or `REMOVE UNIT <ID> FROM BUS <I>`.
      - **The file ends with a final `END`** after the last record's. Lines after it are
        ignored, as after `case.raw`'s and `case.inl`'s ends.
      - **Errors naming the line:** a blank line, a start line other than
        `CONTINGENCY <label>`, a repeated label, another kind of event (A.5 lists 59 keywords
        and Challenge 1 uses 10), a second event, a bad bus number, CKT or ID, and a file that
        ends before its final `END`. From `to_outage`, an element the keys don't have, at the
        event's line. A branch is looked up in the direction written, as `GoKeys::branch_row`
        is, and since 0.4.2 `to_case` refuses a branch repeated in the other direction, so no
        other branch can answer to the reverse.

      Tests: the fixture (`tests/data/go/small/case.con`) has both events, a transformer, runs
      of blanks, a contingency with no event and an outage of a line already out; it reads
      contingency by contingency and maps onto outages worked out by hand. CRLF, a missing
      final newline and lines after the end read the same, and an empty file, 3 truncations and
      15 edits are each refused at their line (`tests/go_con_test.rs`). Over the data
      (`tests/go_files_data_test.rs`): 245,702 contingencies, of which 184,506 are line
      outages, 23,396 transformer outages and 37,788 generator outages, 12 have no event and 2
      name a transformer already out (no generator outage names one already out), and every
      one maps to an `OpfOutage` of one element or none. `tests/go_fuzz_test.rs` fuzzes
      `case.con` too.
- [x] **`GoInstance`** (`case/go/instance.rs`): the `RawCase`, the `Case` with `gencost` from
      `.rop`, the `GoKeys`, the participation factors, the contingencies and each one's
      `OpfOutage`, all lined up by case row or file order.
      - **`from_paths(raw, rop, inl, con)`** reads the four files through their readers, and
        checks that they fit: costs, factors and contingencies resolve through the keys, and
        the case with its costs validates. A file it can't read is
        `PowerflowError::NoCaseFile`, and the rest are the readers' own errors.
      - **`from_scenario_dir`** finds them through the network folder's `inputfiles.ini`,
        whose `[INPUTS]` section maps `RAW`, `ROP`, `INL` and `CON` to `.` (the network
        folder) or `x` (the scenario folder); Network 10 has `ROP=x` and `INL=x`. Files it
        doesn't name, such as the stray `case.raw3`, are ignored. A missing `inputfiles.ini`
        or file is `NoCaseFile`. The file is read much as Python's `configparser` reads it by
        default: keys in any case, blanks around keys and values, blank lines, `#` and `;`
        comments, other sections and other keys are all allowed, and `=` is the only
        separator. A problem in it is a `GoParse` naming the new `GoFile::InputFiles`, which
        `GoFile`'s `#[non_exhaustive]` allows without a breaking release: a line before the
        first section or without `=`, a second `[INPUTS]`, a repeated key, a value other than
        `.` or `x`, and a missing key or section.
      - **`contingency_case()`:** the `Case` with each branch's `rate_a` set to its `rate_c`
        (RATC), and each bus's voltage limits set to EVHI and EVLO, for outages through
        `ac_opf_outages` and `dc_opf_outages`. Ratings stay in MVA: the factor v in a line's
        current rating is for goal 3 (see "Ratings" under "The format").

      Tests (`tests/go_instance_test.rs`, 8): `from_paths` gives what the four readers give
      one at a time, names a file it can't read, and refuses contingencies that don't fit the
      network; `contingency_case` sets the fixture's RATC and EV limits and changes nothing
      else. The network folders are built from the fixtures under cargo's temporary folder,
      not committed: both layouts, with a decoy in each folder that shouldn't be read and a
      stray `case.raw3`; an `inputfiles.ini` with CRLF, comments and the other leniencies;
      and each error, at its line. Over the data (`tests/go_files_data_test.rs`):
      `from_scenario_dir` reads all 240 scenarios of both bundles, 20 with their own
      `case.rop` and `case.inl` and 220 with their network's (counted with a throwaway
      script), with the same costs and factors as reading the files `inputfiles.ini` names
      one at a time, 88,160 generators, 245,702 contingencies each with its outage, and each
      `contingency_case` valid.
- [x] **The cross-check against GO's `data.py`,** recorded here (2026-12-22). The plan had it
      a docs-only commit; it also adds the ignored test that writes our side out.
      - **What's compared:** in every scenario, each generator's cost points and
        participation factor, by its (bus, ID), and the contingency list in order, labels and
        events, between `data.py`'s reading and `GoInstance`'s. The ignored test
        `write_every_scenario_for_the_data_py_cross_check` (`tests/go_files_data_test.rs`)
        writes ours, with floats in Rust's shortest round-trip form, so Python reads back the
        same `f64`. `data.py` doesn't resolve costs itself, so the script follows each
        generator's chain as C.10 does: dispatch unit, DSPTBL to TBL, CTBL to LTBL. Its files
        are found through `inputfiles.ini` by Python's `configparser`, apart from our reading.
      - **How:** GOCompetition/Evaluation cloned at commit
        `6449d3c58616a49be1787726b308ef00f42e7b10` (2020-03-09, `master`'s last) into a
        directory of its own outside the repository, and the script below run with
        `python3 -I` (Python 3.10.7), the clone, the data and our dump passed as arguments.
        None of GO's code is committed.
      - **Result: everything agrees exactly.** All 240 scenarios: 88,160 generators, in the
        same order, each with its cost points and participation factor equal as `f64`s, and
        245,702 contingencies, labels and events, in the same order, 12 with no event.
        `data.py` keeps each kind of record in a dict, so a repeated key would hide one, but
        its counts match: 88,160 dispatch units and 88,160 `case.inl` records over the
        scenarios. Its `Data.read` doesn't rescale the factors: `normalize_participation_factors`
        runs only in `scrub`, its data-preparation step.
      - **The script finds differences:** run on a copy of our dump with three planted, a
        factor off by 1e-12, a cost point's Y off by about 1e-9 and a contingency dropped,
        it reports all three scenarios.
      - **What `data.py` printed:** 70 alerts while reading `case.raw`, one in each scenario of
        five Real-Time networks (bundle 1's 03, 07 and 10, bundle 2's 03 and 07), all "extra
        field" on line 1. Its end-of-line comment, such as `AUG 24 2018  11:29` after a comma,
        is split as a field by its CSV reading; it removes the comment and reads on, as our
        reader does by A.1.2's comment rule. Nothing to change.

<details>
<summary>The cross-check's commands and script (throwaway, read-only)</summary>

```sh
mkdir -p go-eval/script && cd go-eval
git clone https://github.com/GOCompetition/Evaluation.git clone
git -C clone checkout 6449d3c58616a49be1787726b308ef00f42e7b10
# Our side, from the repository
YBUS_GO_DUMP=$PWD/ybus-dump.tsv cargo test -p ybus_powerflow --test go_files_data_test \
    write_every -- --ignored
# The script below, saved as script/crosscheck.py, run from its own folder
cd script && python3 -I crosscheck.py ../clone <repository>/testdata/go-c1 ../ybus-dump.tsv
```

```python
"""Compares GoInstance's reading of every GO Challenge 1 scenario, as the ignored test
write_every_scenario_for_the_data_py_cross_check dumps it, with GO's own reader, data.py.

Usage: python3 -I crosscheck.py <clone of GOCompetition/Evaluation> <GO data folder> <dump>
"""
import configparser
import contextlib
import io
import os
import sys
from multiprocessing import Pool

clone, data_dir, dump = sys.argv[1:4]
sys.path.insert(0, clone)
import data  # GO's data.py


def read_dump(path):
    scenarios, current = {}, None
    with open(path) as f:
        for line in f:
            fields = line.rstrip('\n').split('\t')
            if fields[0] == 'S':
                current = {'generators': [], 'contingencies': []}
                scenarios[fields[1]] = current
            elif fields[0] == 'G':
                bus, gid, factor = int(fields[1]), fields[2], float(fields[3])
                points = [tuple(float(v) for v in p.split(',')) for p in fields[4:]]
                current['generators'].append(((bus, gid), factor, points))
            elif fields[0] == 'C':
                label, kind = fields[1], fields[2]
                if kind == 'B':
                    event = ('B', int(fields[3]), int(fields[4]), fields[5])
                elif kind == 'G':
                    event = ('G', int(fields[3]), fields[4])
                else:
                    event = None
                current['contingencies'].append((label, event))
    return scenarios


def paths(scenario):
    """The four files, found through inputfiles.ini by configparser"""
    network = os.path.dirname(scenario)
    ini = configparser.ConfigParser()
    ini.read(os.path.join(network, 'inputfiles.ini'))
    out = []
    for key in ('raw', 'rop', 'inl', 'con'):
        folder = {'x': scenario, '.': network}[ini['INPUTS'][key]]
        out.append(os.path.join(folder, 'case.' + key))
    return out


def compare(item):
    name, ours = item
    problems = []
    d = data.Data()
    noise = io.StringIO()
    with contextlib.redirect_stdout(noise):
        d.read(*paths(os.path.join(data_dir, name)))
    rop, inl = d.rop, d.inl
    # The generators, in file order, then each one's cost chain and participation factor
    keys = list(d.raw.generators.keys())
    our_keys = [key for key, _, _ in ours['generators']]
    if keys != our_keys:
        problems.append('generator keys differ')
    counts = (len(rop.generator_dispatch_records), len(inl.generator_inl_records))
    for key, factor, points in ours['generators']:
        try:
            unit = rop.generator_dispatch_records[key]
            table = rop.active_power_dispatch_records[unit.dsptbl]
            curve = rop.piecewise_linear_cost_functions[table.ctbl]
            theirs = [(p.x, p.y) for p in curve.points]
        except KeyError as err:
            problems.append('%s: no cost chain (%s)' % (key, err))
            continue
        if theirs != points:
            problems.append('%s: points %s, ours %s' % (key, theirs, points))
        record = inl.generator_inl_records.get(key)
        r = record.r if record is not None else 0.0
        if r != factor:
            problems.append('%s: factor %r, ours %r' % (key, r, factor))
    # The contingencies, in file order (dicts keep insertion order)
    theirs = []
    for c in d.con.contingencies.values():
        events = [('B', e.i, e.j, e.ckt) for e in c.branch_out_events]
        events += [('G', e.i, e.id) for e in c.generator_out_events]
        if len(events) > 1:
            problems.append('%s: %d events' % (c.label, len(events)))
        theirs.append((c.label, events[0] if events else None))
    if theirs != ours['contingencies']:
        diffs = [(a, b) for a, b in zip(theirs, ours['contingencies']) if a != b]
        problems.append('contingencies differ: %d vs %d, first differences %s'
                        % (len(theirs), len(ours['contingencies']), diffs[:3]))
    return (name, problems, len(keys), counts, len(theirs),
            sum(e is None for _, e in theirs), len(noise.getvalue().splitlines()))


if __name__ == '__main__':
    ours = read_dump(dump)
    with Pool() as pool:
        results = pool.map(compare, sorted(ours.items()), chunksize=1)
    bad = [(name, p) for name, p, *_ in results if p]
    print('scenarios compared: %d' % len(results))
    print('generators: %d, of which with cost records %d and inl records %d'
          % (sum(r[2] for r in results), sum(r[3][0] for r in results),
             sum(r[3][1] for r in results)))
    print('contingencies: %d, of which with no event %d'
          % (sum(r[4] for r in results), sum(r[5] for r in results)))
    print('lines data.py printed while reading: %d' % sum(r[6] for r in results))
    print('scenarios with differences: %d' % len(bad))
    for name, problems in bad[:5]:
        print(name)
        for p in problems[:5]:
            print('   ', p)
```

Its output:

```text
scenarios compared: 240
generators: 88160, of which with cost records 88160 and inl records 88160
contingencies: 245702, of which with no event 12
lines data.py printed while reading: 70
scenarios with differences: 0
```

</details>

- [x] **Write the survey's bar** here, in its own commit, before the survey runs. Written
      2026-12-22, from the plan's outline and the decisions above. Before writing it, one data
      fact was counted, since it decides whether the DC OPF can run at all: no in-service line
      or transformer in any scenario has a reactance of 0, which `dc_opf` refuses
      (`ZeroReactance`). No OPF had been run on the data.

      **The bar.** Every item runs on all 240 scenarios of both bundles, Offline and
      Real-Time, in a release build, one solve at a time. Items 1 to 4 are hard: a miss is
      reported to the maintainer before anything else is done, and the bar changes only with
      them. Items 5 and 6 are recorded, and each failure in them is diagnosed before the survey
      closes.
      1. **Reading:** every scenario reads through `GoInstance::from_scenario_dir`. Each
         scenario's reading time is recorded, with no limit.
      2. **G2's counts:** each network's number of scenarios, and its sizes as the minimum and
         maximum over them of buses, loads, fixed shunts, generators, lines, transformers,
         switched shunts and contingencies, equal the table under "What the data holds"
         exactly.
      3. **G4's revised base case bar** still holds: `scripts/benchmark-go.sh` first runs
         `tests/go_base_case_test.rs` and `tests/go_files_data_test.rs` with
         `YBUS_REQUIRE_CASES=1`, and records that they pass.
      4. **The DC OPF** of every base case, `dc_opf` on `GoInstance::case` with
         `DcOpfOptions::default()` (MIPS, as MATPOWER runs it, with identical generators'
         outputs tied), returns `Ok` with `Status::Converged`. Its objective, iterations and
         time are recorded, and for a failure, the tie analysis of its point.
      5. **The AC OPF** of every base case, `ac_opf` on `GoInstance::case` with
         `AcOpfOptions::default()` (MIPS), from MATPOWER's starting point. Recorded: its
         outcome (converged, `MaxIterations` at MIPS's 150, `NumericalFailure`, or an error),
         objective, iterations and time, and its objective over the DC OPF's. **A failure is
         diagnosed** by the tie analysis of its point, and by solving again with each of these
         relaxations alone, then with all four, and with the predictor-corrector options
         (`AcOpfOptions::mehrotra`) on the unrelaxed case:
         - **Reactive limits:** each generator's widened to ±9,999 MVAr. Not removed: reactive
           power costs nothing, so where a bus has two or more generators, unbounded limits
           leave the split of its reactive power between them undetermined and the KKT system
           singular. A finite bound keeps a barrier term on each generator's QG, which fixes
           the split, and ±9,999 MVAr (about ±100 p.u.) leaves every generator far more than it
           could use. This frees reactive power only at generator buses, so it shows whether
           their reactive capability binds, not which model difference does.
         - **Switched shunts continuous:** each in-service switched shunt becomes a generator
           at its bus with zero cost, PG fixed at 0 and QG within its C.9 range
           (`RawSwitchedShunt::susceptance_range_mvar`, MVAr at 1 p.u.), and its BINIT is taken
           out of the bus's BS. This tests C.9's continuous shunts, which `Case` fixes at
           BINIT, directly, and it's approximate: a shunt's reactive power is B·V², a
           generator's doesn't depend on V, and the two agree at 1 p.u.
         - **Ratings:** every `rate_a_mva` 0, which MATPOWER reads as none. Challenge 1
           penalizes an overload, and limits a line's current rather than its MVA.
         - **Voltage limits:** every bus's to [0.5, 1.5] p.u. Challenge 1's are hard too, so
           this one tests the data, not a model difference.

         Each relaxation that lets it converge alone is recorded as binding, and the all-four
         run and the predictor-corrector's are recorded with them. The relaxations interact,
         so all four together can fail where one alone converges, and that's recorded, not
         counted against it. A case is a solver failure only if no run converges, neither a
         relaxation alone, nor all four, nor the predictor-corrector: it's investigated, and
         the finding recorded.

         (Revised 2026-12-22, before the survey, with the maintainer, twice. First: the
         reactive limits were widened to ±9,999 MVAr, called MATPOWER's convention for none,
         which it isn't; they became −∞ and +∞, and the switched shunt relaxation was added.
         Then, from testing the survey's code on six scenarios of bundle 1 with the diagnosis
         forced on: on Network 03's contingency case, which converges unrelaxed, infinite
         reactive limits failed numerically where ±9,999 MVAr converged, so the limits went
         back to ±9,999 MVAr with the reason above; and on Network 05's Real-Time scenario 1,
         three relaxations converged alone where all four failed, so a solver failure became
         one where no run converges, and the predictor-corrector runs on every failure, not
         only after all four fail.)
      6. **One contingency per scenario,** the first in `case.con` with an event:
         `ac_opf_outages` on `GoInstance::contingency_case()` with that one outage,
         `AcOpfOptions::default()` and `BatchStart::Warm`. The batch solves its own base, the
         contingency case without the outage, cold, and starts the outage from it, or cold if
         that base doesn't converge. Recorded: the label and element, both solves' outcomes,
         objectives, iterations and times, and whether the outage started warm. A failure of
         either is diagnosed as in 5, the relaxations applied to the contingency case. **An
         outage that started warm and failed is also solved cold,** and that solve recorded
         beside it: where the cold solve converges, the failure is the warm start's, not the
         problem's. The library has no fall-back for it yet (`OptimizationChecklist.md`, "Warm
         starts for OPF sequences"), so it's still counted as a failure. The
         survey takes the batch's steps one at a time, through `AcOpfModel`, so that each solve
         is timed on its own; on eight outages of Network 01 that gave bit-for-bit the
         solutions `ac_opf_outages` gives.

      Every scenario also records its identical generators, the groups the OPFs tie and the
      units in them (`opf::ties::identical_generators`). The tie analysis of a failed solve
      (`opf::ties::marginal_ties`) counts the units at its point sharing a marginal cost inside
      a linear piece of their costs, across the network for the DC OPF and at one bus for the
      AC OPF. It's a screen, not a proof: a failed solve's point may be far from the optimum.

      (Revised 2026-12-23, after the survey's first run, with the maintainer.) **The first
      run** read all 240 scenarios and met items 1 to 3, but **missed item 4**: 13 of the 20
      base cases of bundle 1's Network 10 failed the DC OPF numerically. Its diagnosis found
      two library changes, each made in its own PR before the rerun:
      - **Identical generators** (#127): Network 10 has 90 to 92 groups of identical units
        at one bus, 329 to 334 units. Where the price falls inside a linear piece they share, their split
        is arbitrary, the optimum isn't unique and the KKT matrix singular near it; MATPOWER's
        MIPS fails the same way. The OPFs now tie each group's outputs by default, and all 20
        DC OPFs converge. That fixed 17 of Network 10's 20 AC base cases too, and the tie
        analysis was added here, to items 4 to 6.
      - **MIPS's warm shift** (#128): every contingency failure on Networks 03 and 07, 23
        scenarios, was the outage's warm start failing at `warm_shift` 1e-4 where its cold
        solve converged. The default is now 1e-6, at which all 23 converge to the cold optimum.
        The cold solve of a failed warm start was added to item 6.

      The items' tests are otherwise unchanged, and item 4 stays hard. The survey reruns in
      full on the changed library, and its record gives the first run's results beside the
      rerun's. Still unexplained after the first run: the AC OPFs of bundle 1's offline
      Network 10 scenarios 2 and 3, base and contingency, which fail with or without the ties,
      as MATPOWER's do. Explained by the relaxations, as the data rather than the ties: the
      AC base case of the same part's scenario 4, which converges without ratings, and
      Network 05's AC failures.

      **What the survey writes:** `docs/benchmarks/go-c1-reader-<date>.md` and `.csv`, one CSV
      row per scenario with the values above, and in the Markdown the machine, the commit, the
      bar's results item by item, each network's medians, and the diagnosis of every failure.
      The total time and each network's are recorded, with no limit.
- [x] **The survey,** `ybus_powerflow/examples/go_survey.rs` run by
      `scripts/benchmark-go.sh`, as `opf_survey.rs` is by `benchmark-opf.sh`. It writes
      `docs/benchmarks/go-c1-reader-<date>.md` and `.csv`, judged by the bar above. Rerun
      2026-12-24 after the first run's revision:
      [`go-c1-reader-2026-12-24.md`](benchmarks/go-c1-reader-2026-12-24.md). **The bar is
      met:** items 1 to 4 hold on all 240 scenarios, every DC OPF converging. Items 5 and 6
      are recorded and every failure diagnosed, with no solver failure: the AC OPF converges
      on 198 base cases and 200 outages, and all 199 warm-started outages converge. The
      failures:
      - **Network 05's 39:** each converges with its reactive limits widened, or its voltage
        limits relaxed, alone, as in the first run.
      - **Offline Network 10's scenarios 2, 3 and 4,** among them the two the first run left
        unexplained: its files have every switched shunt's BINIT at 0, where the Real-Time
        files' come from a solved point, and `Case` fixes a switched shunt at its BINIT. With
        the Real-Time file's switched shunts, each converges to its Real-Time twin's
        objective. The same files explain why the twins' DC objectives match: they differ
        only in values the DC OPF doesn't read.
      - **Also found:** Network 01's warm-started generator outages take a median 54.5
        iterations at `warm_shift` 1e-6, against 31 cold and 30.5 warm at 1e-4. They
        converge, so it's recorded for the required warm-start fall-back
        (`OptimizationChecklist.md`), not counted here.
- [x] **Close the goal:** a README section on reading GO instances, the CHANGELOG entry under
      `[Unreleased]`, and goal 4 marked done in `LongTermGoals.md`. Done 2026-12-24: the
      section is in `ybus_powerflow`'s README, whose example the doctests compile.
