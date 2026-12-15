# BioTLA

A small, executable state-space explorer for an **abstract** BNT162b2 mRNA lifecycle model
(uptake, translation, RNA degradation), plus an optional sequence validator/translator.
A TLA+ spec of the same model is included for checking with TLC.

> Educational formal-model runner, **not** a biochemical simulator. Reverse transcription is
> excluded by default; `--allow-hypothetical-rt` adds an explicitly hypothetical transition
> only to explore reachability. Results hold only for the transitions encoded here.

## Layout

| Path | Purpose |
|---|---|
| `biotla_runner.py` | Python BFS explorer, invariants, FASTA validator, CDS translator |
| `tla/BioTLA.tla` + `Default.cfg`, `RT.cfg`, `InvalidCds.cfg` | Simple 3-location model and TLC configs |
| `tla/BioTLA2.tla` + `Deep.cfg`, `DeepRT.cfg`, `DeepInvalidCds.cfg` | Deeper model (see below) |
| `data/bnt162b2.fasta` | WHO INN 11889 sequence, 4284 nt (`Y` = N1-methylpseudouridine) |

## Usage

```bash
python3 biotla_runner.py                          # default model
python3 biotla_runner.py --allow-hypothetical-rt --json
python3 biotla_runner.py --sequence data/bnt162b2.fasta   # CDS 55-3879, 1-based inclusive
```

## TLC

```bash
curl -LO https://github.com/tlaplus/tlaplus/releases/latest/download/tla2tools.jar
cd tla
java -cp ../tla2tools.jar tlc2.TLC -deadlock -config Default.cfg BioTLA.tla
java -cp ../tla2tools.jar tlc2.TLC -deadlock -config RT.cfg BioTLA.tla
java -cp ../tla2tools.jar tlc2.TLC -deadlock -config InvalidCds.cfg BioTLA.tla
```

`Translation` requires the constant `CdsValid`. Generate a config from the real sequence check
(`CdsValid = TRUE` only if the CDS translates with no warnings):

```bash
python3 biotla_runner.py --sequence data/bnt162b2.fasta --write-tla-cfg tla/FromFasta.cfg
```

### Deeper model (`BioTLA2.tla`)

Layers: delivery (LNP, endosome, escape or endosomal degradation); decay (deadenylation, decapping,
5'-3' exonuclease); per-codon translation (initiation needs cap and poly(A), elongation with ribosome
exclusion, termination at the stop codon); `Mols` molecules sharing a bounded protein pool with turnover.
`CdsLen` is a scaled-down codon count. The real CDS (1275 codons incl. tandem stop) is validated by
`biotla_runner.py`, which sets `CdsValid` (now also false on a premature in-frame stop).

```bash
cd tla
java -cp ../tla2tools.jar tlc2.TLC -deadlock -workers auto -config Deep.cfg BioTLA2.tla
python3 ../biotla_runner.py --sequence ../data/bnt162b2.fasta --write-tla-deep-cfg DeepFromFasta.cfg
```

Properties: invariants `TypeOK`, `RibosomesOnlyInCytoplasm`, `DecappedImpliesDeadenylated`,
`NoProteinWithoutCds`, `DnaZeroDefault`; action property `DecapNoNewRibosomes`; liveness
`AllEventuallyDegraded` under weak fairness of uptake, endosome exit, deadenylation, decapping and
exonuclease. Results: Deep (2 molecules, 3 codons) 3870 distinct states, no error; 2 molecules and
5 codons 52,254 states, no error; DeepInvalidCds 64 states; DeepRT violates `DnaAlwaysZero` by design.
Mutation checks: removing fairness on `Exo` breaks liveness, and letting a decapped molecule initiate
breaks `DecapNoNewRibosomes`. Symmetry reduction is not used (unsound with liveness in TLC).

Checked properties (simple model): `TypeOK`, `NoDegradedIntact`, `DnaZeroDefault`, `NoProteinWithoutCds`
(invariants) and `DegradationReachable` (liveness, under `WF_vars(Next)`).

## Verified results

- Default model: 7 states / 6 transitions in Python; TLC finds 7 distinct states, no error.
- With hypothetical RT: Python reaches 13 states. TLC reports `DnaAlwaysZero` violated in 3 steps
  (`Uptake`, `HypRT`). This invariant is deliberately violated to show the counterexample.
- Liveness `DegradationReachable` holds in Default, InvalidCds and FromFasta configs.
- `InvalidCds.cfg`: 3 states, no protein is ever produced.
- Sequence: length 4284 (A 1106, C 1315, G 1062, Y 801); CDS 55-3879 translates to a 1273 aa spike
  plus stop with no warnings; residues 986-987 are `PP` (K986P/V987P); stops at 3874-3879;
  poly(A) 4175-4284 = 30 A + linker `GCAYAYGACY` + 70 A.

## Provenance note

`data/bnt162b2.fasta` was transcribed from the public WHO INN 11889 document and checked for
length and position markers; compare against your own copy before relying on it.
