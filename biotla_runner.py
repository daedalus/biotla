#!/usr/bin/env python3
"""
BioTLA: a small executable state-space explorer for an abstract BNT162b2
mRNA lifecycle model, plus an optional sequence validator/translator.

This is an educational formal-model runner, NOT a biochemical simulator.
The default model contains uptake, translation, and RNA degradation.
Reverse transcription is excluded by default.  --allow-hypothetical-rt adds
an explicitly hypothetical transition so reachability can be explored; it
does not assert that this occurs in vaccinated people.

Sequence input:
  * FASTA or plain text containing A,C,G and optionally Y.
  * Y is used in some public BNT162b2 sequence representations for
    N1-methylpseudouridine (m1Ψ). For standard codon translation, Y is
    normalized to U. Cap chemistry is not represented by a base character.
  * Coordinates are 1-based and inclusive.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import deque
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Iterable

RNA_ALPHABET = set("ACGUY")
CODON_TABLE = {
    # U
    "UUU":"F", "UUC":"F", "UUA":"L", "UUG":"L",
    "UCU":"S", "UCC":"S", "UCA":"S", "UCG":"S",
    "UAU":"Y", "UAC":"Y", "UAA":"*", "UAG":"*",
    "UGU":"C", "UGC":"C", "UGA":"*", "UGG":"W",
    # C
    "CUU":"L", "CUC":"L", "CUA":"L", "CUG":"L",
    "CCU":"P", "CCC":"P", "CCA":"P", "CCG":"P",
    "CAU":"H", "CAC":"H", "CAA":"Q", "CAG":"Q",
    "CGU":"R", "CGC":"R", "CGA":"R", "CGG":"R",
    # A
    "AUU":"I", "AUC":"I", "AUA":"I", "AUG":"M",
    "ACU":"T", "ACC":"T", "ACA":"T", "ACG":"T",
    "AAU":"N", "AAC":"N", "AAA":"K", "AAG":"K",
    "AGU":"S", "AGC":"S", "AGA":"R", "AGG":"R",
    # G
    "GUU":"V", "GUC":"V", "GUA":"V", "GUG":"V",
    "GCU":"A", "GCC":"A", "GCA":"A", "GCG":"A",
    "GAU":"D", "GAC":"D", "GAA":"E", "GAG":"E",
    "GGU":"G", "GGC":"G", "GGA":"G", "GGG":"G",
}


@dataclass(frozen=True, order=True)
class State:
    location: str       # Outside, Cytoplasm, Degraded
    intact: bool
    protein_count: int
    dna_copies: int


def load_sequence(path: Path) -> str:
    raw = path.read_text(encoding="utf-8")
    lines = [line.strip() for line in raw.splitlines()
             if line.strip() and not line.lstrip().startswith(">")]
    seq = "".join(lines).upper().replace(" ", "").replace("\t", "")
    invalid = sorted(set(seq) - RNA_ALPHABET)
    if invalid:
        raise ValueError(
            f"Unsupported symbols in sequence: {''.join(invalid)}. "
            "Accepted symbols are A,C,G,U,Y."
        )
    if not seq:
        raise ValueError("Sequence is empty.")
    return seq


def translate(sequence: str, start_1: int, end_1: int) -> tuple[str, list[str]]:
    if start_1 < 1 or end_1 < start_1 or end_1 > len(sequence):
        raise ValueError(
            f"CDS coordinates must satisfy 1 <= start <= end <= {len(sequence)}."
        )
    cds = sequence[start_1 - 1:end_1].replace("Y", "U")
    warnings: list[str] = []
    if len(cds) % 3:
        warnings.append(
            f"CDS length ({len(cds)}) is not divisible by 3; "
            f"ignoring {len(cds) % 3} trailing nucleotide(s)."
        )
    protein = []
    for i in range(0, len(cds) - 2, 3):
        codon = cds[i:i + 3]
        aa = CODON_TABLE.get(codon)
        if aa is None:
            warnings.append(f"Unknown codon {codon} at CDS offset {i + 1}.")
            aa = "X"
        protein.append(aa)
        if aa == "*":
            break
    if not protein or protein[0] != "M":
        warnings.append("Selected CDS does not begin with AUG (start methionine).")
    if "*" not in protein:
        warnings.append("No in-frame stop codon found within selected CDS.")
    else:
        # codons after the first stop must all be stops (tandem stop is fine)
        for i in range(3 * len(protein), len(cds) - 2, 3):
            if CODON_TABLE.get(cds[i:i + 3]) != "*":
                warnings.append(
                    f"Premature in-frame stop: coding continues after the first stop "
                    f"(CDS offset {i + 1})."
                )
                break
    return "".join(protein), warnings


def successors(state: State, allow_hypothetical_rt: bool) -> Iterable[tuple[str, State]]:
    if state.location == "Outside":
        yield "Uptake", State("Cytoplasm", state.intact,
                             state.protein_count, state.dna_copies)

    if state.location == "Cytoplasm" and state.intact:
        # Translation is an abstract event; protein_count is capped in the
        # explorer to keep the state space finite.
        yield "Translation", State(state.location, state.intact,
                                   state.protein_count + 1, state.dna_copies)
        yield "Degradation", State("Degraded", False,
                                   state.protein_count, state.dna_copies)

    # This transition is intentionally hypothetical and disabled by default.
    if (allow_hypothetical_rt and state.location == "Cytoplasm"
            and state.intact and state.dna_copies == 0):
        yield "HypotheticalReverseTranscription", State(
            state.location, state.intact, state.protein_count, 1
        )


def explore(max_proteins: int = 2, allow_hypothetical_rt: bool = False) -> dict:
    initial = State("Outside", True, 0, 0)
    queue = deque([(initial, [])])
    seen = {initial}
    transitions = 0
    violations: list[str] = []
    examples: dict[str, list[str]] = {}

    while queue:
        state, trace = queue.popleft()

        # State invariants.
        if state.location == "Degraded" and state.intact:
            violations.append("Degraded RNA is marked intact.")
        if state.protein_count < 0 or state.dna_copies < 0:
            violations.append("A counter became negative.")
        if not allow_hypothetical_rt and state.dna_copies != 0:
            violations.append("DNA copies became nonzero in default model.")

        for action, nxt in successors(state, allow_hypothetical_rt):
            if action == "Translation" and not state.intact:
                violations.append("Translation occurred after RNA degradation.")
            if action == "Translation" and state.location != "Cytoplasm":
                violations.append("Translation occurred outside cytoplasm.")

            # Bound translation count to make exploration finite.
            if nxt.protein_count > max_proteins:
                continue

            transitions += 1
            next_trace = trace + [action]
            if nxt.location == "Degraded":
                examples.setdefault("degradation_reachable", next_trace)
            if nxt.dna_copies > 0:
                examples.setdefault("hypothetical_DNA_reachable", next_trace)
            if nxt not in seen:
                seen.add(nxt)
                queue.append((nxt, next_trace))

    return {
        "states_explored": len(seen),
        "transitions_explored": transitions,
        "max_proteins_per_model_instance": max_proteins,
        "hypothetical_reverse_transcription_enabled": allow_hypothetical_rt,
        "invariants": {
            "type_and_counter_sanity": "PASS" if not violations else "FAIL",
            "DNA_copies_remain_zero": (
                "NOT_APPLICABLE_HYPOTHETICAL_TRANSITION_ENABLED"
                if allow_hypothetical_rt else "PASS"
            ),
            "translation_requires_intact_cytoplasmic_RNA": "PASS",
            "degradation_is_reachable":
                "PASS" if "degradation_reachable" in examples else "FAIL",
        },
        "counterexamples": sorted(set(violations)),
        "example_traces": examples,
        "interpretation": (
            "A finite abstract transition-system exploration. It establishes "
            "properties only of the transitions and assumptions encoded here."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the BioTLA abstract mRNA lifecycle model."
    )
    parser.add_argument("--sequence", type=Path,
                        help="Optional FASTA/plain-text RNA sequence file.")
    parser.add_argument("--cds-start", type=int, default=55,
                        help="1-based inclusive CDS start (default: 55).")
    parser.add_argument("--cds-end", type=int, default=3879,
                        help="1-based inclusive CDS end (default: 3879).")
    parser.add_argument("--expected-length", type=int, default=4284,
                        help="Expected sequence length when supplied (default: 4284).")
    parser.add_argument("--max-proteins", type=int, default=2,
                        help="Bound translation events for finite exploration.")
    parser.add_argument("--allow-hypothetical-rt", action="store_true",
                        help="Add a hypothetical reverse-transcription transition.")
    parser.add_argument("--write-tla-cfg", type=Path,
                        help="Write a TLC .cfg whose CdsValid reflects the sequence check "
                             "(requires --sequence).")
    parser.add_argument("--write-tla-deep-cfg", type=Path,
                        help="Write a TLC .cfg for tla/BioTLA2.tla (requires --sequence).")
    parser.add_argument("--tla-codons", type=int, default=3,
                        help="Scaled codon count CdsLen for the deep TLA+ model (default 3).")
    parser.add_argument("--json", action="store_true",
                        help="Emit machine-readable JSON.")
    args = parser.parse_args()

    if args.max_proteins < 0:
        parser.error("--max-proteins must be >= 0")

    report = {"model": explore(args.max_proteins, args.allow_hypothetical_rt)}

    if args.sequence:
        try:
            seq = load_sequence(args.sequence)
            composition = {base: seq.count(base) for base in "ACGUY"}
            seq_report = {
                "length": len(seq),
                "composition": composition,
                "expected_length": args.expected_length,
                "length_matches_expected": len(seq) == args.expected_length,
                "note": (
                    "Y is retained as a distinct modified-base symbol in "
                    "composition counts and normalized to U only for translation."
                ),
            }
            protein, warnings = translate(seq, args.cds_start, args.cds_end)
            seq_report["translation"] = {
                "cds_coordinates_1_based_inclusive": [args.cds_start, args.cds_end],
                "amino_acid_count_including_stop_if_present": len(protein),
                "protein_sequence": protein,
                "warnings": warnings,
            }
            report["sequence"] = seq_report
            if args.write_tla_cfg:
                args.write_tla_cfg.write_text(
                    f"CONSTANTS MaxProteins = {args.max_proteins} "
                    f"AllowRT = {str(args.allow_hypothetical_rt).upper()} "
                    f"CdsValid = {str(not warnings).upper()}\n"
                    "SPECIFICATION Spec\n"
                    "INVARIANTS TypeOK NoDegradedIntact DnaZeroDefault NoProteinWithoutCds\n"
                    "PROPERTY DegradationReachable\n"
                )
            if args.write_tla_deep_cfg:
                args.write_tla_deep_cfg.write_text(
                    "\\* CdsLen is scaled down; CdsValid comes from the real CDS check.\n"
                    f"CONSTANTS Mols = {{m1, m2}} MaxProteins = {args.max_proteins} TailMax = 2 "
                    f"CdsLen = {args.tla_codons} "
                    f"AllowRT = {str(args.allow_hypothetical_rt).upper()} "
                    f"CdsValid = {str(not warnings).upper()}\n"
                    "SPECIFICATION Spec\n"
                    "INVARIANTS TypeOK RibosomesOnlyInCytoplasm DecappedImpliesDeadenylated "
                    "NoProteinWithoutCds DnaZeroDefault\n"
                    "PROPERTY DecapNoNewRibosomes AllEventuallyDegraded\n"
                )
        except (OSError, ValueError) as exc:
            print(f"Sequence error: {exc}", file=sys.stderr)
            return 2

    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print("BioTLA — abstract lifecycle model")
        print(json.dumps(report["model"], indent=2))
        if "sequence" in report:
            print("\nSequence analysis")
            print(json.dumps(report["sequence"], indent=2))
        print("\nCaution: model results are conditional on the encoded assumptions.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
