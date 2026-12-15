------------------------------ MODULE BioTLA2 ------------------------------
(* Deeper abstract lifecycle model of an LNP-delivered, capped, polyadenylated
   mRNA.  Layers: delivery (LNP -> endosome -> escape), decay (deadenylation ->
   decapping -> 5'-3' exonuclease), per-codon translation (initiation,
   elongation with ribosome exclusion, termination) and many molecules sharing
   a bounded protein pool with turnover.  Abstract, not biochemical.
   CdsLen is a scaled-down codon count: the real CDS (1275 codons incl. tandem
   stop) is validated by biotla_runner.py; ribosome dynamics here are
   position-homogeneous, so the scaling keeps the same interleavings.        *)
EXTENDS Naturals, FiniteSets

CONSTANTS Mols, MaxProteins, TailMax, CdsLen, AllowRT, CdsValid
ASSUME /\ MaxProteins \in Nat /\ TailMax \in Nat /\ CdsLen \in Nat \ {0}
       /\ AllowRT \in BOOLEAN /\ CdsValid \in BOOLEAN

VARIABLES loc, cap, tail, rib, prot, dna
vars == <<loc, cap, tail, rib, prot, dna>>
Pos == 1..CdsLen   \* CdsLen is the stop codon position

Init == /\ loc  = [m \in Mols |-> "LNP"]
        /\ cap  = [m \in Mols |-> TRUE]
        /\ tail = [m \in Mols |-> TailMax]
        /\ rib  = [m \in Mols |-> {}]
        /\ prot = 0 /\ dna = 0

\* ---- delivery
Uptake(m)      == /\ loc[m] = "LNP" /\ loc' = [loc EXCEPT ![m] = "Endosome"]
                  /\ UNCHANGED <<cap, tail, rib, prot, dna>>
Escape(m)      == /\ loc[m] = "Endosome" /\ loc' = [loc EXCEPT ![m] = "Cytoplasm"]
                  /\ UNCHANGED <<cap, tail, rib, prot, dna>>
EndoDegrade(m) == /\ loc[m] = "Endosome" /\ loc' = [loc EXCEPT ![m] = "Degraded"]
                  /\ UNCHANGED <<cap, tail, rib, prot, dna>>
EndoExit(m)    == Escape(m) \/ EndoDegrade(m)

\* ---- decay
Deadenylate(m) == /\ loc[m] = "Cytoplasm" /\ tail[m] > 0
                  /\ tail' = [tail EXCEPT ![m] = @ - 1]
                  /\ UNCHANGED <<loc, cap, rib, prot, dna>>
Decap(m)       == /\ loc[m] = "Cytoplasm" /\ cap[m] /\ tail[m] = 0
                  /\ cap' = [cap EXCEPT ![m] = FALSE]
                  /\ UNCHANGED <<loc, tail, rib, prot, dna>>
Exo(m)         == /\ loc[m] = "Cytoplasm" /\ ~cap[m]
                  /\ loc' = [loc EXCEPT ![m] = "Degraded"]
                  /\ rib' = [rib EXCEPT ![m] = {}]
                  /\ UNCHANGED <<cap, tail, prot, dna>>

\* ---- translation (per codon)
Initiate(m)  == /\ CdsValid /\ loc[m] = "Cytoplasm" /\ cap[m] /\ tail[m] > 0
                /\ 1 \notin rib[m]
                /\ rib' = [rib EXCEPT ![m] = @ \cup {1}]
                /\ UNCHANGED <<loc, cap, tail, prot, dna>>
Elongate(m)  == \E p \in 1..(CdsLen-1) :
                /\ loc[m] = "Cytoplasm" /\ p \in rib[m] /\ (p+1) \notin rib[m]
                /\ rib' = [rib EXCEPT ![m] = (@ \ {p}) \cup {p+1}]
                /\ UNCHANGED <<loc, cap, tail, prot, dna>>
Terminate(m) == /\ loc[m] = "Cytoplasm" /\ CdsLen \in rib[m] /\ prot < MaxProteins
                /\ rib' = [rib EXCEPT ![m] = @ \ {CdsLen}]
                /\ prot' = prot + 1
                /\ UNCHANGED <<loc, cap, tail, dna>>

\* ---- shared protein pool turnover
ProteinDecay == /\ prot > 0 /\ prot' = prot - 1 /\ UNCHANGED <<loc, cap, tail, rib, dna>>

\* ---- hypothetical, disabled by default
HypRT(m) == /\ AllowRT /\ loc[m] = "Cytoplasm" /\ cap[m] /\ dna = 0
            /\ dna' = 1 /\ UNCHANGED <<loc, cap, tail, rib, prot>>

Next == \/ \E m \in Mols : Uptake(m) \/ EndoExit(m) \/ Deadenylate(m) \/ Decap(m)
                           \/ Exo(m) \/ Initiate(m) \/ Elongate(m) \/ Terminate(m) \/ HypRT(m)
        \/ ProteinDecay

Fairness == \A m \in Mols : /\ WF_vars(Uptake(m)) /\ WF_vars(EndoExit(m))
                            /\ WF_vars(Deadenylate(m)) /\ WF_vars(Decap(m)) /\ WF_vars(Exo(m))
Spec == Init /\ [][Next]_vars /\ Fairness

\* ---- invariants
TypeOK == /\ loc \in [Mols -> {"LNP","Endosome","Cytoplasm","Degraded"}]
          /\ cap \in [Mols -> BOOLEAN] /\ tail \in [Mols -> 0..TailMax]
          /\ rib \in [Mols -> SUBSET Pos] /\ prot \in 0..MaxProteins /\ dna \in 0..1
RibosomesOnlyInCytoplasm == \A m \in Mols : rib[m] # {} => loc[m] = "Cytoplasm"
DecappedImpliesDeadenylated == \A m \in Mols : (~cap[m]) => tail[m] = 0
NoProteinWithoutCds == (~CdsValid) => prot = 0
DnaZeroDefault == (~AllowRT) => dna = 0
DnaAlwaysZero == dna = 0   \* deliberately violated when AllowRT = TRUE

\* ---- action property: a decapped molecule never gains ribosomes
DecapNoNewRibosomes == [][\A m \in Mols : (~cap[m]) =>
                         Cardinality(rib'[m]) <= Cardinality(rib[m])]_vars
\* ---- liveness: every molecule is eventually degraded
AllEventuallyDegraded == \A m \in Mols : <>(loc[m] = "Degraded")
=============================================================================
