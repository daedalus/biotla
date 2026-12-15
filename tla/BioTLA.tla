------------------------------ MODULE BioTLA ------------------------------
EXTENDS Naturals
CONSTANTS MaxProteins, AllowRT, CdsValid
ASSUME CdsValid \in BOOLEAN
VARIABLES loc, intact, prot, dna
vars == <<loc, intact, prot, dna>>

Init == loc = "Outside" /\ intact = TRUE /\ prot = 0 /\ dna = 0

Uptake == loc = "Outside" /\ loc' = "Cytoplasm" /\ UNCHANGED <<intact, prot, dna>>
\* Translation needs a valid CDS (AUG start, in-frame stop, no warnings), as checked by biotla_runner.py
Translation == CdsValid /\ loc = "Cytoplasm" /\ intact /\ prot < MaxProteins
               /\ prot' = prot + 1 /\ UNCHANGED <<loc, intact, dna>>
Degradation == loc = "Cytoplasm" /\ intact
               /\ loc' = "Degraded" /\ intact' = FALSE /\ UNCHANGED <<prot, dna>>
HypRT == AllowRT /\ loc = "Cytoplasm" /\ intact /\ dna = 0
         /\ dna' = 1 /\ UNCHANGED <<loc, intact, prot>>

Next == Uptake \/ Translation \/ Degradation \/ HypRT
Spec == Init /\ [][Next]_vars /\ WF_vars(Next)

TypeOK == loc \in {"Outside","Cytoplasm","Degraded"} /\ intact \in BOOLEAN
          /\ prot \in 0..MaxProteins /\ dna \in 0..1
NoDegradedIntact == loc = "Degraded" => ~intact
DnaZeroDefault == (~AllowRT) => dna = 0
\* Deliberately violated when AllowRT=TRUE (shows the counterexample trace)
DnaAlwaysZero == dna = 0
NoProteinWithoutCds == (~CdsValid) => prot = 0
DegradationReachable == <>(loc = "Degraded")   \* holds under WF_vars(Next)
=============================================================================
