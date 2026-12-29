# Other ways to find possible proteases

> **Context.** This work was done in 2024 as part of an attempt to run qPCR on
> *Paenibacillus dendritiformis*. The qPCR did not work out and no qPCR data appears
> in the thesis. The protease inventory below is kept because it remains the starting
> point for identifying candidate surfactin-degrading enzymes (Table 4.2 in the thesis,
> filtered by SignalP + InterPro + product annotation).

Two routes were used to assemble a list of protease sequences in *P. dendritiformis*
C454, as candidate targets for primer design. Both start from an external source of
protease identities and then retrieve and verify the actual sequences from NCBI or
UniProt.

An earlier version of this post also covered biosynthetic-gene-cluster core genes and a
set of physiological genes (cell division, motility, replication). Neither route led
anywhere and both have been removed.

---

## Route 1 — proteases named in a *Paenibacillus* secretome paper

Source: *"Secretome of Paenibacillus sp. S 12 provides an insight about its survival and
possible pathogenicity"*.

### Procedure

1. Extract the protein sequences of the proteases reported in the paper.
2. BLAST each protein sequence in UniProt, restricted to strain C454.
3. Verify translation accuracy with the ExPASy Translate tool.
4. Confirm sequence fidelity against the original protein sequence using BioEdit.

### Proteases found (5)

| UniProt | Protein |
|---|---|
| K5ABD2 | COG0793 periplasmic protease |
| S9SXA2 | ATP-dependent protease ATP-binding subunit ClpX |
| A0A383R5G4 | ATP-dependent Clp endopeptidase, proteolytic subunit ClpP |
| A0A7Y4IB32 | ATP-dependent zinc metalloprotease FtsH |
| A0A7Y4I7I5 | Trypsin-like serine protease |

---

## Route 2 — proteases listed in MEROPS

Source: the MEROPS peptidase database, organism *Paenibacillus dendritiformis*.

### Procedure

1. On the MEROPS site, select *Paenibacillus dendritiformis* as the organism and
   retrieve the listed peptidases.
2. For each entry, BLAST the protein against *P. dendritiformis* in NCBI and take the
   sequence from the NCBI record.
3. Run SignalP 6.0 to predict the secretion pathway (Sec/SPI or LIPO/SPII).
4. Cross-check the secretion call against UniProt, and verify translation accuracy with
   the ExPASy Translate tool.

Sequences were taken from the NCBI records in step 2, not from MEROPS directly.

### Proteases found (11)

| MEROPS ID | Family / description |
|---|---|
| MER1004512 | Family S12, unassigned peptidases [S12.UPW] |
| MER0354617 | Family S12, unassigned peptidases [S12.UPW] |
| MER0355148 | Family S12, unassigned peptidases [S12.UPW] |
| MER0353974 | Family S12, unassigned peptidases [S12.UPW] |
| MER0297385 | D-Ala-D-Ala carboxypeptidase DacF [S11.005] |
| MER0353802 | XcnG peptidase [S12.011] |
| MER0452375 | PgpA peptidase [C40.006] |
| MER0454194 | Family C40, unassigned peptidases [C40.UPW] |
| MER0295257 | Family M34, unassigned peptidases [M34.UPW] |
| MER0373982 | Subfamily S26A, unassigned peptidases [S26.UPA] |
| — | M15 family metallopeptidase |

---

## Still open

- The SignalP 6.0 calls in route 2 were made on the protein set available in 2024. Any
  gene carrying an argument in the paper needs its annotation re-verified against the
  current table.
- Overlap between this list and the candidate enzymes in Table 4.2 has not been checked
  systematically.
