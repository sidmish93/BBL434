# Universal Plasmid Maker

A modular Python bioinformatics tool that accepts a DNA sequence, identifies its **Origin of Replication (ORI)** using cumulative GC-skew analysis, and constructs a new synthetic plasmid based on a user-provided design specification.

---

## Features

| Capability | Description |
|---|---|
| **ORI Detection** | Cumulative GC-skew algorithm pinpoints the replication origin |
| **Design-Driven Assembly** | Only parts listed in the design file are included |
| **Whitelist Enforcement** | Restriction sites *not* in the design are flagged and excluded |
| **Modular Architecture** | Clean separation into loader, finder, library, and builder |
| **Automated Testing** | 9 unit tests including the critical EcoRI-absence check |

---

## Repository Structure

```
434/
├── main.py                  # Entry-point script
├── test_plasmid.py          # Automated test suite
├── pUC19.fa                 # Input FASTA (pUC19 sequence)
├── Design_pUC19.txt         # Design specification (whitelist)
├── markers.tab              # Restriction enzyme & marker database
├── Output.Fa                # Generated plasmid output
├── README.md
└── plasmid_maker/
    ├── __init__.py
    ├── sequence_loader.py   # FASTA / design / markers parsing
    ├── ori_finder.py        # GC-skew ORI detection
    ├── lookup_library.py    # DNA sequence lookup dictionary
    └── plasmid_builder.py   # Assembly, validation, FASTA export
```

---

## Quick Start

### Prerequisites

- **Python 3.10+** (uses `type | None` union syntax)
- No external dependencies — pure standard-library Python.

### Run the Pipeline

```bash
python main.py
```

Custom file paths:

```bash
python main.py --fasta my_input.fa --design my_design.txt --markers markers.tab --output MyPlasmid.Fa
```

### Run the Tests

```bash
python -m pytest test_plasmid.py -v
# or
python test_plasmid.py
```

---

## How It Works

### 1. Input Parsing (`SequenceLoader`)

| File | Format | Purpose |
|---|---|---|
| `pUC19.fa` | FASTA | Source organism / plasmid sequence |
| `Design_pUC19.txt` | CSV (`part_name, description`) | Whitelist of parts to include |
| `markers.tab` | Pipe-delimited Markdown table | Enzyme recognition sites & marker metadata |

### 2. ORI Detection (`OriFinder`)

The tool uses the **cumulative GC-skew** method — a standard bioinformatics approach for locating origins of replication in circular prokaryotic genomes.

#### Algorithm

1. **Sliding window** — walk the sequence in 500 bp windows with a 100 bp step.
2. **Per-window GC skew** — at each window compute:

$$
\text{GC skew} = \frac{G - C}{G + C}
$$

3. **Cumulative sum** — build a running total of the per-window skew values.
4. **Minimum = ORI** — the global minimum of the cumulative curve corresponds to the point where the leading strand switches polarity. In circular bacterial replicons this is the canonical location of the Origin of Replication.
5. **Extract** — a 500 bp region centred on the minimum is returned as the ORI sequence.

#### Why This Works

On the leading strand, G is favoured over C due to differential mutation/repair pressures (cytosine deamination). The cumulative GC-skew therefore rises along the leading strand and falls along the lagging strand. The minimum marks the transition point — the ORI.

### 3. Sequence Library (`lookup_library`)

Maps each design-file part name to an actual DNA sequence:

- **Restriction sites** ➜ their recognition motif (e.g. `BamHI_site → GGATCC`)
- **Gene sequences** ➜ extracted from pUC19 by published coordinates:
  - `AmpR_gene` — nt 1629–2489 (861 bp, β-lactamase)
  - `lacZ_alpha` — nt 217–582 (366 bp, α-complementation fragment)

### 4. Assembly & Validation (`PlasmidBuilder`)

- **Assembly** — concatenates: `ORI + part₁ + part₂ + … + partₙ` in design-file order.
- **Validation** — scans the final sequence for every restriction site in `markers.tab`. If a site is present but *not* whitelisted in the design file, a violation is reported.

### 5. Output

A standard FASTA file (`Output.Fa`) with 70-character line wrapping.

---

## Key Design Decision: EcoRI Exclusion

The provided `Design_pUC19.txt` deliberately **omits** `EcoRI_site`. Although the original pUC19 sequence contains an EcoRI site (`GAATTC`), the tool:

1. Does **not** copy the full source sequence — it builds from scratch using only designed parts.
2. **Validates** that `GAATTC` is absent from the assembled plasmid.
3. The test suite includes explicit assertions for this (`test_ecori_absent`).

---

## Testing

The test suite (`test_plasmid.py`) covers:

| # | Test | Checks |
|---|---|---|
| 1 | `test_fasta_loading` | Header & sequence parsed, pUC19 = 2686 bp |
| 2 | `test_design_parsing` | 12 parts parsed, key names present |
| 3 | `test_markers_loading` | EcoRI, BamHI, AmpR in database |
| 4 | `test_ori_detection` | ORI found, 500 bp extracted, valid position |
| 5 | `test_ecori_absent` | **GAATTC not in plasmid** (critical) |
| 6 | `test_bamhi_present` | GGATCC present (it *is* in the design) |
| 7 | `test_no_validation_violations` | Zero violations from `validate()` |
| 8 | `test_output_fasta_format` | Starts with `>`, valid nucleotide chars |
| 9 | `test_plasmid_length` | Longer than the ORI alone |

---

## References

- **pUC19** GenBank accession: [M77789.2](https://www.ncbi.nlm.nih.gov/nuccore/M77789.2)
- **Broad-host-range plasmids**: Lale *et al.*, FEMS Microbiology Letters, 2013
- **GC-skew and ORI**: Grigoriev, A. (1998). *Analyzing genomes with cumulative skew diagrams.* Nucleic Acids Research.

---

## License

This project is provided for academic / educational use.
