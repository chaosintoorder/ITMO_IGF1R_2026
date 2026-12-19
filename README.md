# IGF1R. Local environments of Arg437 and Arg461 in domain L2

**Victor Florin** | ITMO University, Saint Petersburg, Russia | [Русская версия](README_RU.md)

This project compares the local environments of two arginines in the extracellular region of the human insulin-like growth factor 1 receptor (IGF1R). The reference structures are [5U8R](https://www.rcsb.org/structure/5U8R), without IGF-1, and [5U8Q](https://www.rcsb.org/structure/5U8Q), with IGF-1. The analysis separates contacts in the crystal structures, modelled side chains and predicted changes in folding energy.

## Review a measurement

1. Download the [English viewer](IGF1R_3D_EN.html) or the [Russian viewer](IGF1R_3D.html) and open the saved file in a browser. The coordinates and viewer are embedded. The viewer works offline.
2. Select **L2 contacts**. The initial pair is Arg461 and Asp435. The minimum heavy-atom distances are **5.26 Å in 5U8R** and **2.48 Å in 5U8Q**. Only the second distance meets the 5 Å cutoff.
3. Switch to **Side-chain N-O**. The distances are now 6.17 and 2.48 Å. In 5U8R the closest atom pair changes from CB and OD1 to NH1 and OD2. [Check the atom names and unrounded values](L2/tables/wt_check.csv).

A dashed line marks a measured distance. The geometry alone does not establish a bond or its energy.

## Run either notebook

Open one notebook in Google Colab and choose **Runtime > Run all**. Both files include the data needed to run independently. No upload prompt, GitHub login or earlier run is required. In a local checkout, each notebook uses the matching project files after checking their SHA-256 hashes.

| Notebook | Inputs and outputs |
|---|---|
| [IGF1R_Florin.ipynb](IGF1R_Florin.ipynb) | Starts from sequence records, five experimental structures, a predicted monomer, its error matrix and a small HW3 record. Calculates 17 tables and plots three figures. Only A10 compares the new tables with archived tables when available. |
| [IGF1R_Colab_3D.ipynb](IGF1R_Colab_3D.ipynb) | Uses the saved PyMOL models and FoldX run. Recalculates distances, checks 20 pairs of energy estimates and rebuilds the viewer. This workflow does not launch either external program. |

Cell labels are permanent. For example, searching for **A05** finds the contact counts regardless of execution order. Each run writes a fresh working folder and a ZIP under `reproduced/`. To download that ZIP in Colab, enable `DOWNLOAD` in A12 or B06 and run that cell again.

## Input and output folders

The notebooks run independently. In a fresh Colab session, A00 and B00 unpack their own verified snapshots to `IGF1R_sources/A/` and `IGF1R_sources/B/`. A local checkout uses the same files on disk. In **Files > reproduced**, repeat runs receive a suffix such as _02 or _03.

- **A**. The [inputs](inputs/) directory holds five mmCIF files, P08069, the coding sequence, the AlphaFold DB v6 model, its PAE and metadata, and the HW3 check record. A02 defines the five substitutions and sample descriptions. A03 checks their codons and lists the publications behind the human observations. The cohort records are literature annotations. `reproduced/A_IGF1R/` contains `tables/`, `plots/` and `article/`. Comparison with archived tables in A10 is optional.
- **B**. Inputs include 5U8R, 5U8Q, P08069, the predicted monomer, four saved tables from the first analysis (L2_pairs, L2_primary, AF_sites, AF_PAE_sites_A) and [L2](L2/), including stored PyMOL models and FoldX data from WSL. The ZIP produced by A is unnecessary. B03 writes [English](IGF1R_3D_EN.html) and [Russian](IGF1R_3D.html) viewers in `reproduced/B_IGF1R/`. PREVIEW selects the displayed language. Both files accept the same saved views.

Each `article/` folder contains tables with the manuscript column names. A03, A04, A05 and A08 produce T01, T02, T03 and T04. B02, B04 and B05 produce T05, T06 and T07. `T01_sources.csv` links observations to publications. `T02_audit.csv` lists the resolution and revision fields read from each mmCIF file. The CSV files in `tables/` retain extra precision.

## Trace a value to its source

| Item | Cell | Files |
|---|---|---|
| Table 1 and Fig. 1. Sequence and numbering | A02, A03, A11 | [Variant map](results/tables/variant_map.csv), [codons](results/tables/codon_check.csv), [processing and domains](results/tables/sequence_annotations.csv) |
| Table 2. Experimental structures | A04 | [Models](results/tables/experimental_models.csv), [coverage](results/tables/coverage.csv) |
| Table 3 and Fig. 2. L2 contacts | A05, A06 | [Counts at 5 Å](results/tables/L2_primary.csv), [all cutoffs](results/tables/L2_sensitivity.csv), [atom pairs](results/tables/L2_pairs.csv) |
| Assembly 1 and IGF-1 | A07 | [Assembly contacts](results/tables/assembly_summary.csv) |
| Table 4 and Fig. 3. Predicted monomer | A08, A09 | [pLDDT](results/tables/AF_sites.csv), [PAE](results/tables/AF_PAE_sites_A.csv), [L2 fit](results/tables/AF_fit_summary.csv) |
| Figures and 3D views | A11, B01, B03 | [Plots](results/plots/), [source distances](L2/tables/wt_check.csv), [saved views](sessions/) |
| Table 5. PyMOL states | B02 | [Counts](L2/tables/table5_counts.csv), [individual pairs](L2/tables/selected_pairs.csv) |
| Table 6. FoldX 5.1 | B04 | [Energy estimates](L2/tables/foldx_wsl/summary.csv), [20 pairs](L2/tables/foldx_wsl/runs.csv) |
| Table 7. Distances at sites 461 and 435 | B05 | [Four stages](L2/tables/foldx_wsl/local_pairs.csv) |

## Numbering and 3D views

[UniProt P08069](https://www.uniprot.org/uniprotkb/P08069/entry) numbers the 1367 residues of the precursor from Met1 at the N-terminus to Cys1367 at the C-terminus. The signal peptide (1-30) and RKRR segment (737-740) are removed during processing. The mature α and β chains span residues 31-736 and 741-1367.

| Study label | P08069 position | Region | Author numbering in receptor chain A |
|---|---|---|---|
| R407H | p.Arg437His | L2 | Arg407 in both structures |
| R431L | p.Arg461Leu | L2 | Arg431 in both structures |
| A37T | p.Ala67Thr, provisional | L1 | Ala37 in 5U8R, unresolved in 5U8Q |
| R739Q | p.Arg739Gln | Processing site | No coordinates at this site |
| D1135E | p.Asp1135Glu | Kinase domain | Outside both constructs |

The offset of 30 applies to the L2 residues in these two PDB chains. R739Q and D1135E already use precursor numbering. A37T is mapped provisionally by counting from the mature α chain. Codon compatibility alone cannot establish the convention used in a historical report.

| Viewer tab | What is shown |
|---|---|
| Full protein | The predicted precursor [AF-P08069-F1 v6](https://alphafold.ebi.ac.uk/entry/P08069). Colour by region, processing or pLDDT. Markers locate the original residues. |
| Receptor and IGF-1 | Experimental 5U8Q, assembly 1. A/1 and A/2 are symmetry copies of the receptor. B/1 and B/2 show IGF-1 in magenta. Gaps mark missing coordinates. |
| L2 contacts | Chain A of each crystal structure in the same orientation. Select a reference arginine or one of three PyMOL side-chain states. A leucine side chain has no nitrogen for the N-O measurement. |

Drag to rotate and scroll to zoom. **Load view** loads [the precursor view](sessions/precursor.json) or [the complex view](sessions/complex_5U8Q.json). The L2 menu lists neighbours present in either original structure. [All PyMOL residue pairs](L2/tables/rotamer_pairs.csv) include newly formed contacts.

## Reading the plots

**1. Precursor map.** The x-axis follows P08069. Bars show processing and annotated regions. Leader lines end at the five positions. R407H and R431L appear as R437H and R461L.

![Processing, domains and five positions in IGF1R](results/plots/01_map.svg)

**2. Neighbour counts.** The x-axis shows the distance cutoff in Å. The y-axis counts distinct L2 residues. Teal circles mark Arg437, orange diamonds mark Arg461 and grey lines show the median for the seven other L2 arginines. Symbols at each cutoff are offset for legibility.

![Number of L2 neighbours at three cutoffs in 5U8R and 5U8Q](results/plots/02_contacts.svg)

A contact requires at least one heavy atom of the target side chain within the cutoff of any heavy atom of a neighbour. The site and its two immediate sequence neighbours are excluded, leaving 158 possible partners. The source rows use `panel = paired`, `role = target` and `excluded = 1`. In the assembly table, `NA` means IGF-1 is absent from 5U8R. A zero for 5U8Q means no resolved IGF-1 residue met the cutoff at the selected site.

**3. Model confidence.** Local confidence (pLDDT) is plotted against precursor position. The bands are very high (>90), confident (70-90 inclusive), low (>50 and <70) and very low (≤50). The predicted aligned error (PAE) matrix uses the row for alignment and the column for evaluation. PAE is 5 Å for position 461 aligned on 437 and 2 Å in the reverse direction. These are predicted errors in position.

![Local confidence in the monomer and directed PAE at five sites](results/plots/03_confidence.svg)

## Model checks

The PyMOL table reports the first three library states for each substitution on a fixed backbone. The [state summary](L2/tables/rotamer_summary.csv) records retained, lost and new neighbours. A flag marks a heavy-atom distance below 2 Å from the modelled side chain to another chain A residue, including immediate sequence neighbours.

FoldX used isolated receptor chain A without ligand from each template. ΔΔG is the predicted folding energy of the variant minus that of its matched wild type, in kcal/mol. Positive values indicate lower predicted stability. The five technical calls agreed within each series. Their spread does not estimate prediction error.

For positions 461 and 435 in 5U8R, `input` and `repair` give 5.26 and 2.59 Å. This comparison checks the effect of preparing the structure. The matched `paired_WT` and `variant` distances are 2.59 and 7.20 Å. The original viewer uses mmCIF coordinates. The exported PDBs use coordinates rounded to 0.001 Å.

<details>
<summary>Versions, local reproduction and optional external runs</summary>

For local execution use Jupyter with Python 3.11-3.13 and `python -m pip install -r requirements.txt`. See the [original run](results/run.json), [3D run](L2/run3.json), [source manifest](results/tables/provenance.csv) and [input hashes](data.sha256). The `online_` entries describe a separate [archive check](results/tables/archive_check.csv). Duplicate downloads are omitted. The [HW3 record](inputs/HW3_IGF1R.json) preserves the sequence lengths and the model hash.

To repeat side-chain modelling in a separate environment with the [recorded PyMOL build](L2/tables/rotamer_method.json), run B00 and B01 first. This example uses a fresh directory.

~~~python
job = Path(tempfile.mkdtemp(prefix="pymol_", dir=base))
for name in ("scripts", "inputs", "wt"):
    shutil.copytree(ROOT / name, job / name)
(job / "tables").mkdir()
subprocess.run([sys.executable, str(job / "scripts/rotamers.py")], cwd=job, check=True)
~~~

The original FoldX 5.1 run used Ubuntu under WSL 2. The [local wrapper](L2/scripts/IGF1R_FoldX.py) checks the source chains with `python L2/scripts/IGF1R_FoldX.py --source L2 --check` from the repository root. To repeat the external calculation in an authorised environment, replace `--check` with `--run /path/to/foldx5_Linux.zip --version 5.1`. A separately licensed [FoldX](https://foldxsuite.crg.eu/) installation is required for this step. No FoldX distribution is included. [Provenance](L2/tables/foldx_wsl/provenance.json) distinguishes the original and published wrapper hashes.

</details>

Data sources include [RCSB PDB](https://www.rcsb.org/), [RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NM_000875.5), [UniProt](https://www.uniprot.org/uniprotkb/P08069/entry) and [AlphaFold DB](https://alphafold.ebi.ac.uk/entry/P08069). AlphaFold DB coordinates and confidence data were adapted for the viewer and plots. Credit to Google DeepMind and EMBL-EBI. The AlphaFold DB and UniProt data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
