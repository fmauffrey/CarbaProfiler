# CarbaProfiler

CarbaProfiler determines the mutation profile of carbapenem resistance–associated genes in *Pseudomonas aeruginosa*. Given a genome assembly as input, it identifies all mutations relative to the PAO1 reference genome, compares them to a curated catalog of mutations known to impact carbapenem resistance, and evaluates mutation tolerance.  
  
This tool covers 23 genes:
- *ampD*, *ampDh2*, *ampDh3*, *ampR*, *dacB*, *mpl* and *creD* (AmpC regulators)
- *mexR*, *nalC* and *nalD* (MexAB-OprM regulators)
- *nfxB* (MexCD-OprJ regulator)
- *armZ*, *mexZ*, *parS* and *parR* (mexXY-OprM regulators)
- *mvaT* (mexEF-OprN regulator)
- *mexS*, *mexT*, *czcS*, *copS* and *copR* (OprD regulators)
- *ampC* (β-lactamase)
- *ftsI* (penicillin-binding protein 3)
- *oprD* (porin, main carbapenems entrance)

Reference sequences come from PAO1 refenrence genome assembly NC_002516.2. The ampC functional sequences come from the [arpbig database](https://arpbigidisba.com/pseudomonas-aeruginosa-derived-cephalosporinase-pdc-database/). The oprD sequence were extracted from the [PorinPredict project](https://github.com/MBiggel/PorinPredict).

## Workflow
![img/workflow.png](img/workflow.png)

## Requirements

- Python 3.8+
- BLAST+ (blastn)
- Python packages: `biopython`, `pandas`

You can create the conda environment from the included `environment.yaml`:

```bash
git clone https://github.com/fmauffrey/CarbaProfiler
cd CarbaProfiler
conda env create -f environment.yaml
conda activate carbaprofiler
```

## Usage

```
./carbaprofiler.py -i genome.fasta
```

Options
- `-i, --input` : input genome assembly in FASTA format (required)
- `-r, --reference` : reference strain (`PAO1` or `PA14`, default `PAO1`)
- `-t, --threads` : number of threads (default 1)
- `-o, --output` : output directory to save results (default stout)
- `--no-info` : suppress info messages (only warnings/errors)

If output directory is provided, the results table as well as the different extracted sequences will be saved.

## Output structure

- `Gene` : name of the gene or region analyzed
- `Coordinates` : contig and position the sequence is extracted from
- `Direction` : direction of the coding sequence in the original genome sequence
- `Alignment` : either full or partial
- `SNPs (nucleotides)` : variants found in the extracted nucleotide sequence compared to the reference strain sequence
- `New SNPs (amono acids)` : variants found in the translated sequence compared to the reference strain sequence and never reported in litterature.
- `Published SNPs (amono acids)` : variants found in the translated sequence compared to the reference strain sequence which have been reported in litterature.

## License

This project is licensed under the MIT License. See `LICENSE` for details.

## Notes

- We advise you to use genome assembly of very high quality and completness. Bad quality genomes can lead to undetected genes or false positive mutations.
- Due to its design based on blastn (local alignment), it is possible for a gene to be detected as partial if an indel is present close to the start or end position of the sequence.