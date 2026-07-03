# CarbaProfiler

CarbaProfiler screens *Pseudomonas aeruginosa* genomes for carbapenem resistance–associated mutations. It scans an input genome FASTA, locates regulator genes plus the oprD porin and its promoter region with BLASTn, extracts nucleotide sequences, translates coding sequences, and reports nucleotide and amino-acid variants against a curated mutation catalogue. This project was inspired by PorinPredict (https://github.com/MBiggel/PorinPredict), and the oprD and oprD promoter reference sequences were obtained from that work.

## Requirements

- Python 3.8+
- BLAST+ (blastn)
- Python packages: `biopython`, `pandas`

You can create the conda environment from the included `environment.yaml`:

```bash
git clone https://github.com/fmauffrey/CarbaProfiler
conda env create -f environment.yaml
conda activate carbaprofiler
```
or
```bash
conda create -n carbaprofiler carbaprofiler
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

- quality genome
- oprd from porinpredict
- 