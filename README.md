# CarbaProfiler

CarbaProfiler determines the mutation profile of carbapenem resistance–associated genes in *Pseudomonas aeruginosa*. Given a genome assembly as input, it identifies all mutations relative to the PAO1 reference genome and compares them to a curated catalog of mutations known to impact carbapenem resistance.  
  
This tool covers 24 genes:
- *ampD*, *ampDh2*, *ampDh3*, *ampR*, *dacB*, *mpl* and *creD* (AmpC regulators)
- *mexR*, *nalC* and *nalD* (MexAB-OprM regulators)
- *nfxB* (MexCD-OprJ regulator)
- *armZ*, *mexZ*, *parS* and *parR* (mexXY-OprM regulators)
- *mvaT* (mexEF-OprN regulator)
- *mexS*, *mexT*, *czcS*, *copS* and *copR* (OprD regulators)
- *ampC* (β-lactamase)
- *ftsI* (penicillin-binding protein 3)
- *oprD* (porin, main carbapenems entrance)

Reference sequences come from PAO1 reference genome assembly NC_002516.2. The only exception is *mexT*, the reference PAO1 strain NC_002516.2 having a non functional *mexT*. The *mexT* from the PAO1-Geneva strain has been described as functional therefore this sequence is used in CarbaProfiler. The *ampC* functional sequences come from the [arpbig database](https://arpbigidisba.com/pseudomonas-aeruginosa-derived-cephalosporinase-pdc-database/). The *oprD* sequences were extracted from the [PorinPredict project](https://github.com/MBiggel/PorinPredict). This tool includes a catalog of mutations associated with increased carbapenem resistance. Detected mutations are compared against this catalog to enhance the significance of the analysis.

## Workflow
![img/workflow.png](img/workflow.png)

## Requirements
- Python 3.8+
- BLAST+ (blastn)
- Python packages: `biopython`, `pandas`

## Install
You can create the conda environment from the included `environment.yaml`:

```bash
git clone https://github.com/fmauffrey/CarbaProfiler
cd CarbaProfiler
conda env create -f environment.yaml
conda activate carbaprofiler
```

## Usage

```
./carbaprofiler.py -i genome.fasta [options]
```

Options
- `-i, --input` : input genome assembly in FASTA format (required)
- `-t, --threads` : number of threads (default 1)
- `-o, --output` : output directory to save results (default stout)
- `-q, --quiet` : suppress info messages (only warnings/errors)

If output directory is provided, the results table as well as the different extracted sequences will be saved.

## Output structure

- `Gene` : name of the gene or region analyzed.
- `Allele` : name of the detected allele. Useful for *oprD* and *ampC*.
- `Coordinates` : contig and position the sequence is extracted from.
- `Direction` : direction of the coding sequence in the original genome sequence.
- `Alignment` : either full or partial.
- `Nuc_identity` : alignment identity between the reference sequence and the extracted sequence.
- `Frameshift` : frameshift status depending on the presence of indel.
- `Nuc_variants` : variants found in the extracted nucleotide sequence compared to the reference sequence.
- `Prot_identity` : alignment identity between the reference sequence and the translated protein sequence.
- `Prot_variants` : all variants found in the translated sequence compared to the reference sequence.
- `Prot_variants_catalog` : variants reported in the litterature.

## Test the tool

You can easily test CarbaProfiler on the two genomes supplied.

```
# Reference PAO1 genome
./carbaprofiler.py -i test/ASM676v1.fna
```
The output should contain no mutations except for mexT since the sequence used by CarbaProfiler is NOT from the reference genome.

```
# Strain resistant to imipenem and meropenem
./carbaprofiler.py -i test/287.5750.fasta 
```
The output should contain a disrupted *oprD* (frameshift due to a deletion) and many mutations.

## License

This project is licensed under the MIT License. See `LICENSE` for details.

## Notes

- We recommend using high-quality, complete genome assemblies. Poor-quality genomes may result in undetected genes or false-positive mutations.
- Because carbaprofiler uses BLASTn (local alignment), genes may be flagged as partial if an indel occurs near the very start or the very end of the sequence.
- Nucleotide variant positions are reported relative to the contig direction, not the start codon, whereas protein variant positions are always reported relative to the start of the protein. This can sometimes lead to discrepancies between variant annotations.