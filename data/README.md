# Data Directory

This directory contains all the data files required for RXNRECer to function properly.

## 📁 Directory Structure

```
data/
├── cpd_svg/           # Compound SVG representations
├── dict/              # Dictionary files for mapping and lookup
├── datasets/          # Training and validation datasets
├── preprocessing/     # S1 benchmark dataset preparation
│   └── s1_prepare_task_dataset.ipynb
├── uniprot/           # UniProt protein sequence data
├── rxn_json/          # Reaction data in JSON format
├── sample/            # Sample data files for testing
├── chebi/             # ChEBI chemical entity data
├── rhea/              # Rhea reaction database
└── feature_bank/      # Pre-computed feature vectors
```

## S1 dataset preprocessing

Open [`s1_prepare_task_dataset.ipynb`](preprocessing/s1_prepare_task_dataset.ipynb) from an RXNRECer checkout or source archive. Run its kernel in the project environment with `pandarallel` and `pyarrow` installed. The notebook reads the January 2018 and January 2024 Swiss-Prot snapshots and builds the train, test, and validation splits and their label dictionaries.

Use `FIRST_TIME_RUN = True` to download missing inputs. The package can download the UniProt snapshots over HTTPS and uses `aria2c` when available. Building the Rhea cache also requires `ds_chebi_cpd.feather` from the data bundle. Fresh downloads use the UniProt–Rhea mappings and Rhea data available at run time, which can differ from the original benchmark inputs.

The default `OUTPUT_DIR` is `data/datasets/task240524_rebuild/`. The notebook creates the output directory and validation fold directories when it writes the files.

## 📥 Download Instructions

Download data files using the RXNRECer command:

```bash
# Download all data files (~8.8GB)
rxnrecer-download-data --data-only

# Or download everything including models (~35.8GB total)
rxnrecer-download-data
```

## 🔍 Data Contents

### cpd_svg/
- Chemical compound SVG representations
- Used for visualization and structure analysis

### dict/
- Mapping dictionaries for various identifiers
- UniProt to Rhea mappings
- Chemical compound mappings

### datasets/
- Training datasets for model development
- Validation datasets for model evaluation
- Test datasets for final testing

### uniprot/
- UniProt protein sequence data
- Protein annotations and metadata
- Sequence features and domains

### rxn_json/
- Reaction data in JSON format
- Enzyme-catalyzed reaction information
- Substrate and product mappings

### sample/
- Sample data files for testing
- Small datasets for quick validation
- Example input files

### chebi/
- ChEBI chemical entity data
- Chemical compound information
- Molecular structure data

### rhea/
- Rhea reaction database
- Enzyme-catalyzed reaction database
- Reaction classification and hierarchy

### feature_bank/
- Pre-computed feature vectors
- Protein sequence embeddings
- Model input features

## 🚀 Usage

After downloading the data files:

1. **Test with Sample Data**:
   ```bash
   rxnrecer -i data/sample/sample10.fasta -o results/test_output.tsv -m s1
   ```

2. **Verify Data Integrity**:
   ```bash
   ls -la data/
   # Should show all subdirectories with files
   ```

## 📊 Data Sources

- **UniProt**: Protein sequence and annotation data
- **Rhea**: Enzyme-catalyzed reaction database
- **ChEBI**: Chemical entities of biological interest
- **Custom datasets**: Curated enzyme reaction datasets

## ⚠️ Important Notes

- **File Size**: Total data size is approximately 8.8GB
- **Download Time**: Depending on your internet connection, download may take 10-60 minutes
- **Disk Space**: Ensure you have at least 10GB free disk space
- **Permissions**: Make sure you have write permissions in the current directory

## 🐛 Troubleshooting

### Download Issues
- Check your internet connection
- Ensure sufficient disk space
- Verify the download completed successfully

### Permission Issues
- Run `chmod -R 755 data/` after extraction
- Check user permissions on the directory


## 🔗 Related Links

- **UniProt**: https://www.uniprot.org/
- **Rhea**: https://www.rhea-db.org/
- **ChEBI**: https://www.ebi.ac.uk/chebi/
