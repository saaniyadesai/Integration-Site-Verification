> *The following script was submitted in part fulfilment of the requirements for the degree of Master of Science (Bioinformatics) at the University of Glasgow.*

# Integration Site Verification
This script was created to clean and process the data from the output of the InteSF pipeline, and apply a the trained random forest model to that data to classify the sites as true or false positives 

## Description
This script was used to:  
1. extract chromosome, location, and QC metrics from the InteSF pipeline output 
2. annotate this data with biological features and GC content 
3. normalize QC metrics 
4. save the annotated data 
5. load and run the pipeline saved in the .pkl file from the Random_Forest_Model run 
6. visualize the results (see Integration_Site_Verification/figures/)

## Environment
The script is run using a conda environment which can be installed by navigating to the Integration_Site_Verification directory and running the following commands: 

```bash
conda env create -f environment.yml
conda activate ISV 
```

## Structure 
The structure of the folder originally is as follows: 

```markdown
    Integration_Site_Verification/
    ├── feature_datasets/
    │   ├── fragilesites.tsv
    │   └── oncogenes.tsv
    ├── raw_data/
    │   └── SRR3104451_hg19.txt
    ├── 1_integration_site_verification.py
    ├── environment.yml
    ├── pipeline.pkl
    ├── process_data_functions.py
    └── README.md
```

## Test data:
the output data from the InteSF run on SRR accession number SRR3104451 is used as proof of concept/test data and is saved as Integration_Site_Verification/raw_data/rSRR3104451_hg19.txt

## process_data.py: 
- pulls functions from process_data_functions.py 
- creates the following folders 
  - data
  - reference_files
  - logs 
- downloads reference files to the reference_files folder
- annotates data & saves this to a new csv 
- load the pipeline and run model 
- visualize results (see Integration_Site_Verification/figures)

After running the scripts in order of: 
- 1_integration_site_verification.py

The structure should look like this: 

```markdown
    Integration_Site_Verification/
    ├── feature_datasets/
    │   ├── cpgIslandExtUnmasked.txt
    │   ├── fragilesites.tsv
    │   ├── hg19.fa
    │   ├── hg19.fai
    │   ├── microsat.txt
    │   ├── oncogenes.tsv
    │   ├── polyDb.txt
    │   └── rnaCluster.txt
    ├── figures/
    │   ├── 1_predicted_true_sites.csv
    │   ├── 2_model_prediction_countplot.png
    │   ├── 3_probability_distributions.png
    │   ├── 4_feature_locations.png
    │   ├── 5_heatmap.png
    │   ├── 6_distribution_of_QC_Metrics.png
    │   ├── 7_site_count_per_chromosome.png
    │   └── 8_window_count.png
    ├── logs/
    │   └── 1_integration_site_verification_log.log
    ├── raw_data/
    │   └── SRR3104451_hg19.txt
    ├── annotated_integration_data_predictions.csv
    ├── annotated_integration_data.csv
    ├── environment.yml
    ├── 1_integration_site_verification.py 
    ├── pipeline.pkl
    ├── process_data_functions
    └── README.md
```
