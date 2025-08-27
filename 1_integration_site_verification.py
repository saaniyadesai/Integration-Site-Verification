# ======================================= SET UP ======================================= #
# --------------------------- import libraries --------------------------- #
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import pysam

import argparse
import logging 
from pathlib import Path
import joblib

# import functions
from process_data_functions import *

# --------------------------- use ArgParse to get the initial file --------------------------- #
# instantiating ArgumentParser object
parser = argparse.ArgumentParser(
    description='This script is used to add in genomic features to the viral integration sites determined at the end of an InteSF run, and apply a machine learning model to validate if those sites are likley true sites or if they are likley artifact.',
    formatter_class= argparse.ArgumentDefaultsHelpFormatter)

# adding arguments 
parser.add_argument('--data', required=False, help = 'Path to the raw integration site data. If left empty, the script will use the test data (Integration_Site_Verification/raw_data/SRR3104451_hg19.txt)')

# assign each argument to the args variable to use in the script
args = parser.parse_args()
InteSF_output = args.data

# --------------------------- directory paths --------------------------- #
base_dir = Path.home() / 'Integration_Site_Verification'

raw_data_path = base_dir / 'raw_data'
feature_dataset_path = base_dir / 'feature_datasets'

reference_file_path = base_dir / 'reference_files'
reference_file_path.mkdir(parents=True, exist_ok=True)

figure_folder = base_dir / 'figures'
figure_folder.mkdir(parents=True, exist_ok=True)

log_dir = base_dir / 'logs'
log_dir.mkdir(parents=True, exist_ok=True)

# --------------------------- set up log  --------------------------- #
logger = logging.getLogger()
logger.setLevel(logging.INFO)

log_path = log_dir / 'integration_site_verification_log.log'

if not logger.hasHandlers(): 
    fh = logging.FileHandler(log_path)
    fh.setFormatter(logging.Formatter('%(levelname)s - %(asctime)s - %(message)s'))
    fh.setLevel(logging.INFO)
    logger.addHandler(fh)

# ======================================= ADD FEATURE ANNOTATIONS ======================================= #
# --------------------------- URLs for files from UCSC Table Browser --------------------------- #

# define each feature and the urls needed to wget 
feature_urls = {
    'CpG': 'ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/database/cpgIslandExtUnmasked.txt.gz',
    'PolyA': 'ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/database/polyaDb.txt.gz',
    'GeneBounds': 'ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/database/rnaCluster.txt.gz', 
    'Microsat': 'ftp://hgdownload.cse.ucsc.edu/goldenPath/hg19/database/microsat.txt.gz', 
    'hg19': 'ftp://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz'
}

# --------------------------- integration site data --------------------------- #
# --------------------------- load data --------------------------- #
InteSF_output = raw_data_path / 'SRR3104451_hg19.txt'
df = pd.read_csv(InteSF_output, sep='\t')

integration_data = df[['chromosome', 'integration_position', 'supporting_reads', 'site_depth', 'num_of_matching_sequences']].rename(columns={'chromosome':'Chromosome', 'integration_position':'Location', 'supporting_reads':'SupportingReads', 'site_depth':'SiteDepth', 'num_of_matching_sequences':'MatchingSequences'})

# check the format of the Chromosome column
integration_data['Chromosome'] = integration_data['Chromosome'].str.replace(r'\s+', '', regex=True)

# drop na values and convert to integer
integration_data['Location'] = integration_data['Location'].astype(int)

# --------------------------- oncogene data --------------------------- #
# get the oncogene data from the Genome Location column in cosmic tsv 
oncogene_data_path = feature_dataset_path / 'oncogenes.tsv'
cosmic = pd.read_csv(oncogene_data_path, sep='\t', usecols=['Genome Location'])

# reconfigure the values in the Genome Location column to be split into chromosome number and location 
cosmic[['Chromosome', 'Location']] = cosmic['Genome Location'].str.split(':', expand=True)
cosmic['Chromosome'] = 'chr' + cosmic['Chromosome'].astype(str)

cosmic[['Start', 'End']] = cosmic['Location'].str.split('-', expand=True)

cosmic = cosmic.drop(['Genome Location', 'Location'], axis=1)

# clean data 
cosmic = clean_tsv_start_end(cosmic)

# --------------------------- fragile site data --------------------------- #
# get the fragile site data from tsv 
fragile_site_data_path = feature_dataset_path / 'fragilesites.tsv'
fragilesites = pd.read_csv(fragile_site_data_path, sep='\t', usecols=[0, 1, 2], names=['Chromosome', 'Start', 'End'])

# clean data 
fragilesites = clean_tsv_start_end(fragilesites)

# ======================================= RUN SCRIPT ======================================= #
# --------------------------- add features --------------------------- #
logger.info('--------------------------- starting run ---------------------------')

# download and get data 
data_files = download_features(feature_urls, feature_dataset_path, logger)

# log the time to process 
total_seconds = len(integration_data) * 0.017
minutes = int(total_seconds // 60)
seconds = int(round(total_seconds % 60))
logger.info(f'processing the data at {InteSF_output} will take approximately {minutes} minutes, {seconds} seconds to complete.')

# load features 
genomic_features = load_feature_data(data_files)

# annotate data 
window_threshold = 5000
annotated_data = annotate_integration_data(integration_data, genomic_features, window_threshold, logger, {'Oncogene': cosmic, 'FragileSites': fragilesites}).copy()

# calculate sequence and the GC content around the site
fasta = pysam.FastaFile(str(data_files['hg19']))
def get_gc(row):
    seq, gc = get_sequence_gc_content(fasta, row['Chromosome'], row['Location'], window=1000)
    return gc

annotated_data['GCContent'] = annotated_data.apply(get_gc, axis=1)
logger.info('GC content calculated')

# copy annotated_data and drop na values 
annotated_data = annotated_data.copy()
annotated_data = annotated_data.dropna()

# convert to integer 
exclude_cols = 'GCContent'
for col in annotated_data.select_dtypes(exclude='object').columns:
    if col not in exclude_cols:
        annotated_data[col] = annotated_data[col].astype(int)

# ----------------------------- normalize QC metrics ----------------------------- #
cols = ['SupportingReads', 'SiteDepth', 'MatchingSequences']

for col in cols:
    max_val = annotated_data[col].max()
    annotated_data[col + 'Norm'] = annotated_data[col] / max_val if max_val > 0 else 0

# --------------------------- add in the QC weight --------------------------- #
# maximum values in each of the QC columns
q_reads = annotated_data['SupportingReadsNorm'].quantile(0.25)
q_depth = annotated_data['SiteDepthNorm'].quantile(0.25)
q_match = annotated_data['MatchingSequencesNorm'].quantile(0.25)

# calculate the weight
annotated_data['QCWeighted'] = annotated_data.apply(
    get_qc_weight,
    axis=1,
    median_reads=q_reads,
    median_depth=q_depth,
    median_match=q_match
)

logger.info(f'QC metrics added')

# --------------------------- drop the raw QC metric columns --------------------------- #
annotated_data = annotated_data.drop(columns=cols)

# ----------------------------- save ----------------------------- #
# save new file to csv 
annotated_data_path = base_dir / 'annotated_integration_data.csv'
annotated_data.to_csv(annotated_data_path, index=False)

logger.info(f'Saved annotated CSV at: {annotated_data_path}')

# ======================================= MODEL ======================================= #
# --------------------------- run model --------------------------- #
# load pipeline
pipeline_path = base_dir / 'pipeline.pkl'
pipeline = joblib.load(pipeline_path)

# load annotated data
model_annotated_data = pd.read_csv(annotated_data_path)

# predict
preds = pipeline.predict(model_annotated_data)
probs = pipeline.predict_proba(model_annotated_data)[:, 1]

# add predictions to the dataframe
model_annotated_data['ModelPrediction'] = preds
model_annotated_data['PredictionProbability'] = probs

# save results
model_annotated_data_path = base_dir / 'annotated_integration_data_predictions.csv'
model_annotated_data.to_csv(model_annotated_data_path, index=False)
logger.info(f'Predictions saved to {model_annotated_data_path}')

logger.info('--------------------------- done ---------------------------')

# ======================================= VISUALIZATION ======================================= #
df = pd.read_csv(model_annotated_data_path)

# --------------------------- 1. csv of predicted true sites --------------------------- #
df_true_path = figure_folder / '1_predicted_true_sites.csv'

# get rows where ModelPrediction is 1
df_true = df[df['ModelPrediction'] == 1]
df_true.to_csv(df_true_path, index=False)

# --------------------------- 2. model prediction bar chart --------------------------- #
df['ModelPrediction'] = df['ModelPrediction'].astype(int)

sns.countplot(x='ModelPrediction', data=df, hue='ModelPrediction', palette={0: '#CDA5D0', 1: '#C60E53'}, legend=False)
plt.yscale('log')

plt.title('Model Predictions')
plt.xlabel('Prediction')
plt.ylabel('Log Count')

plt.savefig(figure_folder / '2_model_prediction_countplot')
plt.close()

# --------------------------- 3. probability distributions --------------------------- #
sns.kdeplot(x='PredictionProbability', data=df, hue='ModelPrediction', palette={0: '#CDA5D0', 1: '#C60E53'}, fill=True, common_norm=False)

plt.title('Distribution of Prediction Probability')
plt.xlabel('Prediction Probability')
plt.ylabel('Density')

plt.savefig(figure_folder / '3_probability_distributions')
plt.close()

# --------------------------- 4. feature distributions --------------------------- #
# subplots for when the feature is present and when absent
fig, axes = plt.subplots(1, 2, figsize=(16, 6), sharey=True)

# color scheme
features = {
    "Oncogene": "#7F0031",
    "FragileSites": "#B1074C",
    "CpG": "#DF217A",
    "PolyA": "#DC67B1",
    "GeneBounds": "#CDA5D0",
    "Microsat": "#E0D3F2"
}

# feature is present
for i, (feature, color) in enumerate(features.items()):
    subset = df[df[feature] == 1]
    axes[0].vlines(subset['Location'], ymin=i, ymax=i+0.4, color=color, alpha=0.7)
    axes[0].scatter(subset['Location'], [i+0.4]*len(subset), color=color, s=60)
axes[0].set_xlabel('Genomic Position')
axes[0].set_yticks(range(len(features)))
axes[0].set_yticklabels(features.keys())
axes[0].set_title('Feature Present')

# feature is absent
for i, (feature, color) in enumerate(features.items()):
    subset = df[df[feature] == 0]
    axes[1].vlines(subset['Location'], ymin=i, ymax=i+0.4, color=color, alpha=0.7)
    axes[1].scatter(subset['Location'], [i+0.4]*len(subset), color=color, s=60)
axes[1].set_xlabel('Genomic Position')
axes[1].set_title('Feature Absent')

plt.tight_layout()
plt.savefig(figure_folder / '4_feature_locations')
plt.close()

# --------------------------- 5. heatmap for prediction probability --------------------------- #
# features
features = ['Oncogene', 'FragileSites', 'CpG', 'PolyA', 'GeneBounds', 'Microsat', 'GCContent', 'PredictionProbability']

# heatmap
heatmap = df[features].corr()

# Plot heatmap
plt.figure(figsize=(8, 6))
sns.heatmap(heatmap, annot=True, cmap='PuRd', fmt='.2f')
plt.title('Feature Correlation Heatmap with Prediction Probability ')

plt.savefig(figure_folder / '5_heatmap')
plt.close()

# --------------------------- 6. distribution of QC metrics --------------------------- #
cols = ['SupportingReadsNorm', 'SiteDepthNorm', 'MatchingSequencesNorm', 'QCWeighted']

# subplots
fig, axes = plt.subplots(2, 2, figsize=(12, 8))

for ax, col in zip(axes.flatten(), cols):
    sns.kdeplot(
        data=df,
        x=col,
        hue='ModelPrediction',
        fill=True,
        palette={0: '#CDA5D0', 1: '#C60E53'},
        common_norm=False,
        ax=ax
    )
    ax.set_xlabel(col)
    ax.set_ylabel('Density')
    ax.set_title(f'Distribution of {col}')

plt.tight_layout()
plt.savefig(figure_folder / '6_distribution_of_QC_Metrics')
plt.close()

# --------------------------- 7. site count per chromosome --------------------------- #
# get rows where ModelPrediction is 1
df_true = df[df['ModelPrediction'] == 1]

# count number of sites per chromosome
count = df_true['Chromosome'].value_counts().reset_index()
count.columns = ['Chromosome', 'Count']

# set palette 
palette = sns.color_palette('PuRd', len(count))[::-1]

# plot
plt.figure(figsize=(10,6))
sns.barplot(x='Chromosome', y='Count', data=count, hue='Chromosome', dodge=False, palette=palette, legend=False)

plt.title('Predicted True Sites per Chromosome')
plt.xlabel('Chromosome')
plt.ylabel('Count of Predicted Sites')
plt.xticks(rotation=45)

plt.savefig(figure_folder / '7_site_count_per_chromosome')
plt.close()

# --------------------------- 8. count of if the site is within the feature window --------------------------- #
# get rows where ModelPrediction is 1
df_true = df[df['ModelPrediction'] == 1]

# columns of interest
features = ['Oncogene', 'FragileSites', 'CpG', 'PolyA', 'GeneBounds', 'Microsat']

# get number of 0s and 1s
counts = df_true[features].apply(pd.Series.value_counts).T.fillna(0).astype(int)

# plot
colors = ["#CDA5D0", "#C60E53"]

counts.plot(kind='bar', color=colors)
plt.title('In-Window Count for Binary Categories')
plt.xlabel('Feature')
plt.ylabel('Count')
plt.xticks(rotation=45, ha='right')
plt.legend(title='Value')
plt.tight_layout()

plt.savefig(figure_folder / '8_window_count')
plt.close()