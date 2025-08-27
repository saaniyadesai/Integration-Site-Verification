# --------------------------- import libraries  --------------------------- #

import pandas as pd
import pyBigWig

import os
from pathlib import Path
from Bio.SeqUtils import gc_fraction
import subprocess

# --------------------------- function to convert bigwig file to BED  --------------------------- #
'''
function to convert genomic coordinates using CrossMap  

Args:
    bigwig_path (str): file path for the bigwig downloaded file
    bedgraph_path (str): file path for the output bed file 
    logger (nonetype): can be set to a logger

Returns:
    bed file: bed file converted from the bigWig file
'''

def bigwig_to_bedgraph(bigwig_path, bedgraph_path, logger=None):
    try:
        bw = pyBigWig.open(str(bigwig_path))
        with open(str(bedgraph_path), 'w') as output:
            for chrom in bw.chroms().keys():
                intervals = bw.intervals(chrom)
                if intervals is None:
                    continue
                for start, end, value in intervals:
                    output.write(f'{chrom}\t{start}\t{end}\t{value}\n')
        bw.close()
        if logger:
            logger.info(f'Converted {bigwig_path} to: {bedgraph_path}')
    except Exception as e:
        print(f'Error converting {bigwig_path} to bedgraph: {e}')

# --------------------------- function to get tables from UCSC Table Browser using wget  --------------------------- #
'''
function to download files using wget  

Args:
    url (str): URL of the file to download
    output_path (str, optional): file path to save the downloaded file
    retries (int): number of retry attempts (default: 3)
    timeout (int): timeout for each retry in seconds (default: 30)
    skip_existing (bool): skips download if the file already exists locally (default: True)
    show_progress (bool): download progress bar (default: False)
    logger (nonetype): can be set to a logger

Returns:
    dict: results to log - status and message
'''

def wget_download(url, output_path=None, retries=3, timeout=30, skip_existing=True, show_progress=False, logger=None):
    # wget command 
    cmd = ['wget', url]

    # optional arguments 
    if output_path:
        cmd.extend(['-O', output_path])
    if retries:
        cmd.extend(['--tries', str(retries)])
    if timeout:
        cmd.extend(['--timeout', str(timeout)])
    if skip_existing:
        cmd.append('--no-clobber') 
    if not show_progress:
        cmd.append('--quiet')

    # run wget command     
    try:
        result = subprocess.run(
            cmd,
            text=True,
            capture_output=True,
            check=True
        )
        if logger:
            logger.info(result)

    except subprocess.CalledProcessError as e:
        if logger:
            logger.error(f'download failed with return code {e.returncode}')
            logger.error(e.stdout)

# --------------------------- index the hg19 genome using samtools --------------------------- #
'''
function to download files using wget  

Args:
    url (str): 
    logger (nonetype): can be set to a logger

Returns:
    dict: results to log - status and message
'''

def get_index_genome(fasta_path, logger=None):
    fasta_path = Path(fasta_path)
    fai_path = fasta_path.with_suffix('.fa.fai')

    if fai_path.exists():
        if logger:
            logger.info(f'skipping indexing: {fai_path.name} already exists')
        return

    try:
        subprocess.run(['samtools', 'faidx', str(fasta_path)], check=True)
        if logger:
            logger.info(f'indexed {fasta_path.name} with samtools faidx')
    except subprocess.CalledProcessError as e:
        if logger:
            logger.error(f'failed to index {fasta_path.name}: {e}')
        raise

# --------------------------- download each file --------------------------- #
'''
function to download the files into the data folder  

Args:
    url (str): URL of the file to download
    data_dir (str): directory to save the downloaded file data into 
    logger (nonetype): can be set to a logger

Returns:
    each of the unzipped data files from the feature_urls dict 
'''

def download_features(urls, data_dir, logger=None):
    # make directory to store data 
    data_dir.mkdir(parents=True, exist_ok=True)
    # create empty dict to store each of the files 
    data_files = {}

    # for each of the urls, get the file name and file path 
    for name, url in urls.items():
        gz_filename = os.path.basename(url)
        gz_filepath = data_dir / gz_filename
        txt_filepath = gz_filepath.with_suffix('')

        if txt_filepath.exists():
            if logger:
                logger.info(f'skipping {gz_filename}: already decompressed')
            data_files[name] = str(txt_filepath)
            continue 

        # download using wget download function 
        wget_download(url, output_path=str(gz_filepath), logger=logger)

        # decompress if .gz
        if gz_filepath.suffix == '.gz':
            try:
                subprocess.run(['gunzip', '-f', str(gz_filepath)], check=True)
                if logger:
                    logger.info(f'decompressed {gz_filename}')
            except subprocess.CalledProcessError as e:
                if logger:
                    logger.error(f'Failed to decompress {gz_filename}: {e}')

        if txt_filepath.suffix == '.fa':
            get_index_genome(txt_filepath, logger=logger)

        if gz_filepath.suffix == '.bigWig':
            bedgraph_path = gz_filepath.with_suffix('.bed')
            bigwig_to_bedgraph(gz_filepath, bedgraph_path, logger=logger)
            
        # store the name and file path in the dict 
        data_files[name] = str(txt_filepath)

    return data_files

# --------------------------- function to check if a site is in a feature --------------------------- #
'''
function to check if an integration site from a provided reference file is in a genomic feature, or the distance to that feature if it is not   

Args:
    row: row from a DataFrame containing integration site data containing the chromosome identifier and location 
    reference_df: dataframe of genomic features containing the chromosome identifier, start, and stop locations
    window (int): window in bp around the integration site (default: 0)

Returns:
    if the site is in a feature and the distance to the nearest feature 
    in feature: (1, 0)
    not in feature: (0, min(distance))
'''

def check_feature_and_distance(row, reference_df, window=0):
    # check if the chromosome matches between integration data and feature data 
    chr_matches = reference_df[reference_df['Chromosome'] == row['Chromosome']]
    loc = row['Location']
    
    # if it does not match the chromosome then return None 
    if chr_matches.empty:
        return (0, None)
    
    # mark the location of the window 
    window_start = loc - window
    window_end = loc + window
    
    # mark start and end points 
    start = chr_matches['Start'].astype(int)
    end = chr_matches['End'].astype(int)
    
    # define the bounds of the region as between start and end 
    in_region = ((end >= window_start) & (start <= window_end))

    # if it is in the region return 1 and that the distance is 0 
    if in_region.any():
        return (1, 0)
    
    # if the location is not in the region then calculate distance to the closest region 
    distances = []
    # loop over start and end 
    for s, e in zip(start, end):
        if loc < s:
            distances.append(s - loc)
        elif loc > e:
            distances.append(loc - e)

    # make sure the distance value is returned as an integer 
    dist_val = int(min(distances)) if distances else None

    # if the above conditions are false then return 0 for not in the feature 
    # and return the shortest distance 
    return (0, dist_val)

# --------------------------- clean data from each of the UCSC Table Browser files --------------------------- #
'''
function to clean data from the UCSC Table Browser files for model use 

Args:
    data_files (str): path to the downloaded data from the USCS Table Browser 

Returns:
    a dict of the dataframe name and the content in it  
'''

def load_feature_data(data_files):
    # create an empty dict to store each dataframe 
    feature_dfs = {}

    # make sure that the hg19 genome is excluded 
    excluded_keys = {'hg19'}

    # using the name of the dataframe and the file path, get the columns we want to use 
    for name, path in data_files.items():
        # skip genome file 
        if name in excluded_keys:
            continue 

        df = pd.read_csv(path, sep='\t', header=None, usecols=[1, 2, 3], names=['Chromosome', 'Start', 'End'])

        # drop na values 
        df.dropna(subset=['Start', 'End'], inplace=True)

        # convert to integer 
        df[['Start', 'End']] = df[['Start', 'End']].astype(int)

        # add to dict 
        feature_dfs[name] = df

    # return the dict
    return feature_dfs

# --------------------------- clean data from uploaded tsv files --------------------------- #
'''
function to clean Start and End column data from the oncogene and fragile site tsvs   

Args:
    df: path to the dataframe  
    start_col: start column  
    end_col: end column 

Returns:
    the cleaned tsv to be used in annotating data    
'''

def clean_tsv_start_end(df, start_col='Start', end_col='End'):

    # get the numeric values for the start and the end 
    df[[start_col, end_col]] = df[[start_col, end_col]].apply(pd.to_numeric, errors='coerce')
    
    # drop/fill na values
    df.dropna(subset=[start_col, end_col], inplace=True)
    
    # convert the start and stop vaues to integers
    df[[start_col, end_col]] = df[[start_col, end_col]].astype(int)
    
    return df


# --------------------------- get the feature and distance and add it to the integration data --------------------------- #
'''
function to get the annotations for the ML model to use  

Args:
    integration_data: path to the downloaded data from the USCS Table Browswe 
    feature_dfs: each of the dataframes containing features 
    extra_features: any additional features (ie. oncogenes, as this can't be downloaded from the UCSC Table Browser)
    threshold: the window to be used 
    logger (nonetype): can be set to a logger 

Returns:
    the final dataframe with annotations for the model to be trained on, without NA values   
'''
def annotate_integration_data(integration_data, feature_dfs, threshold, logger, extra_features=None):
    # if there are no extra features - no oncogenes to add 
    if extra_features is None:
        extra_features = {}
    # combine all features into one dataframe 
    all_features = {**extra_features, **feature_dfs}

    # for each feature and the corresponding dataframe, add in that feature and the distance columns 
    # each row of integration_data is automatically passed by .apply()
    for feature_name, df in all_features.items():
        cols = [feature_name, f'{feature_name}Distance']
        integration_data[cols] = integration_data.apply(
            lambda row: pd.Series(check_feature_and_distance(row, df, threshold)), axis=1
        )
        if logger:
            logger.info(f'{feature_name} sites processed')
            
    return integration_data.dropna()

# --------------------------- GC content --------------------------- #
'''
function to get the GC content for a given windown around a site  

Args:
    fasta: path to fasta file 
    chrom: chromosome number 
    pos: location 
    window (int): number of total base pairs to use for the window  

Returns:
    the final dataframe with annotations for the model to be trained on, without NA values   
'''

def get_sequence_gc_content(fasta, chrom, pos, window=100):
    # get the window for calculating GC content 
    half_win = window // 2

    # use a 0 based start and exclusive end 
    start = max(0, pos - half_win)  
    end = pos + half_win          

    seq = fasta.fetch(chrom, start, end).upper()
    if not seq or len(seq) != window:
        return None 
    
    # return a float between 0 and 1
    gc = round(gc_fraction(seq), 4)
    return seq, gc 

# --------------------------- get weight of QC metrics --------------------------- #
'''
function to add in a weighted QC column based on the proportion of the max value

Args:
    row: use with df.apply()
    max_reads (int): maximum number of supporting reads  
    max_depth (int): maximum depth  
    max_match (int): maximum number of matching sequences   
    w_*: weight for each metric to compute 

Returns:
    weight of the QC metrics     
'''

# Define QC weight using proportions of max
def get_qc_weight(row, median_reads, median_depth, median_match):
    weight = 0
    if row['SupportingReadsNorm'] > median_reads:
        weight += 1
    if row['SiteDepthNorm'] > median_depth:         
        weight += 1
    if row['MatchingSequencesNorm'] > median_match: 
        weight += 1
    return weight