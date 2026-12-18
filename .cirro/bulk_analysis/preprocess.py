#!/usr/bin/env python3

from cirro.helpers.preprocess_dataset import PreprocessDataset
import pandas as pd

# 1. Get parameters from cirro pipeline call
ds = PreprocessDataset.from_running()
ds.logger.info("List of starting params")
ds.logger.info(ds.params)

ds.logger.info('checking ds.files')
files = ds.files
ds.logger.info(files.head())
ds.logger.info(files.columns)

# 2. Add samplesheet parameter and set equal to ds.samplesheet
ds.logger.info("Checking samplesheet parameter")
ds.logger.info(ds.samplesheet)
samplesheet = ds.samplesheet

# Replace local links with s3 paths, matched BY SAMPLE NAME.
# ds.files is not in samplesheet order (and may have a different length), so a
# positional `samplesheet['file'] = files['file']` assigns the wrong file to
# samples and leaves NaN (-> empty `file` -> "Argument of file() cannot be empty"
# in INPUT_CHECK) for any row past the end of ds.files.
file_map = files[['sample', 'file']].drop_duplicates()
dup = file_map[file_map['sample'].duplicated(keep=False)]
if not dup.empty:
    raise ValueError(f"Multiple files registered for the same sample in ds.files:\n{dup.to_string()}")

samplesheet = samplesheet.drop(columns=['file'], errors='ignore')
cols = list(samplesheet.columns)
samplesheet = samplesheet.merge(file_map, on='sample', how='left')
samplesheet = samplesheet[['sample', 'file'] + [c for c in cols if c != 'sample']]

missing = samplesheet.loc[samplesheet['file'].isna() | (samplesheet['file'].astype(str).str.strip() == ''), 'sample'].tolist()
if missing:
    raise ValueError(
        f"{len(missing)} samplesheet sample(s) have no matching file in ds.files "
        f"({len(files)} files indexed for {len(samplesheet)} samples): {missing}"
    )
extra = sorted(set(file_map['sample']) - set(samplesheet['sample']))
if extra:
    ds.logger.warning(f"{len(extra)} file(s) in ds.files have no samplesheet row and will be ignored: {extra}")

samplesheet.to_csv('samplesheet.csv', index=None)
ds.add_param("samplesheet", "samplesheet.csv")

ds.logger.info(ds.params)
