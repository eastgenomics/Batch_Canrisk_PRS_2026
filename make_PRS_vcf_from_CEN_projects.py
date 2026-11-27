import dxpy
import pandas as pd
from datetime import datetime, timezone


# Get the list of all CEN projects to generate PRS files
# Testing from May_2023,
projects = list(dxpy.find_projects(
    name="002_*_CEN",
    name_mode="glob",
    describe=True,
    created_before="2026-11-01",
    created_after="2023-05-01"
))

# Create a dataframe with the name, project-id, date created as columns.
rows = []
for project in projects:
    info = project['describe']
    rows.append({
        "name": info["name"],
        "id": info['id'],
        "created_date": datetime.fromtimestamp(
            info["created"]/ 1000, tz=timezone.utc).date()
    })

# creating a dataframe of projects
df = pd.DataFrame.from_records(
    rows,
    columns=["name", "id", "created_date"]
)

# Sort columns by name, making it easier to split _38_CEN from _CEN.
df.sort_values(by="name", inplace=True)
# Extract pattern unique CEN run names, ignoring the _38_CEN or _CEN suffixes.
df['run_name'] = df['name'].str.extract(
    r'(002_\d{6}_A\d{5}_\d{4}_[A-Z0-9]{10})'
)
# Filter out the _38_CEN projects if the _CEN project exists.
df_unique = df.drop_duplicates(subset='run_name', keep='first')
# Sort rows on reverse alphabetical order
df_unique.sort_values(by="name", inplace=True, ascending=False)

# Save dataframe
df_unique.to_csv("CEN_project_list.csv", index=False)


# For each project, get the list of all bam files.
rows = []
for project in df_unique.to_dict("records"):
    bam_files = dxpy.find_data_objects(
        classname='file',
        name='*.bam',
        name_mode='glob',
        project=project['id'],
        describe=True
        )

    for bam_file in bam_files:
        info = bam_file['describe']
        rows.append({
            "project_name": project['name'],
            "project_id": project['id'],
            "bam_file_name": info["name"],
            "bam_file_id": info['id'],
        })

bam_df = pd.DataFrame.from_records(
    rows,
    columns=["project_name", "project_id", "bam_file_name", "bam_file_id"]
)

# create a new col with the sample name (i.e. no _markdup.bam suffix)
bam_df['sample_name'] = bam_df['bam_file_name'].str.replace(
    r'_markdup\.bam$', '', regex=True
    )

# Save bam_df content
bam_df.to_csv("bam_df.csv", index=False)


# For each bam file, get a list of all fastq_files in 001_Staging_Area_52.
# F(x) to find the fastq files in the staging area given sample name.
def find_fastq_files(
    samplename,
    project_id,
    latest_only: bool = False
    ):
    """
    Given the samplename and staging area project id,
    return with all fastq files.

    Args:
        samplename   (_str_):
            (e.g. 146011812-26287R0022-26TULIP124-9527-F-99347387)
        project_id   (_str_):
            Normally it is 001_Staging_Area_52
        latest_only (_bool_):
            If true, return only the latest 4 fastqs with
            unique suffix. Default=false

    Return:
        all_fastqs (pandas.DataFrame): table with at least 4 entries
        The following columns are are:
            - filename (_str_): filename in DNAnexus
            - file-id (_str_): DNAnexus file-id
            - status (_str_): (categorical) normally is 'live' or 'archived'
            - created_date (_str_): date in  format YYYY-MM-DD
            - suffix type (_str_): (categorical) should only be one of these 4:
                1. L001_R1_001.fastq.gz
                2. L002_R1_001.fastq.gz
                3. L001_R2_001.fastq.gz
                4. L002_R2_001.fastq.gz
    """
    fastq_files = dxpy.find_data_objects(
        classname='file',
        name=f'{samplename}*.fastq.gz',
        name_mode='glob',
        project=project_id,
        describe=True
    )

    fastq_rows = []
    for fastq_file in fastq_files:
        fastq_info = fastq_file['describe']
        fastq_rows.append({
            "filename": fastq_info['name'],
            "file-id": fastq_info['id'],
            "status": fastq_info['archivalState'],
            "created_date": datetime.fromtimestamp(
                fastq_info["created"]/ 1000, tz=timezone.utc).date()
        })

    fastq_file_df = pd.DataFrame.from_records(
        fastq_rows,
        columns=["filename", "file-id", "status", "created_date"]
    )

    fastq_file_df["suffix_type"] = fastq_file_df["filename"].str.extract(
        r"(L00[12]_R[12]_001\.fastq\.gz)$"
    )

    # ERRORS:
    # Raise an error if the fastq_file_df is empty
    if fastq_file_df.empty:
        raise ValueError(
            f"No fastq files found for sample {samplename}"
            )

    # Raise an error the suffix pattern is not found for the given sample
    if fastq_file_df["suffix_type"].isna().any():
        raise ValueError(
            f"Fastq files for {samplename} found without expected suffix pattern"
            )

    # If latest_only variable is set to True
    if latest_only:
        target_suffixes = {
            "L001_R1_001.fastq.gz",
            "L002_R1_001.fastq.gz",
            "L001_R2_001.fastq.gz",
            "L002_R2_001.fastq.gz"
            }
        df_filtered = fastq_file_df[fastq_file_df["suffix_type"].isin(
            target_suffixes
            )]
        df_filtered["_dt"] = pd.to_datetime(
            df_filtered["created_date"],
            format="%Y-%m-%d")

        # Find dates that contain all 4 required suffixes
        suffix_sets_by_date = df_filtered.groupby("_dt")["suffix_type"].apply(set)
        complete_dates = suffix_sets_by_date[
            suffix_sets_by_date.map(target_suffixes.issubset)
        ].index

        latest_complete_date = complete_dates.max()

        result = (
            df_filtered[df_filtered["_dt"] == latest_complete_date]
            .sort_values("suffix_type")
            .drop_duplicates(subset=["suffix_type"], keep="last")
            .drop(columns=['_dt'])
            )

        return result

    return fastq_file_df

# Make a table or database with all of the possible fastqs
columns = [
    "project_name",
    "project_id",
    "bam_file_name",
    "bam_file_id",
    "sample_name",
    "filename",
    "file-id",
    "status",
    "created_date",
    "suffix_type",
    ]

all_fastq_df = pd.DataFrame([], columns=columns)

# Run the for loop to compile all of the fastqs
for bam in bam_df.to_dict("records"):
    try:
        fastq_df = find_fastq_files(
            samplename=bam["sample_name"],
            project_id='project-FpVG0G84X7kzq58g19vF1YJQ',
            latest_only=True
        )
    except Exception:
        continue

    fastq_df["project_name"] = bam["project_name"]
    fastq_df["project_id"] = bam["project_id"]
    fastq_df["bam_file_name"] = bam["bam_file_name"]
    fastq_df["bam_file_id"] = bam["bam_file_id"]

    all_fastq_df = pd.concat(
        [all_fastq_df, fastq_df],
        join="inner",
        ignore_index=True
        )

# There were some duplicate Bam files therefore these were
# dropped by removing fastq filename duplicates.
all_fastq_df = all_fastq_df.drop_duplicates(subset=["filename"])

all_fastq_df.to_csv("all_fastq_df.csv", index=False)
