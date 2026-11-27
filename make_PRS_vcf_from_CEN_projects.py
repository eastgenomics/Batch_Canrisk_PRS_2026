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


