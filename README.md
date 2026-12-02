# Batch_Canrisk_PRS_2026
This is a repository to hold the python script used to generate a really big batch of canrisk vcf files from CEN samples spanning form May 2023.


## Steps
1. List of all CEN projects to generate PRS files:
    - Make sure that if a sequencing run has both a _38_CEN and the _CEN project,
        pick the _CEN project.
2. For each project, get the list of all bam files.
    - This is to ensure that given the TULIP project, we can get the list of
        sample filenames that are part of a CEN sequencing run.
3. For each bam file, get a list of all fastq_files in 001_Staging_Area_52.
    - If the fastq file is not found, then mark is as not found.
4. For each fastq file, check if the fastq file is archived.

There are 3 scenarios that we need to consider before when running the Canrisk workflow given the sample:
1. The fastqs are live.
    - Run the canrisk workflow for each live fastq file.
    - Make a record of the list of files which we have run the workflow.
    - Make a record of the archived files that were left behind
2. The fastqs are in archival or archived.
    - With band 8 and 7 consent, run an unarchival request for each of these files
    - Once they are unarchived, run the canrisk workflow.
3. There are no fastqs given the bam file.
    - Run the bam to fastq workflow
    - Collect the list of fastqs per bam
    - Run the canrisk workflow

