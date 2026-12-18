# @author: Vivek Bhardwaj (@vivekbhr)
# @desc: Snakemake workflow for creating pseudo-bulk coverage bigwigs from bam files and a tsv file with cell->group information
# @desc: use conda-env "chicflow"
# Usage: snakemake --use-conda --profile /hpc/uu_bhardwaj/group/vbhardwaj/programs/scChICflow/profiles/cluster -j 20 \
# -s pseudoBulk_coverage.Snakefile --cores 20 --jobs 4 --config [config params]
## needs: deeptools, samtools, r-histonehmm
# groups tsv (config['groups']): ONE three-column, tab-separated file for all samples
# A header line (sample  barcode  group) is allowed.
import csv
import os
import glob
import sys
from collections import defaultdict

infolder = config['bamfolder']
groups_tsv = config['groups']
outfolder = config['outfolder']
bctag = config['barcodetag']
genome_idx=config['genomeidx']#'/hpc/uu_bhardwaj/references/mm39_gencode35/genome_fasta/genome.fa.fai'

if 'deeptoolsArgs' in config.keys():
    deeptoolsArgs = config['deeptoolsArgs']
else:
    deeptoolsArgs = ""

## samples = basenames of the input BAM files
if 'samples' in config and config['samples']:
    samples = config['samples']
    if isinstance(samples, str):
        samples = samples.split()
else:
    samples = sorted(os.path.basename(f)[:-len('.bam')]
                     for f in glob.glob(os.path.join(infolder, '*.bam')))
if not samples:
    sys.exit("No samples given and no BAM files found in {}".format(infolder))


def parse_groups(tsv, samples):
    """Read the combined sample/barcode/group tsv -> {sample: {group: [barcodes]}}"""
    sample_groups = defaultdict(lambda: defaultdict(list))
    unmatched = defaultdict(int)
    with open(tsv) as fh:
        for i, row in enumerate(csv.reader(fh, delimiter='\t')):
            row = [x.strip() for x in row]
            if len(row) < 3 or not row[0]:
                continue
            if i == 0 and [x.lower() for x in row[:3]] == ['sample', 'barcode', 'group']:
                continue  # header
            s, bc, g = row[:3]
            if s not in samples:
                unmatched[s] += 1
                continue
            sample_groups[s][g].append(bc)
    if unmatched:
        print("WARNING: rows with samples that have no BAM in the bam folder were skipped: {}"
              .format(", ".join("{} ({} rows)".format(k, v) for k, v in unmatched.items())),
              file=sys.stderr)
    return sample_groups

# histoneHMM formatting
def format_HMM_output(infile,outfile):
    f=open(infile)
    header=''
    body=[]
    for idx, line in enumerate(f):
        if idx==0:
            header=line
        if idx>0:
            cols = line.split("\t")
            cols1_3=cols[1:3]
            cols1_3_new=['{0:n}'.format(int(float(x))) for x in cols1_3]
            cols_new=cols
            cols_new[1:3]=cols1_3_new
            j='\t'.join(cols)
            body.append(j)
    f.close()
    with open(outfile, 'w') as f:
        f.write("%s" % header)
    with open(outfile, 'a') as f:
        for item in body:
            f.write("%s" % item)


sample_groups = parse_groups(groups_tsv, samples)
missing = [s for s in samples if s not in sample_groups]
if missing:
    print("WARNING: no cells assigned to samples: {} (skipped)".format(", ".join(missing)),
          file=sys.stderr)
samples = [s for s in samples if s in sample_groups]
groups = sorted(set(g for s in samples for g in sample_groups[s]))
# samples that actually contain cells of a given group
group_samples = {g: [s for s in samples if g in sample_groups[s]] for g in groups}

#print("samples:", samples)
#print("groups:", groups)

rule all:
    input:
        fileList = [
        expand(os.path.join(outfolder, "bam", "{group}.bam"), group = groups),
        expand(os.path.join(outfolder, "bam", "{group}.bam.bai"), group = groups),
        expand(os.path.join(outfolder, "bigwig", "{group}.bw"), group = groups),
        expand(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-regions.gff.gz"), group = groups)
        ]

## write the per-sample barcode -> group file expected by splitbam
rule barcodeFile:
    input: groups_tsv
    output: "barcodes/{sample}/{group}.txt"
    run:
        with open(output[0], 'w') as out:
            for bc in sample_groups[wildcards.sample][wildcards.group]:
                out.write(bc + "\n")

## extract the reads of one group from one sample: keep reads whose barcode tag is in the list
rule splitBAM:
    input:
        bam = os.path.join(infolder, "{sample}.bam"),
        barcodes = "barcodes/{sample}/{group}.txt"
    output: temp("groups_split/{sample}/{group}.bam")
    params:
        bctag = bctag
    threads: 4
    shell:
        "samtools view -b -@ {threads} -D {params.bctag}:{input.barcodes} -o {output} {input.bam}"

## optionally: index + bigwig per sample and group (not in rule all; request e.g.
## groups_split/<sample>/<group>.bw on the command line)
rule index:
    input: "groups_split/{sample}/{group}.bam"
    output: temp("groups_split/{sample}/{group}.bam.bai")
    threads: 1
    shell:
        "samtools index {input}"

rule bamcov:
    input:
        bam = "groups_split/{sample}/{group}.bam",
        bai = "groups_split/{sample}/{group}.bam.bai"
    output: "groups_split/{sample}/{group}.bw"
    params:
        args = deeptoolsArgs
    threads: 20
    shell:
        "bamCoverage -p {threads} --skipNAs "
        "{params.args} -b {input.bam} -o {output}"

## merge bams across samples (only samples that contain the group)
rule mergeBam:
    input:
        lambda wc: expand("groups_split/{sample}/{group}.bam",
                          sample = group_samples[wc.group], group = wc.group)
    output: os.path.join(outfolder, "bam", "{group}.bam")
    threads: 10
    shell:
        "samtools merge -f -@ {threads} {output} {input}"

rule idx_mergeBam:
    input: os.path.join(outfolder, "bam", "{group}.bam")
    output: os.path.join(outfolder, "bam", "{group}.bam.bai")
    threads: 1
    shell:
        "samtools index {input}"

rule bamcov_mergeBam:
    input:
        bam = os.path.join(outfolder, "bam",  "{group}.bam"),
        bai = os.path.join(outfolder, "bam", "{group}.bam.bai")
    output: os.path.join(outfolder, "bigwig", "{group}.bw")
    params:
        args = deeptoolsArgs
    threads: 20
    log: "logs/{group}_bamCoverage.log"
    shell:
        "bamCoverage -p {threads} --skipNAs "
        "{params.args} -b {input.bam} -o {output} > {log} 2>&1"


# -b 750 -P 0.1
rule histoneHMM:
    input:
        bam = os.path.join(outfolder, "bam", "{group}.bam"),
        bai = os.path.join(outfolder, "bam", "{group}.bam.bai")
    output:
        regions = temp(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-regions.gff")),
        post = temp(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-em-posterior.txt")),
        txt = temp(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM.txt"))
    params:
        prefix = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM"),
        genome_index = genome_idx,
        binsize = 750,
        pos_prob = 0.1
    resources:
        mem_mb = 20000
    shell: """
        RHOME=`R RHOME`
        $RHOME/library/histoneHMM/bin/histoneHMM_call_regions.R \
        -b {params.binsize} -c {params.genome_index} -o {params.prefix} -P {params.pos_prob} {input}
        """

rule format_HMM_output:
    input:
        post = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-em-posterior.txt"),
        txt = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM.txt")
    output:
        post = temp(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-em-posterior_formatted.txt")),
        txt = temp(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM_formatted.txt"))
    run:
        format_HMM_output(input.post,output.post)
        format_HMM_output(input.txt,output.txt)


### compress and index GFF result file from histoneHMM for usage with IGV ######
### compress txt result files to save space ####################################
rule histoneHMM_out_gz:
    input:
        gff = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-regions.gff"),
        post = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-em-posterior_formatted.txt"),
        txt = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM_formatted.txt")
    output:
        gff = os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-regions.gff.gz"),
        # touch output files as their modification date must more recent than
        # the modification date of the input files
        post = touch(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM-em-posterior.txt.gz")),
        txt = touch(os.path.join(outfolder, "histoneHMM", "{group}.histoneHMM.txt.gz"))
    threads: 2
    shell: """
        grep -v ^\"#\" {input.gff} | sort -k1,1 -k4,4n | bgzip > {output.gff}
        gzip {input.post}
        gzip {input.txt}
        """
