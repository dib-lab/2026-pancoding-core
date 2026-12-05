rule do_mapping:
    input:
        'outputs.mapping/cds-min50-singleclust/all-dedup-95.fa',
        'outputs.mapping/rand100-cds3.min50.depth.csv',
        'outputs.mapping/highcov-cds3.min50.depth.csv',
        'outputs.mapping/cds-min50-singleclust/species_to_genes.csv',
        'outputs.mapping/cds-min10-singleclust/all-dedup-95.fa',
        'outputs.mapping/rand100-cds3.min10.depth.csv',
        'outputs.mapping/highcov-cds3.min10.depth.csv',
        'outputs.mapping/cds-min10-singleclust/species_to_genes.csv',

# build a collection of coding sequences for each species.
rule concat_cds:
    input:
        mag_lin_csv=MAG_LIN_CSV,
    params:
        mag_prodigal='outputs.cds3/prodigal/',
        gtdb_prodigal='~/scratch3/2026-gtdb-dl/prodigal',
        gtdb_lincsv=GTDB_LIN_CSV,
        outdir='outputs.mapping/cds',
    output:
        expand('outputs.mapping/cds/{species}.cds.fa.gz', species=CORE_NAMES),
        summary_csv='outputs.mapping/species-to-ffn-summary.csv'
    shell: """
        scripts/extract-species-cds-from-prodigal.py \
            --prodigal {params.mag_prodigal} {params.gtdb_prodigal} \
           --tax {input.mag_lin_csv} {params.gtdb_lincsv} \
           --species inputs.branchwater/names.list -o {params.outdir} \
           --csv={output.summary_csv}
    """

# deduplicate coding sequences at 100% identity.
rule dedup_ident_cds:
    input:
        'outputs.mapping/cds/{species}.cds.fa.gz'
    output:
        'outputs.mapping/cds-dedup-ident/{species}.cds.fa.gz',
    threads: 16
    shell: """
        cd-hit -c 1.0 -i {input:q} -o {output:q} -T {threads} -M 5000
    """

# make a manifest of the rand100 metagenomes.
rule rand_metags_mf_csv:
    input:
        expand(GRIST_RAND100 + "sigs/{m}.trim.sig.zip", m=RAND_METAG)
    output:
        "outputs.mapping/rand-metags.mf.csv",
    shell: """
        sourmash sig collect --abspath -F csv -o {output} {input}
    """

# remove hashes that are present in less than 50% of metagenomes.
rule screen_min50:
    input:
        sig='inputs.branchwater/queries/gtdb+mags.{s}.cds3.sig.zip',
        metags='outputs.mapping/rand-metags.mf.csv',
    output:
        'outputs.mapping/minsig/{s}.cds3.min50.sig.zip',
    shell: '''
        scripts/screen-sigs-x-metags.py {input.sig:q} {input.metags:q} \
            -m 50 -o {output:q} -k 21
    '''

# get all the sequences corresponding to the k-mers present in
# 50% of the rand collection of metagenomes: cds3.min50.fa.
rule kmers_min50_wc:
    input:
        sig='outputs.mapping/minsig/{s}.cds3.min50.sig.zip',
        seqs='outputs.mapping/cds-dedup-ident/{s}.cds.fa.gz',
    output:
        fa=touch('outputs.mapping/cds-min50/{s}.cds3.min50.fa'),
    shell: """
        sourmash sig kmers --sig {input.sig:q} --sequences {input.seqs:q} \
            --save-sequences {output.fa:q} -k 21 || true
    """

# combine all of the cds-min50 into a single file
rule combine_minsig:
    input:
        expand('outputs.mapping/cds-min50/{s}.cds3.min50.fa',
               s=CORE_NAMES),
    output:
        'outputs.mapping/cds-min50/all.fa',
    shell: """
        cat {input:q} > {output:q}
    """

# cluster all the cds3-min50 sequences at 95% ANI => deduplicate for mapping.
rule cluster_all_minsig:
    input:
        'outputs.mapping/cds-min50/all.fa',
    output:
        fa='outputs.mapping/cds-min50-singleclust/all-dedup-95.fa',
        clstr='outputs.mapping/cds-min50-singleclust/all-dedup-95.fa.clstr',
    threads: 16
    shell: """
        cd-hit -c 0.95 -i {input:q} -o {output.fa:q} -T {threads} -M 5000
    """

# map trimmed reads from rand100 metagenomes to cds3 min50 dedup.
rule map_index_rand_cds3_min:
    input:
        fa='outputs.mapping/cds-min{min}-singleclust/all-dedup-95.fa',
        metag=GRIST_RAND100 + "trim/{m}.trim.fq.gz",
    output:
        bam='outputs.mapping/bams.cds3.min{min}.rand/{m}.x.all-dedup-95.bam',
        bai='outputs.mapping/bams.cds3.min{min}.rand/{m}.x.all-dedup-95.bam.bai',
    threads: 8
    shell: """
        minimap2 -ax sr -t {threads} {input.fa:q} {input.metag:q} | samtools view -b -F 4 - | samtools sort - > {output.bam:q}
        samtools index {output.bam:q}
    """

# calculate coverage txt files for all min50 dedup mappings.
rule map_rand_cds3_min_depth:
    input:
        bam='outputs.mapping/bams.cds3.min{min}.rand/{m}.x.all-dedup-95.bam',
        bai='outputs.mapping/bams.cds3.min{min}.rand/{m}.x.all-dedup-95.bam.bai',
        fa='outputs.mapping/cds-min{min}-singleclust/all-dedup-95.fa',
    output:
        'outputs.mapping/bams.cds3.min{min}.rand/{m}.x.all-dedup-95.depth.txt',
    threads: 8
    shell: """
        samtools depth -aa {input.bam:q} {input.fa:q} > {output:q}
    """

# summarize rand100 depth files to CSV.
rule summarize_rand_cds3_min50_depth:
    input:
        expand('outputs.mapping/bams.cds3.min50.rand/{m}.x.all-dedup-95.depth.txt',
               m=RAND_METAG)
    output:
        'outputs.mapping/rand100-cds3.min50.depth.csv'
    shell: """
        scripts/summarize-mapping-depth-to-csv.py {input} -o {output}
    """
        

# remove hashes that are present in less than 10% of metagenomes.
rule screen_min10:
    input:
        sig='inputs.branchwater/queries/gtdb+mags.{s}.cds3.sig.zip',
        metags='outputs.mapping/rand-metags.mf.csv',
    output:
        'outputs.mapping/minsig/{s}.cds3.min10.sig.zip',
    shell: '''
        scripts/screen-sigs-x-metags.py {input.sig:q} {input.metags:q} \
            -m 10 -o {output:q} -k 21
    '''

# get all the sequences corresponding to the k-mers present in
# 10% of the rand collection of metagenomes: cds3.min10.fa.
rule kmers_min10_wc:
    input:
        sig='outputs.mapping/minsig/{s}.cds3.min10.sig.zip',
        seqs='outputs.mapping/cds-dedup-ident/{s}.cds.fa.gz',
    output:
        fa=touch('outputs.mapping/cds-min10/{s}.cds3.min10.fa'),
    shell: """
        sourmash sig kmers --sig {input.sig:q} --sequences {input.seqs:q} \
            --save-sequences {output.fa:q} -k 21 || true
    """

# combine all of the cds-min10 into a single file
rule combine_minsig10:
    input:
        expand('outputs.mapping/cds-min10/{s}.cds3.min10.fa',
               s=CORE_NAMES),
    output:
        'outputs.mapping/cds-min10/all.fa',
    shell: """
        cat {input:q} > {output:q}
    """

# cluster all the cds3-min10 sequences at 95% ANI => deduplicate for mapping.
rule cluster_all_min10:
    input:
        'outputs.mapping/cds-min10/all.fa',
    output:
        fa='outputs.mapping/cds-min10-singleclust/all-dedup-95.fa',
        clstr='outputs.mapping/cds-min10-singleclust/all-dedup-95.fa.clstr',
    threads: 16
    shell: """
        cd-hit -c 0.95 -i {input:q} -o {output.fa:q} -T {threads} -M 20000
    """

# summarize rand100 depth files to CSV.
rule summarize_rand_cds3_min10_depth:
    input:
        expand('outputs.mapping/bams.cds3.min10.rand/{m}.x.all-dedup-95.depth.txt',
               m=RAND_METAG)
    output:
        'outputs.mapping/rand100-cds3.min10.depth.csv'
    shell: """
        scripts/summarize-mapping-depth-to-csv.py {input} -o {output}
    """
        

# calculate coverage against an independent/non-overlapping set
# of metagenomes (vs the rand100 set)
rule map_index_highcov_cds:
    input:
        metag=GRIST_HIGHCOV + "trim/{m}.trim.fq.gz",
        fa='outputs.mapping/cds-min{min}-singleclust/all-dedup-95.fa',
    output:
        bam='outputs.mapping/bams.cds3.min{min}.highcov/{m}.x.all-dedup-95.bam',
        bai='outputs.mapping/bams.cds3.min{min}.highcov/{m}.x.all-dedup-95.bam.bai',
    threads: 8
    shell: """
        minimap2 -ax sr -t {threads} {input.fa:q} {input.metag:q} | samtools view -b -F 4 - | samtools sort - > {output.bam:q}
        samtools index {output.bam:q}
    """

# convert highcov mapping BAMs -> depth files
rule map_highcov_cds3_min_depth:
    input:
        fa='outputs.mapping/cds-min{min}-singleclust/all-dedup-95.fa',
        bam='outputs.mapping/bams.cds3.min{min}.highcov/{m}.x.all-dedup-95.bam',
        bai='outputs.mapping/bams.cds3.min{min}.highcov/{m}.x.all-dedup-95.bam.bai',
    output:
        'outputs.mapping/bams.cds3.min{min}.highcov/{m}.x.all-dedup-95.depth.txt',
    threads: 8
    shell: """
        samtools depth -aa {input.bam:q} {input.fa:q} > {output:q}
    """

# summarize all the highcov mapping depth files -> CSV
rule summarize_highcov_cds3_mindepth:
    input:
        expand('outputs.mapping/bams.cds3.min{{min}}.highcov/{m}.x.all-dedup-95.depth.txt',
               m=HIGHCOV_METAG)
    output:
        'outputs.mapping/highcov-cds3.min{min}.depth.csv'
    shell: """
        scripts/summarize-mapping-depth-to-csv.py {input} -o {output}
    """

# calculate the mapping of cds3-min50-singleclust sequences to
# species.
rule demux_cds_sequences_by_species:
    input:
        dedup='outputs.mapping/cds-min{min}-singleclust/all-dedup-95.fa',
        species_fa= expand('outputs.mapping/cds-min{{min}}/{s}.cds3.min{{min}}.fa', s=CORE_NAMES),
    output:
        'outputs.mapping/cds-min{min}-singleclust/species_to_genes.csv',
    shell: """
        scripts/demux-cds-sequences-by-species.py {input.dedup:q} --species {input.species_fa:q} -o {output}
    """

