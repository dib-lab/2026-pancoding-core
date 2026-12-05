rule do_intersections:
    input:
        expand('outputs.isect/{s}.isect.abund.csv', s=CORE_NAMES),
        expand('outputs.isect/titration/{m}.titrate.csv', m=RAND_METAG),
        expand('outputs.isect/peaks/{s}.peaks.sig.zip', s=CORE_NAMES),
        expand('outputs.isect/gtdb/{s}.isect.abund.csv', s=CORE_NAMES),
        expand('outputs.isect/gtdb/titration/{m}.titrate.csv', m=RAND_METAG),
        expand('outputs.isect/gtdb/peaks/{s}.peaks.sig.zip', s=CORE_NAMES),

rule intersection_explosion:
    input:
        queries=expand('inputs.branchwater/queries/gtdb+mags.{s}.cds3.sig.zip',
                       s=CORE_NAMES),
        metag='3216-sigs.txt',
    output:
        directory('outputs.isect/3216_isect.d')
    shell: """
        scripts/extract-intersection-sigs.py --query {input.queries:q} \
             --metagenomes {input.metag} --output-dir {output}
    """

rule intersection_explosion_gtdb_only:
    input:
        queries=expand('inputs.branchwater/queries/gtdb.{s}.cds3.sig.zip',
                       s=CORE_NAMES),
        metag='3216-sigs.txt',
    output:
        directory('outputs.isect/gtdb/3216_isect.d')
    shell: """
        scripts/extract-intersection-sigs.py --query {input.queries:q} \
             --metagenomes {input.metag} --output-dir {output}
    """

rule intersection_collect:
    input:
        'outputs.isect/3216_isect.d'
    output:
        expand('outputs.isect/3216_isect.collect.d/{s}.collected.sig.zip',
               s=CORE_NAMES)
    shell: """
        scripts/collect-intersection-sigs-by-species.py {input} \
             -o outputs.isect/3216_isect.collect.d/
    """

rule intersection_collect_gtdb_only:
    input:
        'outputs.isect/gtdb/3216_isect.d'
    output:
        expand('outputs.isect/gtdb/3216_isect.collect.d/{s}.collected.sig.zip',
               s=CORE_NAMES)
    shell: """
        scripts/collect-intersection-sigs-by-species.py {input} \
             -o outputs.isect/gtdb/3216_isect.collect.d/
    """

rule intersection_do_fits_for_abund:
    input:
        sigs='outputs.isect/3216_isect.collect.d/{s}.collected.sig.zip',
        srapq=BW_SRA_METADATA,
    output:
        abund='outputs.isect/{s}.isect.abund.csv',
        kmer='outputs.isect/{s}.kmer_stats.csv'
    shell: """
        scripts/isect-estimate-species-abundances.py {input.sigs:q} \
            --output-kmer-stats-csv {output.kmer:q} \
            --output-abund-estimates {output.abund:q} \
            --sra-metadata-parquet {input.srapq}
    """

rule titrate_csv_rand:
    input:
        queries=expand('inputs.branchwater/queries/gtdb+mags.{s}.cds3.sig.zip',
                       s=CORE_NAMES),
        metag='../2025-grist-annie/outputs.rand100/trim/{m}.trim.fq.gz',
    output:
        'outputs.isect/titration/{m}.titrate.csv'
    shell: """
        scripts/titrate-cds3-fits.py {input.metag:q} --queries {input.queries:q} \
           -o {output}
    """

rule extract_isect_peaks:
    input:
        'outputs.isect/3216_isect.collect.d/{s}.collected.sig.zip',
    output:
        sigs='outputs.isect/peaks/{s}.peaks.sig.zip',
        csv='outputs.isect/peaks/{s}.peaks.fit.csv',
    shell: """
        scripts/extract-gmm-peaks.py {input:q} -o {output.sigs:q} \
            --output-csv {output.csv:q}
    """
        
rule intersection_do_fits_for_abund_gtdb:
    input:
        sigs='outputs.isect/gtdb/3216_isect.collect.d/{s}.collected.sig.zip',
        srapq=BW_SRA_METADATA,
    output:
        abund='outputs.isect/gtdb/{s}.isect.abund.csv',
        kmer='outputs.isect/gtdb/{s}.kmer_stats.csv'
    shell: """
        scripts/isect-estimate-species-abundances.py {input.sigs:q} \
            --output-kmer-stats-csv {output.kmer:q} \
            --output-abund-estimates {output.abund:q} \
            --sra-metadata-parquet {input.srapq}
    """

rule titrate_csv_rand_gtdb:
    input:
        queries=expand('inputs.branchwater/queries/gtdb.{s}.cds3.sig.zip',
                       s=CORE_NAMES),
        metag='../2025-grist-annie/outputs.rand100/trim/{m}.trim.fq.gz',
    output:
        'outputs.isect/gtdb/titration/{m}.titrate.csv'
    shell: """
        scripts/titrate-cds3-fits.py {input.metag:q} --queries {input.queries:q} \
           -o {output}
    """

rule extract_isect_peaks_gtdb:
    input:
        'outputs.isect/gtdb/3216_isect.collect.d/{s}.collected.sig.zip',
    output:
        sigs='outputs.isect/gtdb/peaks/{s}.peaks.sig.zip',
        csv='outputs.isect/gtdb/peaks/{s}.peaks.fit.csv',
    shell: """
        scripts/extract-gmm-peaks.py {input:q} -o {output.sigs:q} \
            --output-csv {output.csv:q}
    """
