rule do_eggnog:
    input:
        expand('outputs.eggnog/{species}.emapper.annotations', species=CORE_NAMES),

rule run_eggnog_mapper:
    input:
        "outputs.ccc/min10/{species}.ccc95.fa",
    output:
        'outputs.eggnog/{species}.emapper.annotations'
    threads: 16
    conda: "eggnog"
    shell: """
        emapper.py -i {input:q} --itype CDS --cpu {threads} -o outputs.eggnog/{wildcards.species:q}
    """
