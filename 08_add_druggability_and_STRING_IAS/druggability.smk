configfile: 'config.yaml'


rule all:
    input:
        config['output_file']


rule add_druggability_and_STRING_IAS:
    input:
        eGene = config['input_eGene_file'],
        druggable_ref = config['druggable_file'],
        STRING_protein_info_ref = config['STRING_protein_info'],
        STRING_links_ref = config['STRING_links']
    output:
        config['output_file']
    log:
        config['output_file'] + ".log"
    params:
        STRING_links_chunksize = config.get('STRING_links_chunksize', 1000000)
    container:
        "docker://treeslab/toolbox:0.4.0"
    script:
        "scripts/add_druggability_and_STRING_IAS.py"
