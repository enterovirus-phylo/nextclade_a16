# Set the parameters
REFERENCE_ACCESSION =   "U05876"
TAXON_ID =              31704
GENES =                 ["VP4", "VP2", "VP3", "VP1", "2A", "2B", "2C", "3A", "3B", "3C", "3D"]
ALLOWED_DIVERGENCE =    "1350" # TODO: lower this threshold to exclude outliers
MIN_DATE =              "1990-01-01"
MIN_LENGTH =            "6000" # is 6000 for whole genome build on Nextstrain
MAX_SEQS =              "1200" 
ROOTING =               "ancestral_sequence"  # mid_point, outgroup, reference, ancestral sequence
ID_FIELD=               "accession" # either accession or strain, used for meta-id-column in augur
RECOMBINANT_CLADES =    ["C","D","E","F"]  # clades treated as recombinant forms (RFs)

# Set the paths
SEQUENCES =             "data/sequences.fasta"
METADATA =              "data/metadata.tsv"

GFF_PATH =              "dataset/genome_annotation.gff3" 
PATHOGEN_JSON =         "dataset/pathogen.json"
README_PATH =           "dataset/README.md"
CHANGELOG_PATH =        "dataset/CHANGELOG.md"
REFERENCE_PATH =        "dataset/reference.fasta"

GENBANK_PATH =          "resources/reference.gbk"
AUSPICE_CONFIG =        "resources/auspice_config.json"
EXCLUDE =               "resources/exclude.txt"
CLADES =                "resources/clades.tsv"
ACCESSION_STRAIN =      "resources/accession_strain.tsv"
INCLUDE_EXAMPLES =      "resources/include_examples.txt"
COLORS =                "resources/colors.tsv"
COLORS_SCHEMES =        "resources/color_schemes.tsv"
INFERRED_ANCESTOR =     "resources/inferred-root.fasta"

# Testing resources
NON_TARGET_SEQUENCES =  "testing/non-EV-A_sequence.fasta"  # sequences from other species, used as negative controls
RELATED_SPECIES_FASTA = "testing/EV_A.fasta"                # other serotypes of the same species (skips NCBI fetch if present)
RIVM_CLADES =           "resources/subgenotypes_rivm.csv"  # RIVM clade/subgenogroup assignment used to label test fragments
NEXCLADE_TEST_PATH =    "test_out/nextclade"

# Test rule parameters (rule `test`) - species-specific, override per virus/species
VIRUS_ABBREV =           "CVA16"    # short abbreviation for the target virus, used in test sequence labels/filenames
SPECIES_TAXID =          "138948"    # NCBI taxon ID for the species the target virus belongs to (used to fetch other serotypes of the same species for recombination tests)
RELATED_SPECIES_LABEL =  "EV-A"      # optional: label for a closely related species to flag separately in the test QC breakdown (set to "" to disable)

# Fragment benchmark design (rules `test` / `test_clades`).
# lengths x (genes + whole genome) x replicates fragments are generated; the replicates
# give the per-cell confidence intervals, so keep the total within what can reasonably be
# pushed through the RIVM web tool in one batch (~200-300).
FRAGMENT_GENES =         ["VP1", "3D"]   # currently only genes annotated in the GFF3 are supported
FRAGMENT_LENGTHS =       [100, 150, 200, 300, 500, 700, 1000, 1500, 2500, 3000]
FRAGMENT_DIVERGENCE =    [0.01]          # divergence levels for mutated fragments

FETCH_SEQUENCES = True              # whether to fetch sequences from NCBI Virus via ingest workflow
STATIC_ANCESTRAL_INFERRENCE = True  # whether to use the static inferred ancestral sequence
INFERRENCE_RERUN = False            # whether to rerun the inference of the ancestral sequence worfkflow (inferred-root)

INFERRED_SEQ_PATH = "results/sequences_with_ancestral.fasta" if STATIC_ANCESTRAL_INFERRENCE else SEQUENCES
INFERRED_META_PATH = "results/metadata_with_ancestral.tsv" if STATIC_ANCESTRAL_INFERRENCE else "results/metadata.tsv"

include: "scripts/workflow_messages.snkm"
configfile: PATHOGEN_JSON

rule all:
    input:
        auspice = "results/auspice.json",
        data = "dataset.zip",
        seqs = "results/example_sequences.fasta",
        file = "results/virus_properties.json",
        json = "out-dataset/pathogen.json",
        **({"root": INFERRED_ANCESTOR} if STATIC_ANCESTRAL_INFERRENCE else {})

rule viz:
    input: "results/auspice.json"
    shell: "auspice view --datasetDir results"

rule serve:
    input: "out-dataset/pathogen.json","out-dataset/tree.json", "results/virus_properties.json"
    params: "out-dataset"
    shell: "serve --cors {params} -l 3000"

rule test_all:
    input:
        "test_out/all_test_sequences.fasta",
        "test_out/nextclade/nextclade.tsv",
        "test_out/clades/clade_assignment_summary.tsv",

if FETCH_SEQUENCES == True:
    rule fetch:
        input:
            dir = "ingest"
        output:
            sequences = SEQUENCES,
            metadata = METADATA
        threads: workflow.cores
        shell:
            """
            cd {input.dir} 
            snakemake --cores {threads} all
            cd ../
            """

rule curate:
    message:
        """
        Cleaning up metadata with augur curate
        """
    input:
        meta = METADATA,  # Path to input metadata file
    params:
        strain_id_field = ID_FIELD,
    output:
        metadata = "results/metadata.tsv",  # Final output file for publications metadata
    shell:
        """
        augur curate normalize-strings \
            --metadata {input.meta} \
            --id-column {params.strain_id_field} \
            --output-metadata {output.metadata}
        """

rule add_reference_to_include:
    """
    Create an include file for augur filter
    """
    input:
        "resources/include.txt",
    output:
        "results/include.txt",
    shell:
        """
        cat {input} >> {output}
        echo "{REFERENCE_ACCESSION}" >> {output}
        
        """
        #echo ancestral_sequence >> {output}

if STATIC_ANCESTRAL_INFERRENCE and INFERRENCE_RERUN:
    rule static_inferrence:
        message:
            """
            Running "inferred-root" snakefile for inference of the ancestral root. 
            This reference will be included in the Nextclade reference tree.
            WARNING: This will overwrite your {output.seq} & {output.meta} files!
            """
        input:
            dir = "inferred-root",
            dataset_path = "dataset",
            meta = rules.curate.output.metadata,
            seq = SEQUENCES,
            meta_ancestral = "resources/static_inferred_metadata.tsv",
            include = "results/include.txt"
        params:
            strain_id_field = ID_FIELD,
        output:
            inref = INFERRED_ANCESTOR,
            seq = INFERRED_SEQ_PATH,
            meta = INFERRED_META_PATH,
            ref_path = REFERENCE_PATH
        threads: workflow.cores
        shell:
            r"""
            set -euo pipefail

            echo "Cleaning previous results..."
            rm -rf {input.dir}/results/* {input.dir}/resources/inferred-root.fasta

            echo "Running inferred-root workflow..."
            cd {input.dir}
            snakemake --cores {threads} all_sub
            cd - > /dev/null

            echo "Combining sequences with ancestral root..."
            cat {input.seq} {output.inref} > {output.seq}

            echo "Merging metadata..."
            augur merge \
                --metadata metadata={input.meta} ancestral={input.meta_ancestral} \
                --metadata-id-columns {params.strain_id_field} \
                --output-metadata {output.meta}

            cp {output.inref} {output.ref_path}

            echo "Static ancestral inference completed successfully!"
            """

if STATIC_ANCESTRAL_INFERRENCE and not INFERRENCE_RERUN:
    rule add_ancestral:
        input:
            meta = rules.curate.output.metadata,
            seq = SEQUENCES,
            meta_ancestral = "resources/static_inferred_metadata.tsv",
            inref = INFERRED_ANCESTOR,
        output:
            seq = INFERRED_SEQ_PATH,
            meta = INFERRED_META_PATH,
        params:
            strain_id_field = "accession",
        shell:
            """
            echo "Combining sequences with ancestral root..."
            cat {input.seq} {input.inref} > {output.seq}

            echo "Merging metadata..."
            augur merge \
                --metadata metadata={input.meta} ancestral={input.meta_ancestral} \
                --metadata-id-columns {params.strain_id_field} \
                --output-metadata {output.meta}

            echo "Static ancestral sequence imported successfully!"
            """

rule index_sequences:
    message:
        """
        Creating an index of sequence composition for filtering
        """
    input:
        sequences = INFERRED_SEQ_PATH,
    output:
        sequence_index = "results/sequence_index.tsv"
    shell:
        """
        augur index \
            --sequences {input.sequences} \
            --output {output.sequence_index}
        """

rule filter:
    """
    Exclude sequences from before {MIN_DATE} and subsample to {MAX_SEQS} sequences.
    Only take sequences longer than {MIN_LENGTH}
    """
    input:
        sequences = INFERRED_SEQ_PATH,
        sequence_index = rules.index_sequences.output.sequence_index,
        metadata = INFERRED_META_PATH,
        include = rules.add_reference_to_include.output,
    output:
        filtered_sequences = "results/filtered_sequences_raw.fasta",
        filtered_metadata = "results/filtered_metadata_raw.tsv",
    params: 
        min_date="" if MIN_DATE == "" else "--min-date " + MIN_DATE,
        min_length="" if MIN_LENGTH == "" else "--min-length " + MIN_LENGTH,
        max_seqs = MAX_SEQS,
        categories = "country year", #TODO: add subsampling per category?
        strain_id_field = ID_FIELD,
    shell:
        """
        augur filter \
            --sequences {input.sequences} \
            --sequence-index {input.sequence_index} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            {params.min_length} \
            {params.min_date} \
            --include {input.include} \
            --group-by {params.categories} \
            --subsample-max-sequences {params.max_seqs} \
            --output-sequences {output.filtered_sequences} \
            --output-metadata {output.filtered_metadata}
        """
        #             --exclude-where full_authors="Xu,Q." \


rule align:
    message:
        """
        Aligning sequences to {input.reference} using Nextclade3.
        """
    input:
        sequences = rules.filter.output.filtered_sequences,
        reference = REFERENCE_PATH,
        annotation = GFF_PATH,
    output:
        alignment = "results/aligned.fasta",
        tsv = "results/nextclade.tsv",
    params:
        translation_template = lambda w: "results/translations/cds_{cds}.translation.fasta",
        penalty_gap_extend = config["alignmentParams"]["penaltyGapExtend"],
        penalty_gap_open = config["alignmentParams"]["penaltyGapOpen"],
        penalty_gap_open_in_frame = config["alignmentParams"]["penaltyGapOpenInFrame"],
        penalty_gap_open_out_of_frame = config["alignmentParams"]["penaltyGapOpenOutOfFrame"],
        kmer_length = config["alignmentParams"]["kmerLength"],
        kmer_distance = config["alignmentParams"]["kmerDistance"],
        min_match_length = config["alignmentParams"]["minMatchLength"],
        allowed_mismatches = config["alignmentParams"]["allowedMismatches"],
        min_length = config["alignmentParams"]["minLength"],
        gap_alignment_side = config["alignmentParams"]["gapAlignmentSide"],  
        min_seed_cover = config["alignmentParams"]["minSeedCover"],
    shell:
        """
        nextclade3 run \
        -j {threads} \
        {input.sequences} \
        --input-ref {input.reference} \
        --input-annotation {input.annotation} \
        --alignment-preset high-diversity \
        --penalty-gap-open {params.penalty_gap_open} \
        --penalty-gap-extend {params.penalty_gap_extend} \
        --penalty-gap-open-in-frame {params.penalty_gap_open_in_frame} \
        --penalty-gap-open-out-of-frame {params.penalty_gap_open_out_of_frame} \
        --gap-alignment-side {params.gap_alignment_side} \
        --kmer-length {params.kmer_length} \
        --kmer-distance {params.kmer_distance} \
        --min-match-length {params.min_match_length} \
        --allowed-mismatches {params.allowed_mismatches} \
        --min-seed-cover {params.min_seed_cover} \
        --min-length {params.min_length} \
        --max-alignment-attempts 5 \
        --include-reference true \
        --output-tsv {output.tsv} \
        --output-translations {params.translation_template} \
        --output-fasta {output.alignment} 
        """
        #         --penalty-mismatch 



rule get_outliers:
    """
    Automatically identify sequences with >{ALLOWED_DIVERGENCE} substitutions
    (likely to be sequencing errors or low quality/misannotated sequences) and put them in outliers.txt
    """
    input:
        nextclade = rules.align.output.tsv,
    output:
        outliers = "results/outliers.txt",
        tmp = "tmp/outliers.txt",
    params:
        allowed_divergence = lambda w: ALLOWED_DIVERGENCE,
    shell:
        """
        tsv-filter -H -v --is-numeric totalSubstitutions {input.nextclade} \
        > {output.tmp}
        tsv-filter -H \
            --is-numeric totalSubstitutions \
            --gt totalSubstitutions:{params.allowed_divergence} \
            {input.nextclade} \
        | tail -n +2 >> {output.tmp}
        cat {output.tmp} \
        | tsv-select -H -f seqName \
        | tail -n +2 > {output.outliers}
        """


rule exclude:
    """
    Rule to allow for manual and automatic exclusion of sequences
    without triggering a new subsampling that could
    surface new bad sequences resulting in an infinite loop
    """
    input:
        sequences = rules.align.output.alignment,
        sequence_index = rules.index_sequences.output.sequence_index,
        metadata = INFERRED_META_PATH,
        exclude = EXCLUDE,
        outliers = rules.get_outliers.output.outliers,
        example = INCLUDE_EXAMPLES,
        include = rules.add_reference_to_include.output,
    params:
        strain_id_field = ID_FIELD,
    output:
        filtered_sequences = "results/filtered_aligned.fasta",
        filtered_metadata = "results/filtered_metadata.tsv",
        strains = "results/tree_strains.txt",
    shell:
        """
        augur filter \
            --sequences {input.sequences} \
            --sequence-index {input.sequence_index} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --exclude {input.exclude} {input.outliers} {input.example} \
            --include {input.include} \
            --output-sequences {output.filtered_sequences} \
            --output-metadata tmp.o \
            --output-strains {output.strains}

        csvtk mutate2 -t \
          -n url \
          -e '"https://www.ncbi.nlm.nih.gov/nuccore/" + ${params.strain_id_field:q}' \
          tmp.o > {output.filtered_metadata:q}
          
        rm tmp.o          
        """


rule tree:
    message:
        """
        Creating a maximum likelihood tree
        """
    input:
        alignment = rules.exclude.output.filtered_sequences,
    output:
        tree = "results/tree_raw.nwk",
    threads: workflow.cores
    shell:
        """
        augur tree \
            --alignment {input.alignment} \
            --nthreads {threads}\
            --output {output.tree} \
        """

rule refine:
    input:
        tree = rules.tree.output.tree,
        alignment = rules.exclude.output.filtered_sequences,
    output:
        tree = "results/tree.nwk",
        node_data = "results/branch_lengths.json",
    shell:
        """
        augur refine \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --root {ROOTING} \
            --keep-polytomies \
            --divergence-unit mutations-per-site \
            --output-node-data {output.node_data} \
            --output-tree {output.tree}
        """


rule ancestral:
    input:
        tree=rules.refine.output.tree,
        alignment=rules.exclude.output.filtered_sequences,
        annotation=GENBANK_PATH,
        ref = REFERENCE_PATH,
    output:
        node_data="results/muts.json",
        ancestral_sequences="results/ancestral_sequences.fasta",
    params:
        translation_template=r"results/translations/cds_%GENE.translation.fasta",
        output_translation_template=r"results/translations/cds_%GENE.ancestral.fasta",
        genes=" ".join(GENES),
    shell:
        """
        augur ancestral \
            --tree {input.tree} \
            --alignment {input.alignment} \
            --annotation {input.annotation} \
            --genes {params.genes} \
            --translations {params.translation_template} \
            --output-node-data {output.node_data} \
            --root-sequence {input.ref} \
            --output-translations {params.output_translation_template}\
            --output-sequences {output.ancestral_sequences}
        """


rule clades:
    input:
        tree = rules.refine.output.tree,
        mutations = rules.ancestral.output.node_data,
        clades = CLADES
    output:
        json = "results/clades.json",
    shell:
        """
        augur clades --tree {input.tree} \
            --mutations {input.mutations} \
            --clades {input.clades} \
            --output-node-data {output.json}
        """

rule get_dates:
    """Create ordering for color assignment"""
    input:
        metadata = rules.exclude.output.filtered_metadata
    output:
        ordering = "results/color_ordering.tsv"
    run:
        import pandas as pd
        column = "date"
        meta = pd.read_csv(input.metadata, delimiter='\t')

        if column not in meta.columns:
            print(f"The column '{column}' does not exist in the file.")
            sys.exit(1)

        deflist = meta[column].dropna().tolist()
        # Store unique values (ordered)
        deflist = sorted(set(deflist))
        if "XXXX-XX-XX" in deflist:
            deflist.remove("XXXX-XX-XX")

        result_df = pd.DataFrame({
            'column': ['date'] * len(deflist),
            'value': deflist
        })

        result_df.to_csv(output.ordering, sep='\t', index=False, header=False)
        

rule colors:
    """Assign colors based on ordering"""
    input:
        ordering = rules.get_dates.output.ordering,
        color_schemes = COLORS_SCHEMES,
        colors = COLORS,
    output:
        colors = "results/colors_dates.tsv",
        final_colors = "results/final_colors.tsv"
    shell:
        """
        python3 scripts/assign-colors.py \
            --ordering {input.ordering} \
            --color-schemes {input.color_schemes} \
            --output {output.colors}

        echo -e '\ndate\tXXXX-XX-XX\t#a6acaf' >> {output.colors}

        cat {output.colors} {input.colors} >> {output.final_colors}
        """

rule export: 
    input:
        tree = rules.refine.output.tree,
        metadata = rules.exclude.output.filtered_metadata,
        mutations = rules.ancestral.output.node_data,
        branch_lengths = rules.refine.output.node_data,
        clades = rules.clades.output.json, # dummy_clades if not set yet
        auspice_config = AUSPICE_CONFIG,
        colors = rules.colors.output.final_colors,
    params:
        strain_id_field = ID_FIELD,
        fields = "region country date",
    output:
        auspice = "results/auspice.json",
    shell:
        """
        augur export v2 \
            --tree {input.tree} \
            --metadata {input.metadata} \
            --metadata-id-columns {params.strain_id_field} \
            --auspice-config {input.auspice_config} \
            --color-by-metadata {params.fields} \
            --colors {input.colors} \
            --include-root-sequence \
            --node-data {input.mutations} {input.branch_lengths} {input.clades} \
            --output {output.auspice}
        """

rule extract_clades_tsv:
    input:
        json = rules.clades.output.json,
    output:
        tsv = "results/clades_metadata.tsv"
    run:
        import json
        import csv

        with open(input.json) as f:
            data = json.load(f)

        nodes = data.get("nodes", {})

        with open(output.tsv, "w", newline="") as out_f:
            writer = csv.writer(out_f, delimiter="\t")
            writer.writerow(["accession", "clade"])

            for accession, values in nodes.items():
                clade = values.get("clade_membership", None)
                if clade:
                    writer.writerow([accession, clade])


rule subsample_example_sequences:
    input:
        all_sequences = INFERRED_SEQ_PATH,
        metadata = INFERRED_META_PATH,
        exclude = EXCLUDE,
        outliers = rules.get_outliers.output.outliers,
        incl_examples = INCLUDE_EXAMPLES,
        clades =  rules.extract_clades_tsv.output.tsv,
        tree_strains = "results/tree_strains.txt",  # strains in the tree
    output:
        example_sequences = "results/example_sequences.fasta",
        tmp = temp("tmp/metadata.tmp"),
    params:
        strain_id_field = ID_FIELD,
    shell:
        """
        augur merge \
            --metadata metadata={input.metadata} clades={input.clades} \
            --metadata-id-columns {params.strain_id_field} \
            --output-metadata {output.tmp}
        augur filter \
            --sequences {input.all_sequences} \
            --metadata {output.tmp} \
            --metadata-id-columns {params.strain_id_field} \
            --min-length 3000 \
            --include {input.incl_examples} \
            --exclude {input.exclude} {input.outliers} \
            --exclude-ambiguous-dates-by year \
            --exclude-where clade=A clade=B2 clade=D clade=E\
            --min-date 2015 --group-by clade \
            --subsample-max-sequences 25  \
            --probabilistic-sampling \
            --output-sequences {output.example_sequences}
        """
        # seqkit grep -v -f {input.tree_strains} {input.all_sequences} \
        # | seqkit sample -n 100 -s 41 > {output.example_sequences}

rule assemble_dataset:
    input:
        tree = rules.export.output.auspice,
        reference = REFERENCE_PATH,
        annotation = GFF_PATH,
        sequences = rules.subsample_example_sequences.output.example_sequences,
        pathogen = PATHOGEN_JSON,
        readme = README_PATH,
        changelog = CHANGELOG_PATH,
    params:
        pathogen = "out-dataset/pathogen.json",
    output:
        tree = "out-dataset/tree.json",
        reference = "out-dataset/reference.fasta",
        annotation = "out-dataset/genome_annotation.gff3",
        sequences = "out-dataset/sequences.fasta",
        readme = "out-dataset/README.md",
        changelog = "out-dataset/CHANGELOG.md",
        dataset_zip = "dataset.zip",
    shell:
        """
        cp {input.tree} {output.tree}
        cp {input.reference} {output.reference}
        cp {input.annotation} {output.annotation}
        cp {input.sequences} {output.sequences}
        cp {input.pathogen} {params.pathogen}
        cp {input.readme} {output.readme}
        cp {input.changelog} {output.changelog}
        zip -rj dataset.zip  out-dataset/*
        """ 

rule mutLabels:
    input:
        table = rules.align.output.tsv,
        clade = rules.extract_clades_tsv.output.tsv,
        json = PATHOGEN_JSON,
        dataset = rules.assemble_dataset.output.dataset_zip,
    params:
        min_proportion = 0.2,
        high_threshold_proportion = 0.60,
        clades_high_threshold = ["B1a","B1b","B1c"],
        clades_to_drop = ["unassigned"],
    output:
        clade_meta = "results/clades_mut_metadata.tsv",
        properties = "results/virus_properties.json",
        json = "out-dataset/pathogen.json",
        newly_relevant = "results/newly_relevant_mutations.tsv",
    shell:
        """
        augur merge \
            --metadata meta={input.table} clade={input.clade} \
            --metadata-id-columns meta=seqName clade=accession \
            --output-metadata {output.clade_meta}

        python3 scripts/generate_virus_properties.py \
            --clade_meta {output.clade_meta} \
            --properties {output.properties} \
            --min-prop {params.min_proportion} \
            --high-min-prop {params.high_threshold_proportion} \
            --high-prop-clades "{params.clades_high_threshold}" \
            --exclude-clades "{params.clades_to_drop}" \
            --newly-relevant-output {output.newly_relevant}

        jq --slurpfile v {output.properties} \
           '.mutLabels.nucMutLabelMap = $v[0].nucMutLabelMap' \
           {input.json} > {output.json}

        zip -rj dataset.zip  out-dataset/*
        """

rule create_test:
    input:
        sequences = SEQUENCES,                                  # NCBI sequences
        clades = "results/clades_metadata.tsv",                 # Table containing clades and accession
        reference = REFERENCE_PATH,                                  # reference sequence
        gff = GFF_PATH,                                          # reference annotation
        non_targets = NON_TARGET_SEQUENCES,                      # sequences from other species (negative controls)
        related_species = RELATED_SPECIES_FASTA if os.path.exists(RELATED_SPECIES_FASTA) else [],  # or we do a Entrez with the taxonid
        muts = rules.mutLabels.output.newly_relevant
    output:
        test_sequences = "test_out/all_test_sequences.fasta",
        fragments = "test_out/fragments.fasta",
        nextstrain_meta_file = "test_out/nextstrain_vp1_metadata.tsv",
        filtered_seq = "test_out/fitered_nextstrain_seq.fasta",
        path_blastdb = directory("test_out/blast"),
        recombinants = "test_out/recombinants.fasta",
    params:
        seed = 42,                                              # random seed number
        species_taxid = SPECIES_TAXID,                          # taxid of the species the target virus belongs to
        virus = config["attributes"]["name"],                   # virus name
        genes = " ".join(FRAGMENT_GENES),                       # currently only genes supported
        lengths = " ".join(str(l) for l in FRAGMENT_LENGTHS),   # fragment lengths
        divergence = " ".join(str(d) for d in FRAGMENT_DIVERGENCE),  # divergence threshold for fragment generation

    log:
        "logs/create_test.log"
    shell:
        """
        mkdir -p test_out

        # Generate test sequences
        python scripts/generate_test_sequences.py \
            --sequences {input.sequences} \
            --gff {input.gff} \
            --reference {input.reference} \
            --clades {input.clades} \
            --ev-fasta {input.related_species} \
            --taxid {params.species_taxid} \
            --virus "{params.virus}" \
            --genes {params.genes} \
            --lengths {params.lengths} \
            --blastdb {output.path_blastdb} \
            --div {params.divergence} \
            --nextstrain-file-path {output.nextstrain_meta_file} \
            --output-fragments {output.fragments} \
            --filtered-seq {output.filtered_seq} \
            --output-recombinants {output.recombinants} \
            --output-ev test_out/related_species_fetched.fasta \
            --seed {params.seed}
        
        # Use provided related-species sequences if available, else use fetched
        if [ -f "{input.related_species}" ]; then
            RELATED_FILE="{input.related_species}"
        else
            RELATED_FILE="test_out/related_species_fetched.fasta"
        fi

        # Filter input sequences to >100 nt, then randomly subsample to 2,000
        seqkit seq -m 101 {input.sequences} \
            | seqkit sample -n 2000 -s {params.seed} > test_out/sequences_subset.fasta

        # Combine all test sequences
        cat test_out/sequences_subset.fasta \
            test_out/fragments.fasta \
            test_out/recombinants.fasta \
            {input.non_targets} \
            "$RELATED_FILE" > {output.test_sequences}
        """


rule analyze_test:
    input:
        dataset = rules.assemble_dataset.output.dataset_zip,
        sequences = rules.create_test.output.test_sequences,            # NCBI sequences + fragments + recombinants + non-targets + related species
        nextstrain = rules.create_test.output.nextstrain_meta_file,     # Nextstrain VP1 assignment
        tree = "out-dataset/tree.json",
        properties = "results/virus_properties.json",
        reference = REFERENCE_PATH,
    output:
        nextclade_dir = directory(NEXCLADE_TEST_PATH),
        nextclade_tsv = f"{NEXCLADE_TEST_PATH}/nextclade.tsv",
        qc_plot = f"{NEXCLADE_TEST_PATH}/test_sequences_qc_distribution.png",
    params:
        do_alignment = "False",                                 # set to True to test the alignment of fragments (will run mafft on the fragments and reference)
        seed = 42,                                              # random seed number
        seedCover = config["alignmentParams"]["minSeedCover"],  # min-seed-match
        virus = config["attributes"]["name"],                   # virus name
        abbrev = VIRUS_ABBREV,
        related_label = RELATED_SPECIES_LABEL,                  # closely related species to flag separately (optional)
        related_patterns = ["EV-A,CVA"],
    benchmark:
        "benchmarks/analyze_test.tsv"
    log:
        "logs/test_dataset.log"
    shell:
        """
        # Run Nextclade
        echo "\nRunning Nextclade3 on all test sequences..."
        time nextclade3 run \
            --input-dataset {input.dataset} \
            --output-all {output.nextclade_dir} \
            {input.sequences} \
            > {log} 2>&1
        echo "\nNextclade3 run completed. Log written to {log}."

        # Parse results
        python scripts/parse_nextclade_log.py \
            --log-file {log} \
            --fasta-file {input.sequences} \
            --tsv-file {output.nextclade_dir}/nextclade.tsv \
            --output-dir {output.nextclade_dir} \
            --virus-name "{params.virus}" \
            --tree-file {input.tree} \
            --short-name {params.abbrev} \
            --related-label "{params.related_label}" \
            --related-patterns "{params.related_patterns}"

        echo "Running with min-seed-cover: {params.seedCover}"

        # Optional: align failed sequences with MAFFT
        if [ "{params.do_alignment}" = "True" ]; then
            mafft --thread 9 --addfragments test_out/failed_sequences.fasta {input.reference} > test_out/failed_sequences_aligned.fasta
        fi
        """

rule test_seed_match:
    input:
        dataset = rules.assemble_dataset.output.dataset_zip,
        sequences = rules.create_test.output.test_sequences,            # NCBI sequences + fragments + recombinants + non-targets + related species
    output:
        nextclade_dir = directory("test_out/seed_match_results"),
        seed_cover = "test_out/seed_match_required_cover.tsv",          # per sequence: seed cover reported by Nextclade
        tsv = "test_out/seed_match_results.tsv",                        # per threshold and category: aligned / failed counts
    params:
        min_seed_cover = 0.99,
        seedrange = [0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95], # range of seed cover values to test, 0.05 increments
        virus = config["attributes"]["name"],
        abbrev = VIRUS_ABBREV,
        related_label = RELATED_SPECIES_LABEL,
        related_patterns = ["EV-A", "CVA"],
    log:
        "logs/seed_match.log"
    run:
        # 1. Run all sequences with a min seed cover of 0.99: every sequence below that fails,
        #    and Nextclade logs the seed cover it reached.
        # 2. Extract the seed cover per sequence from the log.
        # 3. For each value in seedrange, count per category the sequences that would align or fail.
        # 4. Save the results to a TSV file.
        import sys
        import csv
        from Bio import SeqIO
        sys.path.insert(0, "scripts")
        from parse_nextclade_log import parse_nextclade_log, extract_seed_cover_per_sequence, categorize_test_sequences

        shell("""nextclade3 run \
            --input-dataset {input.dataset} \
            --min-seed-cover {params.min_seed_cover} \
            --output-all {output.nextclade_dir} \
            {input.sequences} \
            > {log} 2>&1
            """)

        failed_seqs, _ = parse_nextclade_log(log[0])
        seed_cover = extract_seed_cover_per_sequence(log[0])    # failed seqs only; None = failed for another reason

        categories = categorize_test_sequences(
            failed_seqs, input.sequences, {}, params.virus, params.abbrev,
            params.related_label or None, params.related_patterns,
        )
        # categorize_test_sequences does not assign every sequence, so also report all sequences together
        category_of = {seq_id: cat for cat, stats in categories.items() for seq_id in stats["seq_ids"]}
        all_seq_ids = [record.id for record in SeqIO.parse(input.sequences, "fasta")]
        groups = {**{cat: stats["seq_ids"] for cat, stats in categories.items()}, "all": all_seq_ids}

        def aligns(seq_id, threshold):
            if seq_id not in seed_cover:
                return True                                     # passed at min_seed_cover, so passes any lower threshold
            cover = seed_cover[seq_id]
            return cover is not None and cover >= threshold * 100

        # Per-sequence table
        with open(output.seed_cover, "w", newline="") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["accession", "category", "seed_cover_pct", "status"])
            for seq_id in all_seq_ids:
                if seq_id not in seed_cover:
                    cover, status = "", f"passed_at_{params.min_seed_cover}"
                elif seed_cover[seq_id] is None:
                    cover, status = "", "failed_other_reason"
                else:
                    cover, status = seed_cover[seq_id], "failed_seed_cover"
                writer.writerow([seq_id, category_of.get(seq_id, "uncategorized"), cover, status])

        # Per-threshold summary
        with open(output.tsv, "w", newline="") as f:
            writer = csv.writer(f, delimiter="\t")
            writer.writerow(["min_seed_cover", "category", "total", "aligned", "failed", "pct_aligned"])
            for threshold in params.seedrange:
                for cat, seq_ids in groups.items():
                    total = len(seq_ids)
                    aligned = sum(aligns(s, threshold) for s in seq_ids)
                    pct = round(100 * aligned / total, 1) if total else ""
                    writer.writerow([threshold, cat, total, aligned, total - aligned, pct])

        print(f"Per-sequence seed cover written to: {output.seed_cover}")
        print(f"Seed cover threshold summary written to: {output.tsv}")


## Package the fragments (test_out/fragments.fasta) for the manual RIVM round-trip.
## Upload the resulting FASTA to the RIVM Enterovirus Genotyping Tool and save the
## CSV export as testing/rivm_results.csv, then run `snakemake test_clades`.

## Test clade assignment: Nextclade vs RIVM on the same fragments
rule test_clades:
    input:
        dataset = rules.assemble_dataset.output.dataset_zip,
        fragments = rules.create_test.output.fragments,
        sequences = rules.create_test.output.test_sequences,
        rivm_results = "testing/rivm_results.csv",
        rivm_WG = RIVM_CLADES,
        clade_map = "resources/clade_name_map.json",           # RIVM clade -> Nextstrain subclades it covers
        gff =GFF_PATH,
        nextstrain = rules.create_test.output.nextstrain_meta_file,
    output:
        dir = directory("test_out/clades/nextclade"),
        report = "test_out/clades/clade_assignment_report.tsv",
        summary = "test_out/clades/clade_assignment_summary.tsv",
        table_class = "test_out/clades/table_clade_by_class.tsv",
        table_length = "test_out/clades/table_clade_by_length.tsv",
    params:
        recombinant_clades = ",".join(RECOMBINANT_CLADES),
        virus = VIRUS_ABBREV,
    benchmark:
        "benchmarks/test_clades.tsv"
    log:
        "logs/clade_assignment.log"
    shell:
        """
        # Stop if the RIVM export predates the current fragments (manual upload not redone)
        if [ {input.rivm_results} -ot {input.fragments} ]; then
            echo "" >&2
            echo "WARNING: {input.rivm_results} is older than {input.fragments}." >&2
            echo "The fragments were regenerated, so the RIVM results are out of date." >&2
            echo "Upload {input.fragments} to the RIVM Enterovirus Genotyping Tool," >&2
            echo "save the CSV export as {input.rivm_results}, then rerun 'snakemake test_clades'." >&2
            exit 1
        fi

        mkdir -p {output.dir}

        /usr/bin/time -v -o benchmarks/nextclade_fragments.time \
            nextclade3 run \
            --input-dataset {input.dataset} \
            --output-all {output.dir} \
            {input.fragments} > {log} 2>&1

        python scripts/compare_clade_assignments.py \
            --nextclade {output.dir}/nextclade.tsv \
            --rivm {input.rivm_results} \
            --wg-rivm {input.rivm_WG} \
            --clade-map {input.clade_map} \
            --nextstrain {input.nextstrain} \
            --virus "{params.virus}" \
            --recombinant-clades "{params.recombinant_clades}" \
            --report {output.report} \
            --summary {output.summary} \
            --table-class {output.table_class} \
            --table-length {output.table_length}
        """


rule clean:
    shell:
        """
        rm -v ingest/data/*.* data/*.*
        rm -rv results out-dataset test_out dataset.zip tmp ingest/data/nextclade_data
        """
