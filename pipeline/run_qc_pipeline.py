from qc_pipeline.trinity_basic_stats import trinity_basic_stats
from qc_pipeline.read_content import build_bowtie2
from qc_pipeline.trinity_post_trim import trinity_run_trim


def step_01_basic_stats():
    results=  trinity_basic_stats(
        batch_name="batch_1",
        transcriptome_dir="01_assembled",
        output_dir="08_qc_assembly/trinity_stats",
        #run_id= "SRR1145698"
    )
    results = trinity_basic_stats(
        batch_name="batch_2",
        transcriptome_dir="01_assembled",
        output_dir="08_qc_assembly/trinity_stats",

    )
    results = trinity_basic_stats(
        batch_name="batch_3",
        transcriptome_dir="01_assembled",
        output_dir="08_qc_assembly/trinity_stats",
    )

def step_02_bowtie2_build_index():
    results = build_bowtie2(
        batch_name="batch_1",
        transcriptome_dir="01_assembled",
        output_base="08_qc_assembly/bowtie2_build_index",
        #run_id= "SRR1145698"
    )
    results = build_bowtie2(
        batch_name="batch_2",
        transcriptome_dir="01_assembled",
        output_base="08_qc_assembly/bowtie2_build_index",
        # run_id= "SRR1145698"
    )
    results = build_bowtie2(
        batch_name="batch_3",
        transcriptome_dir="01_assembled",
        output_base="08_qc_assembly/bowtie2_build_index",
        # run_id= "SRR1145698"
    )

if __name__ == "__main__":
    #step_01_basic_stats()
    step_02_bowtie2_build_index()