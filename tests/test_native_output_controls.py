"""Behavioral regressions for native workflow output controls and coverage.

Run optional engine checks with:
CBICALL_TEST_WORKFLOW_ENGINES=1 pytest tests/test_native_output_controls.py --no-cov
"""

import glob
import json
import os
import shutil
import subprocess
import textwrap
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

from cbicall.execution import CromwellRunner


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize("pipeline", ["wes", "wgs"])
@pytest.mark.parametrize("cleanup", [False, True, "false", "true"])
@pytest.mark.parametrize("export", [False, True, "false", "true"])
def test_snakemake_output_controls(tmp_path, monkeypatch, pipeline, cleanup, export):
    text = (ROOT / f"workflows/snakemake/gatk-4.6/{pipeline}_single.smk").read_text()
    ns = {"config": {"cleanup_bam": cleanup, "export_mtdna_bam": export}}
    # Execute the workflow's own conversion, target selection and cleanup code.
    boolean_code = text[text.index("def config_bool("):]
    boolean_code = boolean_code[:boolean_code.index('EXPORT_MTDNA_BAM =')].rstrip()
    exec(boolean_code, ns)
    ns["EXPORT_MTDNA_BAM"] = ns["config_bool"]("export_mtdna_bam")
    expected_cleanup = str(cleanup).lower() == "true"
    expected_export = str(export).lower() == "true"
    assert ns["CLEANUP_BAM"] is expected_cleanup
    assert ns["EXPORT_MTDNA_BAM"] is expected_export
    ns.update(
        os=os, glob=glob, Path=Path, ID="sample", VARCALLDIR="02_varcall",
        STATSDIR="03_stats", LOGDIR="logs",
        MT_BAM="exports/mtdna/sample-DNA_MIT.bam",
        MT_BAI="exports/mtdna/sample-DNA_MIT.bam.bai",
    )
    targets_code = "FINAL_INPUTS = " + text.split("FINAL_INPUTS = ", 1)[1].split("rule all:", 1)[0]
    exec(targets_code, ns)
    assert (ns["MT_BAM"] in ns["FINAL_INPUTS"]) is expected_export
    assert ("logs/sample.cleanup.done" in ns["FINAL_INPUTS"]) is expected_cleanup
    assert (ns["MT_BAM"] in ns["CLEANUP_INPUTS"]) is expected_export
    monkeypatch.chdir(tmp_path)
    for name in ["01_bam/sample.bam", "01_bam/sample.bam.bai",
                 "01_bam/sample.metrics.txt", ns["MT_BAM"], ns["MT_BAI"]]:
        path = Path(name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("test")
    Path("logs").mkdir()
    ns["output"] = SimpleNamespace(done="logs/sample.cleanup.done")
    ns["log"] = ["logs/cleanup.log"]
    cleanup_code = text.split("rule cleanup_bams:", 1)[1].split("    run:", 1)[1]
    exec(textwrap.dedent(cleanup_code), ns)
    assert Path("01_bam/sample.bam").exists() is not expected_cleanup
    assert Path("01_bam/sample.bam.bai").exists() is not expected_cleanup
    assert Path("01_bam/sample.metrics.txt").exists()
    assert Path(ns["MT_BAM"]).exists()
    assert Path(ns["MT_BAI"]).exists()


@pytest.mark.parametrize("cleanup", [False, True])
@pytest.mark.parametrize("export", [False, True])
def test_cromwell_promotes_retained_bams(tmp_path, cleanup, export):
    task = tmp_path / "task"
    task.mkdir()
    outputs = {}
    for key, filename, enabled in [
        ("bams", "sample.bam", not cleanup),
        ("bam_indexes", "sample.bam.bai", not cleanup),
        ("mtdna_bam", "sample-DNA_MIT.bam", export),
        ("mtdna_bai", "sample-DNA_MIT.bam.bai", export),
    ]:
        path = task / filename
        path.write_text("test")
        outputs[f"CBIcallWesSingle.{key}"] = [str(path)] if enabled else []
    run = tmp_path / "run"
    run.mkdir()
    (run / "cbicall_cromwell.metadata.json").write_text(json.dumps({"outputs": outputs}))
    # Output promotion only needs the run directory and Cromwell metadata.
    CromwellRunner._promote_outputs(SimpleNamespace(
        workdir=run, metadata_json=run / "cbicall_cromwell.metadata.json",
    ))
    assert (run / "01_bam/sample.bam").exists() is not cleanup
    assert (run / "01_bam/sample.bam.bai").exists() is not cleanup
    assert (run / "exports/mtdna/sample-DNA_MIT.bam").exists() is export
    assert (run / "exports/mtdna/sample-DNA_MIT.bam.bai").exists() is export


@pytest.mark.parametrize("backend", ["bash", "snakemake"])
@pytest.mark.parametrize("genome,contig", [("b37", "1"), ("hg38", "chr1")])
@pytest.mark.parametrize("mode", ["WES", "WGS"])
@pytest.mark.parametrize("failure", ["", "header", "depth"])
def test_coverage_reference_and_errors(tmp_path, backend, genome, contig, mode, failure):
    sam = tmp_path / "samtools"
    sam.write_text("""#!/usr/bin/env bash
set -eu
if [ "$1" = view ] && [ "$2" = -H ]; then
    printf '@SQ\tSN:%s\tLN:10\n' "$TEST_CONTIG"
elif [ "$1" = depth ]; then
    if [ "$TEST_FAILURE" = depth ]; then echo 'depth failed' >&2; exit 1; fi
    printf '%s\t1\t20\n' "$TEST_CONTIG"
elif [ "$1" = view ] && [ "$2" = -c ]; then
    echo 2
else
    printf 'read\t0\t%s\t1\t60\t10M\t=\t1\t100\n' "$TEST_CONTIG"
fi
""")
    sam.chmod(0o755)
    for name, chrom in [("b37", "1"), ("hg38", "chr1")]:
        (tmp_path / f"{name}.fa.fai").write_text(f"{chrom}\t10\t0\t10\t11\n")
    envfile = tmp_path / "env.sh"
    intervals = tmp_path / "targets.interval_list"
    intervals.write_text(f"{contig}\t1\t10\t+\ttarget\n")
    envfile.write_text(
        f'REF="{tmp_path}/${{GENOME:-b37}}.fa"\nSAM="{sam}"\n'
        f'INTERVAL_LIST="{intervals}"\n'
    )
    env = dict(os.environ, GENOME=genome, CBICALL_ENV_FILE=str(envfile),
               CBICALL_COVERAGE_REGION="chr1",
               TEST_CONTIG="wrong" if failure == "header" else contig,
               TEST_FAILURE=failure)
    result = subprocess.run(
        ["bash", str(ROOT / f"workflows/{backend}/gatk-4.6/coverage.sh"),
         "sample", "raw.bam", "dedup.bam", mode],
        env=env, capture_output=True, text=True,
    )
    if failure:
        assert result.returncode != 0
        assert ("missing from BAM header" if failure == "header" else "depth failed") in result.stderr
    else:
        assert result.returncode == 0, result.stderr
        assert result.stdout.splitlines()[1].split("\t")[:5] == [contig, "sample", mode, "2", "2.0"]


@pytest.mark.parametrize("pipeline", ["wes", "wgs"])
def test_engine_output_and_genome_wiring(pipeline):
    smk = (ROOT / f"workflows/snakemake/gatk-4.6/{pipeline}_single.smk").read_text()
    nf = (ROOT / f"workflows/nextflow/gatk-4.6/{pipeline}_single.nf").read_text()
    wdl = (ROOT / f"workflows/cromwell/gatk-4.6/{pipeline}_single.wdl").read_text()
    assert "GENOME={GENOME:q} bash {COV}" in smk
    assert "GENOME=${q(GENOME)} bash ${q(COV)}" in nf
    assert 'GENOME="~{genome}" bash "~{coverage_script}"' in wdl
    assert nf.count("enabled: !CLEANUP_BAM") == 2
    assert nf.count("CLEANUP_BAM && (name.endsWith('.bam') || name.endsWith('.bai')) ? null : name") == 2
    assert "publishDir MTDNADIR, mode: 'copy'" in nf
    assert 'Array[File] bams = glob("01_bam/*.bam")' in wdl
    assert "Array[File] bams = RunWesSingle.bams" in wdl
    assert 'Array[File] bam_indexes = glob("01_bam/*.bai")' in wdl


@pytest.mark.skipif(
    os.environ.get("CBICALL_TEST_WORKFLOW_ENGINES") != "1",
    reason="set CBICALL_TEST_WORKFLOW_ENGINES=1 for installed-engine smoke tests",
)
@pytest.mark.parametrize("cleanup", ["false", "true"])
def test_nextflow_publication_rules_with_engine(tmp_path, cleanup):
    if not shutil.which("nextflow"):
        pytest.skip("Nextflow not installed")
    text = (ROOT / "workflows/nextflow/gatk-4.6/wes_single.nf").read_text()
    # Reuse actual directives, including their closures, with tiny task outputs.
    for process, filename in [
        ("ALIGN_RG", "sample.rg.bam"),
        ("MERGE_BAMS", "sample.rg.merged.bam"),
        ("MARK_DUPLICATES", "sample.rg.merged.dedup.bam"),
        ("BQSR", "sample.rg.merged.dedup.recal.bam"),
    ]:
        block = text.split(f"process {process} {{", 1)[1]
        directive = block.split("publishDir BAMDIR", 1)[1].split("publishDir LOGDIR", 1)[0]
        script = tmp_path / f"{process}.nf"
        script.write_text(
            "nextflow.enable.dsl=2\ndef ID='sample'\n"
            f"def CLEANUP_BAM={cleanup}\ndef BAMDIR='published'\n"
            "process CHECK {\n    publishDir BAMDIR" + directive +
            f"\noutput:\npath '{filename}*'\nscript:\n"
            f'\"\"\"\ntouch {filename} {filename}.bai {filename}.metrics.txt\n\"\"\"\n'
            "}\nworkflow { CHECK() }\n"
        )
        result = subprocess.run(
            ["nextflow", "run", str(script), "-ansi-log", "false"],
            cwd=tmp_path, capture_output=True, text=True, timeout=90,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        assert (tmp_path / "published" / filename).exists() is (cleanup == "false")
        if process in ("MARK_DUPLICATES", "BQSR"):
            assert (tmp_path / "published" / (filename + ".metrics.txt")).exists()


@pytest.mark.skipif(
    os.environ.get("CBICALL_TEST_WORKFLOW_ENGINES") != "1",
    reason="set CBICALL_TEST_WORKFLOW_ENGINES=1 for installed-engine smoke tests",
)
@pytest.mark.parametrize("pipeline,genome", [("wes", "b37"), ("wgs", "b37"), ("wgs", "hg38")])
@pytest.mark.parametrize("cleanup,export", [("false", "false"), ("false", "true"),
                                          ("true", "false"), ("true", "true")])
def test_snakemake_dag_with_engine(tmp_path, pipeline, genome, cleanup, export):
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake not installed")
    workflow = ROOT / f"workflows/snakemake/gatk-4.6/{pipeline}_single.smk"
    cfg = yaml.safe_load(workflow.with_name("config.yaml").read_text())
    dbdir = str(tmp_path / "Databases")
    resource = cfg["resources"][genome]
    bundle = resource["bundle"].format(dbdir=dbdir)
    ref = Path(resource["ref"].format(bundle=bundle))
    ref.parent.mkdir(parents=True)
    ref.with_name(ref.name + ".fai").write_text(
        ("chr1" if genome == "hg38" else "1") + "\t10\t0\t10\t11\n"
    )
    sample = tmp_path / "sample_ex"
    run = sample / "run"
    run.mkdir(parents=True)
    for mate in (1, 2):
        (sample / f"sample_R{mate}_001.fastq.gz").touch()
    result = subprocess.run(
        ["snakemake", "--snakefile", str(workflow), "--directory", str(run),
         "--cores", "1", "--dry-run", "--config", f"datadir={tmp_path}",
         f"tmpdir={tmp_path}", f"pipeline={pipeline}", f"genome={genome}",
         f"cleanup_bam={cleanup}", f"export_mtdna_bam={export}"],
        cwd=tmp_path, capture_output=True, text=True, timeout=60,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    output = result.stdout + result.stderr
    assert ("rule cleanup_bams:" in output) is (cleanup == "true")
    assert ("rule export_mtdna_bam:" in output) is (export == "true")
