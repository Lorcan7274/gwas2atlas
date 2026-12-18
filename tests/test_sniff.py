import base64
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from gwas2atlas import run, sniff

FAKE_MUNGE = """
import json, os, sys
import pandas as pd
with open(os.environ["FAKE_POLYFUN_CALLS"], "a") as fh:
    fh.write(json.dumps(["munge"] + sys.argv[1:]) + "\\n")
args = dict(zip(sys.argv[1::2], sys.argv[2::2]))
pd.read_table(args["--sumstats"]).to_parquet(args["--out"])
"""

FAKE_POLYFUN = """
import json, os, sys
argv = sys.argv[1:]
value = lambda flag: argv[argv.index(flag) + 1]
with open(os.environ["FAKE_POLYFUN_CALLS"], "a") as fh:
    fh.write(json.dumps(["polyfun"] + argv) + "\\n")
prefix = value("--output-prefix")
if "--compute-ldscores" in argv:
    if os.environ.get("FAKE_POLYFUN_FAIL_CHR") == value("--chr"):
        sys.exit(3)
    open(f"{prefix}.{value('--chr')}.l2.ldscore.parquet", "w").write("")
if "--compute-h2-bins" in argv:
    import pandas as pd
    s = pd.read_parquet(value("--sumstats"))
    for c in range(1, 23):
        d = s[s.CHR == c].assign(SNPVAR=1e-6)
        d[["CHR", "SNP", "BP", "A1", "A2", "SNPVAR", "Z", "N"]].to_csv(
            f"{prefix}.{c}.snpvar_constrained.gz", sep="\\t", index=False)
"""


@pytest.fixture
def setup(tmp_path, monkeypatch):
    polyfun = tmp_path / "polyfun"
    polyfun.mkdir()
    (polyfun / "munge_polyfun_sumstats.py").write_text(FAKE_MUNGE)
    (polyfun / "polyfun.py").write_text(FAKE_POLYFUN)
    annotations = tmp_path / "annotations"
    annotations.mkdir()
    for name in sniff.needed():
        (annotations / name).write_text("")
    calls = tmp_path / "calls.jsonl"
    monkeypatch.setenv("FAKE_POLYFUN_CALLS", str(calls))
    s = {"polyfun": str(polyfun), "python": sys.executable, "annotations": str(annotations)}
    return s, calls


def gwas():
    return pd.DataFrame({"chrom": ["1", "1", "22"], "pos": [1000, 2000, 3000], "ref": ["A", "C", "G"],
                         "alt": ["G", "T", "A"], "z": [2.0, -1.0, 0.5], "n": [1000.0, 1000.0, 900.0],
                         "eaf": [0.9, 0.2, 0.5]})


def read_calls(calls):
    return [json.loads(line) for line in calls.read_text().splitlines()] if calls.exists() else []


def names(calls):
    out = []
    for c in read_calls(calls):
        if c[0] == "munge":
            out.append("munge")
        else:
            out.append(next(f for f in ("--compute-h2-L2", "--compute-ldscores", "--compute-h2-bins") if f in c)
                       + (f" {c[c.index('--chr') + 1]}" if "--chr" in c else ""))
    return out


def test_munge_input_makes_the_alternative_allele_a1_with_its_z():
    m = sniff.munge_input(gwas())
    assert list(m.columns) == ["SNP", "CHR", "BP", "A1", "A2", "Z", "N", "MAF"]
    assert m.CHR.dtype.kind == "i" and m.BP.dtype.kind == "i"
    assert m.iloc[0][["SNP", "A1", "A2", "Z"]].tolist() == ["1:1000:A:G", "G", "A", 2.0]
    assert m.MAF.round(3).tolist() == [0.1, 0.2, 0.5]


def test_the_stages_run_in_order_with_the_published_files_and_a_rerun_reuses_them(tmp_path, setup):
    s, calls = setup
    said = []
    template = sniff.compute_priors(gwas(), s, tmp_path / "out" / "sniff", tmp_path / "ld", "k1", 0.001, 0.6,
                                     say=said.append)
    assert names(calls) == (["munge", "--compute-h2-L2"] + [f"--compute-ldscores {c}" for c in range(1, 23)]
                            + ["--compute-h2-bins"])
    munge, l2, ld1, bins = read_calls(calls)[0], read_calls(calls)[1], read_calls(calls)[2], read_calls(calls)[-1]
    assert munge[munge.index("--min-maf") + 1] == "0.001" and munge[munge.index("--min-info") + 1] == "0.6"
    a = s["annotations"]
    assert l2[l2.index("--ref-ld-chr") + 1] == f"{a}/baselineLF2.2.UKB.,{a}/borzoi."
    assert l2[l2.index("--w-ld-chr") + 1] == bins[bins.index("--w-ld-chr") + 1] == f"{a}/weights.UKB."
    assert "--ld-ukb" in ld1 and ld1[ld1.index("--ld-dir") + 1] == str(tmp_path / "ld")
    assert all("--allow-missing" in c for c in read_calls(calls)[1:])
    priors = pd.read_table(template.format(chrom="1"))
    assert priors[["BP", "A1", "A2", "Z"]].values.tolist() == [[1000, "G", "A", 2.0], [2000, "T", "C", -1.0]]
    calls.unlink()
    said.clear()
    assert sniff.compute_priors(gwas(), s, tmp_path / "out" / "sniff", tmp_path / "ld", "k1", say=said.append) == template
    assert not calls.exists() and said == [f"[1 priors] reusing the priors in {tmp_path / 'out' / 'sniff'}"]


def test_a_failed_step_names_its_log_and_a_rerun_resumes_there(tmp_path, setup, monkeypatch):
    s, calls = setup
    work = tmp_path / "sniff"
    monkeypatch.setenv("FAKE_POLYFUN_FAIL_CHR", "5")
    with pytest.raises(RuntimeError, match=f"ldscores_chr5 step stopped with exit code 3; its output is in {work}"):
        sniff.compute_priors(gwas(), s, work, tmp_path / "ld", "k1", say=lambda m: None)
    assert names(calls)[-1] == "--compute-ldscores 5"
    calls.unlink()
    monkeypatch.delenv("FAKE_POLYFUN_FAIL_CHR")
    sniff.compute_priors(gwas(), s, work, tmp_path / "ld", "k1", say=lambda m: None)
    assert names(calls)[0] == "--compute-ldscores 5" and names(calls)[-1] == "--compute-h2-bins"


def test_other_summary_statistics_start_again(tmp_path, setup):
    s, calls = setup
    work = tmp_path / "sniff"
    sniff.compute_priors(gwas(), s, work, tmp_path / "ld", "k1", say=lambda m: None)
    calls.unlink()
    sniff.compute_priors(gwas().iloc[:2], s, work, tmp_path / "ld", "k2", say=lambda m: None)
    assert names(calls)[0] == "munge"
    assert len(pd.read_table(work / "polyfun.22.snpvar_constrained.gz")) == 0


def test_stage_priors_points_finemap_priors_at_the_files(tmp_path, setup):
    s, calls = setup
    cfg = {"sniff": s, "sumstats": {"min_maf": None}, "finemap": {"priors": ["sniff"], "ld_dir": tmp_path / "ld"}}
    run.stage_priors(cfg, tmp_path, gwas(), "data")
    assert cfg["finemap"]["priors"] == [str(tmp_path / "sniff" / "polyfun.{chrom}.snpvar_constrained.gz")]
    table = run.polyfun.read_priors((cfg["finemap"]["priors"][0].format(chrom="22"),), "22")
    assert table[["chrom", "pos", "p1", "p2"]].values.tolist() == [["22", 3000, "A", "G"]]
    munge = read_calls(calls)[0]
    assert munge[munge.index("--min-maf") + 1] == "0" and munge[munge.index("--min-info") + 1] == "0.6"


def config(tmp_path, s, **finemap):
    chain = tmp_path / "hg19ToHg38.chain"
    chain.write_text("")
    path = tmp_path / "gwas.tsv"
    path.write_text("")
    f = {"method": "susie", "ld": "ukb", "ld_dir": str(tmp_path / "ld"), "priors": "sniff"}
    f.update(finemap)
    cfg = {"study_id": "x", "out_dir": str(tmp_path / "out"), "allow_unverified_alleles": True,
           "output_chain": str(chain), "finemap": f, "sniff": s,
           "sumstats": {"path": str(path), "columns": {"chrom": "c", "pos": "p", "ref": "r", "alt": "a", "z": "z"}}}
    return run.settle(cfg)


def test_a_complete_setup_passes_preflight(tmp_path, setup):
    run.preflight(config(tmp_path, setup[0]))


@pytest.mark.parametrize("change, message", [
    (lambda c: c["finemap"].update(priors=["sniff", "x.parquet"]), "either sniff or a list of prior files"),
    (lambda c: c["finemap"].update(ld="none", ld_bfile="panel", ld_build="hg19"), "needs method: susie with ld: ukb"),
    (lambda c: c.update(sniff={"python": sys.executable}), "needs sniff.polyfun, sniff.annotations"),
    (lambda c: c["sniff"].update(python="/no/python"), "sniff.python /no/python is not a program"),
])
def test_preflight_stops_a_sniff_setup_that_cannot_run(tmp_path, setup, change, message):
    cfg = config(tmp_path, dict(setup[0]))
    change(cfg)
    with pytest.raises(SystemExit, match=message):
        run.preflight(cfg)


def test_preflight_names_a_polyfun_checkout_without_its_scripts(tmp_path, setup):
    s = dict(setup[0], polyfun=str(tmp_path))
    with pytest.raises(SystemExit, match="checkout of PolyFun's sniff-paper branch, but it lacks .*munge_polyfun"):
        run.preflight(config(tmp_path, s))


def test_preflight_says_how_to_get_missing_annotations(tmp_path, setup):
    s = setup[0]
    (tmp_path / "annotations" / "borzoi.7.l2.ldscore.parquet").unlink()
    with pytest.raises(SystemExit, match=f"lacks 1 of the 154 files PolyFun needs, such as borzoi.7.l2.ldscore.parquet. "
                                         f"Run gwas2atlas-sniff-annotations {s['annotations']}"):
        run.preflight(config(tmp_path, s))


def bucket(contents):
    """A stand-in for the Sniff bucket: its listing and its files."""
    items = [{"name": f"sniff/processed_x/{n}", "size": str(len(b)),
              "md5Hash": base64.b64encode(hashlib.md5(b).digest()).decode()} for n, b in contents.items()]
    return items


def test_fetch_downloads_only_what_is_missing_and_checks_each_file(tmp_path, monkeypatch):
    contents = {n: n.encode() for n in sniff.needed()}
    items = bucket(contents)
    fetched = []

    def fake_download(url, target, size, md5):
        fetched.append(target.name)
        target.write_bytes(contents[target.name])

    monkeypatch.setattr(sniff, "list_objects", lambda prefix: items if prefix == sniff.FOLDERS[0] else [])
    monkeypatch.setattr(sniff, "download", fake_download)
    (tmp_path / "borzoi.1.l2.M").write_bytes(contents["borzoi.1.l2.M"])
    sniff.fetch_annotations(tmp_path, say=lambda m: None)
    assert len(fetched) == 153 and "borzoi.1.l2.M" not in fetched
    assert not sniff.missing_files(tmp_path)


def test_fetch_stops_when_the_bucket_lacks_a_file(tmp_path, monkeypatch):
    items = bucket({n: b"x" for n in sniff.needed() if n != "weights.UKB.3.l2.ldscore.parquet"})
    monkeypatch.setattr(sniff, "list_objects", lambda prefix: items if prefix == sniff.FOLDERS[0] else [])
    with pytest.raises(ValueError, match="lacks 1 of the files PolyFun needs, such as weights.UKB.3.l2.ldscore.parquet"):
        sniff.fetch_annotations(tmp_path, say=lambda m: None)


class Response:
    def __init__(self, data):
        self.data = data

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False

    def read(self, n):
        out, self.data = self.data[:n], self.data[n:]
        return out


def test_download_keeps_a_file_only_when_its_md5_matches(tmp_path, monkeypatch):
    monkeypatch.setattr(sniff.urllib.request, "urlopen", lambda url, timeout: Response(b"payload"))
    good = base64.b64encode(hashlib.md5(b"payload").digest()).decode()
    sniff.download("u", tmp_path / "a", 7, good)
    assert (tmp_path / "a").read_bytes() == b"payload"
    with pytest.raises(ValueError, match="arrived damaged: 7 bytes"):
        sniff.download("u", tmp_path / "b", 7, "wrong")
    assert not list(tmp_path.glob("b*"))


POLYFUN = os.environ.get("GWAS2ATLAS_POLYFUN")
POLYFUN_PYTHON = os.environ.get("GWAS2ATLAS_POLYFUN_PYTHON")


@pytest.mark.skipif(not (POLYFUN and POLYFUN_PYTHON),
                    reason="needs GWAS2ATLAS_POLYFUN and GWAS2ATLAS_POLYFUN_PYTHON, a PolyFun checkout and its python")
def test_real_polyfun_turns_its_example_data_into_priors_gwas2atlas_reads(tmp_path, monkeypatch):
    example = Path(POLYFUN) / "example_data"
    subprocess.run([POLYFUN_PYTHON, str(Path(__file__).with_name("polyfun_example.py")), str(example), str(tmp_path)],
                   check=True)
    monkeypatch.setattr(sniff, "ANNOTATIONS", ["example."])
    monkeypatch.setattr(sniff, "WEIGHTS", "weights.")
    windows = sorted(p.name for p in (tmp_path / "ld").iterdir())
    s = pd.read_parquet(example / "sumstats.parquet")
    df = pd.DataFrame({"chrom": s.CHR.astype(str), "pos": s.BP, "ref": s.A2, "alt": s.A1, "z": s.Z, "n": s.N})
    cfg = {"polyfun": POLYFUN, "python": POLYFUN_PYTHON, "annotations": str(tmp_path / "annotations")}
    template = sniff.compute_priors(df, cfg, tmp_path / "sniff", tmp_path / "ld", "k", say=lambda m: None)
    assert sorted(p.name for p in (tmp_path / "ld").iterdir()) == windows
    snps = sum(len(pd.read_parquet(tmp_path / "annotations" / f"example.{c}.annot.parquet")) for c in range(1, 23))
    priors = pd.concat(run.polyfun.read_priors((template.format(chrom=c),), str(c)) for c in range(1, 23))
    assert len(priors) == snps and (priors.prior > 0).all()
    assert 2 <= priors.prior.nunique() <= 1000
