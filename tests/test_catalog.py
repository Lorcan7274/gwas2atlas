import json
import urllib.error
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from scipy.stats import norm

from gwas2atlas import catalog, run

DATA = Path(__file__).parent / "data" / "gwas_catalog"
BELLENGUEZ_NEFF = 4 / (1 / 85_934 + 1 / 401_577)


@pytest.fixture
def api(monkeypatch):
    """The GWAS Catalog API, answered from the saved responses in tests/data/gwas_catalog."""
    calls = []

    def get_json(url):
        calls.append(url)
        accession, _, rest = url.split("/studies/")[1].partition("/")
        if not (DATA / f"{accession}.json").exists():
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        saved = json.loads((DATA / f"{accession}.json").read_text())
        return saved["ancestries"] if rest == "ancestries" else saved["study"]

    monkeypatch.setattr(catalog, "get_json", get_json)
    return calls


def load(accession, tmp_path, min_maf=0.001):
    meta = catalog.fetch_study(accession, tmp_path)
    return catalog.load_sumstats(DATA / f"{accession}.h.tsv.gz", meta, min_maf=min_maf, min_info=0.6)


def test_a_file_from_before_gwas_ssf_is_read_from_its_harmonised_columns(tmp_path, api):
    out = load("GCST90027158", tmp_path)
    notes = " ".join(out.attrs["notes"])
    assert "pre-GWAS-SSF" in notes and "4 rows the GWAS Catalog could not harmonise" in notes
    flipped = out[out.pos == 595762].iloc[0]
    assert (flipped.ref, flipped.alt, flipped.beta) == ("CTG", "C", 0.2494)
    assert np.allclose(out.n, BELLENGUEZ_NEFF) and "effective sample size" in notes and "not their total" in notes
    assert (out.attrs["n_read"], out.attrs["n_quality"], len(out)) == (34, 7, 23)


def test_a_beta_left_empty_beside_an_odds_ratio_is_its_logarithm(tmp_path, api):
    out = load("GCST90027158", tmp_path)
    assert list(out[out.pos.isin([1191721, 1332779])].beta) == [0.0, 0.0]
    assert "2 variants have an odds ratio and no beta; their beta is log(odds ratio)" in out.attrs["notes"]


def test_a_gwas_ssf_file_of_odds_ratios_gets_betas_z_from_p_and_each_variants_effective_n(tmp_path, api):
    out = load("GCST90479138", tmp_path, min_maf=None)
    raw = pd.read_csv(DATA / "GCST90479138.h.tsv.gz", sep="\t")
    row = out.iloc[0]
    first = raw[raw.base_pair_location == row.pos].iloc[0]
    assert row.beta == pytest.approx(np.log(first.odds_ratio))
    assert row.z == pytest.approx(np.sign(row.beta) * norm.isf(first.p_value / 2))
    assert np.allclose(out.n, 4 / (1 / 1661 + 1 / 115_793))
    notes = " ".join(out.attrs["notes"])
    assert "GWAS-SSF" in notes and "comes from the p-value" in notes and "num_cases and num_controls" in notes


def test_a_quantitative_study_takes_each_variants_n_from_the_file_over_the_catalogs_total(tmp_path, api):
    out = load("GCST90310295", tmp_path)
    raw = pd.read_csv(DATA / "GCST90310295.h.tsv.gz", sep="\t")
    assert sorted(out.n) == sorted(raw.n) and 1_028_980 not in set(out.n)
    assert "from the file's n column" in " ".join(out.attrs["notes"])


def test_a_file_with_no_effect_column_stops(tmp_path, api):
    with pytest.raises(ValueError, match="no effect column: neither beta nor odds_ratio"):
        load("GCST90013069", tmp_path)


def test_a_file_that_is_not_harmonised_stops(tmp_path):
    path = tmp_path / "GCST1.tsv"
    path.write_text("CHR\tBP\tA1\tA2\tBETA\tSE\n1\t10\tA\tG\t0.1\t0.01\n")
    with pytest.raises(ValueError, match="not a GWAS Catalog harmonised file"):
        catalog.read_harmonised(path)


def test_a_study_the_api_does_not_know_stops(tmp_path, api):
    with pytest.raises(ValueError, match="has no study GCST99999999"):
        catalog.fetch_study("GCST99999999", tmp_path)


def test_a_sample_size_the_api_does_not_count_usably_stops(tmp_path, api):
    meta = catalog.fetch_study("GCST90027158", tmp_path)
    for text in ("NR", "1,000 European ancestry cases", "1,000 cases, 2,000 controls, 300 trios"):
        meta["study"]["initial_sample_size"] = text
        with pytest.raises(ValueError, match="no usable sample size for GCST90027158"):
            catalog.load_sumstats(DATA / "GCST90027158.h.tsv.gz", meta)


def test_the_catalogs_sample_size_text_is_read_as_cases_controls_and_total():
    read = catalog.parse_sample_size
    assert read("39,106 European ancestry clinically diagnosed cases, 46,828 European ancestry proxy cases, "
                "401,577 European ancestry controls") == {"cases": 85_934, "controls": 401_577, "total": 487_511}
    assert read("2,538 European ancestry individuals, 3,477 individuals")["total"] == 6015
    assert read("up to 1,028,980 European ancestry individuals")["total"] == 1_028_980
    assert read("17,008 Alzheimer's disease cases and 37,154 controls")["controls"] == 37_154


def test_a_p_value_below_the_smallest_float_keeps_its_size():
    assert catalog.log10_p("5.75e-659") == pytest.approx(np.log10(5.75) - 659)
    assert np.isnan(catalog.log10_p("NA")) and np.isnan(catalog.log10_p("0"))


def test_the_api_is_asked_once_and_then_read_from_the_saved_answer(tmp_path, api):
    first = catalog.fetch_study("GCST90027158", tmp_path)
    assert catalog.fetch_study("GCST90027158", tmp_path) == first and len(api) == 2


def chain(path, chr1_length):
    path.write_text(f"chain 1000 chr1 {chr1_length} + 0 500 chr1 249250621 + 100 600 1\n500\n\n")
    return str(path)


def ukb_config(tmp_path, accession, **extra):
    cfg = {"out_dir": str(tmp_path / "out"), "allow_unverified_alleles": True,
           "output_chain": chain(tmp_path / "hg19ToHg38.chain", 249_250_621),
           "sumstats": {"source": "gwas_catalog", "accession": accession,
                        "path": str(DATA / f"{accession}.h.tsv.gz"),
                        "chain": chain(tmp_path / "hg38ToHg19.chain", 248_956_422)},
           "finemap": {"method": "susie", "ld": "ukb", "ld_dir": str(tmp_path / "ld")}}
    cfg.update(extra)
    path = tmp_path / "cfg.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return str(path), cfg


def test_ukb_ld_without_a_chain_into_grch37_stops_before_any_work(tmp_path, api):
    path, cfg = ukb_config(tmp_path, "GCST90027158")
    del cfg["sumstats"]["chain"]
    Path(path).write_text(yaml.safe_dump(cfg))
    with pytest.raises(SystemExit, match="Set sumstats.chain to a GRCh38-to-GRCh37 chain"):
        run.main([path])
    assert not api


def test_a_chain_that_lifts_from_grch37_stops_before_any_work(tmp_path, api):
    path, cfg = ukb_config(tmp_path, "GCST90027158")
    cfg["sumstats"]["chain"] = chain(tmp_path / "hg19ToHg38_again.chain", 249_250_621)
    Path(path).write_text(yaml.safe_dump(cfg))
    with pytest.raises(SystemExit, match="lifts from GRCh37"):
        run.main([path])


def test_ukb_ld_is_refused_for_a_study_that_is_not_mostly_european(tmp_path, api):
    path, _ = ukb_config(tmp_path, "GCST90479138")
    with pytest.raises(SystemExit, match=r"not predominantly of European ancestry.*African American or Afro-Caribbean"):
        run.main([path])
    assert not (tmp_path / "out" / "sumstats.parquet").exists()
    meta = catalog.fetch_study("GCST000510", tmp_path)
    with pytest.raises(ValueError, match=r"share of its discovery samples is 42% \(European 2,538; NR 3,477\)"):
        catalog.check_ancestry(meta)


def test_allow_ancestry_mismatch_lets_a_study_through_and_says_so(tmp_path, api, capsys):
    _, cfg = ukb_config(tmp_path, "GCST90479138", allow_ancestry_mismatch=True)
    meta = run.study_metadata(cfg, tmp_path)
    assert meta["study"]["accession_id"] == "GCST90479138"
    assert "allow_ancestry_mismatch is set, so UK Biobank LD is used anyway" in capsys.readouterr().out
    assert cfg["trait"] == meta["study"]["disease_trait"]


def test_an_accession_that_disagrees_with_the_file_name_stops(tmp_path, api):
    path, cfg = ukb_config(tmp_path, "GCST90027158")
    cfg["sumstats"]["accession"] = "GCST90479138"
    Path(path).write_text(yaml.safe_dump(cfg))
    with pytest.raises(SystemExit, match="names GCST90027158, but sumstats.accession is GCST90479138"):
        run.main([path])


def test_a_catalog_study_runs_end_to_end_and_reruns_without_the_api(tmp_path, api, capsys, monkeypatch):
    cfg = {"out_dir": str(tmp_path / "out"), "allow_unverified_alleles": True, "finemap": {"method": "abf"},
           "sumstats": {"source": "gwas_catalog", "accession": "GCST90027158",
                        "path": str(DATA / "GCST90027158.h.tsv.gz")}}
    (tmp_path / "cfg.yaml").write_text(yaml.safe_dump(cfg))
    run.main([str(tmp_path / "cfg.yaml")])
    log = capsys.readouterr().out
    assert "[0 study] GCST90027158: Alzheimer's disease; discovery samples: European 487,511" in log
    assert f"= {BELLENGUEZ_NEFF:,.0f} from the GWAS Catalog's cases and controls" in log
    assert "[4 tables] 1 of 1 credible-set variants are indels" in log
    stats = pd.read_parquet(tmp_path / "out" / "sumstats.parquet")
    assert len(stats) == 23 and np.allclose(stats.n, BELLENGUEZ_NEFF)
    loci = pd.read_csv(tmp_path / "out" / "loci.tsv", sep="\t")
    assert list(loci.chrom) == [19] and loci.start[0] < 44_909_521 < loci.end[0]
    monkeypatch.setattr(catalog, "get_json", lambda url: pytest.fail("the API was asked again"))
    run.main([str(tmp_path / "cfg.yaml")])
    assert "reusing" in capsys.readouterr().out
