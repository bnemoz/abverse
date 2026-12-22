"""Tests for _germline_db.py — germline translation and database building."""

import os

import pytest

from abverse._germline_db import (
    _build_j_aa_fasta,
    _build_v_aa_fasta,
    _db_dir,
    _detect_j_frame,
    _load_germline_nt,
    _read_alleles_tsv,
    _read_nt_fasta,
    _translate_nt,
    build_germline_aa_db,
)


@pytest.fixture(scope="module")
def human_bcr_germlines():
    # Works with both abstar >= 1.0 (alleles.tsv) and abstar < 1.0 (ungapped FASTA).
    return _load_germline_nt("human", "bcr")


@pytest.fixture(scope="module")
def v_nt_seqs(human_bcr_germlines):
    return human_bcr_germlines[0]


@pytest.fixture(scope="module")
def j_nt_seqs(human_bcr_germlines):
    return human_bcr_germlines[1]


_TSV_HEADER = "id\tname\tgene\tlocus\tsegment\tspecies\tfunctionality\tsequence_gapped\tanchor\tsource\tusage\n"


def _tsv_row(allele_id, locus, segment, seq):
    gene = allele_id.split("*")[0]
    return f"{allele_id}\t{allele_id}\t{gene}\t{locus}\t{segment}\thuman\tF\t{seq}\t\tsrc\t\n"


class TestReadAllelesTsv:
    @pytest.fixture
    def tsv(self, tmp_path):
        path = tmp_path / "alleles.tsv"
        path.write_text(
            _TSV_HEADER
            + _tsv_row("IGHV1-2*02", "IGH", "V", "CAG...GTG")
            + _tsv_row("IGKV1-5*01", "IGK", "V", "GAC..ATC")
            + _tsv_row("IGHD3-3*01", "IGH", "D", "GTATTACGAT")
            + _tsv_row("IGHJ4*02", "IGH", "J", "ACTACTTTGACTACTGGGGC")
            + _tsv_row("IGHG1*01", "IGH", "C", "GCCTCCACC")
            + _tsv_row("TRBV2*01", "TRB", "V", "GAACCT...GAA")
            + _tsv_row("TRBJ1-1*01", "TRB", "J", "TGAACACTGAAGCTTTCTTTGGA")
        )
        return str(path)

    def test_bcr_filters_loci_and_segments(self, tsv):
        v, j = _read_alleles_tsv(tsv, ("IGH", "IGK", "IGL"))
        assert set(v) == {"IGHV1-2*02", "IGKV1-5*01"}
        assert set(j) == {"IGHJ4*02"}

    def test_tcr_filters_loci(self, tsv):
        v, j = _read_alleles_tsv(tsv, ("TRA", "TRB", "TRG", "TRD"))
        assert set(v) == {"TRBV2*01"}
        assert set(j) == {"TRBJ1-1*01"}

    def test_gaps_stripped(self, tsv):
        v, _ = _read_alleles_tsv(tsv, ("IGH", "IGK", "IGL"))
        assert v["IGHV1-2*02"] == "CAGGTG"
        assert v["IGKV1-5*01"] == "GACATC"

    def test_missing_columns_raise(self, tmp_path):
        path = tmp_path / "alleles.tsv"
        path.write_text("id\tlocus\tsegment\nIGHV1-2*02\tIGH\tV\n")
        with pytest.raises(RuntimeError, match="sequence_gapped"):
            _read_alleles_tsv(str(path), ("IGH",))


class TestLoadGermlineNt:
    def test_human_bcr_has_v_and_j(self, v_nt_seqs, j_nt_seqs):
        assert any(name.startswith("IGHV") for name in v_nt_seqs)
        assert any(name.startswith("IGKV") for name in v_nt_seqs)
        assert any(name.startswith("IGHJ") for name in j_nt_seqs)
        assert not any(name.startswith("TR") for name in v_nt_seqs)

    def test_unknown_receptor_raises(self):
        with pytest.raises(ValueError, match="receptor"):
            _load_germline_nt("human", "xcr")


class TestCacheDir:
    def test_name_stays_under_cache_root(self, tmp_path, monkeypatch):
        import abverse._germline_db as gdb
        monkeypatch.setattr(gdb, "_CACHE_ROOT", str(tmp_path))
        assert _db_dir("human", "bcr", "v") == os.path.join(str(tmp_path), "bcr", "human", "v_aa")

    def test_path_stays_under_cache_root(self, tmp_path, monkeypatch):
        import abverse._germline_db as gdb
        monkeypatch.setattr(gdb, "_CACHE_ROOT", str(tmp_path / "cache"))
        d = _db_dir("/data/germlines/mydb", "bcr", "v")
        assert d.startswith(str(tmp_path / "cache") + os.sep)
        assert os.path.basename(os.path.dirname(d)).startswith("mydb-")


class TestReadFasta:
    def test_v_genes_loaded(self, v_nt_seqs):
        assert len(v_nt_seqs) > 0

    def test_j_genes_loaded(self, j_nt_seqs):
        assert len(j_nt_seqs) > 0

    def test_sequences_are_nt(self, v_nt_seqs):
        for name, seq in list(v_nt_seqs.items())[:5]:
            assert all(c in "ACGTacgt" for c in seq), f"Non-ACGT in {name}"


class TestTranslateNt:
    def test_methionine(self):
        assert _translate_nt("ATG") == "M"

    def test_stop_codon(self):
        assert _translate_nt("TAA") == "*"

    def test_full_codon(self):
        assert _translate_nt("ATGAAACCC") == "MKP"


class TestDetectJFrame:
    def test_igh_j_gene(self, j_nt_seqs):
        # IGH J4*02: ACTACTTTGACTACTGGGGCCAGGGAACCCTGGTCACCGTCTCCTCAG
        # Frame 1: TTLTLAGGTP… no WG/FG motif
        # Need to find a gene with WG.G motif
        for name, nt in j_nt_seqs.items():
            frame = _detect_j_frame(nt)
            assert frame in (1, 2, 3), f"Invalid frame {frame} for {name}"

    def test_all_j_genes_have_stop_free_frame(self, j_nt_seqs):
        for name, nt in j_nt_seqs.items():
            frame = _detect_j_frame(nt)
            offset = frame - 1
            aa = _translate_nt(nt[offset:])
            # The translation up to the first stop should be at least 5 AA
            clean = aa.split("*")[0]
            assert len(clean) >= 5, f"J gene {name} (frame {frame}) too short: {aa!r}"


class TestBuildVaaFasta:
    def test_all_v_genes_translate_clean(self, v_nt_seqs, tmp_path):
        out = str(tmp_path / "v_aa.fasta")
        frame_map = _build_v_aa_fasta(v_nt_seqs, out)
        # Read back and verify no stop codons in the main body
        seqs = _read_nt_fasta(out)
        for name, aa in seqs.items():
            assert "*" not in aa, f"Stop codon in V gene AA: {name}: {aa!r}"
        assert len(frame_map) == len(v_nt_seqs)
        assert all(f == 1 for f in frame_map.values())

    def test_fasta_file_written(self, v_nt_seqs, tmp_path):
        out = str(tmp_path / "v_aa.fasta")
        _build_v_aa_fasta(v_nt_seqs, out)
        assert os.path.isfile(out)
        assert os.path.getsize(out) > 0


class TestBuildJaaFasta:
    def test_all_j_genes_translate_clean(self, j_nt_seqs, tmp_path):
        out = str(tmp_path / "j_aa.fasta")
        frame_map = _build_j_aa_fasta(j_nt_seqs, out)
        seqs = _read_nt_fasta(out)
        for name, aa in seqs.items():
            assert "*" not in aa, f"Stop codon in J gene AA: {name}: {aa!r}"
        assert len(frame_map) == len(j_nt_seqs)


class TestBuildGermlineAaDb:
    def test_builds_and_caches(self, tmp_path, monkeypatch):
        # Patch cache root to tmp_path
        import abverse._germline_db as gdb
        monkeypatch.setattr(gdb, "_CACHE_ROOT", str(tmp_path))
        db = build_germline_aa_db(species="human", receptor="bcr")
        assert "v_db_path" in db
        assert "j_db_path" in db
        assert "v_nt_seqs" in db
        assert "j_nt_seqs" in db
        assert "v_frame_map" in db
        assert "j_frame_map" in db
        assert os.path.isfile(db["v_db_path"])
        assert os.path.isfile(db["j_db_path"])

    def test_cache_reuse(self, tmp_path, monkeypatch):
        import abverse._germline_db as gdb
        monkeypatch.setattr(gdb, "_CACHE_ROOT", str(tmp_path))
        db1 = build_germline_aa_db(species="human", receptor="bcr")
        db2 = build_germline_aa_db(species="human", receptor="bcr")
        assert db1["v_db_path"] == db2["v_db_path"]

    def test_force_rebuild(self, tmp_path, monkeypatch):
        import abverse._germline_db as gdb
        monkeypatch.setattr(gdb, "_CACHE_ROOT", str(tmp_path))
        db1 = build_germline_aa_db(species="human", receptor="bcr")
        db2 = build_germline_aa_db(species="human", receptor="bcr", force_rebuild=True)
        assert db2["v_db_path"] == db1["v_db_path"]
