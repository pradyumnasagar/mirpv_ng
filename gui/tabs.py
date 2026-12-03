# gui/tabs.py
"""
GUI tab widgets for miRPV-NG.

Extracted from gui/mirpv.py to reduce MainWindow complexity.
"""
from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Dict

if TYPE_CHECKING:
    from PySide6.QtWidgets import QWidget

from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QScrollArea, QGroupBox, QFormLayout, QGridLayout,
    QLineEdit, QCheckBox, QSpinBox, QComboBox, QLabel,
)
from PySide6.QtCore import Qt

from gui.config import STAGE_PARAMS, DEFAULT_ADAPTER
from gui.widgets import FileRow, CollapsibleSection, StageParamEditor


class SrnaTab(QWidget):
    """
    sRNA-seq mode tab widget.

    Contains all input widgets, stage selectors, and advanced parameter
    editors for the sRNA-seq pipeline mode.
    """

    def __init__(self, stage_param_editors: Dict[str, "StageParamEditor"], parent=None) -> None:
        super().__init__(parent)
        self.stage_param_editors = stage_param_editors
        self._build()

    def _build(self) -> None:
        layout = QVBoxLayout(self)

        # grp_run
        grp_run = QGroupBox("Run naming / output")
        frm_run = QFormLayout(grp_run)
        self.sample_id = QLineEdit("TEST1")
        self.out_root = FileRow("Output root folder", "dir", "e.g., results/TEST1_run")
        self.out_root.setText(str(Path("results") / "TEST1_gui_run"))
        frm_run.addRow("Sample ID", self.sample_id)
        frm_run.addRow(self.out_root)

        # grp_inputs
        grp_inputs = QGroupBox("Inputs (sRNA-seq)")
        grid = QGridLayout(grp_inputs)

        self.fastq = FileRow("FASTQ(.gz)", "file", "reads.fastq.gz")
        self.bowtie_index_dir = FileRow("Bowtie1 genome index folder", "dir", "refs/genome/")
        self.bowtie_index_base = QLineEdit("hg38main")
        self.blocklist_index_dir = FileRow("Blocklist index folder", "dir", "refs/indexes/blocklist/")
        self.blocklist_index_base = QLineEdit("rfam_trna")
        self.blocklist_name = QLineEdit("rfam")
        self.blocklist_enable = QCheckBox("Enable blocklist")
        self.blocklist_enable.setChecked(True)
        self.genome_fa = FileRow("Genome FASTA", "file", "refs/genome/hg38.main.fa")
        self.repeat_bed = FileRow("Repeat BED (repClass)", "file", "refs/genome/hg38.rmsk.repClass.bed")
        self.mirgenedb_gff = FileRow("MirGeneDB GFF", "file", "refs/known/hsa_mirgene.gff")
        self.mirbase_gff = FileRow("miRBase GFF3", "file", "refs/known/hsa_mirbase.gff3")
        self.rf_model = FileRow("Pre-miRNA RF model", "file", "models/hsa_premirna_rf_v1.1_sigmoid.pkl")
        self.mature_model = FileRow("Mature XGBRanker model", "file", "models/hsa_mature_xgbrank_len18_26_v4.pkl")

        r = 0
        grid.addWidget(self.fastq, r, 0, 1, 2); r += 1
        grid.addWidget(self.bowtie_index_dir, r, 0, 1, 2); r += 1
        grid.addWidget(QLabel("Bowtie genome index basename"), r, 0)
        grid.addWidget(self.bowtie_index_base, r, 1); r += 1
        grid.addWidget(self.blocklist_enable, r, 0, 1, 2); r += 1
        grid.addWidget(self.blocklist_index_dir, r, 0, 1, 2); r += 1
        grid.addWidget(QLabel("Blocklist index basename"), r, 0)
        grid.addWidget(self.blocklist_index_base, r, 1); r += 1
        grid.addWidget(QLabel("Blocklist name"), r, 0)
        grid.addWidget(self.blocklist_name, r, 1); r += 1
        grid.addWidget(self.genome_fa, r, 0, 1, 2); r += 1
        grid.addWidget(self.repeat_bed, r, 0, 1, 2); r += 1
        grid.addWidget(self.mirgenedb_gff, r, 0, 1, 2); r += 1
        grid.addWidget(self.mirbase_gff, r, 0, 1, 2); r += 1
        grid.addWidget(self.rf_model, r, 0, 1, 2); r += 1
        grid.addWidget(self.mature_model, r, 0, 1, 2); r += 1

        # v1.1 analysis options
        self.opt_read_evidence = QCheckBox("Read evidence + multi-mapper placement for novel calls (v1.1, recommended)")
        self.opt_read_evidence.setChecked(True)
        self.opt_read_evidence.setToolTip("fastq-to-peaks --mmap-local and peaks-to-finalists --read-evidence-reads "
                                          "(see docs/READ_EVIDENCE_RULES.md)")
        self.opt_fix_known = QCheckBox("Keep Known-Confirmed miRNAs skipped by candidates-filter (bug fix)")
        self.opt_fix_known.setChecked(True)
        self.opt_best_hairpin = QCheckBox("Report highest-scoring hairpin per candidate (bug fix)")
        self.opt_best_hairpin.setChecked(True)
        self.opt_annotation_free = QCheckBox("Annotation-free (de novo) mode: do not use MirGeneDB/miRBase")
        self.opt_annotation_free.setChecked(False)
        for cb in (self.opt_read_evidence, self.opt_fix_known, self.opt_best_hairpin, self.opt_annotation_free):
            grid.addWidget(cb, r, 0, 1, 2); r += 1

        # Advanced toggle + collapsible params
        adv_bar = QWidget()
        adv_bar_l = QHBoxLayout(adv_bar)
        adv_bar_l.setContentsMargins(0, 0, 0, 0)
        self.adv_toggle = QCheckBox("Show advanced parameters")
        self.adv_toggle.setChecked(False)
        adv_bar_l.addWidget(self.adv_toggle)
        adv_bar_l.addStretch(1)

        grp_params = QGroupBox("Advanced parameters (sRNA-seq)")
        grp_params.setVisible(False)
        prm = QGridLayout(grp_params)
        self.adv_toggle.toggled.connect(grp_params.setVisible)

        self.threads = QSpinBox(); self.threads.setRange(1, 256); self.threads.setValue(16)
        self.adapter = QLineEdit(DEFAULT_ADAPTER)
        self.use_scipy = QCheckBox("Use SciPy peak calling"); self.use_scipy.setChecked(False)
        self.smooth_w = QSpinBox(); self.smooth_w.setRange(0, 99); self.smooth_w.setValue(1)
        self.peak_distance = QSpinBox(); self.peak_distance.setRange(1, 500); self.peak_distance.setValue(5)
        self.scipy_width_min = QSpinBox(); self.scipy_width_min.setRange(1, 50); self.scipy_width_min.setValue(2)
        self.pad1 = QSpinBox(); self.pad1.setRange(10, 1000); self.pad1.setValue(70)
        self.pad2 = QSpinBox(); self.pad2.setRange(10, 1000); self.pad2.setValue(100)
        self.species = QLineEdit("hsa")
        self.feature_set = QComboBox(); self.feature_set.addItems(["extended", "core36"])
        self.tier2 = QCheckBox("Tier2 (soft-gated)"); self.tier2.setChecked(True)

        row = 0
        prm.addWidget(QLabel("Threads"), row, 0); prm.addWidget(self.threads, row, 1)
        prm.addWidget(QLabel("Species"), row, 2); prm.addWidget(self.species, row, 3); row += 1
        prm.addWidget(QLabel("Adapter"), row, 0); prm.addWidget(self.adapter, row, 1, 1, 3); row += 1
        prm.addWidget(self.use_scipy, row, 0, 1, 2)
        prm.addWidget(QLabel("Smooth w"), row, 2); prm.addWidget(self.smooth_w, row, 3); row += 1
        prm.addWidget(QLabel("Peak distance"), row, 0); prm.addWidget(self.peak_distance, row, 1)
        prm.addWidget(QLabel("SciPy width min"), row, 2); prm.addWidget(self.scipy_width_min, row, 3); row += 1
        prm.addWidget(QLabel("Pads"), row, 0)
        pad_box = QWidget(); pad_l = QHBoxLayout(pad_box); pad_l.setContentsMargins(0, 0, 0, 0)
        pad_l.addWidget(self.pad1); pad_l.addWidget(QLabel(",")); pad_l.addWidget(self.pad2); pad_l.addStretch(1)
        prm.addWidget(pad_box, row, 1)
        prm.addWidget(QLabel("Feature set"), row, 2); prm.addWidget(self.feature_set, row, 3); row += 1
        prm.addWidget(self.tier2, row, 0, 1, 2); row += 1

        prm.addWidget(QLabel("--- Parallelism ---"), row, 0, 1, 4); row += 1
        self.parallel_jobs = QSpinBox()
        self.parallel_jobs.setRange(1, 128)
        self.parallel_jobs.setValue(1)
        self.parallel_jobs.setToolTip("Number of parallel workers (1 = sequential)")
        self.parallel_backend = QComboBox()
        self.parallel_backend.addItems(["process", "thread"])
        self.parallel_backend.setToolTip("Parallelization backend")
        self.parallel_tmpdir = QLineEdit()
        self.parallel_tmpdir.setPlaceholderText("(system default)")
        self.parallel_tmpdir.setToolTip("Temporary directory for parallel workers")
        prm.addWidget(QLabel("Jobs"), row, 0); prm.addWidget(self.parallel_jobs, row, 1)
        prm.addWidget(QLabel("Backend"), row, 2); prm.addWidget(self.parallel_backend, row, 3); row += 1
        prm.addWidget(QLabel("Tmpdir"), row, 0); prm.addWidget(self.parallel_tmpdir, row, 1, 1, 3); row += 1

        # Stage checkboxes
        grp_stages = QGroupBox("Stages (sRNA-seq)")
        st = QGridLayout(grp_stages)

        self.st_fastq_to_peaks = QCheckBox("01 fastq-to-peaks (Stage 1-8)")
        self.st_peaks_to_known_early = QCheckBox("01b peaks-to-known-early (fast pre-filter)")
        self.st_peaks_to_known_early.setToolTip(
            "Label peaks as Known-Confirmed before scoring to skip RNAfold on already-confirmed miRNAs"
        )
        self.st_candidates_filter = QCheckBox("01c candidates-filter (skip Known-Confirmed)")
        self.st_candidates_filter.setToolTip(
            "Remove Known-Confirmed candidates from scoring input — requires 01b"
        )
        self.st_candidates_to_scored = QCheckBox("02 candidates-to-scored (Stage 9)")
        self.st_scored_to_peaks = QCheckBox("03 scored-to-peaks (Stage 9.5)")
        self.st_peaks_to_known = QCheckBox("04 peaks-to-known (Stage 10)")
        self.st_peaks_to_finalists = QCheckBox("05 peaks-to-finalists (Stage 11)")
        self.st_finalists_to_struct = QCheckBox("06 finalists-to-struct (Stage 12)")
        self.st_predict_mature = QCheckBox("07 predict-mature (mature XGBRanker)")
        self.st_final_candidates = QCheckBox("08 final-candidates (Stage 13 merge)")
        self.st_final_report = QCheckBox("08b final-report (Stage 14: summary + merged rejects)")
        self.st_make_report = QCheckBox("09 make-report (HTML+PDF)")

        for cb in [
            self.st_fastq_to_peaks, self.st_peaks_to_known_early, self.st_candidates_filter,
            self.st_candidates_to_scored, self.st_scored_to_peaks, self.st_peaks_to_known,
            self.st_peaks_to_finalists, self.st_finalists_to_struct, self.st_predict_mature,
            self.st_final_candidates, self.st_final_report, self.st_make_report,
        ]:
            cb.setChecked(True)

        st.addWidget(self.st_fastq_to_peaks, 0, 0, 1, 2)
        st.addWidget(self.st_peaks_to_known_early, 1, 0, 1, 2)
        st.addWidget(self.st_candidates_filter, 2, 0, 1, 2)
        st.addWidget(self.st_candidates_to_scored, 3, 0, 1, 2)
        st.addWidget(self.st_scored_to_peaks, 4, 0, 1, 2)
        st.addWidget(self.st_peaks_to_known, 5, 0, 1, 2)
        st.addWidget(self.st_peaks_to_finalists, 6, 0, 1, 2)
        st.addWidget(self.st_finalists_to_struct, 7, 0, 1, 2)
        st.addWidget(self.st_predict_mature, 8, 0, 1, 2)
        st.addWidget(self.st_final_candidates, 9, 0, 1, 2)
        st.addWidget(self.st_final_report, 10, 0, 1, 2)
        st.addWidget(self.st_make_report, 11, 0, 1, 2)

        # Stage-specific advanced params
        self.adv_stage_params_container = QWidget()
        adv_stage_layout = QVBoxLayout(self.adv_stage_params_container)
        adv_stage_layout.setContentsMargins(0, 5, 0, 0)
        adv_stage_layout.setSpacing(2)

        stage_display_names = {
            "fastq-to-peaks": "Stage 1-8: fastq-to-peaks",
            "candidates-to-scored": "Stage 9: candidates-to-scored",
            "peaks-to-known": "Stage 10: peaks-to-known",
            "peaks-to-finalists": "Stage 11: peaks-to-finalists",
            "predict-mature": "Stage 7: predict-mature",
        }

        for stage_name, params in STAGE_PARAMS.items():
            display_name = stage_display_names.get(stage_name, stage_name)
            section = CollapsibleSection(display_name)
            editor = StageParamEditor(stage_name, params)
            section.add_widget(editor)
            adv_stage_layout.addWidget(section)
            self.stage_param_editors[stage_name] = editor

        self.adv_stage_params_container.setVisible(False)
        self.adv_toggle.toggled.connect(self.adv_stage_params_container.setVisible)

        layout.addWidget(grp_run)
        layout.addWidget(grp_inputs)
        layout.addWidget(adv_bar)
        layout.addWidget(grp_params)
        layout.addWidget(grp_stages)
        layout.addWidget(self.adv_stage_params_container)
        layout.addStretch(1)

    def make_scrollable(self) -> QScrollArea:
        """Wrap this tab in a QScrollArea."""
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        scroll.setWidget(self)
        return scroll


class SeqOnlyTab(QWidget):
    """
    Sequence-only mode tab widget.

    Contains inputs for the score-fasta workflow with optional
    mature prediction and report generation.
    """

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.stage_param_editors: Dict[str, "StageParamEditor"] = {}
        self._build()

    def _build(self) -> None:
        layout = QVBoxLayout(self)

        seq_run = QGroupBox("Sequence-only: score-fasta (+optional mature prediction)")
        seq_frm = QFormLayout(seq_run)

        self.seq_fasta = FileRow("Input FASTA", "file", "candidates.fa")
        self.seq_model = FileRow("RF model", "file", "models/hsa_premirna_rf_v1.1_sigmoid.pkl")
        self.seq_out_dir = FileRow("Output Folder", "dir", str(Path.cwd()))
        self.seq_out_name = QLineEdit("out.scored.tsv")
        self.seq_species = QLineEdit("hsa")
        self.seq_feature_set = QComboBox(); self.seq_feature_set.addItems(["extended", "core36"])
        self.seq_tier2 = QCheckBox("Enable tier2 filters")
        self.seq_tier2.setChecked(True)

        self.seq_do_mature = QCheckBox("Also run predict-mature miRNA")
        self.seq_mature_model = FileRow("Mature model", "file", "models/hsa_mature_xgbrank_len18_26_v4.pkl")
        self.seq_mature_name = QLineEdit("mature_predictions.tsv")

        self.seq_make_report = QCheckBox("Generate HTML+PDF report after scoring")
        self.seq_make_report.setChecked(True)
        self.seq_make_report.setToolTip(
            "Runs make-report-seqonly to produce report.html and report.pdf"
        )

        seq_frm.addRow(self.seq_fasta)
        seq_frm.addRow(self.seq_model)

        line1 = QWidget(); line1.setFixedHeight(1); line1.setStyleSheet("background-color: #cccccc;")
        seq_frm.addRow(line1)

        seq_frm.addRow(self.seq_out_dir)
        seq_frm.addRow("Output Filename", self.seq_out_name)
        seq_frm.addRow("Species", self.seq_species)
        seq_frm.addRow("Feature set", self.seq_feature_set)
        seq_frm.addRow(self.seq_tier2)

        line2 = QWidget(); line2.setFixedHeight(1); line2.setStyleSheet("background-color: #cccccc;")
        seq_frm.addRow(line2)

        seq_frm.addRow(self.seq_do_mature)
        seq_frm.addRow(self.seq_mature_model)
        seq_frm.addRow("Mature Filename", self.seq_mature_name)

        line3 = QWidget(); line3.setFixedHeight(1); line3.setStyleSheet("background-color: #cccccc;")
        seq_frm.addRow(line3)
        seq_frm.addRow(self.seq_make_report)

        # Advanced params
        seq_adv_toggle = QCheckBox("Show advanced parameters")
        seq_adv_toggle.setChecked(False)

        self.seq_adv_container = QWidget()
        seq_adv_layout = QVBoxLayout(self.seq_adv_container)
        seq_adv_layout.setContentsMargins(0, 5, 0, 0)
        seq_adv_layout.setSpacing(2)

        if "score-fasta" in STAGE_PARAMS:
            section = CollapsibleSection("score-fasta parameters")
            editor = StageParamEditor("score-fasta", STAGE_PARAMS["score-fasta"])
            section.add_widget(editor)
            seq_adv_layout.addWidget(section)
            self.stage_param_editors["score-fasta"] = editor

        seq_par_section = CollapsibleSection("Parallelism")
        par_w = QWidget()
        par_l = QGridLayout(par_w)
        par_l.setContentsMargins(5, 5, 5, 5)

        self.seq_threads = QSpinBox()
        self.seq_threads.setRange(1, 256)
        self.seq_threads.setValue(1)
        self.seq_threads.setToolTip("Number of parallel workers")

        self.seq_backend = QComboBox()
        self.seq_backend.addItems(["process", "thread", "external"])
        self.seq_backend.setToolTip("Parallelization backend")

        par_l.addWidget(QLabel("Threads"), 0, 0)
        par_l.addWidget(self.seq_threads, 0, 1)
        par_l.addWidget(QLabel("Backend"), 0, 2)
        par_l.addWidget(self.seq_backend, 0, 3)

        seq_par_section.add_widget(par_w)
        seq_adv_layout.addWidget(seq_par_section)

        self.seq_adv_container.setVisible(False)
        seq_adv_toggle.toggled.connect(self.seq_adv_container.setVisible)

        layout.addWidget(seq_run)
        layout.addWidget(seq_adv_toggle)
        layout.addWidget(self.seq_adv_container)
        layout.addStretch(1)

    def make_scrollable(self) -> QScrollArea:
        """Wrap this tab in a QScrollArea."""
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.NoFrame)
        scroll.setWidget(self)
        return scroll