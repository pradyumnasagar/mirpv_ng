#!/usr/bin/env python3
"""
miRPV-NG GUI (single-file) — PySide6 wrapper that runs miRPV-NG stages via subprocess.

Fixes vs earlier version:
1) Bowtie / blocklist "index prefix" validation:
   - user selects INDEX FOLDER (dir) + BASENAME (string)
   - GUI validates folder/basename*.ebwt exists
   - CLI receives prefix: folder/basename

2) rejects.merged.tsv not selectable:
   - report step assumes: OUTROOT/09_final_report/rejects.merged.tsv

Run:
  python mirpv_ng_gui.py

Requires:
  pip/conda install pyside6
"""

from __future__ import annotations

import json
import subprocess
import sys
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Dict, Any

from PySide6.QtCore import Qt, QProcess, QProcessEnvironment, QUrl, QObject, Signal
from PySide6.QtGui import QAction, QDesktopServices, QFont, QPixmap
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QLabel, QLineEdit, QPushButton, QFileDialog, QComboBox, QGroupBox, QCheckBox,
    QSpinBox, QDoubleSpinBox, QTextEdit, QMessageBox, QTabWidget, QFormLayout, QProgressBar,
    QSplitter, QSizePolicy, QScrollArea, QFrame
)

# gui.config holds STAGE_PARAMS / DEFAULT_ADAPTER — shared by both modules to
# break the import cycle between mirpv.py and gui/tabs.py
from gui.config import STAGE_PARAMS, DEFAULT_ADAPTER
from gui.widgets import FileRow, CollapsibleSection, StageParamEditor
from gui.tabs import SrnaTab, SeqOnlyTab

APP_TITLE = "miRPV-NG"
LOGO_FILENAME = "miRPV.png"

# =============================================================================
# STAGE PARAMETERS CONFIGURATION
# (now imported from gui.config to break circular imports with gui/tabs.py)
# Kept here as a reference — actual definition is in gui/config.py
# =============================================================================

def ensure_dir(p: Path) -> None:
    p.mkdir(parents=True, exist_ok=True)


def path_text(s: str) -> str:
    return s.strip()


def must_exist_file(p: str, label: str) -> Path:
    pp = Path(p.strip())
    if not pp.exists():
        raise FileNotFoundError(f"{label} not found: {pp}")
    if pp.is_dir():
        raise FileNotFoundError(f"{label} must be a file, got directory: {pp}")
    return pp


def must_exist_dir(p: str, label: str) -> Path:
    pp = Path(p.strip())
    if not pp.exists():
        raise FileNotFoundError(f"{label} not found: {pp}")
    if not pp.is_dir():
        raise FileNotFoundError(f"{label} must be a directory, got file: {pp}")
    return pp


def validate_bowtie1_index_prefix(index_dir: Path, basename: str, label: str) -> str:
    base = basename.strip()
    if not base:
        raise ValueError(f"{label} basename is required (e.g., hg38).")
    # Bowtie1 builds .ebwt files; check any matching exists
    hits = list(index_dir.glob(f"{base}*.ebwt"))
    if not hits:
        # also allow if user entered full prefix path as basename by mistake
        alt = index_dir / base
        hits2 = list(index_dir.glob(f"{alt.name}*.ebwt"))
        raise FileNotFoundError(
            f"{label} not found: expected files like {index_dir}/{base}*.ebwt\n"
            f"Found none."
        )
    # return prefix for bowtie: "<dir>/<basename>"
    return str(index_dir / base)


@dataclass
class CmdSpec:
    name: str
    cmd: List[str]
    workdir: Optional[Path] = None


class Runner(QObject):
    started = Signal(str, list)              # stage name, cmd
    output = Signal(str)                     # line
    finished_stage = Signal(str, int)        # stage name, return code
    finished_all = Signal(bool)              # ok
    status = Signal(str)                     # status line

    def __init__(self) -> None:
        super().__init__()
        self._queue: List[CmdSpec] = []
        self._proc: Optional[QProcess] = None
        self._current: Optional[CmdSpec] = None
        self._stopping: bool = False

    def is_running(self) -> bool:
        return self._proc is not None and self._proc.state() != QProcess.NotRunning

    def stop(self) -> None:
        self._stopping = True
        if self._proc is None:
            return
        self.status.emit("Stopping…")
        try:
            self._proc.terminate()
        except Exception:
            pass

    def run_queue(self, cmds: List[CmdSpec]) -> None:
        if self.is_running():
            raise RuntimeError("Runner is already running.")
        self._stopping = False
        self._queue = list(cmds)
        self._run_next()

    def _run_next(self) -> None:
        if self._stopping:
            self._queue.clear()
            self._current = None
            self._cleanup_proc()
            self.finished_all.emit(False)
            return

        if not self._queue:
            self._current = None
            self._cleanup_proc()
            self.finished_all.emit(True)
            return

        self._current = self._queue.pop(0)
        spec = self._current
        self._proc = QProcess()
        env = QProcessEnvironment.systemEnvironment()
        env.insert("PYTHONUNBUFFERED", "1")
        self._proc.setProcessEnvironment(env)
        self._proc.setProcessChannelMode(QProcess.MergedChannels)

        if spec.workdir is not None:
            self._proc.setWorkingDirectory(str(spec.workdir))

        self._proc.readyReadStandardOutput.connect(self._on_ready_read)
        self._proc.finished.connect(self._on_finished)
        self._proc.errorOccurred.connect(self._on_error)

        self.started.emit(spec.name, spec.cmd)
        self.status.emit(f"Running: {spec.name}")

        program = spec.cmd[0]
        args = spec.cmd[1:]
        self.output.emit(f"[DEBUG] Starting: {program} {' '.join(args[:3])}...\n")
        self._proc.start(program, args)

        if not self._proc.waitForStarted(5000):
            err_msg = self._proc.errorString() if self._proc else "Unknown error"
            self.output.emit(f"[ERROR] Failed to start process: {program}\n")
            self.output.emit(f"[ERROR] Reason: {err_msg}\n")
            self.finished_stage.emit(spec.name, 127)
            self._run_next()

    def _on_error(self, error: QProcess.ProcessError) -> None:
        error_names = {
            QProcess.FailedToStart: "FailedToStart",
            QProcess.Crashed: "Crashed",
            QProcess.Timedout: "Timedout",
            QProcess.WriteError: "WriteError",
            QProcess.ReadError: "ReadError",
            QProcess.UnknownError: "UnknownError",
        }
        self.output.emit(f"[ERROR] Process error: {error_names.get(error, error)}\n")

    def _on_ready_read(self) -> None:
        if self._proc is None:
            return
        data = bytes(self._proc.readAllStandardOutput()).decode(errors="replace")
        for line in data.splitlines(True):
            self.output.emit(line)

    def _on_finished(self, code: int, _status: QProcess.ExitStatus) -> None:
        spec = self._current
        if spec is None:
            return
        self.finished_stage.emit(spec.name, code)
        if self._stopping:
            self._queue.clear()
            self.finished_all.emit(False)
            self._cleanup_proc()
            return
        self._run_next()

    def _cleanup_proc(self) -> None:
        if self._proc is not None:
            try:
                self._proc.deleteLater()
            except Exception:
                pass
        self._proc = None


class FileRow(QWidget):
    def __init__(self, label: str, mode: str, placeholder: str = "") -> None:
        super().__init__()
        self.mode = mode  # "file" or "dir"
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(8)

        self.lbl = QLabel(label)
        self.lbl.setMinimumWidth(120)
        
        
        self.edit = QLineEdit()
        self.edit.setMinimumHeight(20)
        
        
        
        if placeholder:
            self.edit.setPlaceholderText(placeholder)
            self.edit.setMinimumWidth(200)
            self.edit.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            
        self.btn = QPushButton("Browse")
        self.btn.setMinimumWidth(90)
        self.btn.setMinimumHeight(44)
        self.btn.clicked.connect(self._browse)
        self.btn.setSizePolicy(QSizePolicy.Minimum, QSizePolicy.Fixed)

        lay.addWidget(self.lbl)
        lay.addWidget(self.edit, 1)
        lay.addWidget(self.btn)

    def text(self) -> str:
        return self.edit.text().strip()

    def setText(self, t: str) -> None:
        self.edit.setText(t)

    def _browse(self) -> None:
        if self.mode == "file":
            p, _ = QFileDialog.getOpenFileName(self, "Select file", self.text() or str(Path.cwd()))
            if p:
                self.setText(p)
        elif self.mode == "save":
            p, _ = QFileDialog.getSaveFileName(self, "Save as", self.text() or str(Path.cwd()))
            if p:
                self.setText(p)
        elif self.mode == "dir":
            p = QFileDialog.getExistingDirectory(self, "Select folder", self.text() or str(Path.cwd()))
            if p:
                self.setText(p)


class CollapsibleSection(QWidget):
    """A collapsible section with a toggle button and content area."""
    
    def __init__(self, title: str, parent=None) -> None:
        super().__init__(parent)
        
        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(0)
        
        # Header button
        self._toggle_btn = QPushButton(f"▶ {title}")
        self._toggle_btn.setStyleSheet("""
            QPushButton {
                text-align: left;
                padding: 6px 10px;
                background-color: #3a3a3a;
                border: none;
                border-radius: 3px;
                font-weight: bold;
            }
            QPushButton:hover {
                background-color: #4a4a4a;
            }
        """)
        self._toggle_btn.clicked.connect(self._toggle)
        self._layout.addWidget(self._toggle_btn)
        
        # Content area
        self._content = QWidget()
        self._content_layout = QVBoxLayout(self._content)
        self._content_layout.setContentsMargins(15, 5, 5, 5)
        self._content.setVisible(False)
        self._layout.addWidget(self._content)
        
        self._title = title
        self._expanded = False
    
    def content_layout(self) -> QVBoxLayout:
        return self._content_layout
    
    def add_widget(self, widget: QWidget) -> None:
        self._content_layout.addWidget(widget)
    
    def _toggle(self) -> None:
        self._expanded = not self._expanded
        self._content.setVisible(self._expanded)
        arrow = "▼" if self._expanded else "▶"
        self._toggle_btn.setText(f"{arrow} {self._title}")
    
    def set_expanded(self, expanded: bool) -> None:
        if self._expanded != expanded:
            self._toggle()


class StageParamEditor(QWidget):
    """
    Editor widget for stage parameters based on STAGE_PARAMS configuration.
    Creates appropriate widgets (spinbox, checkbox, lineedit) for each param.
    """
    
    def __init__(self, stage_name: str, params: List[Dict[str, Any]], parent=None) -> None:
        super().__init__(parent)
        self.stage_name = stage_name
        self.params = params
        self.widgets: Dict[str, QWidget] = {}
        
        layout = QGridLayout(self)
        layout.setContentsMargins(5, 5, 5, 5)
        layout.setSpacing(8)
        
        row = 0
        col = 0
        max_cols = 4  # 2 params per row (label + widget each)
        
        for param in params:
            flag = param["flag"]
            ptype = param["type"]
            default = param["default"]
            help_text = param.get("help", "")
            
            # Label
            label_text = flag.replace("--", "").replace("-", " ").title()
            label = QLabel(label_text + ":")
            label.setToolTip(f"{flag}: {help_text}")
            layout.addWidget(label, row, col)
            col += 1
            
            # Widget based on type
            if ptype == "int":
                widget = QSpinBox()
                widget.setRange(-10000, 100000)
                widget.setValue(default if default is not None else 0)
                widget.setToolTip(help_text)
            elif ptype == "float":
                widget = QDoubleSpinBox()
                widget.setRange(-10000.0, 100000.0)
                widget.setDecimals(3)
                widget.setValue(default if default is not None else 0.0)
                widget.setToolTip(help_text)
            elif ptype == "bool":
                widget = QCheckBox()
                widget.setChecked(bool(default))
                widget.setToolTip(help_text)
            else:  # str
                widget = QLineEdit()
                widget.setText(str(default) if default is not None else "")
                widget.setToolTip(help_text)
            
            layout.addWidget(widget, row, col)
            self.widgets[flag] = widget
            col += 1
            
            # Move to next row after 2 params
            if col >= max_cols:
                col = 0
                row += 1
    
    def get_cli_args(self) -> List[str]:
        """Get CLI arguments based on current widget values."""
        args = []
        for param in self.params:
            flag = param["flag"]
            ptype = param["type"]
            default = param["default"]
            widget = self.widgets.get(flag)
            
            if widget is None:
                continue
            
            if ptype == "int":
                value = widget.value()
                if value != default:
                    args.extend([flag, str(value)])
            elif ptype == "float":
                value = widget.value()
                if value != default:
                    args.extend([flag, str(value)])
            elif ptype == "bool":
                if widget.isChecked() and not default:
                    args.append(flag)
            else:  # str
                value = widget.text().strip()
                if value and value != str(default):
                    args.extend([flag, value])
        
        return args


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle(APP_TITLE)
        self.resize(1200, 760)

        self.runner = Runner()
        self.runner.started.connect(self._on_stage_started)
        self.runner.output.connect(self._on_output)
        self.runner.finished_stage.connect(self._on_stage_finished)
        self.runner.finished_all.connect(self._on_all_finished)
        self.runner.status.connect(self._set_status)

        self._report_html_to_open: Optional[Path] = None
        self._stages_total: int = 0
        self._stages_done: int = 0
        self.stage_param_editors: Dict[str, "StageParamEditor"] = {}

        self._build_ui()




    def _build_ui(self) -> None:
        act_quit = QAction("Quit", self)
        act_quit.triggered.connect(self.close)
        self.menuBar().addMenu("File").addAction(act_quit)

        root = QWidget()
        self.setCentralWidget(root)
        main = QVBoxLayout(root)
        main.setContentsMargins(10, 10, 10, 10)

        top = QHBoxLayout()
        self.mode = QComboBox()
        self.mode.addItems(["sRNA-seq mode", "Sequence-only mode"])
        self.mode.currentIndexChanged.connect(self._sync_mode)

        self.btn_run = QPushButton("Run selected stages")
        self.btn_run.clicked.connect(self._run_clicked)
        self.btn_stop = QPushButton("Stop")
        self.btn_stop.setEnabled(False)
        self.btn_stop.clicked.connect(self._stop_clicked)
        
         


        top.addWidget(QLabel("Mode:"))
        top.addWidget(self.mode)
        
        
        top.addStretch(1)
         # --- START LOGO  ---
        # Try to find the logo file (prefer package asset; fallback to local file)
        logo_path = None
        try:
            from importlib.resources import files as rfiles
            
            # The context manager returns a Traversable, but we need an actual file path
            # to pass to QPixmap. Using as_file() handles extracted assets.
            try:
                from importlib.resources import as_file
                with as_file(rfiles("mirpv_ng.assets").joinpath(LOGO_FILENAME)) as p:
                    if p.exists():
                        logo_path = Path(p)
            except Exception:
                pass
        except Exception:
            pass

        if logo_path is None or not logo_path.exists():
            # Fallback: look in ../mirpv_ng/assets
            logo_path = Path(__file__).resolve().parent.parent / "mirpv_ng" / "assets" / LOGO_FILENAME
            if not logo_path.exists():
                # another fallback just in case
                logo_path = Path(__file__).resolve().parent / LOGO_FILENAME

        lbl_logo = QLabel()
        lbl_logo.setAlignment(Qt.AlignCenter)
        lbl_logo.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)

        if logo_path.exists():
            # Load image
            pix = QPixmap(str(logo_path))
            if not pix.isNull():
                pix = pix.scaled(180, 60, Qt.KeepAspectRatio, Qt.SmoothTransformation)
                lbl_logo.setPixmap(pix)
            else:
                lbl_logo.setText(APP_TITLE)
                lbl_logo.setStyleSheet("font-size: 24px; font-weight: bold; color: #38bdf8;")
        else:
            # Fallback if image missing
            lbl_logo.setText(APP_TITLE)
            lbl_logo.setStyleSheet("font-size: 24px; font-weight: bold; color: #38bdf8;")

        top.addWidget(lbl_logo, 0, Qt.AlignCenter)
# --- END LOGO  ---
        top.addStretch(1)
        
        
        
        
#        top.addStretch(1)
        
        top.addWidget(self.btn_run)
        top.addWidget(self.btn_stop)

        splitter = QSplitter(Qt.Horizontal)

        # LEFT
        left = QWidget()
        left_layout = QVBoxLayout(left)
        left_layout.setContentsMargins(0, 0, 0, 0)

        self.tabs = QTabWidget()

        # ---------- sRNA-seq TAB ----------
        self.srna_tab = SrnaTab(self.stage_param_editors)
        self.tabs.addTab(self.srna_tab.make_scrollable(), "sRNA-seq")

        self.seq_tab = SeqOnlyTab()
        self.tabs.addTab(self.seq_tab.make_scrollable(), "Sequence-only")

        left_layout.addWidget(self.tabs)

        # RIGHT: log
        right = QWidget()
        right_layout = QVBoxLayout(right)
        right_layout.setContentsMargins(0, 0, 0, 0)

        self.progress = QProgressBar()
        self.progress.setRange(0, 100)
        self.progress.setValue(0)

        self.status = QLabel("Ready.")
        self.log = QTextEdit()
        self.log.setReadOnly(True)
        mono = QFont("Monospace"); mono.setStyleHint(QFont.TypeWriter)
        self.log.setFont(mono)

        # --- Command Preview ---
        preview_label = QLabel("Command Preview:")
        preview_label.setStyleSheet("font-weight: bold; margin-top: 6px;")
        self.cmd_preview = QTextEdit()
        self.cmd_preview.setReadOnly(True)
        self.cmd_preview.setMaximumHeight(80)
        self.cmd_preview.setFont(QFont("Monospace"))
        self.cmd_preview.setPlaceholderText("Click 'Preview' to see the command...")

        btnrow = QHBoxLayout()
        self.btn_clear = QPushButton("Clear log")
        self.btn_clear.clicked.connect(lambda: self.log.clear())
        self.btn_preview = QPushButton("Preview")
        self.btn_preview.setToolTip("Show the CLI command that will be run")
        self.btn_preview.clicked.connect(self._update_preview)
        self.btn_export_config = QPushButton("Export Config")
        self.btn_export_config.setToolTip("Save current settings to a JSON config file")
        self.btn_export_config.clicked.connect(self._export_config)
        
        self.btn_import_config = QPushButton("Import Config")
        self.btn_import_config.setToolTip("Load settings from a JSON config file")
        self.btn_import_config.clicked.connect(self._import_config)

        self.btn_open_report = QPushButton("Open report.html")
        self.btn_open_report.setEnabled(False)
        self.btn_open_report.clicked.connect(self._open_report_html)
        
        btnrow.addWidget(self.btn_clear)
        btnrow.addWidget(self.btn_preview)
        btnrow.addWidget(self.btn_export_config)
        btnrow.addWidget(self.btn_import_config)
        btnrow.addStretch(1)
        btnrow.addWidget(self.btn_open_report)

        right_layout.addWidget(self.progress)
        right_layout.addWidget(self.status)
        right_layout.addWidget(preview_label)
        right_layout.addWidget(self.cmd_preview)
        right_layout.addLayout(btnrow)
        right_layout.addWidget(self.log, 1)

        splitter.addWidget(left)
        splitter.addWidget(right)
        splitter.setStretchFactor(0, 3)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([800, 400])

        main.addLayout(top)
        main.addWidget(splitter, 1)

        self._sync_mode()
        self._sync_seq_mature_enabled()


    # ------------------- sync helpers -------------------

    def _sync_mode(self) -> None:
        # 0: sRNA-seq, 1: sequence-only
        self.tabs.setCurrentIndex(self.mode.currentIndex())

    def _sync_seq_mature_enabled(self) -> None:
        en = self.seq_tab.seq_do_mature.isChecked()
        self.seq_tab.seq_mature_model.setEnabled(en)
        self.seq_tab.seq_mature_name.setEnabled(en)

    # ------------------- runner hooks -------------------

    def _append(self, text: str) -> None:
        """Append text to the log widget."""
        self.log.moveCursor(self.log.textCursor().End)
        self.log.insertPlainText(text)
        self.log.moveCursor(self.log.textCursor().End)






    # ------------------- button actions -------------------

    def _stop_clicked(self) -> None:
        self.runner.stop()
        self.btn_stop.setEnabled(False)

    def _run_clicked(self) -> None:
        if self.runner.is_running():
            QMessageBox.warning(self, "Running", "A run is already in progress.")
            return

        try:
            self.btn_open_report.setEnabled(False)
            self._report_html_to_open = None
            cmds = self._build_commands()
        except Exception as e:
            QMessageBox.critical(self, "Invalid configuration", str(e))
            return

        if not cmds:
            QMessageBox.information(self, "Nothing to do", "No stages selected.")
            return

        self.log.append("[GUI] Starting run…\n")
        self.log.append(f"[GUI] Total stages: {len(cmds)}\n")
        self._stages_total = len(cmds)
        self._stages_done = 0
        self.btn_run.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.progress.setValue(0)

        self.runner.run_queue(cmds)


    def _build_commands(self) -> List[CmdSpec]:
        cmds: List[CmdSpec] = []

        # ==========================================
        # MODE 1: SEQUENCE-ONLY
        # ==========================================
        if self.mode.currentIndex() == 1:
            st = self.seq_tab
            fasta = must_exist_file(st.seq_fasta.text(), "Input FASTA")
            model = must_exist_file(st.seq_model.text(), "RF model")

            # Output Paths
            out_dir = Path(st.seq_out_dir.text() or ".")
            out_name = st.seq_out_name.text().strip() or "out.scored.tsv"
            out_tsv = out_dir / out_name
            ensure_dir(out_tsv.parent)

            # 1. Score Fasta Command
            cmd = [sys.executable, "-m", "mirpv_ng.cli",
                "score-fasta",
                "--model", str(model),
                "--fasta", str(fasta),
                "--out", str(out_tsv),
                "--species", (st.seq_species.text().strip() or "hsa"),
                "--feature-set", st.seq_feature_set.currentText(),
            ]
            if st.seq_tier2.isChecked():
                cmd.append("--tier2")

            # Parallelism
            threads = st.seq_threads.value()
            if threads > 1:
                cmd.extend(["--threads", str(threads)])
                cmd.extend(["--backend", st.seq_backend.currentText()])

            # Advanced stage params for score-fasta
            if "score-fasta" in self.stage_param_editors:
                cmd.extend(self.stage_param_editors["score-fasta"].get_cli_args())

            cmds.append(CmdSpec(name="score-fasta", cmd=cmd))

            # 2. Mature Prediction Command (Optional)
            m_out = None
            if st.seq_do_mature.isChecked():
                m_model = must_exist_file(st.seq_mature_model.text(), "Mature model")
                m_name = st.seq_mature_name.text().strip() or "mature_predictions.tsv"
                m_out = out_dir / m_name

                cmd2 = [sys.executable, "-m", "mirpv_ng.cli",
                    "predict-mature",
                    "--mature-model", str(m_model),
                    "--fasta", str(fasta),
                    "--out", str(m_out),
                ]
                # Add predict-mature advanced params
                if "predict-mature" in self.stage_param_editors:
                    cmd2.extend(self.stage_param_editors["predict-mature"].get_cli_args())
                cmds.append(CmdSpec(name="predict-mature", cmd=cmd2))

            # 3. Sequence-only report
            if st.seq_make_report.isChecked():
                out_name_base = (st.seq_out_name.text().strip() or "scored.tsv").replace(".tsv", "")
                report_dir = out_dir / f"{out_name_base}_report"
                m_tsv_for_report = str(m_out) if m_out else ""
                cmd3 = [
                    sys.executable, "-m", "mirpv_ng.cli", "make-report-seqonly",
                    "--scored-tsv", str(out_tsv),
                    "--sample-id", out_name_base,
                    "--outdir", str(report_dir),
                ]
                if m_tsv_for_report:
                    cmd3 += ["--mature-tsv", m_tsv_for_report]
                cmds.append(CmdSpec(name="seqonly-report", cmd=cmd3))
                self._report_html_to_open = report_dir / "report.html"

            return cmds


        # sRNA-seq mode
        st = self.srna_tab
        sample = st.sample_id.text().strip()
        if not sample:
            raise ValueError("Sample ID is required.")
        outroot = Path(st.out_root.text())
        ensure_dir(outroot)

        fastq = must_exist_file(st.fastq.text(), "FASTQ")
        genome_fa = must_exist_file(st.genome_fa.text(), "Genome FASTA")
        repeat_bed = must_exist_file(st.repeat_bed.text(), "Repeat BED")
        annotation_free = st.opt_annotation_free.isChecked()
        read_evidence = st.opt_read_evidence.isChecked()
        if annotation_free:
            mirgenedb_gff = mirbase_gff = None
            known_args: List[str] = []
        else:
            mirgenedb_gff = must_exist_file(st.mirgenedb_gff.text(), "MirGeneDB GFF")
            mirbase_gff = must_exist_file(st.mirbase_gff.text(), "miRBase GFF3")
            known_args = ["--mirgenedb-gff", str(mirgenedb_gff), "--mirbase-gff", str(mirbase_gff)]
        rf_model = must_exist_file(st.rf_model.text(), "Pre-miRNA RF model")
        mature_model = must_exist_file(st.mature_model.text(), "Mature model")

        # Bowtie genome index prefix = dir + base
        bowtie_dir = must_exist_dir(st.bowtie_index_dir.text(), "Bowtie genome index folder")
        bowtie_base = st.bowtie_index_base.text().strip()
        bowtie_prefix = validate_bowtie1_index_prefix(bowtie_dir, bowtie_base, "Bowtie genome index")

        # Blocklist index prefix = dir + base (optional)
        blocklist_prefix: Optional[str] = None
        if st.blocklist_enable.isChecked():
            blk_dir = must_exist_dir(st.blocklist_index_dir.text(), "Blocklist index folder")
            blk_base = st.blocklist_index_base.text().strip()
            blocklist_prefix = validate_bowtie1_index_prefix(blk_dir, blk_base, "Blocklist index")
        blocklist_name = st.blocklist_name.text().strip() or "rfam"

        threads = int(st.threads.value())
        adapter = st.adapter.text().strip()
        if not adapter:
            raise ValueError("Adapter is required.")

        pads = [int(st.pad1.value()), int(st.pad2.value())]
        if pads[0] == pads[1]:
            raise ValueError("Pads must be two different integers (e.g., 70 and 100).")

        use_scipy = st.use_scipy.isChecked()
        smooth_w = int(st.smooth_w.value())
        peak_dist = int(st.peak_distance.value())
        scipy_width_min = int(st.scipy_width_min.value())

        species = st.species.text().strip() or "hsa"
        feature_set = st.feature_set.currentText()
        tier2 = st.tier2.isChecked()

        # stage folders
        s01     = outroot / "01_fastq_to_peaks"
        s01b    = outroot / "01b_peaks_to_known_early"
        s01c    = outroot / "01c_candidates_filter"
        s02     = outroot / "02_candidates_to_scored"
        s03     = outroot / "03_scored_to_peaks"
        s04     = outroot / "04_peaks_to_known"
        s05     = outroot / "05_peaks_to_finalists"
        s06     = outroot / "06_finalists_to_struct"
        s07     = outroot / "07_mature_prediction"
        s08     = outroot / "08_final_candidates"
        s09_final = outroot / "09_final_report"
        s10_report = outroot / "10_report"

        # raw candidates from fastq-to-peaks
        candidates_tsv_raw = s01 / "candidates.tsv"
        candidates_fa_raw  = s01 / "candidates.fa"
        # after candidates-filter (if enabled)
        candidates_tsv_filt = s01c / "candidates.filtered.tsv"
        candidates_fa_filt  = s01c / "candidates.filtered.fa"
        # peaks from fastq-to-peaks (for early annotation)
        peaks_tsv_raw       = s01 / f"{sample}.peaks.tsv"   # fastq-to-peaks writes <sample>.peaks.tsv
        placed_reads        = s01 / "placed_reads.tsv.gz"
        peaks_known_early_tsv = s01b / "peaks.known_early.tsv"

        candidates_scored_tsv = s02 / "candidates.scored.tsv"
        peaks_scored_tsv      = s03 / "peaks.scored.tsv"
        peaks_known_tsv       = s04 / "peaks.known.tsv"
        strict_finalists_tsv  = s05 / "strict_finalists.tsv"
        candidates_struct_tsv = s06 / "candidates_struct.tsv"
        candidates_struct_fa  = s06 / "candidates_struct.fa"
        mature_predictions_tsv = s07 / "mature_predictions.tsv"
        final_candidates_tsv  = s08 / "final_candidates.tsv"
        rejects_merged_tsv    = s09_final / "rejects.merged.tsv"
        report_html           = s10_report / "report.html"

        cmds: List[CmdSpec] = []

        if st.st_fastq_to_peaks.isChecked():
            ensure_dir(s01)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "fastq-to-peaks",
                "--fastq", str(fastq),
                "--sample-id", sample,
                "--outdir", str(s01),
                "--bowtie-index", bowtie_prefix,
                "--threads", str(threads),
                "--adapter", adapter,
                "--repeat-bed", str(repeat_bed),
                "--genome-fasta", str(genome_fa),
                "--pads", str(pads[0]), str(pads[1]),
                "--no-bam",   # BAM conversion of bowtie text output is broken upstream
                # run_pipe.sh / v1.1 defaults
                "--max-multimaps", "50", "--island-gap", "50", "--min-depth", "5", "--min-cpm", "0.5",
                "--fallback-prom-frac", "0.00", "--support-window", "15", "--hard-frac-20-24", "0.0",
            ]
            if not use_scipy:
                cmd += ["--smooth-w", str(smooth_w), "--peak-distance", str(peak_dist)]
            if read_evidence:
                cmd += ["--mmap-local", "--placed-reads-out", str(placed_reads)]
            if blocklist_prefix is not None:
                cmd += ["--blocklist-index", blocklist_prefix, "--blocklist-name", blocklist_name]
            if use_scipy:
                cmd += [
                    "--use-scipy",
                    "--smooth-w", str(smooth_w),
                    "--peak-distance", str(peak_dist),
                    "--scipy-width-min", str(scipy_width_min),
                ]
            if st.adv_toggle.isChecked() and "fastq-to-peaks" in self.stage_param_editors:
                cmd.extend(self.stage_param_editors["fastq-to-peaks"].get_cli_args())
            cmds.append(CmdSpec("01_fastq_to_peaks", cmd))

        # --- Early known annotation (optional fast pre-filter) ---
        if st.st_peaks_to_known_early.isChecked():
            ensure_dir(s01b)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "peaks-to-known-early",
                "--peaks-tsv", str(peaks_tsv_raw),
                "--outdir", str(s01b),
                "--max-pad", "100",
            ] + known_args
            cmds.append(CmdSpec("01b_peaks_to_known_early", cmd))

        # --- Candidates filter (drop Known-Confirmed before scoring) ---
        if st.st_candidates_filter.isChecked():
            ensure_dir(s01c)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "candidates-filter",
                "--candidates-tsv", str(candidates_tsv_raw),
                "--candidates-fa", str(candidates_fa_raw),
                "--peaks-known-early-tsv", str(peaks_known_early_tsv),
                "--outdir", str(s01c),
            ]
            cmds.append(CmdSpec("01c_candidates_filter", cmd))

        # Decide which candidates to score: filtered (if filter ran) or raw
        use_filtered = st.st_candidates_filter.isChecked()
        candidates_tsv = candidates_tsv_filt if use_filtered else candidates_tsv_raw
        candidates_fa  = candidates_fa_filt  if use_filtered else candidates_fa_raw

        if st.st_candidates_to_scored.isChecked():
            ensure_dir(s02)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "candidates-to-scored",
                "--candidates-tsv", str(candidates_tsv),
                "--candidates-fa", str(candidates_fa),
                "--model", str(rf_model),
                "--outdir", str(s02),
                "--sample-id", sample,
                "--species", species,
                "--feature-set", feature_set,
                "--window-len", "120", "--step", "3",
                "--threads", str(threads),
            ]
            if tier2:
                cmd += ["--tier2"]
            if st.opt_best_hairpin.isChecked():
                cmd += ["--best-hairpin", "max"]
            if st.adv_toggle.isChecked() and "candidates-to-scored" in self.stage_param_editors:
                cmd.extend(self.stage_param_editors["candidates-to-scored"].get_cli_args())
            cmds.append(CmdSpec("02_candidates_to_scored", cmd))

        if st.st_scored_to_peaks.isChecked():
            ensure_dir(s03)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "scored-to-peaks",
                "--scored-tsv", str(candidates_scored_tsv),
                "--outdir", str(s03),
            ]
            cmds.append(CmdSpec("03_scored_to_peaks", cmd))

        if st.st_peaks_to_known.isChecked():
            ensure_dir(s04)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "peaks-to-known",
                "--peaks-tsv", str(peaks_tsv_raw),
                "--outdir", str(s04),
                "--sample-id", sample,
            ] + (known_args if not annotation_free else ["--allow-no-annotation"])
            if st.adv_toggle.isChecked() and "peaks-to-known" in self.stage_param_editors:
                cmd.extend(self.stage_param_editors["peaks-to-known"].get_cli_args())
            cmds.append(CmdSpec("04_peaks_to_known", cmd))

        if st.st_peaks_to_finalists.isChecked():
            ensure_dir(s05)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "peaks-to-finalists",
                "--peaks-scored-tsv", str(peaks_scored_tsv),
                "--peaks-known-tsv", str(peaks_known_tsv),
                "--outdir", str(s05),
                "--sample-id", sample,
            ]
            if st.opt_fix_known.isChecked():
                cmd += ["--include-unscored-known"]
            if read_evidence:
                cmd += ["--read-evidence-reads", str(placed_reads)]
            if st.adv_toggle.isChecked() and "peaks-to-finalists" in self.stage_param_editors:
                cmd.extend(self.stage_param_editors["peaks-to-finalists"].get_cli_args())
            cmds.append(CmdSpec("05_peaks_to_finalists", cmd))

        if st.st_finalists_to_struct.isChecked():
            ensure_dir(s06)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "finalists-to-struct",
                "--strict-finalists-tsv", str(strict_finalists_tsv),
                "--candidates-fa", str(candidates_fa),
                "--outdir", str(s06),
                "--sample-id", sample,
                "--threads", str(threads),
            ]
            cmds.append(CmdSpec("06_finalists_to_struct", cmd))

        if st.st_predict_mature.isChecked():
            ensure_dir(s07)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "predict-mature",
                "--mature-model", str(mature_model),
                "--fasta", str(candidates_struct_fa),
                "--out", str(mature_predictions_tsv),
                "--rnafold-bin", "RNAfold",
            ]
            if not (st.adv_toggle.isChecked() and "predict-mature" in self.stage_param_editors):
                cmd += ["--lengths", "18,19,20,21,22,23,24", "--max-per-arm", "40", "--min-paired-context", "4",
                        "--loop-buffer", "0", "--fallback-loop-buffer", "10", "--fallback-max-per-arm", "160",
                        "--fallback-min-paired-context", "0"]
            if st.adv_toggle.isChecked() and "predict-mature" in self.stage_param_editors:
                cmd.extend(self.stage_param_editors["predict-mature"].get_cli_args())
            cmds.append(CmdSpec("07_predict_mature", cmd))

        if st.st_final_candidates.isChecked():
            ensure_dir(s08)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "final-candidates",
                "--candidates-struct-tsv", str(candidates_struct_tsv),
                "--mature-tsv", str(mature_predictions_tsv),
                "--outdir", str(s08),
                "--sample-id", sample,
            ]
            cmds.append(CmdSpec("08_final_candidates", cmd))

        if st.st_final_report.isChecked():
            ensure_dir(s09_final)
            cmd = [
                sys.executable, "-m", "mirpv_ng.cli", "final-report",
                "--final-candidates-tsv", str(final_candidates_tsv),
                "--outdir", str(s09_final),
                "--sample-id", sample,
                "--rejects", str(s01 / "rejects.tsv"), str(s02 / "rejects.tsv"), str(s03 / "rejects.tsv"),
                str(s04 / "rejects.tsv"), str(s05 / "rejects.tsv"), str(s06 / "rejects.tsv"), str(s08 / "rejects.tsv"),
            ]
            if st.st_peaks_to_known_early.isChecked():
                cmd += ["--known-early-tsv", str(peaks_known_early_tsv)]
            cmds.append(CmdSpec("08b_final_report", cmd))

        if st.st_make_report.isChecked():
            ensure_dir(s10_report)
            cmd = [
                sys.executable, "-m", "mirpv_ng.make_report",
                "--sample-id", sample,
                "--outdir", str(s10_report),
                "--final-candidates-tsv", str(final_candidates_tsv),
                "--candidates-struct-tsv", str(candidates_struct_tsv),
                "--rejects-merged-tsv", str(rejects_merged_tsv),
            ]
            cmds.append(CmdSpec("09_make_report", cmd))
            self._report_html_to_open = report_html

        return cmds

    def _on_stage_started(self, name: str, cmd: list) -> None:
        self._append(f"\n=== [{name}] ===\n")
        self._append(f"$ {' '.join(map(str, cmd))}\n")

    def _on_output(self, line: str) -> None:
        self._append(line)

    def _on_stage_finished(self, name: str, rc: int) -> None:
        self._stages_done += 1
        pct = int((self._stages_done / max(1, self._stages_total)) * 100)
        self.progress.setValue(pct)
        self._append(f"\n[GUI] Stage finished: {name} (rc={rc})\n")
        if rc != 0:
            self._append("[GUI] Non-zero exit code. Stopping remaining stages.\n")
            self.runner.stop()

    def _on_all_finished(self, ok: bool) -> None:
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        if ok:
            self._set_status("Done.")
            if self._report_html_to_open and self._report_html_to_open.exists():
                self.btn_open_report.setEnabled(True)
                self._append(f"[GUI] Report ready: {self._report_html_to_open}\n")
            else:
                self.btn_open_report.setEnabled(False)
        else:
            self._set_status("Stopped / failed.")
            self.btn_open_report.setEnabled(False)

    def _set_status(self, s: str) -> None:
        self.status.setText(s)

    def _update_preview(self) -> None:
        """Show the exact CLI command(s) that would be run."""
        try:
            cmds = self._build_commands()
            lines = []
            for c in cmds:
                lines.append(f"# {c.name}")
                lines.append(" \\ \n    ".join(c.cmd))
                lines.append("")
            self.cmd_preview.setPlainText("\n".join(lines) if lines else "(no stages selected)")
        except Exception as e:
            self.cmd_preview.setPlainText(f"Error: {e}")

    def _export_config(self) -> None:
        """Export current GUI settings to a JSON config file."""
        config: Dict[str, Any] = {}
        if self.mode.currentIndex() == 1:
            # Sequence-only mode
            st = self.seq_tab
            config["mode"] = "sequence-only"
            config["fasta"] = st.seq_fasta.text()
            config["model"] = st.seq_model.text()
            config["out_dir"] = st.seq_out_dir.text()
            config["out_name"] = st.seq_out_name.text()
            config["species"] = st.seq_species.text()
            config["feature_set"] = st.seq_feature_set.currentText()
            config["tier2"] = st.seq_tier2.isChecked()
            config["threads"] = st.seq_threads.value()
            config["backend"] = st.seq_backend.currentText()
            config["predict_mature"] = st.seq_do_mature.isChecked()
            config["make_report"] = st.seq_make_report.isChecked()
            if st.seq_do_mature.isChecked():
                config["mature_model"] = st.seq_mature_model.text()
                config["mature_out_name"] = st.seq_mature_name.text()
            # Advanced params
            if "score-fasta" in self.stage_param_editors:
                config["score_fasta_params"] = self.stage_param_editors["score-fasta"].get_cli_args()
        else:
            # sRNA-seq mode
            st = self.srna_tab
            config["mode"] = "srna-seq"
            config["sample_id"] = st.sample_id.text()
            config["out_root"] = st.out_root.text()
            config["fastq"] = st.fastq.text()
            config["bowtie_index_dir"] = st.bowtie_index_dir.text()
            config["bowtie_index_base"] = st.bowtie_index_base.text()
            config["genome_fasta"] = st.genome_fa.text()
            config["repeat_bed"] = st.repeat_bed.text()
            config["mirgenedb_gff"] = st.mirgenedb_gff.text()
            config["mirbase_gff"] = st.mirbase_gff.text()
            config["rf_model"] = st.rf_model.text()
            config["mature_model"] = st.mature_model.text()
            config["threads"] = st.threads.value()
            config["adapter"] = st.adapter.text()
            config["species"] = st.species.text()
            config["feature_set"] = st.feature_set.currentText()
            config["tier2"] = st.tier2.isChecked()
            config["use_scipy"] = st.use_scipy.isChecked()
            config["pads"] = [st.pad1.value(), st.pad2.value()]
            # Stage selections
            config["stages"] = {
                "fastq_to_peaks": st.st_fastq_to_peaks.isChecked(),
                "peaks_to_known_early": st.st_peaks_to_known_early.isChecked(),
                "candidates_filter": st.st_candidates_filter.isChecked(),
                "candidates_to_scored": st.st_candidates_to_scored.isChecked(),
                "scored_to_peaks": st.st_scored_to_peaks.isChecked(),
                "peaks_to_known": st.st_peaks_to_known.isChecked(),
                "peaks_to_finalists": st.st_peaks_to_finalists.isChecked(),
                "finalists_to_struct": st.st_finalists_to_struct.isChecked(),
                "predict_mature": st.st_predict_mature.isChecked(),
                "final_candidates": st.st_final_candidates.isChecked(),
                "make_report": st.st_make_report.isChecked(),
            }
            # Advanced params per stage
            for stage_name, editor in self.stage_param_editors.items():
                args = editor.get_cli_args()
                if args:
                    config.setdefault("advanced_params", {})[stage_name] = args

        path, _ = QFileDialog.getSaveFileName(
            self, "Export Config", "mirpv_config.json", "JSON files (*.json)"
        )
        if path:
            with open(path, "w") as f:
                json.dump(config, f, indent=2)
            self._append(f"[GUI] Config exported to: {path}\n")

    def _import_config(self) -> None:
        """Import GUI settings from a JSON config file."""
        path, _ = QFileDialog.getOpenFileName(
            self, "Import Config", "", "JSON files (*.json)"
        )
        if not path:
            return

        try:
            with open(path, "r") as f:
                config = json.load(f)

            mode = config.get("mode")
            if mode == "sequence-only":
                self.mode.setCurrentIndex(1)
                st = self.seq_tab
                st.seq_fasta.setText(config.get("fasta", ""))
                st.seq_model.setText(config.get("model", ""))
                st.seq_out_dir.setText(config.get("out_dir", ""))
                st.seq_out_name.setText(config.get("out_name", ""))
                st.seq_species.setText(config.get("species", ""))

                feat_set = config.get("feature_set", "")
                idx = st.seq_feature_set.findText(feat_set)
                if idx >= 0:
                    st.seq_feature_set.setCurrentIndex(idx)

                st.seq_tier2.setChecked(config.get("tier2", True))
                st.seq_threads.setValue(config.get("threads", 1))

                backend = config.get("backend", "")
                idx_b = st.seq_backend.findText(backend)
                if idx_b >= 0:
                    st.seq_backend.setCurrentIndex(idx_b)

                st.seq_do_mature.setChecked(config.get("predict_mature", False))
                st.seq_make_report.setChecked(config.get("make_report", True))
                if st.seq_do_mature.isChecked():
                    st.seq_mature_model.setText(config.get("mature_model", ""))
                    st.seq_mature_name.setText(config.get("mature_out_name", ""))

                # In this simple implementation, importing complex advanced param overrides
                # from the CLI list mapping back to individual widgets is non-trivial so we
                # notify if advanced params were present but skipped logic
                pass

            elif mode == "srna-seq":
                self.mode.setCurrentIndex(0)
                st = self.srna_tab
                st.sample_id.setText(config.get("sample_id", ""))
                st.out_root.setText(config.get("out_root", ""))
                st.fastq.setText(config.get("fastq", ""))
                st.bowtie_index_dir.setText(config.get("bowtie_index_dir", ""))
                st.bowtie_index_base.setText(config.get("bowtie_index_base", ""))
                st.genome_fa.setText(config.get("genome_fasta", ""))
                st.repeat_bed.setText(config.get("repeat_bed", ""))
                st.mirgenedb_gff.setText(config.get("mirgenedb_gff", ""))
                st.mirbase_gff.setText(config.get("mirbase_gff", ""))
                st.rf_model.setText(config.get("rf_model", ""))
                st.mature_model.setText(config.get("mature_model", ""))

                st.threads.setValue(config.get("threads", 16))
                st.adapter.setText(config.get("adapter", ""))
                st.species.setText(config.get("species", ""))

                feat_set = config.get("feature_set", "")
                idx = st.feature_set.findText(feat_set)
                if idx >= 0:
                    st.feature_set.setCurrentIndex(idx)

                st.tier2.setChecked(config.get("tier2", True))
                st.use_scipy.setChecked(config.get("use_scipy", True))

                pads = config.get("pads", [70, 100])
                if len(pads) == 2:
                    st.pad1.setValue(pads[0])
                    st.pad2.setValue(pads[1])

                stages = config.get("stages", {})
                st.st_fastq_to_peaks.setChecked(stages.get("fastq_to_peaks", True))
                st.st_peaks_to_known_early.setChecked(stages.get("peaks_to_known_early", True))
                st.st_candidates_filter.setChecked(stages.get("candidates_filter", True))
                st.st_candidates_to_scored.setChecked(stages.get("candidates_to_scored", True))
                st.st_scored_to_peaks.setChecked(stages.get("scored_to_peaks", True))
                st.st_peaks_to_known.setChecked(stages.get("peaks_to_known", True))
                st.st_peaks_to_finalists.setChecked(stages.get("peaks_to_finalists", True))
                st.st_finalists_to_struct.setChecked(stages.get("finalists_to_struct", True))
                st.st_predict_mature.setChecked(stages.get("predict_mature", True))
                st.st_final_candidates.setChecked(stages.get("final_candidates", True))
                st.st_make_report.setChecked(stages.get("make_report", True))
                
            else:
                QMessageBox.warning(self, "Import Failed", "Unknown config mode")
                return

            self._append(f"[GUI] Config imported from: {path}\n")
            QMessageBox.information(self, "Import Successful", "Configuration loaded successfully.")

        except Exception as e:
            QMessageBox.critical(self, "Import Failed", f"Failed to load config: {e}")

    def _open_report_html(self) -> None:
        if self._report_html_to_open is None:
            return
        p = self._report_html_to_open.resolve()
        if not p.exists():
            QMessageBox.information(self, "Not found", f"Report not found:\n{p}")
            return
        # Convert to Windows path for WSL, or use xdg-open on native Linux
        opened = False
        try:
            import shutil as _shutil
            # WSL: invoke Windows explorer so the browser opens
            if _shutil.which("explorer.exe"):
                win_path = subprocess.check_output(
                    ["wslpath", "-w", str(p)], text=True
                ).strip()
                subprocess.Popen(["explorer.exe", win_path])
                opened = True
        except Exception:
            pass
        if not opened:
            try:
                subprocess.Popen(["xdg-open", str(p)])
                opened = True
            except Exception:
                pass
        if not opened:
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(p)))



def main() -> int:
    app = QApplication(sys.argv)
    w = MainWindow()
    w.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
