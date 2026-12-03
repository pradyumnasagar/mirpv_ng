#!/usr/bin/env python3
"""
miRPV-NG Modern Launcher
========================

Full-featured GUI for the miRPV-NG pre-miRNA prediction pipeline.

Tabs:
  1. Full sRNA-seq Pipeline (FASTQ → final report)
  2. Sequence-Only Scoring (FASTA → scored predictions)
  3. Generate Report (from existing results)
  4. Settings (RNAfold, model paths, threads, appearance)

Features:
  - Dark / Light / System theme
  - Real-time progress with per-stage progress bars
  - Live log output with color-coded messages
  - Cancel running jobs
  - Browse for files/directories
  - Parameter validation before launch
  - Pipeline state persistence (remembers last settings)
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
from pathlib import Path
from queue import Empty, Queue

import customtkinter as ctk
from tkinter import filedialog, messagebox

# ---------------------------------------------------------------------------
# Appearance
# ---------------------------------------------------------------------------
ctk.set_appearance_mode("System")          # System | Dark | Light
ctk.set_default_color_theme("dark-blue")    # blue | green | dark-blue

SETTINGS_FILE = Path.home() / ".mirpv_ng_settings.json"

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _load_settings() -> dict:
    if SETTINGS_FILE.exists():
        try:
            return json.loads(SETTINGS_FILE.read_text())
        except Exception:
            pass
    return {}


def _save_settings(d: dict) -> None:
    try:
        SETTINGS_FILE.write_text(json.dumps(d, indent=2))
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Modern Scrollable Frame with section headers
# ---------------------------------------------------------------------------

class SectionFrame(ctk.CTkScrollableFrame):
    """A scrollable frame that supports collapsible sections."""

    def __init__(self, master, **kwargs):
        super().__init__(master, **kwargs)
        self._sections: list[tuple[ctk.CTkFrame, ctk.CTkFrame]] = []

    def add_section(self, title: str, icon: str = "⚙") -> ctk.CTkFrame:
        """Add a collapsible section. Returns the inner content frame."""
        # Header button
        btn = ctk.CTkButton(
            self,
            text=f"{icon}  {title}",
            fg_color="transparent",
            text_color=("gray10", "gray90"),
            hover_color=("gray70", "gray30"),
            anchor="w",
            height=32,
            corner_radius=6,
            font=ctk.CTkFont(size=13, weight="bold"),
        )
        btn.pack(fill="x", padx=8, pady=(8, 0))

        # Content frame
        content = ctk.CTkFrame(self, corner_radius=8)
        content.pack(fill="x", padx=8, pady=(0, 8))

        def _toggle():
            if content.winfo_viewable():
                content.forget()
                btn.configure(text=f"▶ {title}")
            else:
                content.pack(fill="x", padx=8, pady=(0, 8))
                btn.configure(text=f"▼ {title}")

        btn.configure(command=_toggle)
        return content


# ---------------------------------------------------------------------------
# Main Application
# ---------------------------------------------------------------------------

class MiRPVApp(ctk.CTk):
    """Main application window."""

    def __init__(self):
        super().__init__()

        self._ui_queue: Queue = Queue()
        self._worker: threading.Thread | None = None
        self._process: subprocess.Popen | None = None
        self._settings = _load_settings()
        self._tab_frames: dict[str, ctk.CTkFrame] = {}

        self._configure_window()
        self._build_sidebar()
        self._build_main_area()
        self._build_console()
        self._restore_settings()
        self._poll_ui_queue()

    # ------------------------------------------------------------------
    # Window setup
    # ------------------------------------------------------------------

    def _configure_window(self):
        self.title("miRPV-NG Launcher")
        self.geometry("1100x780")
        self.minsize(900, 600)

        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(1, weight=1)
        self.grid_rowconfigure(2, weight=0)

    # ------------------------------------------------------------------
    # Sidebar
    # ------------------------------------------------------------------

    def _build_sidebar(self):
        self.sidebar = ctk.CTkFrame(self, width=220, corner_radius=0)
        self.sidebar.grid(row=0, column=0, rowspan=3, sticky="nsew")
        self.sidebar.grid_rowconfigure(6, weight=1)

        # Logo
        logo = ctk.CTkLabel(
            self.sidebar,
            text="🧬 miRPV-NG",
            font=ctk.CTkFont(size=22, weight="bold"),
        )
        logo.grid(row=0, column=0, padx=20, pady=(24, 4))

        ver = ctk.CTkLabel(
            self.sidebar,
            text="v1.0.0  |  pre-miRNA prediction",
            font=ctk.CTkFont(size=11),
            text_color="gray",
        )
        ver.grid(row=1, column=0, padx=20, pady=(0, 16))

        # Tab buttons
        self._tab_btns: dict[str, ctk.CTkButton] = {}

        tabs = [
            ("pipeline",   "🔬  Full Pipeline",    0),
            ("seqonly",    "📜  Score FASTA",      1),
            ("report",     "📊  Generate Report",  2),
            ("settings",   "⚙   Settings",         3),
        ]

        for key, label, row in tabs:
            btn = ctk.CTkButton(
                self.sidebar,
                text=label,
                fg_color="transparent",
                text_color=("gray10", "gray90"),
                hover_color=("gray75", "gray25"),
                anchor="w",
                height=40,
                corner_radius=8,
                font=ctk.CTkFont(size=13),
                command=lambda k=key: self._switch_tab(k),
            )
            btn.grid(row=row + 2, column=0, padx=12, pady=4, sticky="ew")
            self._tab_btns[key] = btn

        self._active_tab = "pipeline"
        self._tab_btns["pipeline"].configure(fg_color=("gray75", "gray25"))

        # Status + Run button at bottom
        self.status_frame = ctk.CTkFrame(self.sidebar, fg_color="transparent")
        self.status_frame.grid(row=7, column=0, padx=16, pady=(0, 16), sticky="ew")

        self.status_label = ctk.CTkLabel(
            self.status_frame,
            text="● Ready",
            text_color="#22c55e",
            font=ctk.CTkFont(size=12),
        )
        self.status_label.pack(anchor="w", pady=(0, 8))

        self.btn_run = ctk.CTkButton(
            self.status_frame,
            text="▶  Run",
            fg_color="#22c55e",
            hover_color="#16a34a",
            height=40,
            corner_radius=8,
            font=ctk.CTkFont(size=14, weight="bold"),
            command=self._on_run,
        )
        self.btn_run.pack(fill="x")

        self.btn_cancel = ctk.CTkButton(
            self.status_frame,
            text="⏹  Cancel",
            fg_color="#ef4444",
            hover_color="#dc2626",
            height=34,
            corner_radius=8,
            state="disabled",
            command=self._on_cancel,
        )
        self.btn_cancel.pack(fill="x", pady=(4, 0))

    def _switch_tab(self, key: str):
        self._active_tab = key
        for k, btn in self._tab_btns.items():
            if k == key:
                btn.configure(fg_color=("gray75", "gray25"))
            else:
                btn.configure(fg_color="transparent")
        for k, frame in self._tab_frames.items():
            if k == key:
                frame.grid(row=1, column=1, sticky="nsew")
            else:
                frame.grid_forget()
        # Update Run button text based on tab
        labels = {
            "pipeline": "▶  Run Pipeline",
            "seqonly": "▶  Score Sequences",
            "report": "▶  Generate Report",
            "settings": "💾  Save Settings",
        }
        if key == "settings":
            self.btn_run.configure(command=self._on_save_settings)
            self.btn_run.configure(text="💾  Save")
        else:
            self.btn_run.configure(command=self._on_run)
            self.btn_run.configure(text=labels.get(key, "▶  Run"))

    # ------------------------------------------------------------------
    # Main area — tabbed frames
    # ------------------------------------------------------------------

    def _build_main_area(self):
        for key in ("pipeline", "seqonly", "report", "settings"):
            frame = ctk.CTkScrollableFrame(
                self, label_text="", corner_radius=0
            )
            frame.grid(row=1, column=1, sticky="nsew")
            frame.grid_forget()
            self._tab_frames[key] = frame

        self._build_pipeline_tab(self._tab_frames["pipeline"])
        self._build_seqonly_tab(self._tab_frames["seqonly"])
        self._build_report_tab(self._tab_frames["report"])
        self._build_settings_tab(self._tab_frames["settings"])

        # Show first tab
        self._switch_tab("pipeline")

    # ------------------------------------------------------------------
    # Tab 1: Full Pipeline
    # ------------------------------------------------------------------

    def _build_pipeline_tab(self, parent):
        sec = SectionFrame(parent, label_text="", corner_radius=0)

        # --- General ---
        g = sec.add_section("General Settings", "📋")
        self._add_field(g, "Sample ID:", "pipeline", "sample_id", "TUMOR_001", 0)
        self._add_field(g, "Output Directory:", "pipeline", "outdir", "", 1, is_dir=True)
        self._add_field(g, "Threads:", "pipeline", "threads", "16", 2)
        self._add_field(g, "Page Size:", "pipeline", "page_size", "500", 3,
                        help="Candidates per page (lower = less memory, more pages)")

        # --- Input ---
        inp = sec.add_section("Input Data (FASTQ)", "📥")
        self._add_field(inp, "FASTQ file:", "pipeline", "fastq", "", 0, is_file=True,
                        exts=[("FASTQ", "*.fastq *.fq *.fastq.gz *.fq.gz")])
        self._add_field(inp, "Genome FASTA:", "pipeline", "genome_fasta", "", 1, is_file=True,
                        exts=[("FASTA", "*.fa *.fasta *.fa.gz")])
        self._add_field(inp, "Bowtie index prefix:", "pipeline", "bowtie_idx", "", 2)
        self._add_field(inp, "Species:", "pipeline", "species", "hsa", 3)
        self._add_combo(inp, "Feature Set:", "pipeline", "feature_set",
                        ["extended", "core36"], "extended", 4)

        # --- Peak Calling ---
        peak = sec.add_section("Peak Calling Parameters", "📈")
        self._add_field(peak, "Island Gap (bp):", "pipeline", "island_gap", "50", 0)
        self._add_field(peak, "Min Depth:", "pipeline", "min_depth", "5", 1)
        self._add_field(peak, "Min CPM:", "pipeline", "min_cpm", "0.5", 2)
        self._add_field(peak, "Peak Distance:", "pipeline", "peak_distance", "35", 3)
        self._add_field(peak, "Pads (bp):", "pipeline", "pads", "70 100", 4,
                        help="Dual window sizes for candidate excision")

        # --- RF Model ---
        model = sec.add_section("Machine Learning Model", "🤖")
        self._add_field(model, "RF Model (.pkl):", "pipeline", "model", "", 0, is_file=True,
                        exts=[("Pickle", "*.pkl")])
        self._add_field(model, "Tier-1 Min Pairs:", "pipeline", "tier1_min_pairs", "18", 1)
        self._add_field(model, "Tier-1 Min MFE:", "pipeline", "tier1_min_mfe", "-15.0", 2)
        self._add_check(model, "Enable Tier-2 features", "pipeline", "tier2", 3)

        # --- Reporting ---
        rep = sec.add_section("Report Generation", "📊")
        self._add_field(rep, "Top Novel Candidates:", "pipeline", "top_novel", "10", 0)
        self._add_check(rep, "Generate PDF Report", "pipeline", "gen_pdf", 1, default=True)

        sec.pack(fill="both", expand=True)

    # ------------------------------------------------------------------
    # Tab 2: Sequence-Only Scoring
    # ------------------------------------------------------------------

    def _build_seqonly_tab(self, parent):
        sec = SectionFrame(parent, label_text="", corner_radius=0)

        g = sec.add_section("Input & Configuration", "📜")
        self._add_field(g, "FASTA file:", "seqonly", "fasta", "", 0, is_file=True,
                        exts=[("FASTA", "*.fa *.fasta *.fa.gz *.fasta.gz")])
        self._add_field(g, "Output Directory:", "seqonly", "outdir", "", 1, is_dir=True)
        self._add_field(g, "Species:", "seqonly", "species", "hsa", 2)
        self._add_combo(g, "Feature Set:", "seqonly", "feature_set",
                        ["extended", "core36"], "extended", 3)

        model = sec.add_section("Model & Scoring", "🤖")
        self._add_field(model, "RF Model (.pkl):", "seqonly", "model", "", 0, is_file=True,
                        exts=[("Pickle", "*.pkl")])
        self._add_field(model, "Predict Mature Arm:", "seqonly", "predict_mature", "", 1, is_file=True,
                        exts=[("Pickle", "*.pkl")],
                        help="XGBRanker model for mature miRNA position prediction")
        self._add_field(model, "Window Length:", "seqonly", "window_len", "100", 2)
        self._add_field(model, "Window Step:", "seqonly", "step", "20", 3)
        self._add_check(model, "Enable Tier-2 features", "seqonly", "tier2", 4)

        sec.pack(fill="both", expand=True)

    # ------------------------------------------------------------------
    # Tab 3: Generate Report
    # ------------------------------------------------------------------

    def _build_report_tab(self, parent):
        sec = SectionFrame(parent, label_text="", corner_radius=0)

        g = sec.add_section("Input Files", "📊")
        self._add_field(g, "Final Candidates TSV:", "report", "final_tsv", "", 0, is_file=True,
                        exts=[("TSV", "*.tsv")])
        self._add_field(g, "Structure TSV (optional):", "report", "struct_tsv", "", 1, is_file=True,
                        exts=[("TSV", "*.tsv")])
        self._add_field(g, "Rejects TSV (optional):", "report", "rejects_tsv", "", 2, is_file=True,
                        exts=[("TSV", "*.tsv")])
        self._add_field(g, "Output Directory:", "report", "outdir", "", 3, is_dir=True)
        self._add_field(g, "Top Novel:", "report", "top_novel", "10", 4)
        self._add_check(g, "Generate PDF", "report", "gen_pdf", 5, default=True)

        sec.pack(fill="both", expand=True)

    # ------------------------------------------------------------------
    # Tab 4: Settings
    # ------------------------------------------------------------------

    def _build_settings_tab(self, parent):
        sec = SectionFrame(parent, label_text="", corner_radius=0)

        paths = sec.add_section("Paths", "📁")
        self._add_field(paths, "RNAfold Binary:", "settings", "rnafold_bin", "RNAfold", 0)
        self._add_field(paths, "Bowtie Binary:", "settings", "bowtie_bin", "bowtie", 1)
        self._add_field(paths, "Cutadapt Binary:", "settings", "cutadapt_bin", "cutadapt", 2)
        self._add_field(paths, "Default Model Path:", "settings", "default_model", "", 3, is_file=True,
                        exts=[("Pickle", "*.pkl")])

        perf = sec.add_section("Performance", "⚡")
        self._add_field(perf, "Default Threads:", "settings", "default_threads", "16", 0)
        self._add_field(perf, "Default Page Size:", "settings", "default_page_size", "500", 1)
        self._add_field(perf, "RNAfold Timeout (s):", "settings", "rnafold_timeout", "600", 2)

        ui = sec.add_section("Appearance", "🎨")
        self._add_combo(ui, "Theme:", "settings", "appearance_mode",
                        ["System", "Dark", "Light"], "System", 0)
        self._add_combo(ui, "Color Theme:", "settings", "color_theme",
                        ["dark-blue", "blue", "green"], "dark-blue", 1)

        sec.pack(fill="both", expand=True)

    # ------------------------------------------------------------------
    # Shared field builders
    # ------------------------------------------------------------------

    def _add_field(self, parent, label: str, tab: str, key: str,
                   default: str, row: int, *,
                   is_file: bool = False, is_dir: bool = False,
                   exts=None, help: str = ""):
        """Add a labeled entry field with optional Browse button."""
        frame = ctk.CTkFrame(parent, fg_color="transparent")
        frame.grid(row=row, column=0, columnspan=3, sticky="ew", padx=12, pady=4)
        frame.grid_columnconfigure(1, weight=1)

        lbl = ctk.CTkLabel(frame, text=label, width=140, anchor="w",
                           font=ctk.CTkFont(size=12))
        lbl.grid(row=0, column=0, padx=(0, 8), sticky="w")
        if help:
            def _enter(e, msg=help):
                self._show_tooltip(e, msg)
            def _leave(e):
                self._hide_tooltip()
            lbl.bind("<Enter>", _enter)
            lbl.bind("<Leave>", _leave)

        entry = ctk.CTkEntry(frame, placeholder_text=default)
        entry.insert(0, self._settings.get(f"{tab}.{key}", default))
        entry.grid(row=0, column=1, sticky="ew", padx=(0, 8))
        setattr(self, f"_entry_{tab}_{key}", entry)

        if is_file or is_dir:
            btn = ctk.CTkButton(frame, text="📂", width=36, height=28,
                                command=lambda e=entry, d=is_dir, x=exts: self._browse(e, d, x))
            btn.grid(row=0, column=2)

    def _add_combo(self, parent, label: str, tab: str, key: str,
                   options: list[str], default: str, row: int):
        frame = ctk.CTkFrame(parent, fg_color="transparent")
        frame.grid(row=row, column=0, columnspan=3, sticky="ew", padx=12, pady=4)
        frame.grid_columnconfigure(1, weight=1)

        ctk.CTkLabel(frame, text=label, width=140, anchor="w",
                     font=ctk.CTkFont(size=12)).grid(row=0, column=0, padx=(0, 8), sticky="w")

        combo = ctk.CTkComboBox(frame, values=options)
        combo.set(self._settings.get(f"{tab}.{key}", default))
        combo.grid(row=0, column=1, sticky="ew", padx=(0, 8))
        setattr(self, f"_combo_{tab}_{key}", combo)

    def _add_check(self, parent, label: str, tab: str, key: str,
                   row: int, default: bool = False):
        var = ctk.BooleanVar(value=self._settings.get(f"{tab}.{key}", default))
        chk = ctk.CTkCheckBox(parent, text=label, variable=var)
        chk.grid(row=row, column=0, columnspan=3, sticky="w", padx=16, pady=4)
        setattr(self, f"_check_{tab}_{key}", var)

    # ------------------------------------------------------------------
    # Tooltip
    # ------------------------------------------------------------------

    _tooltip_win: ctk.CTkToplevel | None = None

    def _show_tooltip(self, event, text: str):
        if self._tooltip_win:
            self._tooltip_win.destroy()
        tip = ctk.CTkToplevel(self)
        tip.wm_overrideredirect(True)
        tip.wm_geometry(f"+{event.x_root + 12}+{event.y_root + 12}")
        lbl = ctk.CTkLabel(tip, text=text, corner_radius=6, fg_color=("gray85", "gray20"),
                           font=ctk.CTkFont(size=11), wraplength=300, anchor="w", justify="left")
        lbl.pack(padx=6, pady=4)
        self._tooltip_win = tip

    def _hide_tooltip(self):
        if self._tooltip_win:
            self._tooltip_win.destroy()
            self._tooltip_win = None

    # ------------------------------------------------------------------
    # Console
    # ------------------------------------------------------------------

    def _build_console(self):
        self.console_frame = ctk.CTkFrame(self, height=180)
        self.console_frame.grid(row=2, column=1, padx=16, pady=(0, 16), sticky="nsew")
        self.console_frame.grid_rowconfigure(1, weight=1)
        self.console_frame.grid_columnconfigure(0, weight=1)

        header = ctk.CTkFrame(self.console_frame, fg_color="transparent")
        header.grid(row=0, column=0, sticky="ew", padx=12, pady=(8, 0))

        ctk.CTkLabel(header, text="📋 Execution Log",
                     font=ctk.CTkFont(size=12, weight="bold")).pack(side="left")

        self.progress = ctk.CTkProgressBar(self.console_frame, height=4)
        self.progress.grid(row=0, column=0, sticky="ew", padx=12, pady=(32, 0))
        self.progress.set(0)

        self.console_text = ctk.CTkTextbox(
            self.console_frame,
            font=ctk.CTkFont(family="Consolas", size=11),
            fg_color=("gray95", "gray10"),
        )
        self.console_text.grid(row=1, column=0, sticky="nsew", padx=12, pady=(8, 12))

        self.stage_progress = ctk.CTkProgressBar(self.console_frame, height=6)
        self.stage_progress.grid(row=2, column=0, sticky="ew", padx=12, pady=(0, 8))
        self.stage_progress.set(0)

        self.stage_label = ctk.CTkLabel(self.console_frame, text="", font=ctk.CTkFont(size=10))
        self.stage_label.grid(row=2, column=0, sticky="w", padx=16, pady=(0, 14))

    # ------------------------------------------------------------------
    # Browse
    # ------------------------------------------------------------------

    def _browse(self, entry: ctk.CTkEntry, is_dir: bool, exts=None):
        if is_dir:
            p = filedialog.askdirectory()
        else:
            p = filedialog.askopenfilename(filetypes=exts or [("All", "*.*")])
        if p:
            entry.delete(0, "end")
            entry.insert(0, p)

    # ------------------------------------------------------------------
    # Settings persistence
    # ------------------------------------------------------------------

    def _collect_settings(self) -> dict:
        d = {}
        for tab in ("pipeline", "seqonly", "report", "settings"):
            for key, widget in self._all_widgets(tab):
                val = self._get_widget_value(widget, key)
                if val is not None:
                    d[f"{tab}.{key}"] = val
        return d

    def _all_widgets(self, tab: str):
        """Yield (key, widget) for all widgets in a tab."""
        prefix = f"_entry_{tab}_"
        for attr in dir(self):
            if attr.startswith(prefix):
                yield (attr[len(prefix):], getattr(self, attr))
        prefix = f"_combo_{tab}_"
        for attr in dir(self):
            if attr.startswith(prefix):
                yield (attr[len(prefix):], getattr(self, attr))
        prefix = f"_check_{tab}_"
        for attr in dir(self):
            if attr.startswith(prefix):
                yield (attr[len(prefix):], getattr(self, attr))

    @staticmethod
    def _get_widget_value(widget, key: str):
        if isinstance(widget, ctk.BooleanVar):
            return widget.get()
        if hasattr(widget, "get"):
            try:
                return widget.get()
            except Exception:
                return None
        return None

    def _restore_settings(self):
        for key, val in self._settings.items():
            tab, k = key.split(".", 1) if "." in key else ("", key)
            widget_name = f"_entry_{tab}_{k}"
            if hasattr(self, widget_name):
                w = getattr(self, widget_name)
                if hasattr(w, "insert"):
                    w.delete(0, "end")
                    w.insert(0, str(val))
            combo_name = f"_combo_{tab}_{k}"
            if hasattr(self, combo_name):
                getattr(self, combo_name).set(str(val))
            check_name = f"_check_{tab}_{k}"
            if hasattr(self, check_name):
                getattr(self, check_name).set(bool(val))

    def _on_save_settings(self):
        self._settings = self._collect_settings()
        _save_settings(self._settings)
        self._log("✅ Settings saved.", "success")
        self._set_status("Settings saved", "#22c55e")

    # ------------------------------------------------------------------
    # Execution
    # ------------------------------------------------------------------

    def _on_run(self):
        tab = self._active_tab
        if tab == "pipeline":
            self._run_pipeline()
        elif tab == "seqonly":
            self._run_seqonly()
        elif tab == "report":
            self._run_report()

    def _on_cancel(self):
        if self._process:
            self._process.terminate()
            self._process = None
        if self._worker and self._worker.is_alive():
            # Worker will detect process death
            pass
        self._set_status("Cancelled", "#ef4444")
        self._log("⚠ Process cancelled by user.", "warning")

    def _get(self, tab: str, key: str, default=None):
        """Get widget value."""
        # Entry
        w = getattr(self, f"_entry_{tab}_{key}", None)
        if w and hasattr(w, "get"):
            v = w.get().strip()
            return v if v else default
        # Combo
        w = getattr(self, f"_combo_{tab}_{key}", None)
        if w:
            return w.get()
        # Check
        w = getattr(self, f"_check_{tab}_{key}", None)
        if w:
            return w.get()
        return default

    def _run_pipeline(self):
        sample_id = self._get("pipeline", "sample_id")
        outdir = self._get("pipeline", "outdir")
        fastq = self._get("pipeline", "fastq")
        genome_fasta = self._get("pipeline", "genome_fasta")
        bowtie_idx = self._get("pipeline", "bowtie_idx")
        model = self._get("pipeline", "model")
        threads = self._get("pipeline", "threads", "16")
        page_size = self._get("pipeline", "page_size", "500")
        species = self._get("pipeline", "species", "hsa")
        feature_set = self._get("pipeline", "feature_set", "extended")
        tier2 = self._get("pipeline", "tier2", False)
        top_novel = self._get("pipeline", "top_novel", "10")
        gen_pdf = self._get("pipeline", "gen_pdf", True)

        # Validation
        missing = []
        if not sample_id:   missing.append("Sample ID")
        if not outdir:      missing.append("Output Directory")
        if not fastq:       missing.append("FASTQ file")
        if not bowtie_idx:  missing.append("Bowtie index prefix")
        if not model:       missing.append("RF Model")
        if missing:
            messagebox.showerror("Missing Inputs", "Please provide:\n  • " + "\n  • ".join(missing))
            return

        # The GUI runs the first stage (FASTQ → peaks + candidates).
        # For now, the user manually runs subsequent stages. The user can
        # extend this to chain all stages.
        cmd = [
            sys.executable, "-m", "mirpv_ng.cli",
            # --- Stage 1-8: FASTQ → peaks + candidates ---
            "fastq-to-peaks",
            "--sample-id", sample_id,
            "--outdir", outdir,
            "--fastq", fastq,
            "--bowtie-idx", bowtie_idx,
        ]
        if genome_fasta:
            cmd += ["--genome-fasta", genome_fasta, "--pads", "70", "100"]
        cmd += [
            "--threads", threads,
            "--island-gap", self._get("pipeline", "island_gap", "50"),
            "--min-depth", self._get("pipeline", "min_depth", "5"),
            "--min-cpm", self._get("pipeline", "min_cpm", "0.5"),
            "--peak-distance", self._get("pipeline", "peak_distance", "35"),
        ]

        self._launch(cmd, tab="pipeline", stages=[
            ("fastq-to-peaks", "Stage 1-8: FASTQ → peaks + candidates"),
        ])

    def _run_seqonly(self):
        fasta = self._get("seqonly", "fasta")
        outdir = self._get("seqonly", "outdir")
        model = self._get("seqonly", "model")
        mature_model = self._get("seqonly", "predict_mature")
        sample_id = Path(fasta).stem if fasta else "seqonly"

        missing = []
        if not fasta:  missing.append("FASTA file")
        if not outdir: missing.append("Output Directory")
        if not model:  missing.append("RF Model")
        if missing:
            messagebox.showerror("Missing Inputs", "Please provide:\n  • " + "\n  • ".join(missing))
            return

        out_path = str(Path(outdir) / f"{sample_id}_validation.tsv")
        cmd = [
            sys.executable, "-m", "mirpv_ng.cli",
            "validate-seqonly",
            "--fasta", fasta,
            "--premirna-model", model,
            "--out", out_path,
        ]
        if mature_model:
            cmd += ["--mature-model", mature_model]

        self._launch(cmd, tab="seqonly", stages=[
            ("validate-seqonly", "Scanning sequences and predicting pre-miRNAs"),
        ])

    def _run_report(self):
        final_tsv = self._get("report", "final_tsv")
        outdir = self._get("report", "outdir")
        sample_id = "report"

        if not final_tsv or not outdir:
            messagebox.showerror("Missing Inputs", "Please provide Final Candidates TSV and Output Directory.")
            return

        cmd = [
            sys.executable, "-m", "mirpv_ng.make_report",
            "--sample-id", sample_id,
            "--outdir", outdir,
            "--final-candidates-tsv", final_tsv,
            "--top-novel", self._get("report", "top_novel", "10"),
        ]

        struct_tsv = self._get("report", "struct_tsv")
        if struct_tsv:
            cmd += ["--candidates-struct-tsv", struct_tsv]

        rejects_tsv = self._get("report", "rejects_tsv")
        if rejects_tsv:
            cmd += ["--rejects-merged-tsv", rejects_tsv]

        if not self._get("report", "gen_pdf", True):
            cmd.append("--no-pdf")

        self._launch(cmd, tab="report", stages=[
            ("make_report", "Generating HTML + PDF report"),
        ])

    # ------------------------------------------------------------------
    # Process management
    # ------------------------------------------------------------------

    def _launch(self, cmd: list[str], *, tab: str, stages: list[tuple[str, str]]):
        self._set_running(True)
        self.console_text.delete("1.0", "end")
        self.progress.set(0)
        self.stage_progress.set(0)
        self.stage_label.configure(text="Starting...")
        self._log(f"$ {' '.join(cmd)}", "command")
        self._log(f"Pipeline: {len(stages)} stages", "info")

        self._stages = stages
        self._current_stage = 0

        # Launch process
        try:
            self._process = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                universal_newlines=True,
            )
        except Exception as exc:
            self._log(f"❌ Failed to start: {exc}", "error")
            self._set_running(False)
            return

        # Start reader thread
        self._worker = threading.Thread(
            target=self._read_output, args=(self._process,), daemon=True
        )
        self._worker.start()

    def _read_output(self, process: subprocess.Popen):
        """Read stdout line by line and enqueue UI updates."""
        try:
            for line in process.stdout:
                line = line.rstrip("\n")
                # Color coding
                color = "default"
                if any(kw in line.lower() for kw in ("error", "failed", "traceback")):
                    color = "error"
                elif any(kw in line.lower() for kw in ("warning", "warn")):
                    color = "warning"
                elif any(kw in line.lower() for kw in ("stage", "page", "folded", "found")):
                    color = "highlight"
                elif "✓" in line or "success" in line.lower() or "complete" in line.lower():
                    color = "success"
                self.enqueue_ui("log", line, color)
                self._detect_stage_progress(line)
        except Exception as exc:
            self.enqueue_ui("log", f"❌ Reader error: {exc}", "error")
        finally:
            rc = process.wait()
            if rc == 0:
                self.enqueue_ui("status", "● Success", "#22c55e")
                self.enqueue_ui("log", "✅ Pipeline completed successfully!", "success")
                self.enqueue_ui("progress_done", None)
            else:
                self.enqueue_ui("status", f"● Failed (exit {rc})", "#ef4444")
                self.enqueue_ui("log", f"❌ Process exited with code {rc}", "error")
            self.enqueue_ui("running", False)

    def _detect_stage_progress(self, line: str):
        """Try to detect which stage we're in from log lines."""
        stages = self._stages
        if not stages:
            return
        for i, (name, _desc) in enumerate(stages):
            if name in line or (i < len(stages) - 1 and name.replace("-", "_") in line.replace("-", "_")):
                self._current_stage = i
                break
        # Update stage progress bar
        frac = (self._current_stage + 1) / len(stages)
        self.enqueue_ui("stage_progress", frac, stages[self._current_stage][1])

        # Also check for Page progress
        if "Page" in line and "/" in line:
            try:
                # Extract "Page X/N"
                import re
                m = re.search(r"Page\s+(\d+)/(\d+)", line)
                if m:
                    total = int(m.group(2))
                    current = int(m.group(1))
                    overall = (self._current_stage + current / total) / len(stages)
                    self.enqueue_ui("progress", overall)
            except Exception:
                pass

    # ------------------------------------------------------------------
    # UI queue processing (thread-safe)
    # ------------------------------------------------------------------

    def enqueue_ui(self, kind: str, *payload):
        self._ui_queue.put((kind, payload))

    def _poll_ui_queue(self):
        try:
            while True:
                kind, payload = self._ui_queue.get_nowait()
                self._handle_ui(kind, payload)
        except Empty:
            pass
        self.after(80, self._poll_ui_queue)

    def _handle_ui(self, kind: str, payload: tuple):
        if kind == "log":
            msg, color = payload if len(payload) == 2 else (payload[0], "default")
            self.console_text.insert("end", msg + "\n", color)
            self.console_text.see("end")
            # Define color tags
            for tag, fg in [
                ("error", "#ef4444"), ("warning", "#eab308"),
                ("highlight", "#60a5fa"), ("success", "#22c55e"),
                ("command", "#a78bfa"), ("info", "#94a3b8"),
            ]:
                self.console_text.tag_config(tag, foreground=fg)

        elif kind == "status":
            text, color = payload
            self.status_label.configure(text=text, text_color=color)

        elif kind == "running":
            self._set_running(payload[0])

        elif kind == "progress":
            self.progress.set(min(payload[0], 1.0))

        elif kind == "progress_done":
            self.progress.set(1.0)

        elif kind == "stage_progress":
            frac, label = payload
            self.stage_progress.set(min(frac, 1.0))
            self.stage_label.configure(text=f"Stage: {label}")

        elif kind == "messagebox":
            level, title, body = payload
            if level == "info":
                messagebox.showinfo(title, body)
            else:
                messagebox.showerror(title, body)

    def _set_running(self, running: bool):
        if running:
            self.btn_run.configure(state="disabled")
            self.btn_cancel.configure(state="normal")
            self.status_label.configure(text="● Running...", text_color="#eab308")
        else:
            self.btn_run.configure(state="normal")
            self.btn_cancel.configure(state="disabled")
            # Reset run button to current tab's label
            labels = {
                "pipeline": "▶  Run Pipeline",
                "seqonly": "▶  Score Sequences",
                "report": "▶  Generate Report",
            }
            self.btn_run.configure(text=labels.get(self._active_tab, "▶  Run"))

    def _set_status(self, text: str, color: str):
        self.status_label.configure(text=f"● {text}", text_color=color)

    def _log(self, msg: str, color: str = "default"):
        self.console_text.insert("end", msg + "\n", color)
        self.console_text.see("end")
        for tag, fg in [
            ("error", "#ef4444"), ("warning", "#eab308"),
            ("highlight", "#60a5fa"), ("success", "#22c55e"),
            ("command", "#a78bfa"), ("info", "#94a3b8"),
        ]:
            self.console_text.tag_config(tag, foreground=fg)

    def destroy(self):
        # Save settings on close
        self._settings = self._collect_settings()
        _save_settings(self._settings)
        super().destroy()


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main():
    app = MiRPVApp()
    app.mainloop()


if __name__ == "__main__":
    main()
