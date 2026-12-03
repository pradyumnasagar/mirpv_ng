# gui/widgets.py
"""
Shared widget classes used by both gui/mirpv.py and gui/tabs.py.
Extracted from gui/mirpv.py to break the circular import between mirpv.py and tabs.py.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List

from PySide6.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout, QGridLayout, QSizePolicy,
    QLabel, QLineEdit, QPushButton, QFileDialog, QCheckBox,
    QSpinBox, QDoubleSpinBox,
)


class FileRow(QWidget):
    def __init__(self, label: str, mode: str, placeholder: str = "") -> None:
        super().__init__()
        self.mode = mode  # "file", "save", or "dir"
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(8)

        self.lbl = QLabel(label)
        self.lbl.setMinimumWidth(120)
        self.edit = QLineEdit()
        self.edit.setMinimumHeight(20)

        if placeholder:
            self.edit.setPlaceholderText(placeholder)
            # v1.1: pre-fill bundled reference/model paths when they exist (relative to the repo root)
            from pathlib import Path as _P
            _repo = _P(__file__).resolve().parents[1]
            if mode in ("file", "dir") and (_repo / placeholder).exists():
                self.edit.setText(str(_repo / placeholder))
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
        self._title = title
        self._expanded = False

        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(0)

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

        self._content = QWidget()
        self._content_layout = QVBoxLayout(self._content)
        self._content_layout.setContentsMargins(15, 5, 5, 5)
        self._content.setVisible(False)
        self._layout.addWidget(self._content)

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
        max_cols = 4

        for param in params:
            flag = param["flag"]
            ptype = param["type"]
            default = param["default"]
            help_text = param.get("help", "")

            label_text = flag.replace("--", "").replace("-", " ").title()
            label = QLabel(label_text + ":")
            label.setToolTip(f"{flag}: {help_text}")
            layout.addWidget(label, row, col)
            col += 1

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
            else:
                widget = QLineEdit()
                widget.setText(str(default) if default is not None else "")
                widget.setToolTip(help_text)

            layout.addWidget(widget, row, col)
            self.widgets[flag] = widget
            col += 1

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
            else:
                value = widget.text().strip()
                if value and value != str(default):
                    args.extend([flag, value])

        return args
