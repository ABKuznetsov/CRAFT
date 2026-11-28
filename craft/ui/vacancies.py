"""Editing user-declared vacancy positions without modifying atomic input."""

from dataclasses import replace
from uuid import uuid4

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QCheckBox, QColorDialog, QDialog, QDialogButtonBox, QDoubleSpinBox,
    QFormLayout, QHeaderView, QLabel, QLineEdit, QMenu, QPushButton,
    QTableWidget, QTableWidgetItem,
)

from craft.core.vacancies import VacancyMarker


class VacancyDialog(QDialog):
    def __init__(self, marker, parent=None):
        super().__init__(parent)
        self.marker = marker
        self.setWindowTitle("Vacancy position")
        form = QFormLayout(self)
        self.name = QLineEdit(marker.label)
        form.addRow("Label", self.name)
        self.coordinates = []
        for label, value in zip(("x", "y", "z"), marker.fractional):
            spin = QDoubleSpinBox()
            spin.setRange(-1e6, 1e6)
            spin.setDecimals(6)
            spin.setSingleStep(.025)
            spin.setValue(value)
            self.coordinates.append(spin)
            form.addRow(f"Fractional {label}", spin)
        self.size = QDoubleSpinBox()
        self.size.setRange(.01, 20)
        self.size.setDecimals(3)
        self.size.setValue(marker.size)
        self.size.setSuffix(" Å")
        form.addRow("Cube edge", self.size)
        self.color = marker.color
        self.color_button = QPushButton(self.color)
        self.color_button.clicked.connect(self._choose_color)
        form.addRow("Color", self.color_button)
        self.symmetry = QCheckBox("Show symmetry equivalents and cell repeats")
        self.symmetry.setChecked(marker.symmetry_equivalents)
        form.addRow(self.symmetry)
        note = QLabel("Display marker only. Does not change atoms, composition or calculated bonds.")
        note.setWordWrap(True)
        form.addRow(note)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        self.name.textChanged.connect(lambda text: buttons.button(QDialogButtonBox.StandardButton.Ok).setEnabled(bool(text.strip())))
        form.addRow(buttons)

    def _choose_color(self):
        color = QColorDialog.getColor(QColor(self.color), self, "Vacancy color")
        if color.isValid():
            self.color = color.name()
            self.color_button.setText(self.color)

    def value(self):
        return replace(self.marker, label=self.name.text().strip(),
                       fractional=tuple(spin.value() for spin in self.coordinates),
                       color=self.color, size=self.size.value(),
                       symmetry_equivalents=self.symmetry.isChecked())


class VacancyTable(QTableWidget):
    state_changed = Signal()

    def __init__(self, parent=None):
        super().__init__(0, 3, parent)
        self.document = None
        self.setHorizontalHeaderLabels(("Vacancy", "Color", "Visible"))
        self.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        for column in (1, 2):
            self.horizontalHeader().setSectionResizeMode(column, QHeaderView.ResizeMode.ResizeToContents)
        self.verticalHeader().hide()
        self.setAlternatingRowColors(True)
        self.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.customContextMenuRequested.connect(self._context_menu)
        self.cellDoubleClicked.connect(self._double_clicked)
        self.itemChanged.connect(self._changed)
        self.setToolTip("Right-click to add or remove a vacancy. Double-click a name to edit coordinates and size.")

    def set_document(self, document):
        self.document = document
        self.refresh()

    def refresh(self):
        blocked = self.blockSignals(True)
        try:
            markers = self.document.visual.vacancy_markers if self.document else ()
            self.setRowCount(len(markers))
            for row, marker in enumerate(markers):
                name = QTableWidgetItem(marker.label)
                name.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
                name.setData(Qt.ItemDataRole.UserRole, marker.id)
                name.setToolTip(f"Fractional: {marker.fractional}\nCube edge: {marker.size:g} Å\nSymmetry copies: {marker.symmetry_equivalents}")
                self.setItem(row, 0, name)
                color = QTableWidgetItem("■")
                color.setFlags(name.flags())
                color.setForeground(QColor(marker.color))
                color.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                self.setItem(row, 1, color)
                visible = QTableWidgetItem()
                visible.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                visible.setCheckState(Qt.CheckState.Unchecked if marker.id in self.document.visual.hidden_vacancy_ids else Qt.CheckState.Checked)
                self.setItem(row, 2, visible)
        finally:
            self.blockSignals(blocked)

    def add_marker(self):
        if self.document is None:
            return
        marker = VacancyMarker(str(uuid4()), f"V{len(self.document.visual.vacancy_markers) + 1}", (0., 0., 0.))
        dialog = VacancyDialog(marker, self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            self.document.visual.vacancy_markers += (dialog.value(),)
            self.refresh()
            self.state_changed.emit()

    def _marker(self, row):
        if self.document is None or row < 0 or self.item(row, 0) is None:
            return None
        identifier = self.item(row, 0).data(Qt.ItemDataRole.UserRole)
        return next((m for m in self.document.visual.vacancy_markers if m.id == identifier), None)

    def _double_clicked(self, row, column):
        marker = self._marker(row)
        if marker is None:
            return
        if column == 1:
            color = QColorDialog.getColor(QColor(marker.color), self, "Vacancy color")
            if not color.isValid():
                return
            updated = replace(marker, color=color.name())
        elif column == 0:
            dialog = VacancyDialog(marker, self)
            if dialog.exec() != QDialog.DialogCode.Accepted:
                return
            updated = dialog.value()
        else:
            return
        self.document.visual.vacancy_markers = tuple(updated if m.id == marker.id else m for m in self.document.visual.vacancy_markers)
        self.refresh()
        self.state_changed.emit()

    def remove_marker(self, row):
        marker = self._marker(row)
        if marker is not None:
            self.document.visual.vacancy_markers = tuple(m for m in self.document.visual.vacancy_markers if m.id != marker.id)
            self.document.visual.hidden_vacancy_ids.discard(marker.id)
            self.refresh()
            self.state_changed.emit()

    def _changed(self, item):
        marker = self._marker(item.row())
        if marker is not None and item.column() == 2:
            hidden = self.document.visual.hidden_vacancy_ids
            (hidden.discard if item.checkState() == Qt.CheckState.Checked else hidden.add)(marker.id)
            self.state_changed.emit()

    def _context_menu(self, point):
        row = self.indexAt(point).row()
        menu = QMenu(self)
        menu.addAction("Add vacancy…", self.add_marker).setEnabled(self.document is not None)
        menu.addAction("Edit vacancy…", lambda: self._double_clicked(row, 0)).setEnabled(row >= 0)
        menu.addAction("Remove vacancy", lambda: self.remove_marker(row)).setEnabled(row >= 0)
        menu.exec(self.viewport().mapToGlobal(point))
