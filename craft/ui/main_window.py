from __future__ import annotations

from collections import Counter
from dataclasses import replace
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt, QTimer, QSignalBlocker
from PySide6.QtGui import (
    QAction,
    QColor,
    QCloseEvent,
    QDragEnterEvent,
    QDropEvent,
    QIcon,
    QKeySequence,
    QPixmap,
)
from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGridLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSlider,
    QSplitter,
    QStackedWidget,
    QStyle,
    QTabBar,
    QTabWidget,
    QToolBar,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from craft.analysis.morphology_export import export_morphology_csv, export_morphology_json
from craft.analysis.morphology_state import (
    load_morphology_state,
    save_morphology_state,
)
from craft.analysis.comparison import (
    ComparisonReport,
    cached_compare,
    compare_documents,
)
from craft.analysis.motif_comparison import MatchLimits, MotifComparisonReport
from craft.analysis.comparison_export import (
    export_comparison_csv,
    export_comparison_json,
)
from craft.analysis.cristma_inorganic import iter_analyze_inorganic
from craft.analysis.hierarchy import (
    HierarchyLevel,
    HierarchyReport,
)
from craft.analysis.passport import build_structural_passport
from craft.analysis.structure_profile import (
    RequestedProfile,
    ResolvedProfile,
)
from craft.analysis.reporting import (
    FigureKind,
    LabelMode,
    ReportFigure,
    StructureReportBuilder,
    ensure_report_draft,
    export_report_json,
    export_table_csv,
)
from craft.core.collection import StructureCollection
from craft.core.document import StructureDocument, load_document
from craft.core.project import PROJECT_SUFFIX, LoadedProject, load_project, save_project
from craft.core.progressive_load import (
    LoadStage,
    StructureLoadUpdate,
    iter_load_updates,
    iter_reanalysis_updates,
)
from craft.core.reference_data_warmup import start_cristma_reference_data_warmup
from craft.core.scientific_cache import ScientificRequestKey
from craft.core.structure_io import is_supported_structure_path, load_structure_files
from craft.core.scene import build_scene
from craft.core.site_orbits import (
    hierarchy_object_orbits,
    polyhedron_orbits,
    site_orbit_key,
    site_orbits,
)
from craft.presentation.organic_scene import (
    OrganicSceneData,
    OrganicSceneMode,
    build_organic_scene,
)
from craft.ui.organic_views import (
    OrganicViewKind,
    default_organic_view,
    organic_analysis_summary,
    organic_scene_mode,
)
from craft.ui.analysis_workspace import AnalysisWorkspace
from craft.ui.compare_workspace import CompareWorkspace
from craft.ui.camera_controls import view_lattice_axis, zoom_view
from craft.ui.comparison_requests import (
    ComparisonRequestManager,
    QtComparisonExecutor,
)
from craft.ui.dual_viewer import DualStructureViewer
from craft.ui.hierarchy_tree import HierarchyTree
from craft.ui.inspector_sections import InspectorSections
from craft.ui.interpretation_panel import InterpretationPanel
from craft.ui.morphology_workspace import MorphologyWorkspace

from craft.ui.report_capture import (
    capture_report_figure,
    capture_automatic_report_figure,
    capture_morphology_report_figure,
    render_manifest_preview,
    standard_overview_manifest,
)
from craft.ui.sites_panel import SitesPanel
from craft.ui.structure_load_requests import (
    QtStructureLoadExecutor,
    StructureLoadRequestManager,
)
from craft.ui.viewer import StructureViewer
from craft.ui.workspace_stack import WorkspaceStack
from craft.ui.viewer_state import read_viewer_state, clear_viewer_document
from craft.ui.project_view import capture_project_view, capture_project_workspace, restore_project_camera, restore_project_controls
from craft.knowledge.resolve import (
    remove_overlay,
    resolve_interpretation,
)

REPRESENTATIONS = (
    ("Structure", HierarchyLevel.SITES),
    ("Topology", HierarchyLevel.TOPOLOGY),
)

SPECIAL_WORKSPACE_TABS = (
    ("Morphology", "morphology"),
    ("Report", "report"),
)

PROJECT_ROOT = Path(__file__).resolve().parents[3]
GEHLENITE_DEMO = PROJECT_ROOT / "examples" / "gehlenite_Ca2Al2SiO7_average.cif"
APPLICATION_COMPARISON_LIMITS = MatchLimits(
    max_states=50_000,
    max_seconds=5.0,
    max_nodes=128,
)


def _caption(text: str) -> QLabel:
    label = QLabel(text)
    label.setObjectName("eyebrow")
    return label


def _metric_card(title: str) -> tuple[QFrame, QLabel, QLabel]:
    frame = QFrame()
    frame.setObjectName("dashboardCard")
    layout = QVBoxLayout(frame)
    layout.setContentsMargins(14, 12, 14, 12)
    caption = QLabel(title)
    caption.setObjectName("metricTitle")
    value = QLabel("—")
    value.setObjectName("metricValue")
    value.setWordWrap(True)
    layout.addWidget(caption)
    layout.addWidget(value)
    return frame, caption, value


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("CRAFT — Structural Mechanics")
        self.resize(1500, 920)
        self.setAcceptDrops(True)
        self.collection = StructureCollection(max_compared=2)
        self.comparison_limits = APPLICATION_COMPARISON_LIMITS
        self.active_document_id: str | None = None
        self.structure = None
        self.hierarchy = None
        # Reserved for a future immutable series result supplied by CrIStMa.
        # CRAFT no longer owns or imports a local series-analysis model.
        self.series_report: object | None = None
        self.current_path: Path | None = None
        self.project_path: Path | None = None
        self._picked_polyhedron_id: str | None = None
        self._picked_scene_object: tuple[str, object] | None = None
        self._focused_molecule_id: str | None = None
        self.scene_rebuild_timer = QTimer(self)
        self.scene_rebuild_timer.setSingleShot(True)
        self.scene_rebuild_timer.setInterval(90)
        self.scene_rebuild_timer.timeout.connect(self._rebuild_scene)
        self._build_ui()
        self._build_actions()
        self._visualization_changed(redraw=False)
        self._initialize_comparison_requests(QtComparisonExecutor(self))
        self._initialize_structure_load_requests(QtStructureLoadExecutor(self))
        self.statusBar().showMessage("Ready · drop a CIF or open a structure")
        start_cristma_reference_data_warmup()

    def _build_ui(self) -> None:
        self.compare_workspace = CompareWorkspace()
        self.compare_workspace.visual_requested.connect(self.show_visual_comparison)
        self.compare_workspace.focus_requested.connect(self._focus_comparison)
        self.compare_workspace.export_csv_requested.connect(self.export_comparison_csv)
        self.compare_workspace.export_json_requested.connect(self.export_comparison_json)
        self.compare_workspace.export_images_requested.connect(self.export_comparison_images)
        self.morphology_workspace = MorphologyWorkspace()
        self.morphology_workspace.cif_files_dropped.connect(self._load_dropped_cifs)
        self.morphology_workspace.save_requested.connect(self.save_morphology_model)
        self.morphology_workspace.open_requested.connect(self.open_morphology_model)
        self.morphology_workspace.export_csv_requested.connect(self.export_morphology_table)
        self.morphology_workspace.export_png_requested.connect(self.export_morphology_image)
        self.morphology_workspace.result_installed.connect(self._update_morphology_actions)
        self.analysis_workspace = AnalysisWorkspace()
        self.analysis_workspace.draft_changed.connect(self._report_draft_changed)
        self.analysis_workspace.snapshot_requested.connect(self._snapshot_for_report)
        self.analysis_workspace.standard_overview_requested.connect(
            self._standard_overview_for_report
        )
        self.analysis_workspace.export_csv_requested.connect(self.export_analysis_csv)
        self.analysis_workspace.export_json_requested.connect(self.export_analysis_json)
        self.analysis_workspace.export_html_requested.connect(self.export_illustrated_report)
        self.analysis_workspace.export_docx_requested.connect(self.export_word_report)
        root = QSplitter(Qt.Orientation.Horizontal)
        root.setChildrenCollapsible(False)
        root.addWidget(self._hierarchy_explorer())
        root.addWidget(self._workspace())
        root.addWidget(self._inspector())
        root.setSizes([285, 930, 285])
        self.structure_workspace = root
        self.comparison_mode_stack.currentChanged.connect(self._sync_report_layout)
        self.central_stack = QStackedWidget()
        self.central_stack.addWidget(self.structure_workspace)
        self.setCentralWidget(self.central_stack)
        self._build_output_dock()

    def _sync_report_layout(self, _index: int = -1) -> None:
        """Give the report the full workspace, preserving the structure layout."""
        root = self.structure_workspace
        report_open = self.comparison_mode_stack.currentWidget() is self.analysis_workspace
        saved = getattr(self, "_report_layout_state", None)
        panels = (root.widget(0), root.widget(2))
        if report_open and saved is None:
            self._report_layout_state = (root.sizes(), tuple(not panel.isHidden() for panel in panels))
            for panel in panels:
                panel.hide()
        elif not report_open and saved is not None:
            sizes, visibility = saved
            for panel, visible in zip(panels, visibility):
                panel.setVisible(visible)
            root.setSizes(sizes)
            self._report_layout_state = None

    def _hierarchy_explorer(self) -> QWidget:
        panel = QWidget()
        panel.setObjectName("sidePanel")
        panel.setMinimumWidth(255)
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(11, 13, 11, 11)
        browser = QWidget()
        browser_layout = QVBoxLayout(browser)
        browser_layout.setContentsMargins(0, 0, 0, 0)
        browser_layout.addWidget(_caption("HIERARCHY EXPLORER"))
        self.tree_filter = QLineEdit()
        self.tree_filter.setPlaceholderText("Filter objects…")
        self.tree_filter.textChanged.connect(self._filter_tree)
        browser_layout.addWidget(self.tree_filter)
        self.object_tree = HierarchyTree()
        self.object_tree.setHeaderHidden(True)
        self.object_tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.object_tree.object_selected.connect(self._hierarchy_object_selected)
        self.object_tree.object_selected.connect(self._hierarchy_scope_selected)
        self.object_tree.compare_toggled.connect(self._toggle_compare_document)
        self.object_tree.visibility_changed.connect(self._set_document_visibility)
        self.object_tree.customContextMenuRequested.connect(self._tree_context_menu)
        browser_layout.addWidget(self.object_tree, 1)
        self.sites_panel = SitesPanel()
        self.sites_panel.setMinimumHeight(220)
        self.sites_panel.state_changed.connect(self._sites_state_changed)
        self.sites_panel.scope_object_selected.connect(self._table_object_selected)
        self.sites_panel.report_draft_changed.connect(self._report_draft_changed)
        self.sites_panel.organic_object_activated.connect(
            self._organic_object_activated
        )
        self.explorer_splitter = QSplitter(Qt.Orientation.Vertical)
        self.explorer_splitter.setChildrenCollapsible(False)
        self.explorer_splitter.addWidget(browser)
        self.explorer_splitter.addWidget(self.sites_panel)
        self.explorer_splitter.setStretchFactor(0, 1)
        self.explorer_splitter.setStretchFactor(1, 1)
        self.explorer_splitter.setSizes((390, 390))
        layout.addWidget(self.explorer_splitter, 1)
        self.compare_structures_button = QPushButton("Compare structures")
        self.compare_structures_button.setEnabled(False)
        self.compare_structures_button.clicked.connect(self.show_selected_comparison)
        layout.addWidget(self.compare_structures_button)
        return panel

    def _workspace(self) -> QWidget:
        center = QWidget()
        layout = QVBoxLayout(center)
        layout.setContentsMargins(7, 7, 7, 7)
        layout.setSpacing(6)
        self.view_tabs = QTabBar()
        self.view_tabs.setObjectName("hierarchyScale")
        self.view_tabs.setExpanding(True)
        for name, level in REPRESENTATIONS:
            index = self.view_tabs.addTab(name)
            self.view_tabs.setTabData(index, level.value)
        for name, value in SPECIAL_WORKSPACE_TABS:
            index = self.view_tabs.addTab(name)
            self.view_tabs.setTabData(index, value)
        self.view_tabs.currentChanged.connect(self._view_tab_changed)
        layout.addWidget(self.view_tabs)
        self.viewer = StructureViewer()
        self.viewer.cif_files_dropped.connect(self._load_dropped_cifs)
        self.viewer.scene_object_picked.connect(self._scene_object_picked)
        self.viewer.scene_selection_cleared.connect(self._scene_selection_cleared)
        self.viewer.edit_context_menu_requested.connect(self._scene_edit_context_menu)
        self.dual_viewer: DualStructureViewer | None = None
        self.viewer_stack = QStackedWidget()
        self.viewer_stack.addWidget(self.viewer)
        self.comparison_mode_tabs = QTabBar()
        self.comparison_mode_tabs.setObjectName("comparisonModeTabs")
        self.comparison_mode_tabs.setExpanding(True)
        self.comparison_mode_tabs.addTab("Visual comparison")
        self.comparison_mode_tabs.addTab("Comparison table")
        self.comparison_mode_tabs.currentChanged.connect(self._comparison_mode_tab_changed)
        self.comparison_mode_tabs.hide()
        layout.addWidget(self.comparison_mode_tabs)
        self.comparison_visual_page = QWidget()
        visual_layout = QVBoxLayout(self.comparison_visual_page)
        visual_layout.setContentsMargins(0, 0, 0, 0)
        visual_layout.setSpacing(6)
        self._structure_summary().hide()
        visual_layout.addWidget(self.viewer_stack, 1)
        self.comparison_mode_stack = WorkspaceStack()
        self.comparison_mode_stack.addWidget(self.comparison_visual_page)
        self.comparison_mode_stack.addWidget(self.compare_workspace)
        self.comparison_mode_stack.addWidget(self.morphology_workspace)
        self.comparison_mode_stack.addWidget(self.analysis_workspace)
        layout.addWidget(self.comparison_mode_stack, 1)
        return center

    def _structure_summary(self) -> QWidget:
        summary = QFrame()
        self.summary_bar = summary
        summary.setObjectName("summaryBar")
        summary.setMaximumHeight(132)
        layout = QVBoxLayout(summary)
        layout.setContentsMargins(9, 6, 9, 6)
        layout.addWidget(_caption("STRUCTURE SUMMARY"))
        grid = QGridLayout()
        self.dashboard_values: dict[str, QLabel] = {}
        cards = (
            ("hierarchy", "Structural passport"),
            ("rigidity", "Polyhedral geometry"),
            ("mechanism", "Dominant mechanism"),
            ("nte", "Potential NTE mechanism"),
            ("flexibility", "Predicted flexibility"),
        )
        for index, (key, label) in enumerate(cards):
            frame, _caption_label, value = _metric_card(label)
            self.dashboard_values[key] = value
            grid.addWidget(frame, 0, index)
        layout.addLayout(grid)
        return summary

    def _inspector(self) -> QWidget:
        panel = QWidget()
        panel.setObjectName("sidePanel")
        panel.setMinimumWidth(270)
        layout = QVBoxLayout(panel)
        layout.setContentsMargins(8, 8, 8, 8)
        self.inspector_tabs = QTabWidget()
        self.inspector_tabs.addTab(self._analysis_inspector(), "Details")
        self.inspector_tabs.addTab(self._visualization_inspector(), "Display")
        self.interpretation_panel = InterpretationPanel()
        self.interpretation_panel.remove_requested.connect(self._remove_interpretation)
        interpretation_tab = self.inspector_tabs.addTab(self.interpretation_panel, "Interpretation")
        self.inspector_tabs.setTabVisible(interpretation_tab, False)
        self.inspector_tabs.setCurrentIndex(1)
        layout.addWidget(self.inspector_tabs)
        return panel

    def _analysis_inspector(self) -> QWidget:
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.addWidget(_caption("SELECTED OBJECT ANALYSIS"))
        self.selected_title = QLabel("Nothing selected")
        self.selected_title.setObjectName("selectedTitle")
        self.selected_analysis = QLabel("Choose an object in the hierarchy tree.")
        self.selected_analysis.setWordWrap(True)
        self.selected_analysis.setTextFormat(Qt.TextFormat.RichText)
        self.selected_analysis.setAlignment(Qt.AlignmentFlag.AlignTop)
        layout.addWidget(self.selected_title)
        layout.addWidget(self.selected_analysis)
        self.local_environment_caption = _caption("LOCAL BLOCK ENVIRONMENT")
        self.local_environment = QLabel()
        self.local_environment.setObjectName("localEnvironment")
        self.local_environment.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.local_environment.setTextFormat(Qt.TextFormat.RichText)
        self.local_environment.setWordWrap(True)
        self.local_environment_caption.hide()
        self.local_environment.hide()
        layout.addWidget(self.local_environment_caption)
        layout.addWidget(self.local_environment)
        layout.addStretch()
        scroll.setWidget(body)
        return scroll

    def _visualization_inspector(self) -> QWidget:
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.setContentsMargins(2, 4, 2, 2)
        layout.addWidget(_caption("VISUALIZATION"))
        sections = InspectorSections()
        self.display_sections = sections
        layout.addWidget(sections)

        self.show_checks: dict[str, QCheckBox] = {}

        def show_checkbox(key: str, label: str) -> QCheckBox:
            checkbox = QCheckBox(label)
            checkbox.setChecked(True)
            checkbox.toggled.connect(self._visualization_changed)
            self.show_checks[key] = checkbox
            return checkbox

        general = QWidget()
        general_layout = QVBoxLayout(general)
        general_form = QFormLayout()
        self.render_style_combo = QComboBox()
        self.render_style_combo.addItems(("Publication", "Soft", "Technical"))
        self.render_style_combo.currentTextChanged.connect(self._visualization_changed)
        general_form.addRow("Rendering style", self.render_style_combo)
        self.representation_combo = QComboBox()
        for label, level in REPRESENTATIONS:
            self.representation_combo.addItem(label, level.value)
        self.representation_combo.currentIndexChanged.connect(self._representation_changed)
        general_form.addRow("Hierarchy level", self.representation_combo)
        self.topology_node_combo = QComboBox()
        self.topology_node_combo.addItem('Polyhedron centres', 'polyhedra')
        self.topology_node_combo.addItem('Atomic positions', 'sites')
        self.topology_node_combo.setToolTip(
            'Polyhedron centres show shared corners, edges and faces. Atomic positions show atoms and contacts.'
        )
        self.topology_node_combo.currentIndexChanged.connect(self._visualization_changed)
        general_form.addRow('Topology nodes', self.topology_node_combo)
        self.topology_node_size_slider = QSlider(Qt.Orientation.Horizontal)
        self.topology_node_size_slider.setRange(25, 400)
        self.topology_node_size_slider.setValue(175)
        self.topology_node_size_slider.setToolTip('Topology node size: independent of atom radii in the structure view.')
        self.topology_node_size_slider.valueChanged.connect(self._visualization_changed)
        general_form.addRow('Topology node size', self.topology_node_size_slider)
        self.color_combo = QComboBox()
        self.color_combo.addItems(("Automatic", "Element", "Structural block", "Mechanical block", "Distortion"))
        self.color_combo.currentTextChanged.connect(self._visualization_changed)
        general_form.addRow("Color by", self.color_combo)
        general_layout.addLayout(general_form)
        self.cell_check = QCheckBox("Unit-cell frame")
        self.cell_check.setChecked(True)
        self.cell_check.toggled.connect(self._visualization_changed)
        self.axes_check = QCheckBox("Orientation compass")
        self.axes_check.setChecked(True)
        self.axes_check.toggled.connect(self._visualization_changed)
        self.legend_check = QCheckBox("Publication legend")
        self.legend_check.toggled.connect(self._visualization_changed)
        self.cell_dimensions_check = QCheckBox("Cell dimensions")
        self.cell_dimensions_check.setChecked(False)
        self.cell_dimensions_check.toggled.connect(self._visualization_changed)
        general_layout.addWidget(self.cell_check)
        general_layout.addWidget(self.axes_check)
        general_layout.addWidget(self.legend_check)
        general_layout.addWidget(self.cell_dimensions_check)
        general_layout.addWidget(QLabel("Unit-cell line width"))
        self.cell_line_slider = QSlider(Qt.Orientation.Horizontal)
        self.cell_line_slider.setRange(5, 40)
        self.cell_line_slider.setValue(18)
        self.cell_line_slider.valueChanged.connect(self._visualization_changed)
        general_layout.addWidget(self.cell_line_slider)
        general_layout.addWidget(QLabel("Compass size"))
        self.axes_size_slider = QSlider(Qt.Orientation.Horizontal)
        self.axes_size_slider.setRange(20, 42)
        self.axes_size_slider.setValue(30)
        self.axes_size_slider.valueChanged.connect(self._visualization_changed)
        general_layout.addWidget(self.axes_size_slider)
        general_layout.addWidget(QLabel("Legend scale"))
        self.legend_scale_slider = QSlider(Qt.Orientation.Horizontal)
        self.legend_scale_slider.setRange(50, 200)
        self.legend_scale_slider.setValue(100)
        self.legend_scale_slider.setToolTip("Legend size: 50–200%; symbols and captions scale together")
        self.legend_scale_slider.valueChanged.connect(self._visualization_changed)
        general_layout.addWidget(self.legend_scale_slider)
        layout_hint = QLabel("Drag to rotate. Double-click the structure, legend or compass, then drag to move it. Esc cancels.")
        layout_hint.setWordWrap(True)
        general_layout.addWidget(layout_hint)
        general_layout.addStretch()
        sections.add_section("General", general, expanded=True)

        atoms = QWidget()
        atoms_layout = QVBoxLayout(atoms)
        atoms_layout.addWidget(show_checkbox("atoms", "Show atoms"))
        atoms_form = QFormLayout()
        self.radius_combo = QComboBox()
        self.radius_combo.addItem("Coordination ionic", "coordination_ionic")
        self.radius_combo.addItem("Covalent", "covalent")
        self.radius_combo.addItem("Uniform", "uniform")
        self.radius_combo.currentIndexChanged.connect(self._visualization_changed)
        atoms_form.addRow("Radius model", self.radius_combo)
        atoms_layout.addLayout(atoms_form)
        atoms_layout.addWidget(QLabel("Atomic scale"))
        self.atom_scale = QSlider(Qt.Orientation.Horizontal)
        self.atom_scale.setRange(45, 180)
        self.atom_scale.setValue(100)
        self.atom_scale.valueChanged.connect(self._visualization_changed)
        atoms_layout.addWidget(self.atom_scale)
        self.labels_check = QCheckBox("Site labels with subscripts")
        self.labels_check.toggled.connect(self._visualization_changed)
        self.boundary_atoms_check = QCheckBox("Complete coordination beyond cell")
        self.boundary_atoms_check.setChecked(False)
        self.boundary_atoms_check.toggled.connect(self._rebuild_scene)
        self.split_occupancy_check = QCheckBox("Split mixed occupancies")
        self.split_occupancy_check.setChecked(True)
        self.split_occupancy_check.toggled.connect(self._visualization_changed)
        self.vacancy_sector_check = QCheckBox("Show vacancy sectors")
        self.vacancy_sector_check.setChecked(True)
        self.vacancy_sector_check.toggled.connect(self._visualization_changed)
        atoms_layout.addWidget(self.labels_check)
        atoms_layout.addWidget(self.boundary_atoms_check)
        atoms_layout.addWidget(self.split_occupancy_check)
        atoms_layout.addWidget(self.vacancy_sector_check)
        atoms_layout.addStretch()
        sections.add_section("Atoms", atoms)

        bonds = QWidget()
        bonds_layout = QVBoxLayout(bonds)
        bonds_layout.addWidget(show_checkbox("bonds", "Show bonds"))
        bonds_form = QFormLayout()
        self.bond_style_combo = QComboBox()
        self.bond_style_combo.addItem("Bicolor cylinder", "bicolor")
        self.bond_style_combo.addItem("Unicolor cylinder", "unicolor")
        self.bond_style_combo.currentIndexChanged.connect(self._visualization_changed)
        bonds_form.addRow("Bond style", self.bond_style_combo)
        bonds_layout.addLayout(bonds_form)
        bonds_layout.addWidget(QLabel("Cylinder radius"))
        self.bond_radius_slider = QSlider(Qt.Orientation.Horizontal)
        self.bond_radius_slider.setRange(1, 15)
        self.bond_radius_slider.setValue(3)
        self.bond_radius_slider.valueChanged.connect(self._visualization_changed)
        bonds_layout.addWidget(self.bond_radius_slider)
        bonds_layout.addStretch()
        sections.add_section("Bonds", bonds)

        polyhedra = QWidget()
        polyhedra_layout = QVBoxLayout(polyhedra)
        polyhedra_layout.addWidget(show_checkbox("polyhedra", "Show polyhedra"))
        polyhedra_layout.addWidget(show_checkbox("centers", "Show central atoms"))
        self.poly_edges_check = QCheckBox("Show polyhedral edges")
        self.poly_edges_check.setChecked(True)
        self.poly_edges_check.toggled.connect(self._visualization_changed)
        self.spokes_check = QCheckBox("Show center–vertex bonds")
        self.spokes_check.setChecked(True)
        self.spokes_check.toggled.connect(self._visualization_changed)
        polyhedra_layout.addWidget(self.poly_edges_check)
        polyhedra_layout.addWidget(self.spokes_check)
        polyhedra_layout.addWidget(QLabel("Plane opacity"))
        self.poly_opacity = QSlider(Qt.Orientation.Horizontal)
        self.poly_opacity.setRange(8, 95)
        self.poly_opacity.setValue(36)
        self.poly_opacity.valueChanged.connect(self._visualization_changed)
        polyhedra_layout.addWidget(self.poly_opacity)
        polyhedra_layout.addWidget(QLabel("Edge width"))
        self.poly_edge_slider = QSlider(Qt.Orientation.Horizontal)
        self.poly_edge_slider.setRange(5, 45)
        self.poly_edge_slider.setValue(20)
        self.poly_edge_slider.valueChanged.connect(self._visualization_changed)
        polyhedra_layout.addWidget(self.poly_edge_slider)
        polyhedra_layout.addStretch()
        sections.add_section("Polyhedra", polyhedra)

        blocks = QWidget()
        blocks_layout = QVBoxLayout(blocks)
        self.pivots_check = QCheckBox("Shared atoms / pivot candidates")
        self.pivots_check.setChecked(False)
        self.pivots_check.toggled.connect(self._visualization_changed)
        self.show_checks["connectors"] = self.pivots_check
        blocks_layout.addWidget(self.pivots_check)
        self.pivot_labels_check = QCheckBox("Pivot labels and angles")
        self.pivot_labels_check.setChecked(False)
        self.pivot_labels_check.toggled.connect(self._visualization_changed)
        blocks_layout.addWidget(self.pivot_labels_check)
        blocks_layout.addWidget(QLabel(
            "Pivot candidates are geometric only.\n"
            "A structure series is required to\n"
            "confirm RUM-like motion.\n\n"
            "Choose “Mechanical block” in Color by\n"
            "to show stable colors by block type."
        ))
        blocks_layout.addStretch()
        sections.add_section("Blocks", blocks)
        sections.add_section("Cell", self._cell_inspector())

        return body

    def _cell_inspector(self) -> QWidget:
        body = QWidget()
        layout = QVBoxLayout(body)
        layout.addWidget(_caption("CELL"))
        self.cell_summary = QLabel("No structure")
        self.cell_summary.setWordWrap(True)
        layout.addWidget(self.cell_summary)
        layout.addWidget(QLabel("Compound type"))
        self.compound_type_combo = QComboBox()
        self.compound_type_combo.addItem("Auto", RequestedProfile.AUTO.value)
        self.compound_type_combo.addItem("Inorganic", RequestedProfile.INORGANIC.value)
        self.compound_type_combo.addItem(
            "Organic / metal-organic",
            RequestedProfile.ORGANIC_METAL_ORGANIC.value,
        )
        self.compound_type_combo.currentIndexChanged.connect(
            self._profile_requested_changed
        )
        layout.addWidget(self.compound_type_combo)
        self.compound_type_result = QLabel("Detected: not analyzed")
        self.compound_type_result.setWordWrap(True)
        layout.addWidget(self.compound_type_result)
        layout.addWidget(QLabel("Cell bounds (fractional)"))
        bounds_grid = QGridLayout()
        bounds_grid.addWidget(QLabel("Axis"), 0, 0)
        bounds_grid.addWidget(QLabel("Min"), 0, 1)
        bounds_grid.addWidget(QLabel("Max"), 0, 2)
        self.cell_min_spins = []
        self.cell_max_spins = []
        for row, axis in enumerate(("a", "b", "c"), start=1):
            bounds_grid.addWidget(QLabel(axis), row, 0)
            minimum = QDoubleSpinBox()
            maximum = QDoubleSpinBox()
            for spin in (minimum, maximum):
                spin.setRange(-6.0, 6.0)
                spin.setDecimals(3)
                spin.setSingleStep(0.1)
                spin.setAccelerated(False)
                spin.setKeyboardTracking(False)
                spin.valueChanged.connect(self._schedule_scene_rebuild)
            minimum.setValue(0.0)
            maximum.setValue(1.0)
            bounds_grid.addWidget(minimum, row, 1)
            bounds_grid.addWidget(maximum, row, 2)
            self.cell_min_spins.append(minimum)
            self.cell_max_spins.append(maximum)
        layout.addLayout(bounds_grid)
        self.periodic_grid_check = QCheckBox("Periodic cell grid")
        self.periodic_grid_check.setChecked(False)
        self.periodic_grid_check.setToolTip(
            "Draw all unit-cell frames inside the selected Min/Max range"
        )
        self.periodic_grid_check.toggled.connect(self._visualization_changed)
        self.periodic_check = self.periodic_grid_check
        layout.addWidget(self.periodic_grid_check)
        self.contact_limit_label = QLabel("Contact limit ρ")
        layout.addWidget(self.contact_limit_label)
        self.contact_limit = QDoubleSpinBox()
        self.contact_limit.setRange(1.0, 3.0)
        self.contact_limit.setSingleStep(0.05)
        self.contact_limit.setValue(1.60)
        self.contact_limit.setKeyboardTracking(False)
        self.contact_limit.valueChanged.connect(self._contact_limit_changed)
        layout.addWidget(self.contact_limit)
        layout.addStretch()
        return body

    def _show_cell_settings(self) -> None:
        self.inspector_tabs.setCurrentIndex(1)
        self.display_sections.reveal("Cell")

    def _build_output_dock(self) -> None:
        self.output_dock = QDockWidget("Output / Console / History", self)
        tabs = QTabWidget()
        self.output = QPlainTextEdit()
        self.output.setReadOnly(True)
        self.output.setPlainText("Crystal Mechanics ready.")
        self.console = QPlainTextEdit()
        self.console.setReadOnly(True)
        self.history = QPlainTextEdit()
        self.history.setReadOnly(True)
        tabs.addTab(self.output, "Output")
        tabs.addTab(self.console, "Console")
        tabs.addTab(self.history, "History")
        self.output_dock.setWidget(tabs)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, self.output_dock)
        self.output_dock.hide()

    def _build_actions(self) -> None:
        menu_bar = self.menuBar()
        file_menu = menu_bar.addMenu("File")
        edit_menu = menu_bar.addMenu("Edit")
        view_menu = menu_bar.addMenu("View")
        structure_menu = menu_bar.addMenu("Structure")
        hierarchy_menu = menu_bar.addMenu("Hierarchy")
        analysis_menu = menu_bar.addMenu("Analysis")
        mechanics_menu = menu_bar.addMenu("Mechanics")
        dynamics_menu = menu_bar.addMenu("Dynamics")
        tools_menu = menu_bar.addMenu("Tools")
        window_menu = menu_bar.addMenu("Window")
        help_menu = menu_bar.addMenu("Help")

        new_action = self._menu_action(file_menu, "New Session", self.close_project, "Ctrl+N")
        open_action = self._menu_action(file_menu, "Open Structure…", self.open_file, "Ctrl+O")
        self._menu_action(file_menu, "Open Project…", self.open_project)
        recent = file_menu.addMenu("Recent Files")
        self._menu_action(recent, "No recent files", enabled=False)
        if GEHLENITE_DEMO.is_file():
            examples = file_menu.addMenu("Open Example")
            self._menu_action(examples, "Gehlenite — Ca₂Al₂SiO₇", self.open_demo)
        file_menu.addSeparator()
        import_menu = file_menu.addMenu("Import")
        self._menu_action(import_menu, "CIF", self.open_file)
        for label in ("POSCAR / CONTCAR", "SHELX RES / INS", "PDB", "XYZ"):
            self._menu_action(import_menu, label, self.open_file)
        export_menu = file_menu.addMenu("Export")
        snapshot_action = self._menu_action(export_menu, "Image…", self.save_screenshot, "Ctrl+Shift+S")
        for label in ("Animation", "Video", "STL", "GLTF", "OBJ"):
            self._menu_action(export_menu, label, enabled=False)
        self._menu_action(export_menu, "Current Analysis Table (CSV)…", self.export_analysis_csv)
        self._menu_action(export_menu, "Analysis Report (JSON)…", self.export_analysis_json)
        self._menu_action(export_menu, "Illustrated Report (HTML)…", self.export_illustrated_report)
        self._menu_action(export_menu, "Word Report (.docx)…", self.export_word_report)
        self.morphology_csv_action = self._menu_action(
            export_menu, "Morphology CSV…", self.export_morphology_table, enabled=False
        )
        self.morphology_json_action = self._menu_action(
            export_menu, "Morphology JSON…", self.export_morphology_json, enabled=False
        )
        self.morphology_png_action = self._menu_action(
            export_menu, "Morphology PNG…", self.export_morphology_image, enabled=False
        )
        file_menu.addSeparator()
        self.open_morphology_action = self._menu_action(
            file_menu, "Open Morphology Model…", self.open_morphology_model, enabled=False
        )
        self.save_morphology_action = self._menu_action(
            file_menu, "Save Morphology Model…", self.save_morphology_model, enabled=False
        )
        file_menu.addSeparator()
        self.save_project_action = self._menu_action(file_menu, "Save Project", self.save_project, "Ctrl+S")
        self._menu_action(file_menu, "Save Project As…", lambda: self.save_project(save_as=True), "Ctrl+Alt+S")
        file_menu.addSeparator()
        self._menu_action(file_menu, "Close Structure", self.close_structure)
        self._menu_action(file_menu, "Close Project", self.close_project)
        file_menu.addSeparator()
        self._menu_action(file_menu, "Preferences…", enabled=False)
        self._menu_action(file_menu, "Exit", self.close, "Ctrl+Q")

        for label in ("Undo", "Redo"):
            self._menu_action(edit_menu, label, enabled=False)
        edit_menu.addSeparator()
        for label in ("Copy Image", "Copy Structure", "Copy Selection"):
            self._menu_action(edit_menu, label, enabled=False)
        edit_menu.addSeparator()
        self._menu_action(edit_menu, "Find Object…", lambda: self.tree_filter.setFocus(), "Ctrl+F")
        self._menu_action(edit_menu, "Rename Block", enabled=False)

        representation = view_menu.addMenu("Representation")
        for label, level in REPRESENTATIONS:
            self._menu_action(representation, label, lambda _checked=False, value=level: self._show_level(value))
        camera = view_menu.addMenu("Camera")
        for label, callback in (
            ("Front", lambda: self._camera("front")),
            ("Back", lambda: self._camera("back")),
            ("Left", lambda: self._camera("left")),
            ("Right", lambda: self._camera("right")),
            ("Top", lambda: self._camera("top")),
            ("Bottom", lambda: self._camera("bottom")),
            ("Along a", lambda: self._view_axis("a")),
            ("Along b", lambda: self._view_axis("b")),
            ("Along c", lambda: self._view_axis("c")),
        ):
            self._menu_action(camera, label, callback)
        projection = view_menu.addMenu("Projection")
        self._menu_action(projection, "Perspective", lambda: self._camera_viewer().plotter.disable_parallel_projection())
        self._menu_action(projection, "Orthographic", lambda: self._camera_viewer().plotter.enable_parallel_projection())
        show = view_menu.addMenu("Show")
        for label, checkbox in (
            ("Unit Cell", self.cell_check),
            ("Axes", self.axes_check),
            ("Labels", self.labels_check),
        ):
            action = self._menu_action(show, label, checkable=True)
            action.setChecked(checkbox.isChecked())
            action.toggled.connect(checkbox.setChecked)
        connectors_action = self._menu_action(show, "Shared atoms / pivot candidates", checkable=True)
        connectors_action.setChecked(False)
        connectors_action.toggled.connect(lambda checked: self._set_show_check("connectors", checked))
        for label in ("Hydrogen", "Symmetry"):
            self._menu_action(show, label, enabled=False)
        color_menu = view_menu.addMenu("Color")
        for label in ("Element", "Structural block", "Mechanical block", "Motion", "Distortion"):
            enabled = label != "Motion" or self.series_report is not None
            self._menu_action(
                color_menu,
                f"By {label}",
                lambda _checked=False, value=label: self._set_color_mode(value),
                enabled=enabled,
            )
        view_menu.addSeparator()
        for label in ("Lighting", "Background", "Stereo"):
            self._menu_action(view_menu, label, enabled=False)
        self._menu_action(view_menu, "Fullscreen", self._toggle_fullscreen, "Ctrl+Shift+F")

        self._menu_action(structure_menu, "Supercell…", self._show_cell_settings)
        self._menu_action(structure_menu, "Add vacancy…", self._add_vacancy)
        for label in ("Wrap Atoms", "Primitive Cell", "Conventional Cell", "Expand Coordination"):
            self._menu_action(structure_menu, label, enabled=False)
        self._menu_action(structure_menu, "Recalculate Polyhedra", self._rebuild_hierarchy)
        self._menu_action(structure_menu, "Recalculate Bonds", self._rebuild_hierarchy)
        measure = structure_menu.addMenu("Measure")
        for label in ("Distance", "Angle", "Torsion", "Plane", "Volume", "Surface"):
            self._menu_action(measure, label, enabled=False)
        structure_menu.addSeparator()
        self._menu_action(structure_menu, "Hide from View", self._hide_selected, "Delete")
        self._menu_action(structure_menu, "Isolate Selected", self._isolate_selected)
        self._menu_action(structure_menu, "Restore Hidden Objects", self._restore_scene)

        for label in (
            "Detect Polyhedra",
            "Build Structural Blocks",
            "Detect Mechanical Blocks",
            "Detect Shared Sites",
            "Generate Skeleton",
            "Generate Topology",
        ):
            self._menu_action(hierarchy_menu, label, self._rebuild_hierarchy)
        hierarchy_menu.addSeparator()
        self._menu_action(hierarchy_menu, "Rebuild Hierarchy", self._rebuild_hierarchy)
        for label in ("Edit Hierarchy", "Merge Blocks", "Split Block", "Lock Block", "Unlock Block"):
            self._menu_action(hierarchy_menu, label, enabled=False)
        hierarchy_menu.addSeparator()
        self._menu_action(hierarchy_menu, "Hierarchy Statistics", lambda: self.summary_bar.show())

        self._menu_action(analysis_menu, "Open Analysis Workspace", self.show_analysis_workspace, "Ctrl+Shift+A")
        self._menu_action(analysis_menu, "Return to Structure", self.show_structure_workspace, "Ctrl+Shift+V")
        analysis_menu.addSeparator()
        for label in ("Standard Structure Paper", "Inorganic / Mineral", "CRAFT Mechanics", "Full Report"):
            self._menu_action(analysis_menu, label, self.show_analysis_workspace)

        for label in (
            "Polyhedron Distortion",
            "Bond Statistics",
            "Angle Statistics",
            "Coordination",
            "Connectivity",
            "Ring Analysis",
            "Network Analysis",
            "Void Analysis",
            "Packing",
        ):
            self._menu_action(mechanics_menu, label, lambda: self.inspector_tabs.setCurrentIndex(0))
        mechanics_menu.addSeparator()
        for label in ("Connector Flexibility", "DOF Analysis", "Framework Statistics"):
            self._menu_action(mechanics_menu, label, lambda: self.summary_bar.show())
        mechanics_menu.addSeparator()
        for label in ("Crystal Complexity", "Hierarchy Metrics"):
            self._menu_action(mechanics_menu, label, lambda: self.summary_bar.show())
        for label in ("Topological Fingerprint", "Block Fingerprint", "Structure Descriptor"):
            self._menu_action(mechanics_menu, label, enabled=False)

        for label in ("Compare Structures", "Temperature Series", "Pressure Series", "Composition Series"):
            self._menu_action(dynamics_menu, label, self.open_series)
        dynamics_menu.addSeparator()
        self.dynamics_motion_actions = []
        for label in ("Rigid Block Motion", "Rotation", "Translation", "Shear", "Connector Angles"):
            self.dynamics_motion_actions.append(
                self._menu_action(
                    dynamics_menu,
                    label,
                    lambda: self.output_dock.show(),
                    enabled=self.series_report is not None,
                )
            )
        dynamics_menu.addSeparator()
        for label in ("Animation", "Timeline", "Export Motion"):
            self._menu_action(dynamics_menu, label, enabled=False)

        for label in ("Database Browser", "CIF Validator", "Symmetry Finder", "Cell Transformation", "Coordinate Converter", "Tolerance Settings", "Plugin Manager"):
            self._menu_action(tools_menu, label, enabled=False)
        self._menu_action(tools_menu, "Python Console", lambda: self.output_dock.show())

        window_menu.addAction(self.output_dock.toggleViewAction())
        summary_action = self._menu_action(window_menu, "Summary", checkable=True)
        summary_action.setChecked(True)
        summary_action.toggled.connect(self.summary_bar.setVisible)
        self._menu_action(window_menu, "Reset Layout", lambda: self.statusBar().showMessage("Default layout restored"))
        self._menu_action(window_menu, "Tile Windows", enabled=False)

        for label in ("User Guide", "Tutorials", "Hot Keys"):
            self._menu_action(help_menu, label, enabled=False)
        if GEHLENITE_DEMO.is_file():
            self._menu_action(help_menu, "Open Gehlenite Example", self.open_demo)
        self._menu_action(help_menu, "About CRAFT", self._about)

        toolbar = QToolBar("Main")
        toolbar.setMovable(False)
        series_action = QAction("Open Series…", self)
        series_action.triggered.connect(self.open_series)
        open_action.setIcon(self.style().standardIcon(QStyle.StandardPixmap.SP_DialogOpenButton))
        series_action.setIcon(self.style().standardIcon(QStyle.StandardPixmap.SP_DirOpenIcon))
        self.save_project_action.setIcon(self.style().standardIcon(QStyle.StandardPixmap.SP_DialogSaveButton))
        self.save_project_action.setToolTip("Save CRAFT project: structures, colours and visibility (Ctrl+S)")
        toolbar.addActions((open_action, series_action, self.save_project_action))
        toolbar.addSeparator()
        for axis in ("a", "b", "c"):
            action = QAction(axis, self)
            action.triggered.connect(lambda _checked=False, value=axis: self._view_axis(value))
            toolbar.addAction(action)
        toolbar.addSeparator()
        fit_action = QAction("Fit", self)
        fit_action.triggered.connect(lambda: self._camera_viewer().plotter.reset_camera())
        toolbar.addAction(fit_action)
        zoom_in_action = QAction("Zoom +", self)
        zoom_in_action.triggered.connect(lambda: self._zoom_camera(1.2))
        toolbar.addAction(zoom_in_action)
        zoom_out_action = QAction("Zoom −", self)
        zoom_out_action.triggered.connect(lambda: self._zoom_camera(1.0 / 1.2))
        toolbar.addAction(zoom_out_action)
        toolbar.addSeparator()
        self.edit_mode_action = QAction("Select", self)
        self.edit_mode_action.setCheckable(True)
        self.edit_mode_action.setShortcut(QKeySequence("E"))
        self.edit_mode_action.setShortcutContext(Qt.ShortcutContext.ApplicationShortcut)
        self.edit_mode_action.setToolTip(
            "Selection mode (E); hold A/B/P/U/R to choose the object type"
        )
        self.edit_mode_action.toggled.connect(
            lambda checked: self._command_viewer().set_edit_mode(checked)
        )
        if "viewer" in self.__dict__:
            self.viewer.edit_mode_changed.connect(self.edit_mode_action.setChecked)
        toolbar.addAction(self.edit_mode_action)
        report_snapshot_action = QAction("Add to report", self)
        report_snapshot_action.setToolTip(
            "Add this view with an automatic description, caption and relevant tables"
        )
        report_snapshot_action.triggered.connect(self._snapshot_for_report)
        toolbar.addAction(report_snapshot_action)
        toolbar.addSeparator()
        hide_action = QAction("Hide", self)
        hide_action.setToolTip("Hide selected hierarchy objects from the view; CIF stays unchanged")
        hide_action.setShortcut(QKeySequence(Qt.Key.Key_Delete))
        hide_action.triggered.connect(self._hide_selected)
        toolbar.addAction(hide_action)
        isolate_action = QAction("Isolate", self)
        isolate_action.triggered.connect(self._isolate_selected)
        toolbar.addAction(isolate_action)
        restore_action = QAction("Restore", self)
        restore_action.triggered.connect(self._restore_scene)
        toolbar.addAction(restore_action)
        toolbar.addWidget(QLabel("  Hierarchy level  "))
        self.toolbar_view_combo = QComboBox()
        for label, level in REPRESENTATIONS:
            self.toolbar_view_combo.addItem(label, level.value)
        self.toolbar_view_combo.currentIndexChanged.connect(
            lambda index: self._show_level(HierarchyLevel(self.toolbar_view_combo.itemData(index)))
        )
        toolbar.addWidget(self.toolbar_view_combo)
        self.addToolBar(toolbar)
        self._update_morphology_actions()

    def _update_morphology_actions(self, *_args) -> None:
        has_structure = self.structure is not None
        has_result = has_structure and self.morphology_workspace.current_model is not None
        for action in (
            self.open_morphology_action,
            self.save_morphology_action,
        ):
            action.setEnabled(has_structure)
        for action in (
            self.morphology_csv_action,
            self.morphology_json_action,
            self.morphology_png_action,
        ):
            action.setEnabled(has_result)

    def _menu_action(
        self,
        menu,
        text: str,
        callback=None,
        shortcut: str | None = None,
        enabled: bool = True,
        checkable: bool = False,
    ) -> QAction:
        action = QAction(text, self)
        action.setEnabled(enabled)
        action.setCheckable(checkable)
        if shortcut:
            action.setShortcut(shortcut)
        if callback is not None:
            action.triggered.connect(callback)
        menu.addAction(action)
        return action

    def close_project(self) -> None:
        self.collection = StructureCollection(max_compared=self.collection.max_compared)
        self.project_path = None
        self._active_comparison_signature = None
        self._active_comparison_bundle = None
        self._installed_comparison_visual_signature = None
        self.close_structure()
        self.sites_panel.set_document(None)

    def close_structure(self) -> None:
        MainWindow._discard_scene_selection(self)
        self.active_document_id = None
        self._active_structure_load_signature = None
        self._structure_load_document_ids = {}
        self.structure = None
        self.hierarchy = None
        self.series_report = None
        self.current_path = None
        self.object_tree.clear()
        self.selected_title.setText("Nothing selected")
        self.selected_analysis.setText("Choose an object in the hierarchy tree.")
        self._clear_local_environment()
        self.cell_summary.setText("No structure")
        for value in self.dashboard_values.values():
            value.setText("—")
        clear_viewer_document(self.viewer)
        dual = getattr(self, "dual_viewer", None)
        if dual is not None:
            dual.clear_pair()
        comparison = getattr(self, "compare_workspace", None)
        if comparison is not None:
            comparison.set_loading("Open two structures to compare")
        compare_button = getattr(self, "compare_structures_button", None)
        if compare_button is not None:
            compare_button.setEnabled(False)
        self.morphology_workspace.clear_document()
        viewer_stack = getattr(self, "viewer_stack", None)
        if viewer_stack is not None:
            viewer_stack.setCurrentWidget(self.viewer)
        modes = getattr(self, "comparison_mode_stack", None)
        visual_page = getattr(self, "comparison_visual_page", None)
        if modes is not None and visual_page is not None:
            modes.setCurrentWidget(visual_page)
        comparison_tabs = getattr(self, "comparison_mode_tabs", None)
        if comparison_tabs is not None:
            comparison_tabs.setVisible(False)
        MainWindow._sync_hierarchy_controls(self, HierarchyLevel.SITES, force_tab=True)
        self._update_morphology_actions()
        self.statusBar().showMessage("New empty session")

    def closeEvent(self, event: QCloseEvent) -> None:
        MainWindow._close_comparison_requests(self)
        MainWindow._close_structure_load_requests(self)
        self.morphology_workspace.close_requests()
        from pyvistaqt import QtInteractor
        # Hidden morphology/comparison views also own render timers. Stop all
        # of them before closing any native window can dispatch queued signals.
        for plotter in self.findChildren(QtInteractor):
            plotter._suppress_rendering = True
            plotter.render_timer.stop()
        for viewer in self.findChildren(StructureViewer):
            viewer.close()
        self.morphology_workspace.viewer.close()
        super().closeEvent(event)

    def _camera(self, direction: str) -> None:
        viewer = self._camera_viewer()
        mapping = {
            "front": (viewer.plotter.view_xz, False),
            "back": (viewer.plotter.view_xz, True),
            "left": (viewer.plotter.view_yz, False),
            "right": (viewer.plotter.view_yz, True),
            "top": (viewer.plotter.view_xy, False),
            "bottom": (viewer.plotter.view_xy, True),
        }
        callback, negative = mapping[direction]
        callback(negative=negative)
        viewer.plotter.reset_camera()

    def _camera_viewer(self):
        if self.comparison_mode_stack.currentWidget() is self.morphology_workspace:
            return self.morphology_workspace.viewer
        return self._command_viewer()

    def _view_axis(self, axis: str) -> None:
        viewer = self._camera_viewer()
        if viewer is self.morphology_workspace.viewer:
            document = self.morphology_workspace.document
            if document is not None:
                view_lattice_axis(viewer.plotter, document.structure.cell, axis)
        else:
            viewer.view_axis(axis)

    def _zoom_camera(self, factor: float) -> None:
        zoom_view(self._camera_viewer().plotter, factor)

    def _command_viewer(self) -> StructureViewer:
        if self.dual_viewer is not None and self.viewer_stack.currentWidget() is self.dual_viewer:
            return self.dual_viewer.active_viewer or self.dual_viewer.left
        return self.viewer

    def _set_show_check(self, key: str, checked: bool) -> None:
        self.show_checks[key].setChecked(checked)

    def _set_color_mode(self, label: str) -> None:
        index = self.color_combo.findText(label)
        if index >= 0:
            self.color_combo.setCurrentIndex(index)

    def _toggle_fullscreen(self) -> None:
        self.showNormal() if self.isFullScreen() else self.showFullScreen()

    def _rebuild_hierarchy(self) -> None:
        collection = getattr(self, "collection", None)
        document = (
            collection.documents.get(getattr(self, "active_document_id", "") or "")
            if collection is not None
            else None
        )
        if document is None:
            return
        snapshots = iter_analyze_inorganic(document.structure, document.native_settings)
        for snapshot in snapshots:
            document.install_native_inorganic_snapshot(snapshot)
        self.structure = document.legacy_projection
        self.hierarchy = document.hierarchy
        self._rebuild_scene(reset_camera=False)
        self._refresh_models()
        self.statusBar().showMessage("CrIStMa hierarchy rebuilt")

    def _about(self) -> None:
        QMessageBox.about(
            self,
            "About CRAFT",
            "CRAFT — Crystal Representation, Analysis, Frameworks & Topology\n\n"
            "Hierarchy-first structural mechanics for crystals.\n"
            "Atoms → coordination figures → structural blocks → mechanical blocks → connectors → topology.",
        )

    def open_file(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open crystal structure",
            "",
            "Structures and projects (*.craft *.cif *.xpff *.res *.ins *.vasp *.pdb *.xyz POSCAR CONTCAR);;"
            "CRAFT projects (*.craft);;"
            "CIF files (*.cif);;XRD Finder projects (*.xpff);;SHELX files (*.res *.ins);;"
            "VASP files (*.vasp POSCAR CONTCAR);;PDB files (*.pdb);;XYZ files (*.xyz);;All files (*)",
        )
        if path:
            self.load_path(path)

    def open_project(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Open CRAFT project", "", "CRAFT projects (*.craft)")
        if path:
            self.load_path(path)

    def save_project(self, *, save_as: bool = False) -> None:
        if not self.collection.order or self.active_document_id not in self.collection.documents:
            self.statusBar().showMessage("Open a structure before saving a project")
            return
        path = getattr(self, "project_path", None)
        if path is None or save_as:
            proposed = str(path) if path else str(Path(self.current_path or "crystal").with_suffix(PROJECT_SUFFIX))
            selected, _ = QFileDialog.getSaveFileName(self, "Save CRAFT project", proposed,
                                                     "CRAFT projects (*.craft)")
            if not selected:
                return
            path = Path(selected)
            if path.suffix.lower() != PROJECT_SUFFIX:
                path = path.with_name(path.name + PROJECT_SUFFIX)
        try:
            save_project(path, self.collection, self.active_document_id,
                         view_settings=capture_project_workspace(self))
        except Exception as error:
            QMessageBox.critical(self, "Cannot save CRAFT project", str(error))
            return
        self.project_path = Path(path)
        self.statusBar().showMessage(f"Saved project: {self.project_path.name}")

    def _install_project(self, project: LoadedProject, path: Path) -> None:
        self.scene_rebuild_timer.stop()
        MainWindow._discard_scene_selection(self)
        self.morphology_workspace.clear_document()
        self.sites_panel.set_document(None)
        self.object_tree.clear()
        self.collection = project.collection
        self._document_views = project.view_settings.get('document_views', {}).copy()
        self.active_document_id = None
        self._active_comparison_signature = None
        self._active_comparison_bundle = None
        self._installed_comparison_visual_signature = None
        self.viewer_stack.setCurrentWidget(self.viewer)
        self.comparison_mode_stack.setCurrentWidget(self.comparison_visual_page)
        MainWindow._set_sites_comparison_locked(self, False)
        self._set_comparison_tabs_visible(False)
        restore_project_controls(self, project.view_settings)
        self._visualization_changed(redraw=False)
        self._activate_document(project.active_document_id)
        level = self.collection.documents[project.active_document_id].visual.level
        MainWindow._sync_hierarchy_controls(self, level, force_tab=True)
        restore_project_camera(self, project.view_settings)
        self.project_path = path

    def open_demo(self) -> None:
        self.load_path(GEHLENITE_DEMO)

    def open_series(self) -> None:
        paths, _ = QFileDialog.getOpenFileNames(self, "Open structure series", "", "CIF files (*.cif)")
        if len(paths) >= 2:
            self.load_series(paths)

    def load_path(self, path: str | Path) -> None:
        source_path = Path(path).expanduser().resolve()
        generation = getattr(self, "_structure_load_generation", 0) + 1
        self._structure_load_generation = generation
        signature = (generation, str(source_path))
        self._active_structure_load_signature = signature
        self._structure_load_document_ids = {
            key: value
            for key, value in getattr(self, "_structure_load_document_ids", {}).items()
            if key[0] == signature
        }
        self.series_report = None
        project = source_path.suffix.casefold() == PROJECT_SUFFIX
        if not project:
            self.current_path = source_path
        self.statusBar().showMessage(f"Reading {source_path.name}…")
        manager = getattr(self, "_structure_load_requests", None)
        if project:
            def work(progressed) -> None:
                progressed(load_project(source_path))

            if manager is None:
                try:
                    work(lambda result: MainWindow._structure_load_progress(self, signature, result))
                except Exception as error:
                    MainWindow._structure_load_failed(self, signature, error)
                else:
                    MainWindow._structure_load_ready(self, signature)
            else:
                manager.request(signature, work)
            return
        if manager is None:
            try:
                for update in iter_load_updates(source_path):
                    MainWindow._structure_load_progress(self, signature, update)
            except BaseException as error:
                MainWindow._structure_load_failed(self, signature, error)
            else:
                MainWindow._structure_load_ready(self, signature)
            return

        def work(progressed) -> None:
            for update in iter_load_updates(source_path):
                progressed(update)

        manager.request(
            signature,
            work,
        )

    def _initialize_structure_load_requests(self, executor) -> None:
        self._accept_structure_load_results = True
        self._structure_load_generation = 0
        self._structure_load_document_ids: dict[tuple[object, int], str] = {}
        self._structure_load_requests = StructureLoadRequestManager(
            executor,
            lambda signature, update: MainWindow._structure_load_progress(
                self, signature, update
            ),
            lambda signature: MainWindow._structure_load_ready(self, signature),
            lambda signature, error: MainWindow._structure_load_failed(
                self, signature, error
            ),
        )

    def _close_structure_load_requests(self, timeout_ms: int = 100) -> bool:
        self._accept_structure_load_results = False
        manager = getattr(self, "_structure_load_requests", None)
        return True if manager is None else manager.close(timeout_ms)

    def _structure_load_progress(
        self,
        signature: tuple[object, ...],
        update: StructureLoadUpdate,
    ) -> None:
        if (
            not getattr(self, "_accept_structure_load_results", True)
            or signature != getattr(self, "_active_structure_load_signature", signature)
        ):
            return
        if isinstance(update, LoadedProject):
            self._install_project(update, Path(str(signature[-1])))
            return
        key = (signature, update.structure_index)
        if update.stage is LoadStage.PARSED:
            MainWindow._discard_scene_selection(self)
            document = StructureDocument.from_preview(update.loaded)
            if update.structure_count > 1:
                document.id = f"{document.id}-{update.structure_index + 1}"
            self.collection.add(document)
            self._structure_load_document_ids[key] = document.id
            self.active_document_id = document.id
            self.structure = document.legacy_projection
            self.hierarchy = document.hierarchy
            update_actions = getattr(self, "_update_morphology_actions", None)
            if update_actions is not None:
                update_actions()
            self._rebuild_scene(reset_camera=True)
            self._refresh_loading_models(document)
        else:
            document_id = self._structure_load_document_ids.get(key)
            document = self.collection.documents.get(document_id or "")
            if document is None:
                return
            if update.native_organic_snapshot is not None:
                snapshot = update.native_organic_snapshot
                request_key = ScientificRequestKey.from_mapping(
                    structure_fingerprint=document.canonical_structure_identity(),
                    tool_id=snapshot.tool_id,
                    tool_version=snapshot.tool_version,
                    configuration=snapshot.settings.get_config(),
                )
                if not document.install_native_organic_snapshot(snapshot, request_key):
                    return
                if document.id == self.active_document_id:
                    self.structure = document.legacy_projection
                    self.hierarchy = document.hierarchy
                    if update.stage is LoadStage.RETICULAR_NET:
                        self._refresh_models()
                    else:
                        self._refresh_loading_models(document)
                    MainWindow._maybe_apply_organic_default(
                        self, document, refresh=update.stage is LoadStage.RETICULAR_NET,
                    )
                else:
                    self._fill_hierarchy_tree()
            elif update.native_snapshot is not None:
                document.install_native_inorganic_snapshot(update.native_snapshot)
                if document.id == self.active_document_id:
                    self.structure = document.legacy_projection
                    self.hierarchy = document.hierarchy
                    if update.stage in {
                        LoadStage.CONTACTS,
                        LoadStage.POLYHEDRA,
                        LoadStage.BLOCKS,
                    }:
                        self._schedule_scene_rebuild()
                    if update.stage is LoadStage.RINGS:
                        self._refresh_models()
                        if self.comparison_mode_stack.currentWidget() is self.morphology_workspace:
                            self.morphology_workspace.set_document(document)
                    else:
                        self._refresh_loading_models(document)
                else:
                    self._fill_hierarchy_tree()
            else:
                return
        labels = {
            LoadStage.PARSED: "Atoms ready · classifying chemistry…",
            LoadStage.CHEMISTRY: "Chemistry ready · resolving contacts…",
            LoadStage.POLYHEDRA: "Coordination figures ready · building structural graph…",
            LoadStage.UNITS: "Structural graph ready · finding structural blocks…",
            LoadStage.BLOCKS: "Structural blocks ready · finding ring motifs…",
            LoadStage.RINGS: "Structural blocks and ring motifs ready",
            LoadStage.CONTACTS: "Contacts ready · analyzing structural units…",
            LoadStage.PACKING: "Packing analysis ready",
            LoadStage.MOLECULAR: "Molecules and rings ready · finding contacts…",
            LoadStage.INTERMOLECULAR: "Intermolecular contacts ready · analyzing packing…",
            LoadStage.RETICULAR_PRECURSOR: "Coordination nodes and linkers ready · building SBUs…",
            LoadStage.SBU: "Secondary building units ready · reducing the net…",
            LoadStage.RETICULAR_NET: "Molecular and reticular analysis ready",
        }
        position = (
            f" ({update.structure_index + 1}/{update.structure_count})"
            if update.structure_count > 1
            else ""
        )
        self.statusBar().showMessage(f"{update.source_path.name}{position} · {labels[update.stage]}")

    def _maybe_apply_organic_default(
        self, document: StructureDocument, *, refresh: bool = False,
    ) -> None:
        """Install an early scene and refresh the chosen view on completion."""
        if not hasattr(self, "viewer"):
            return
        native_molecular = getattr(document.scientific.molecular, "result", None)
        if native_molecular is None:
            return
        if document.visual.organic_view_user_selected:
            if refresh and document.visual.organic_active_view is not None:
                MainWindow._apply_organic_view(
                    self, document.visual.organic_active_view,
                    identifier=document.visual.organic_active_object_id,
                    user_selected=False,
                )
        else:
            category = default_organic_view(document).value
            if document.visual.organic_active_view == category and not refresh:
                return
            MainWindow._apply_organic_view(self, category, user_selected=False)

    def _refresh_loading_models(self, document: StructureDocument) -> None:
        MainWindow._sync_interpretation_card(self)
        self._fill_hierarchy_tree()
        self.sites_panel.set_document(document)
        self._fill_cell()
        self._fill_dashboard()
        if getattr(document.scientific.molecular, "result", None) is not None:
            self._show_organic_analysis(document)

    def _show_organic_analysis(self, document: StructureDocument) -> None:
        title, summary = organic_analysis_summary(document)
        self.selected_title.setText(title)
        self.selected_analysis.setText(summary)

    def _structure_load_ready(self, signature: tuple[object, ...]) -> None:
        if signature != getattr(self, "_active_structure_load_signature", signature):
            return
        count = sum(1 for key in self._structure_load_document_ids if key[0] == signature)
        count_note = f" · {count} structures" if count > 1 else ""
        name = Path(str(signature[-1])).name
        self.statusBar().showMessage(f"Loaded {name}{count_note}")

    def _structure_load_failed(
        self,
        signature: tuple[object, ...],
        error: BaseException,
    ) -> None:
        if signature != getattr(self, "_active_structure_load_signature", signature):
            return
        name = Path(str(signature[-1])).name
        self.statusBar().showMessage(f"Cannot open {name}: {error}")

    def _register_document(
        self,
        loaded,
        hierarchy: HierarchyReport,
    ) -> StructureDocument:
        document = StructureDocument.from_structure(
            loaded,
            hierarchy,
        )
        self.collection.add(document)
        self.active_document_id = document.id
        self.structure = document.legacy_projection
        self.hierarchy = document.hierarchy
        update_actions = getattr(self, "_update_morphology_actions", None)
        if update_actions is not None:
            update_actions()
        return document

    def load_series(self, paths: list[str] | tuple[str, ...]) -> None:
        try:
            loaded = [load_structure_files(path) for path in paths]
            if any(len(items) != 1 for items in loaded):
                raise ValueError("Each series source must contain exactly one structure.")
            documents = [load_document(path) for path in paths]
        except Exception as error:
            QMessageBox.critical(self, "Cannot open series", str(error))
            return
        for document in documents:
            self.collection.add(document)
        active_document = documents[0]
        self.active_document_id = active_document.id
        self.structure = active_document.legacy_projection
        self.hierarchy = active_document.hierarchy
        # A series is currently a presentation workflow only.  CRAFT must not
        # derive atom correspondence, rigid-body motion, or mechanisms from its
        # legacy model; those scientific results need an explicit CrIStMa
        # contract before they can be shown here.
        self.series_report = None
        for action in self.dynamics_motion_actions:
            action.setEnabled(False)
        self.current_path = Path(paths[0])
        self._rebuild_scene(reset_camera=True)
        self._refresh_models()
        self.output_dock.show()
        labels = [Path(path).stem for path in paths]
        self.statusBar().showMessage(
            f"Loaded series {labels[0]} → {labels[-1]} · mechanics not calculated "
            "(CrIStMa series contract unavailable)"
        )

    def _refresh_models(self, *, defer_report: bool = False) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        MainWindow._sync_interpretation_card(self)
        self._fill_cell()
        self._fill_dashboard()
        self._fill_dynamics()
        self._fill_output()
        self.analysis_report = None
        if not defer_report or self.comparison_mode_stack.currentWidget() is self.analysis_workspace:
            MainWindow._ensure_analysis_report(self)
        if not defer_report or not self.object_tree.shows_collection(self.collection):
            self._fill_hierarchy_tree()
        if document is not None:
            self.sites_panel.set_document(document)

    def _ensure_analysis_report(self):
        report = getattr(self, "analysis_report", None)
        if report is not None or self.structure is None:
            return report
        document = self.collection.documents.get(self.active_document_id or "")
        inorganic_document = (
            document
            if document is not None
            and (
                document.profile_decision is None
                or document.profile_decision.resolved is ResolvedProfile.INORGANIC
            )
            else None
        )
        cache = document.descriptor_cache if document is not None else {}
        key = ("analysis-workspace-report", id(getattr(document, "scientific", None)), id(self.hierarchy))
        if key not in cache:
            cache[key] = StructureReportBuilder(
                self.structure,
                hierarchy=self.hierarchy,
                organic_presentation=(document.organic_presentation() if document is not None else None),
                inorganic_document=inorganic_document,
            ).build()
        self.analysis_report = cache[key]
        if document is not None:
            draft = ensure_report_draft(document, self.analysis_report)
            if document.report_draft is not None:
                document.report_draft = draft
            self.analysis_workspace.set_report(self.analysis_report, draft)
        else:
            self.analysis_workspace.set_report(self.analysis_report)
        return self.analysis_report

    def show_analysis_workspace(self) -> None:
        if self.structure is None:
            QMessageBox.information(self, "Structural Analysis", "Open a CIF structure first.")
            return
        tab_values = [self.view_tabs.tabData(index) for index in range(self.view_tabs.count())]
        if "report" in tab_values:
            self.view_tabs.setCurrentIndex(tab_values.index("report"))
        else:
            self._show_report()

    def show_structure_workspace(self) -> None:
        self.central_stack.setCurrentWidget(self.structure_workspace)
        self._show_level(HierarchyLevel.SITES)
        self.statusBar().showMessage("3D structure workspace")

    def export_analysis_csv(self, table_id: str | None = None) -> None:
        report = MainWindow._ensure_analysis_report(self)
        if report is None:
            QMessageBox.information(self, "Export analysis", "Open a CIF structure first.")
            return
        if not isinstance(table_id, str) or not table_id:
            current = self.analysis_workspace.catalogue.currentItem()
            table_id = current.data(0, Qt.ItemDataRole.UserRole) if current is not None else ""
        if not table_id or table_id not in report.tables:
            QMessageBox.information(self, "Export analysis", "Select an available table first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export analysis table",
            f"{table_id}.csv",
            "CSV files (*.csv)",
        )
        if path:
            try:
                table = report.table(table_id)
                draft = getattr(self.analysis_workspace, "draft", None)
                if draft is not None:
                    table = draft.publication_table(table)
                export_table_csv(table, path)
            except ValueError as error:
                QMessageBox.warning(self, "Cannot export table", str(error))

    def export_analysis_json(self) -> None:
        report = MainWindow._ensure_analysis_report(self)
        if report is None:
            QMessageBox.information(self, "Export analysis", "Open a CIF structure first.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export structural analysis report",
            "structure-analysis.json",
            "JSON files (*.json)",
        )
        if path:
            selected_ids = self.analysis_workspace.selected_table_ids()
            draft = self.analysis_workspace.draft
            selected_tables = {
                table_id: draft.publication_table(report.tables[table_id]) if draft is not None else report.tables[table_id]
                for table_id in selected_ids
                if table_id in report.tables
            }
            export_report_json(replace(report, tables=selected_tables), path)

    def export_illustrated_report(self) -> None:
        self._export_composed_report("html")

    def export_word_report(self) -> None:
        self._export_composed_report("docx")

    def _export_composed_report(self, format: str) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None or MainWindow._ensure_analysis_report(self) is None:
            self.statusBar().showMessage("Open a structure before exporting a report")
            return
        draft = document.report_draft or self.analysis_workspace.draft or ensure_report_draft(document, self.analysis_report)
        title, filter = (("Export Word report", "Word document (*.docx)") if format == "docx" else
                         ("Export illustrated report", "HTML report (*.html)"))
        path, _ = QFileDialog.getSaveFileName(self, title, f"structure-report.{format}", filter)
        if path:
            target = Path(path)
            if target.suffix.lower() != "." + format:
                target = target.with_name(target.name + "." + format)
            try:
                if format == "docx":
                    from craft.analysis.reporting.docx_export import export_report_docx
                    export_report_docx(draft, self.analysis_report, target)
                else:
                    from craft.analysis.reporting.automatic import render_report_html
                    target.write_text(render_report_html(draft, self.analysis_report), encoding="utf-8")
            except (OSError, ValueError) as error:
                QMessageBox.warning(self, "Cannot export report", str(error))
                return
            self.statusBar().showMessage(f"Report exported: {target.name}")

    def save_morphology_model(self) -> None:
        if self.structure is None:
            self.statusBar().showMessage("Open a CIF structure before saving morphology")
            return
        source = self.current_path or self.structure.source_path
        default = (
            str(Path(source).with_suffix(".morphology.json"))
            if source is not None
            else f"{self.structure.name}.morphology.json"
        )
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save morphology model",
            default,
            "Morphology JSON (*.morphology.json *.json)",
        )
        if not path:
            return
        try:
            save_morphology_state(path, self.structure, self.morphology_workspace.state)
        except (OSError, TypeError, ValueError) as error:
            self.morphology_workspace.show_error(str(error))
            return
        self.statusBar().showMessage(f"Saved morphology model: {Path(path).name}")

    def open_morphology_model(self) -> None:
        if self.structure is None:
            self.statusBar().showMessage("Open a CIF structure before loading morphology")
            return
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Open morphology model",
            "",
            "Morphology JSON (*.morphology.json *.json)",
        )
        if not path:
            return
        try:
            loaded = load_morphology_state(path, self.structure)
        except (OSError, TypeError, ValueError) as error:
            self.morphology_workspace.show_error(str(error))
            return
        if not loaded.compatible:
            self.morphology_workspace.offer_incompatible_state(loaded.state, loaded.message)
            return
        document = self.collection.documents.get(self.active_document_id)
        if document is None:
            return
        document.morphology_state = loaded.state
        self.morphology_workspace.set_document(document)
        self.statusBar().showMessage(f"Loaded morphology model: {Path(path).name}")

    def export_morphology_table(self) -> None:
        model = self.morphology_workspace.current_model
        if model is None:
            self.morphology_workspace.show_error("No valid morphology result is available for export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export morphology table",
            "morphology.csv",
            "CSV files (*.csv)",
        )
        if path:
            try:
                calculation = self.morphology_workspace.current_calculation
                export_morphology_csv(
                    path,
                    model,
                    reference_model=(None if calculation is None else calculation.reference_model),
                    state=self.morphology_workspace.state,
                    color_by_family=(None if calculation is None else calculation.color_by_family),
                    aggregate=(None if calculation is None else calculation.twin_aggregate),
                )
            except OSError as error:
                self.morphology_workspace.show_error(str(error))

    def export_morphology_json(self) -> None:
        model = self.morphology_workspace.current_model
        if model is None:
            self.morphology_workspace.show_error("No valid morphology result is available for export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export morphology data",
            "morphology.json",
            "JSON files (*.json)",
        )
        if not path:
            return
        calculation = self.morphology_workspace.current_calculation
        try:
            export_morphology_json(
                path,
                model,
                state=self.morphology_workspace.state,
                reference_model=(None if calculation is None else calculation.reference_model),
                color_by_family=(None if calculation is None else calculation.color_by_family),
                aggregate=(None if calculation is None else calculation.twin_aggregate),
            )
        except (OSError, TypeError, ValueError) as error:
            self.morphology_workspace.show_error(str(error))

    def export_morphology_image(self) -> None:
        if self.morphology_workspace.current_model is None:
            self.morphology_workspace.show_error("No valid morphology result is available for export.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Export morphology image",
            "morphology.png",
            "PNG images (*.png)",
        )
        if path:
            try:
                self.morphology_workspace.viewer.export_png(path)
            except (OSError, RuntimeError) as error:
                self.morphology_workspace.show_error(str(error))

    def _fill_hierarchy_tree(self) -> None:
        self.object_tree.set_collection(self.collection)
        tree_filter = getattr(self, "tree_filter", None)
        if tree_filter is not None:
            MainWindow._filter_tree(self, tree_filter.text())
        self.compare_structures_button.setEnabled(
            len(self.collection.documents) > 1 and len(self.collection.compared_ids) == 2
        )

    @staticmethod
    def _color_icon(color: str) -> QIcon:
        pixmap = QPixmap(12, 12)
        pixmap.fill(QColor(color))
        return QIcon(pixmap)

    def _filter_tree(self, text: str) -> None:
        needle = text.strip().lower()

        def visit(item: QTreeWidgetItem) -> bool:
            child_match = False
            for index in range(item.childCount()):
                # Every child must update its visibility, even after a match.
                child_match = visit(item.child(index)) or child_match
            search_text = item.data(0, HierarchyTree.SearchTextRole) or item.text(0)
            own_match = not needle or needle in str(search_text).lower()
            visible = own_match or child_match
            item.setHidden(not visible or bool(item.data(0, HierarchyTree.TableDetailRole)))
            if needle and child_match:
                item.setExpanded(True)
            return visible

        for index in range(self.object_tree.topLevelItemCount()):
            visit(self.object_tree.topLevelItem(index))

    def _activate_document(self, document_id: str) -> None:
        if document_id == self.active_document_id:
            return
        document = self.collection.documents.get(document_id)
        if document is None:
            return
        if not hasattr(self, '_document_views'):
            self._document_views = {}
        if self.active_document_id in self.collection.documents:
            self._document_views[self.active_document_id] = capture_project_view(self)
        saved_view = self._document_views.get(document_id)
        if saved_view is not None:
            restore_project_controls(self, saved_view)
            self._visualization_changed(redraw=False)
        MainWindow._discard_scene_selection(self)
        self.active_document_id = document_id
        self.structure = document.legacy_projection
        self.hierarchy = document.hierarchy
        self.series_report = None
        self.current_path = document.source.source_path
        update_actions = getattr(self, "_update_morphology_actions", None)
        if update_actions is not None:
            update_actions()
        self._rebuild_scene(reset_camera=saved_view is None)
        self._refresh_models(defer_report=True)
        if saved_view is not None:
            restore_project_camera(self, saved_view)
        if self.comparison_mode_stack.currentWidget() is self.morphology_workspace:
            self.morphology_workspace.set_document(document)

    def _assign_visual_slot(self, slot: str, document_id: str) -> None:
        self.collection.assign_visual(slot, document_id)
        pair = self.collection.visual_pair()
        if pair is not None:
            self._show_visual_pair(pair)
        self.statusBar().showMessage(
            f"Structure {slot}: {self.collection.documents[document_id].display_name}"
        )

    def show_single_document(self, document_id: str) -> None:
        self._activate_document(document_id)
        MainWindow._set_sites_comparison_locked(self, False)
        self.viewer_stack.setCurrentWidget(self.viewer)

    def _set_sites_comparison_locked(self, locked: bool) -> None:
        panel = getattr(self, "sites_panel", None)
        if panel is not None:
            panel.set_comparison_locked(locked)

    def _comparison_mode_tab_changed(self, index: int) -> None:
        if index == 1:
            self.show_compare_workspace()
            return
        self.comparison_mode_stack.setCurrentWidget(self.comparison_visual_page)

    def _set_comparison_mode(self, widget: QWidget, tab_index: int) -> None:
        self.comparison_mode_stack.setCurrentWidget(widget)
        self.comparison_mode_tabs.blockSignals(True)
        self.comparison_mode_tabs.setCurrentIndex(tab_index)
        self.comparison_mode_tabs.blockSignals(False)

    def _set_comparison_tabs_visible(self, visible: bool) -> None:
        self.comparison_mode_tabs.setVisible(visible)

    def _initialize_comparison_requests(self, executor) -> None:
        self._accept_comparison_results = True
        self._comparison_requests = ComparisonRequestManager(
            executor,
            lambda signature, bundle: MainWindow._comparison_ready(
                self, signature, bundle
            ),
            lambda signature, error: MainWindow._comparison_failed(
                self, signature, error
            ),
        )

    def _close_comparison_requests(self, timeout_ms: int = 100) -> bool:
        self._accept_comparison_results = False
        manager = getattr(self, "_comparison_requests", None)
        return True if manager is None else manager.close(timeout_ms)

    @staticmethod
    def _compute_comparison_bundle(
        documents: tuple[StructureDocument, StructureDocument],
        limits: MatchLimits,
    ) -> tuple[ComparisonReport, MotifComparisonReport]:
        motif_report = cached_compare(*documents, limits=limits)
        report = compare_documents(documents, motif_report=motif_report)
        return report, motif_report

    def _request_comparison_bundle(
        self,
        documents: tuple[StructureDocument, StructureDocument],
    ) -> None:
        signature = MainWindow._comparison_signature(self, documents)
        manager = getattr(self, "_comparison_requests", None)
        if manager is None:
            try:
                bundle = MainWindow._comparison_bundle(self, documents)
            except BaseException as error:
                MainWindow._comparison_failed(self, signature, error)
            else:
                MainWindow._comparison_ready(self, signature, bundle)
            return
        limits = getattr(self, "comparison_limits", APPLICATION_COMPARISON_LIMITS)
        manager.request(
            signature,
            lambda: MainWindow._compute_comparison_bundle(documents, limits),
        )

    def _comparison_is_current(self, signature: tuple[object, ...]) -> bool:
        pair = self.collection.visual_pair()
        return (
            pair is not None
            and signature == MainWindow._comparison_signature(self, pair)
        )

    @staticmethod
    def _comparison_outcome_status(motif_report: object) -> str:
        if bool(getattr(motif_report, "exact", False)):
            return "Exact comparison ready"
        if bool(getattr(motif_report, "approximate", False)):
            reasons = tuple(getattr(motif_report, "limit_reasons", ()))
            suffix = f" · {', '.join(reasons)}" if reasons else ""
            return f"Approximate comparison ready{suffix}"
        if bool(getattr(motif_report, "ambiguous", False)):
            return "Non-exact comparison ready · ambiguous"
        return "Comparison ready"

    def _set_comparison_status(self, text: str, *, loading: bool = False) -> None:
        dual_viewer = getattr(self, "dual_viewer", None)
        set_dual_status = getattr(dual_viewer, "set_comparison_status", None)
        if callable(set_dual_status):
            set_dual_status(text)
        workspace = getattr(self, "compare_workspace", None)
        set_workspace_status = getattr(
            workspace,
            "set_loading" if loading else "set_status",
            None,
        )
        if callable(set_workspace_status):
            set_workspace_status(text)
        self.statusBar().showMessage(text)

    def _comparison_ready(
        self,
        signature: tuple[object, ...],
        bundle: tuple[ComparisonReport, MotifComparisonReport],
    ) -> None:
        if not getattr(self, "_accept_comparison_results", True):
            return
        if not MainWindow._comparison_is_current(self, signature):
            return
        report, motif_report = bundle
        self._active_comparison_signature = signature
        self._active_comparison_bundle = bundle
        self.compare_workspace.set_report(report)
        dual_viewer = getattr(self, "dual_viewer", None)
        active_ids = (
            getattr(getattr(dual_viewer, "first_document", None), "id", None),
            getattr(getattr(dual_viewer, "second_document", None), "id", None),
        )
        if active_ids == report.document_ids:
            set_motif_report = getattr(dual_viewer, "set_motif_report", None)
            if (
                callable(set_motif_report)
                and getattr(
                    self,
                    "_installed_comparison_visual_signature",
                    None,
                )
                != signature
            ):
                set_motif_report(motif_report)
                self._installed_comparison_visual_signature = signature
        MainWindow._set_comparison_status(
            self,
            MainWindow._comparison_outcome_status(motif_report),
        )

    def _comparison_failed(
        self,
        signature: tuple[object, ...],
        error: BaseException,
    ) -> None:
        if not getattr(self, "_accept_comparison_results", True):
            return
        if not MainWindow._comparison_is_current(self, signature):
            return
        MainWindow._set_comparison_status(
            self,
            f"Comparison failed: {error}",
        )

    def _show_visual_pair(
        self,
        pair: tuple[StructureDocument, StructureDocument],
    ) -> None:
        dual_viewer = self._ensure_dual_viewer() if self.dual_viewer is None else self.dual_viewer
        dual_viewer.set_pair(*pair)
        MainWindow._set_sites_comparison_locked(self, True)
        self._installed_comparison_visual_signature = None
        MainWindow._apply_dual_label_settings(self, dual_viewer)
        self.viewer_stack.setCurrentWidget(dual_viewer)
        self.central_stack.setCurrentWidget(self.structure_workspace)
        self._set_comparison_tabs_visible(True)
        self._set_comparison_mode(self.comparison_visual_page, 0)
        MainWindow._set_comparison_status(self, "Comparing structures…", loading=True)
        MainWindow._request_comparison_bundle(self, pair)

    def _comparison_bundle(
        self,
        documents: tuple[StructureDocument, StructureDocument],
    ) -> tuple[ComparisonReport, MotifComparisonReport]:
        limits = getattr(self, "comparison_limits", APPLICATION_COMPARISON_LIMITS)
        signature = MainWindow._comparison_signature(self, documents)
        if signature == getattr(self, "_active_comparison_signature", None):
            return self._active_comparison_bundle
        motif_report = cached_compare(*documents, limits=limits)
        report = compare_documents(documents, motif_report=motif_report)
        bundle = (report, motif_report)
        self._active_comparison_signature = signature
        self._active_comparison_bundle = bundle
        return bundle

    def _comparison_signature(
        self,
        documents: tuple[StructureDocument, StructureDocument],
    ) -> tuple[object, ...]:
        limits = getattr(self, "comparison_limits", APPLICATION_COMPARISON_LIMITS)
        return (
            documents[0].id,
            documents[0].content_identity(),
            documents[1].id,
            documents[1].content_identity(),
            limits,
        )

    def show_visual_comparison(self) -> None:
        pair = self.collection.visual_pair()
        if pair is None:
            QMessageBox.information(self, "Visual comparison", "Assign structures to both A and B first.")
            return
        self._show_visual_pair(pair)

    def _ensure_dual_viewer(self) -> DualStructureViewer:
        if self.dual_viewer is None:
            self.dual_viewer = DualStructureViewer()
            self.dual_viewer.table_requested.connect(self.show_compare_workspace)
            self.dual_viewer.pair_swapped.connect(self._dual_pair_swapped)
            dropped = getattr(self.dual_viewer, "cif_files_dropped", None)
            if dropped is not None:
                dropped.connect(self._load_dropped_cifs)
            self.viewer_stack.addWidget(self.dual_viewer)
        return self.dual_viewer

    def _dual_pair_swapped(self, first_id: str, second_id: str) -> None:
        first = self.collection.documents.get(first_id)
        second = self.collection.documents.get(second_id)
        if first is None or second is None:
            return
        self.collection.assign_visual("A", first_id)
        self.collection.assign_visual("B", second_id)
        self._installed_comparison_visual_signature = None
        MainWindow._set_comparison_status(self, "Comparing structures…", loading=True)
        MainWindow._request_comparison_bundle(self, (first, second))

    @staticmethod
    def _apply_dual_label_settings(window, dual_viewer: DualStructureViewer) -> None:
        dual_viewer.set_show_labels(
            window.labels_check.isChecked(),
            window.pivot_labels_check.isChecked(),
        )

    def _toggle_compare_document(self, document_id: str, enabled: bool) -> None:
        try:
            self.collection.set_compared(document_id, enabled)
        except ValueError as error:
            self.statusBar().showMessage(str(error))
        self.compare_structures_button.setEnabled(
            len(self.collection.documents) > 1 and len(self.collection.compared_ids) == 2
        )

    def show_selected_comparison(self) -> None:
        documents = self.collection.compared_documents()
        if len(documents) != 2:
            QMessageBox.information(self, "Compare structures", "Select exactly two structures in the tree.")
            return
        self.collection.assign_visual("A", documents[0].id)
        self.collection.assign_visual("B", documents[1].id)
        self._show_visual_pair(documents)
        self.object_tree.set_collection(self.collection)

    def show_compare_workspace(self) -> None:
        documents = self.collection.visual_pair()
        if documents is None:
            selected_documents = self.collection.compared_documents()
            if len(selected_documents) != 2:
                QMessageBox.information(self, "Comparison table", "Select exactly two structures in the tree.")
                return
            documents = selected_documents
            self.collection.assign_visual("A", documents[0].id)
            self.collection.assign_visual("B", documents[1].id)
        self.central_stack.setCurrentWidget(self.structure_workspace)
        MainWindow._set_sites_comparison_locked(self, True)
        self._set_comparison_tabs_visible(self.collection.visual_pair() is not None)
        self._set_comparison_mode(self.compare_workspace, 1)
        MainWindow._set_comparison_status(self, "Comparing structures…", loading=True)
        MainWindow._request_comparison_bundle(self, documents)

    def _focus_comparison(self, command) -> None:
        dual_viewer = self._ensure_dual_viewer() if self.dual_viewer is None else self.dual_viewer
        pair = self.collection.visual_pair()
        if pair is not None:
            current_pair = (
                getattr(dual_viewer, "first_document", None),
                getattr(dual_viewer, "second_document", None),
            )
            if current_pair != pair:
                dual_viewer.set_pair(*pair)
                self._installed_comparison_visual_signature = None
                MainWindow._set_comparison_status(
                    self,
                    "Comparing structures…",
                    loading=True,
                )
                MainWindow._request_comparison_bundle(self, pair)
        MainWindow._apply_dual_label_settings(self, dual_viewer)
        MainWindow._set_sites_comparison_locked(self, True)
        self.central_stack.setCurrentWidget(self.structure_workspace)
        self.viewer_stack.setCurrentWidget(dual_viewer)
        self._set_comparison_tabs_visible(self.collection.visual_pair() is not None)
        self._set_comparison_mode(self.comparison_visual_page, 0)
        dual_viewer.focus(command)

    def export_comparison_csv(self) -> None:
        report = getattr(self.compare_workspace, "report", None)
        if report is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export comparison", "structure-comparison.csv", "CSV files (*.csv)")
        if path:
            export_comparison_csv(report, path)

    def export_comparison_json(self) -> None:
        report = getattr(self.compare_workspace, "report", None)
        if report is None:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export comparison", "structure-comparison.json", "JSON files (*.json)")
        if path:
            export_comparison_json(report, path)

    def export_comparison_images(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Export comparison images", "structure-comparison.png", "PNG images (*.png)")
        if not path:
            return
        target = Path(path)
        dual_viewer = self._ensure_dual_viewer() if self.dual_viewer is None else self.dual_viewer
        dual_viewer.save_images(
            target.with_name(f"{target.stem}-A.png"),
            target.with_name(f"{target.stem}-B.png"),
        )

    def _set_document_visibility(
        self,
        document_id: str,
        kind: str,
        object_id: object,
        visible: bool,
    ) -> None:
        document = self.collection.documents.get(document_id)
        if document is None:
            return
        if kind == "crystal_layer_group":
            from craft.presentation.layer_state import set_layer_visibility
            for key in object_id:
                set_layer_visibility(document, key, visible,
                                     MainWindow._crystal_layer_ancestors(self, document, key))
            if visible:
                document.visual.level = HierarchyLevel.SITES
            MainWindow._sync_layer_controls(self, document)
            if document_id == self.active_document_id:
                self._rebuild_scene(reset_camera=False)
            return
        if kind == "crystal_layer":
            if visible:
                if document_id == self.active_document_id:
                    MainWindow._select_crystal_layer(self, document, str(object_id))
                    return
                from craft.presentation.layer_state import set_layer_visibility
                set_layer_visibility(document, str(object_id), True,
                                     MainWindow._crystal_layer_ancestors(self, document, str(object_id)))
            else:
                from craft.presentation.layer_state import set_layer_visibility
                set_layer_visibility(document, str(object_id), False,
                                     MainWindow._crystal_layer_ancestors(self, document, str(object_id)))
            MainWindow._sync_layer_controls(self, document)
            if not visible and document_id == self.active_document_id:
                self.viewer.apply_visual_state(document.visual, redraw=True)
            return
        if kind == "contact_group":
            rows = tuple(
                getattr(getattr(document, "contact_presentation", None), "rows", ())
            )
            orbit_ids = {
                row.contact_orbit_id
                for row in rows
                if getattr(row.classification, "value", row.classification)
                == str(object_id)
            }
            if visible:
                document.visual.hidden_contact_orbit_ids.difference_update(orbit_ids)
            else:
                document.visual.hidden_contact_orbit_ids.update(orbit_ids)
            if document_id == self.active_document_id:
                self.viewer.hidden_contact_orbit_ids = set(
                    document.visual.hidden_contact_orbit_ids
                )
                self.viewer.redraw(reset_camera=False)
                self.sites_panel.set_document(document)
            return
        native = document.scientific.crystal_chemistry is not None
        if native and kind == "block":
            from craft.presentation.block_state import set_block_visibility
            if not set_block_visibility(document.visual, document.inorganic_presentation(), object_id, visible):
                return
            MainWindow._sync_layer_controls(self, document)
            if document_id == self.active_document_id:
                self.viewer.apply_visual_state(document.visual, redraw=True)
            return
        attributes = {
            "atom": "hidden_atom_orbit_ids" if native else "hidden_atom_indices",
            "polyhedron": (
                "hidden_polyhedron_orbit_ids" if native else "hidden_polyhedron_ids"
            ),
            "unit": "hidden_unit_ids",
            "ring": "shown_ring_ids",
            "block": "hidden_block_ids",
            "connector": "hidden_connector_ids",
        }
        attribute = attributes.get(kind)
        if attribute is None:
            return
        hidden = getattr(document.visual, attribute)
        value = int(object_id) if kind == "atom" and not native else str(object_id)
        if kind == "ring":
            hidden.add(value) if visible else hidden.discard(value)
        else:
            hidden.discard(value) if visible else hidden.add(value)
        if document_id == self.active_document_id:
            viewer_hidden = getattr(self.viewer, attribute)
            if kind == "ring":
                viewer_hidden.add(value) if visible else viewer_hidden.discard(value)
            else:
                viewer_hidden.discard(value) if visible else viewer_hidden.add(value)
            self.viewer.redraw(reset_camera=False)

    def _hierarchy_object_selected(
        self,
        document_id: str,
        kind: str,
        object_id: object,
    ) -> None:
        self._picked_scene_object = None
        self._picked_polyhedron_id = None
        self.viewer.selected_scene_object = None
        self.viewer.selected_polyhedron_id = None
        self._activate_document(document_id)
        document = self.collection.documents.get(document_id)
        native = (
            document is not None
            and document.scientific.crystal_chemistry is not None
        )
        if kind == "report_section" or (kind == "category" and object_id == "report"):
            section = str(object_id) if kind == "report_section" else "preview"
            self._show_report()
            self.sites_panel.set_category(f"report_{section}" if section != "preview" else "report_figures")
            self.analysis_workspace.select_section(section)
            return
        if native and kind == "crystal_layer_group":
            MainWindow._set_document_visibility(self, document_id, kind, object_id, True)
            self._picked_scene_object = (kind, tuple(object_id))
            return
        if native and kind == "crystal_layer":
            MainWindow._select_crystal_layer(self, document, str(object_id))
            return
        if native and kind == "polyhedron":
            MainWindow._select_crystal_layer(self, document, f"polyhedron:{object_id}")
            self.sites_panel.select_object(kind, object_id)
            return
        if native and kind == "atom" and document.visual.crystal_layers_enabled:
            MainWindow._select_crystal_layer(self, document, f"atom:{object_id}")
            self.sites_panel.select_object(kind, object_id)
            return
        if native and kind in {"atom", "bond", "polyhedron", "ring", "block"}:
            self.sites_panel.select_object(kind, object_id)
            if kind == "block":
                from craft.presentation.block_state import set_block_visibility
                set_block_visibility(document.visual, document.inorganic_presentation(), object_id, True)
                self._show_level(HierarchyLevel.RIGID_BLOCKS)
                self.viewer.apply_visual_state(document.visual, redraw=True)
            self.viewer.edit_default_kind = {
                "atom": "atom",
                "bond": "bond",
                "polyhedron": "polyhedron",
            }.get(kind, self.viewer.edit_default_kind)
            self.statusBar().showMessage(f"Selected {kind}: {object_id}")
            return
        if (native and kind == "category" and str(object_id) != "topology"
                and document.visual.crystal_layers_enabled):
            # Browsing a branch to edit its members must not turn off the
            # illustration that the table is describing.
            self.sites_panel.set_category(str(object_id))
            return
        if self.hierarchy is None:
            return
        if kind == "level":
            self._show_level(HierarchyLevel(object_id))
        elif kind == "category":
            category = str(object_id)
            self.sites_panel.set_category(category)
            document = self.collection.documents.get(document_id)
            organic_categories = {item.value for item in OrganicViewKind}
            if (
                category in organic_categories
                and document is not None
                and getattr(document.scientific.molecular, "result", None) is not None
            ):
                self._show_organic_analysis(document)
                MainWindow._apply_organic_view(
                    self,
                    category,
                    user_selected=True,
                )
                return
            self.viewer.edit_default_kind = {
                "atoms": "atom",
                "bonds": "bond",
                "primary_contacts": "bond",
                "secondary_contacts": "bond",
                "polyhedra": "polyhedron",
                "units": "unit",
                "rings": "ring",
                "blocks": "block",
            }.get(category, self.viewer.edit_default_kind)
            self._show_level(
                HierarchyLevel.TOPOLOGY if category == "topology" else HierarchyLevel.SITES
            )
        elif kind == "block":
            self._show_level(HierarchyLevel.RIGID_BLOCKS)
            self._analyze_block(str(object_id))
        elif kind == "connector":
            self._show_level(HierarchyLevel.FRAMEWORK)
            self._analyze_connector(str(object_id))
        elif kind == "polyhedron":
            self._show_level(HierarchyLevel.POLYHEDRA)
            self._analyze_polyhedron(str(object_id))
        elif kind == "unit":
            self._show_level(HierarchyLevel.STRUCTURAL_UNITS)
            self._analyze_unit(str(object_id))
        elif kind == "ring":
            self._show_level(HierarchyLevel.SITES)
            self.sites_panel.select_object("ring", str(object_id))
        elif kind == "interpretation":
            self._show_interpretation(str(object_id))
        elif kind == "atom":
            self._show_level(HierarchyLevel.ATOMS)
            self._analyze_atom(int(object_id))
        elif kind == "cell":
            self._analyze_cell()

    def _hierarchy_scope_selected(self, document_id, kind, object_id) -> None:
        document = self.collection.documents.get(document_id)
        if document is None or not hasattr(document.structure, "atomic_view"):
            return
        if kind == "category" and object_id == "report":
            return
        if kind not in {"structure", "category", "crystal_layer", "crystal_layer_group", "atom", "polyhedron", "block", "ring"}:
            return
        item = self.object_tree.currentItem()
        if item is not None and item.data(0, Qt.ItemDataRole.UserRole) == (document_id, kind, object_id):
            self.sites_panel.set_tree_scope(document, item)

    def _table_object_selected(self, kind, object_id) -> None:
        """Select a constituent for toolbar commands without enabling it."""
        self._picked_scene_object = (kind, object_id)
        self._picked_polyhedron_id = str(object_id) if kind == "polyhedron" else None
        self.viewer.selected_scene_object = (kind, object_id)
        self.viewer.selected_polyhedron_id = self._picked_polyhedron_id

    @staticmethod
    def _level_node(label: str, level: HierarchyLevel) -> QTreeWidgetItem:
        item = QTreeWidgetItem([label])
        item.setData(0, Qt.ItemDataRole.UserRole, ("level", level.value))
        return item

    def _object_selected(self, current: QTreeWidgetItem | None, _previous: QTreeWidgetItem | None) -> None:
        if current is None or self.hierarchy is None:
            return
        payload = current.data(0, Qt.ItemDataRole.UserRole)
        if not payload:
            return
        if len(payload) == 3:
            self._hierarchy_object_selected(*payload)
        else:
            kind, object_id = payload
            if self.active_document_id is not None:
                self._hierarchy_object_selected(self.active_document_id, kind, object_id)

    def _analyze_block(self, block_id: str) -> None:
        block = next(item for item in self.hierarchy.blocks if item.id == block_id)
        block_polyhedra = [
            polyhedron
            for polyhedron in self.hierarchy.polyhedra
            if polyhedron.id in block.polyhedron_ids
        ]
        distortion_values = [
            polyhedron.distortion * 100.0
            for polyhedron in block_polyhedra
            if polyhedron.distortion is not None
        ]
        angle_spread_values = [
            polyhedron.edge_angle_dispersion_deg
            for polyhedron in block_polyhedra
            if polyhedron.edge_angle_dispersion_deg is not None
        ]
        composition = Counter(self.structure.sites[index].element for index in block.atom_indices)
        connections = [
            connector for connector in self.hierarchy.connectors
            if block.id in {connector.first_block, connector.second_block}
        ]
        series_block = None
        if self.series_report:
            series_block = next((item for item in self.series_report.blocks if item.block_id == block.id), None)
        motion = (
            f"Rotation: {series_block.motion.rotation_degrees:+.3f}°<br>"
            f"Translation: {series_block.motion.translation:.4f} Å<br>"
            f"Internal strain: {series_block.motion.distortion_percent:.3f}%"
            if series_block else "Rotation: —<br>Translation: —<br>Strain: —"
        )
        geometry = (
            f"Series confidence: {series_block.rigidity_confidence:.3f}<br>"
            f"Internal RMSD: {series_block.motion.rmsd:.4f} Å"
            if series_block else (
                (
                    "Bond-length dispersion: "
                    f"mean {np.mean(distortion_values):.3f}% · "
                    f"range {min(distortion_values):.3f}–{max(distortion_values):.3f}%<br>"
                    if distortion_values else ""
                )
                + (
                    "Angular spread: "
                    f"mean {np.mean(angle_spread_values):.3f}° · "
                    f"range {min(angle_spread_values):.3f}–{max(angle_spread_values):.3f}°<br>"
                    if angle_spread_values else ""
                )
                + "Rigidity is not inferred from composition.<br>"
                + "A structure series is required for mechanical evidence."
            )
        )
        self.selected_title.setText(f"Mechanical Block {block.id}")
        self.selected_analysis.setText(
            "<b>⚛ Composition</b><br>"
            f"{len(block.atom_indices)} atoms<br>"
            + "<br>".join(f"{count} {element}" for element, count in sorted(composition.items()))
            + "<br><br><b>⬢ Polyhedral geometry</b><br>"
            + geometry
            + "<br><br><b>⇄ Connectivity</b><br>"
            + ("<br>".join(f"{item.id}: {item.first_block} ↔ {item.second_block}" for item in connections) or "Isolated")
            + "<br><br><b>↻ Motion</b><br>"
            + motion
        )
        self._show_local_environment(block.id, connections)
        self.inspector_tabs.setCurrentIndex(0)

    def _show_local_environment(self, block_id: str, connections) -> None:
        if not connections:
            self._clear_local_environment()
            return
        colors = self.viewer._block_colors()
        rows = []
        for connector in connections:
            other = (
                connector.second_block
                if connector.first_block == block_id
                else connector.first_block
            )
            first, pivot, second = self.viewer._connector_points(connector)
            angle = self.viewer._connector_angle(first, pivot, second)
            shared_label = self.structure.sites[connector.ligand_indices[0]].label
            rows.append(
                "<tr>"
                f"<td><b style='color:{colors[block_id]}'>■ {block_id}</b></td>"
                f"<td>· {connector.id} · shared {shared_label} · {angle:.1f}° ·</td>"
                f"<td><span style='color:{colors[other]}'>■</span> {other}</td>"
                "</tr>"
            )
        self.local_environment.setText(
            "<table cellspacing='4' align='center'>" + "".join(rows) + "</table>"
        )
        self.local_environment_caption.show()
        self.local_environment.show()

    def _clear_local_environment(self) -> None:
        self.local_environment.clear()
        self.local_environment_caption.hide()
        self.local_environment.hide()

    def _analyze_connector(self, connector_id: str) -> None:
        self._clear_local_environment()
        connector = next(item for item in self.hierarchy.connectors if item.id == connector_id)
        series_item = None
        if self.series_report:
            series_item = next((item for item in self.series_report.connectors if item.connector_id == connector.id), None)
        motion = (
            f"{series_item.start_angle:.3f}° → {series_item.end_angle:.3f}°<br>"
            f"Δ angle: {series_item.angle_change:+.3f}°"
            if series_item else "Angle change: —<br>Load a structure series."
        )
        self.selected_title.setText(f"Shared site {connector.id}")
        self.selected_analysis.setText(
            f"<b>Connectivity</b><br>{connector.first_block} ↔ {connector.second_block}<br>"
            f"Type: {connector.kind}<br>Shared atoms: {len(connector.ligand_indices)}<br>"
            "<i>This is a geometric pivot candidate, not a confirmed hinge.</i>"
            f"<br><br><b>Motion</b><br>{motion}"
        )
        self.inspector_tabs.setCurrentIndex(0)

    def _analyze_polyhedron(self, polyhedron_id: str) -> None:
        self._clear_local_environment()
        item = next(polyhedron for polyhedron in self.hierarchy.polyhedra if polyhedron.id == polyhedron_id)
        lengths = ", ".join(f"{value:.3f}" for value in item.bond_lengths)
        distortion = (
            f"{item.distortion * 100:.3f}%"
            if item.distortion is not None
            else "not calculated"
        )
        angle_dispersion = (
            f"{item.edge_angle_dispersion_deg:.3f}°"
            if item.edge_angle_dispersion_deg is not None
            else "not calculated"
        )
        self.selected_title.setText(f"Polyhedron {item.id} — {item.type_name}")
        self.selected_analysis.setText(
            f"<b>Geometry</b><br>Coordination number: {item.coordination_number}<br>"
            f"Bond lengths: {lengths} Å<br>Bond-length distortion: {distortion}"
            f"<br>Angular spread: {angle_dispersion}"
        )

    def _analyze_unit(self, unit_id: str) -> None:
        self._clear_local_environment()
        item = next(unit for unit in self.hierarchy.structural_units if unit.id == unit_id)
        self.selected_title.setText(f"Structural Unit {item.id}")
        self.selected_analysis.setText(
            f"<b>Type</b><br>{item.classification}<br><br>"
            f"<b>Composition</b><br>{len(item.atom_indices)} atoms<br>"
            f"{len(item.polyhedron_ids)} polyhedra"
        )

    def _show_interpretation(self, domain_id: str) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            MainWindow._clear_interpretation_card(self)
            return
        try:
            resolved = resolve_interpretation(document, domain_id)
        except KeyError:
            MainWindow._clear_interpretation_card(self)
            return
        self._interpretation_document = document
        self._selected_interpretation_domain_id = domain_id
        self.interpretation_panel.set_resolved(resolved)
        index = self.inspector_tabs.indexOf(self.interpretation_panel)
        self.inspector_tabs.setTabVisible(index, True)
        self.inspector_tabs.setCurrentIndex(index)

    def _clear_interpretation_card(self) -> None:
        self._interpretation_document = None
        self._selected_interpretation_domain_id = None
        panel = getattr(self, "interpretation_panel", None)
        if panel is not None:
            panel.set_automatic()
            self.inspector_tabs.setTabVisible(self.inspector_tabs.indexOf(panel), False)

    def _sync_interpretation_card(self) -> None:
        owner = getattr(self, "_interpretation_document", None)
        if owner is None:
            return
        document = self.collection.documents.get(self.active_document_id or "")
        domain_id = getattr(self, "_selected_interpretation_domain_id", None)
        if owner is not document or not any(
            item.id == domain_id for item in document.hierarchy.structural_domains
        ):
            MainWindow._clear_interpretation_card(self)
            return
        self.interpretation_panel.set_resolved(resolve_interpretation(document, domain_id))

    def _remove_interpretation(self) -> None:
        MainWindow._sync_interpretation_card(self)
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None or getattr(self, "_interpretation_document", None) is not document:
            return
        domain_id = getattr(self, "_selected_interpretation_domain_id", None)
        remove_overlay(document, domain_id=domain_id)
        self._fill_hierarchy_tree()
        MainWindow._show_interpretation(self, domain_id)

    def _analyze_cell(self) -> None:
        self._clear_local_environment()
        self.selected_title.setText("Unit Cell")
        self.selected_analysis.setText(self.cell_summary.text().replace("\n", "<br>"))
        self._show_cell_settings()

    def _analyze_atom(self, site_index: int) -> None:
        self._clear_local_environment()
        site = self.structure.sites[site_index]
        cartesian = self.structure.cartesian_positions[site_index]
        components = "<br>".join(
            f"{component.element}: {component.occupancy:.3f}"
            for component in site.components
        )
        vacancy = (
            f"<br>Vacancy: {site.vacancy_fraction:.3f}"
            if site.vacancy_fraction > 1e-6
            else ""
        )
        self.selected_title.setText(f"Atom {site.label}")
        self.selected_analysis.setText(
            f"<b>⚛ Element</b><br>{site.element}<br><br>"
            f"<b>◇ Fractional coordinates</b><br>"
            f"{site.fractional[0]:.5f}, {site.fractional[1]:.5f}, {site.fractional[2]:.5f}<br><br>"
            f"<b>◇ Cartesian coordinates</b><br>"
            f"{cartesian[0]:.4f}, {cartesian[1]:.4f}, {cartesian[2]:.4f} Å<br><br>"
            f"<b>Site occupancy</b><br>{site.occupancy:.3f}<br>"
            f"{components}{vacancy}"
        )
        self.inspector_tabs.setCurrentIndex(0)

    def _select_crystal_layer(self, document, key: str) -> None:
        from craft.presentation.layer_state import set_layer_visibility
        if not set_layer_visibility(document, key, True, MainWindow._crystal_layer_ancestors(self, document, key)):
            return
        self._picked_scene_object = ("crystal_layer", key)
        document.visual.level = HierarchyLevel.SITES
        MainWindow._sync_layer_controls(self, document)
        self._rebuild_scene(reset_camera=False)
        self.statusBar().showMessage("Crystal-chemical layer added · other levels retained · right-click to style")

    def _crystal_layer_ancestors(self, document, key):
        tree = getattr(self, "object_tree", None)
        finder = getattr(tree, "find_object", None)
        item = finder(document.id, "crystal_layer", key) if finder is not None else None
        return tree.layer_ancestors(item) if item is not None else ()

    def _sync_layer_controls(self, document):
        tree = getattr(self, "object_tree", None)
        if tree is not None:
            tree.sync_crystal_layers(document)
        panel = getattr(self, "sites_panel", None)
        if panel is not None and getattr(panel, "_document", document) is document:
            panel.set_document(document)

    def _set_crystal_layer_representation(self, representation: str) -> None:
        selected = getattr(self, "_picked_scene_object", None)
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None or selected is None or selected[0] != "crystal_layer":
            return
        style = document.visual.crystal_layers.get(str(selected[1]))
        if style is not None and style.representation != "atoms":
            document.visual.crystal_layers[str(selected[1])] = replace(style, representation=representation)
            self.viewer.apply_visual_state(document.visual, redraw=True)

    def _set_crystal_layer_offset(self, offset) -> None:
        selected = getattr(self, "_picked_scene_object", None)
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None or selected is None or selected[0] != "crystal_layer":
            return
        style = document.visual.crystal_layers.get(str(selected[1]))
        offset = tuple(float(value) for value in offset)
        if len(offset) != 3 or not np.all(np.isfinite(offset)):
            raise ValueError("A display shift requires three finite values")
        if style is not None and style.display_offset != offset:
            document.visual.crystal_layers[str(selected[1])] = replace(style, display_offset=offset)
            self.viewer.apply_visual_state(document.visual, redraw=True)

    def _edit_crystal_layer_offset(self) -> None:
        from craft.ui.crystal_layer_shift import ask_layer_offset

        selected = getattr(self, "_picked_scene_object", None)
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None or selected is None or selected[0] != "crystal_layer":
            return
        style = document.visual.crystal_layers.get(str(selected[1]))
        scene = getattr(self.viewer, "native_scene", None)
        layer = next((layer for layer in getattr(scene, "crystal_layers", ())
                      if layer.key == str(selected[1])), None)
        if style is not None and layer is not None:
            offset = ask_layer_offset(self, layer.label, style.display_offset)
            if offset is not None:
                self._set_crystal_layer_offset(offset)

    def _add_crystal_layer_style_menu(self, menu) -> None:
        menu.addAction("Change layer color…", self._change_picked_color)
        document = self.collection.documents.get(self.active_document_id or "")
        selected = getattr(self, "_picked_scene_object", None)
        style = document.visual.crystal_layers.get(str(selected[1])) if document is not None and selected else None
        if style is not None and style.representation != "atoms":
            menu.addAction("Show polyhedral edges", lambda: self._set_crystal_layer_representation("edges"))
            menu.addAction("Show as polyhedra", lambda: self._set_crystal_layer_representation("polyhedra"))
            menu.addAction("Show topology lines", lambda: self._set_crystal_layer_representation("lines"))
        if style is not None:
            menu.addAction("Move display copy…", self._edit_crystal_layer_offset)
            reset = menu.addAction("Reset display shift", lambda: self._set_crystal_layer_offset((0., 0., 0.)))
            reset.setEnabled(any(style.display_offset))
        menu.addSeparator()

    def _tree_context_menu(self, position) -> None:
        target = self.object_tree.itemAt(position)
        if target is not None:
            self.object_tree.setCurrentItem(target)
        if not self.object_tree.selectedItems():
            return
        menu = QMenu(self)
        selected = getattr(self, "_picked_scene_object", None)
        if selected is not None and selected[0] == "crystal_layer":
            self._add_crystal_layer_style_menu(menu)
        elif selected is not None and selected[0] == "crystal_layer_group":
            menu.addAction("Change group color…", self._change_picked_color)
        menu.addAction("Hide from View", self._hide_selected)
        menu.addAction("Isolate Selected", self._isolate_selected)
        menu.addSeparator()
        menu.addAction("Restore All Hidden Objects", self._restore_scene)
        menu.exec(self.object_tree.viewport().mapToGlobal(position))

    def _selected_payloads(self) -> list[tuple[str, object, QTreeWidgetItem]]:
        payloads = []
        for item in self.object_tree.selectedItems():
            payload = item.data(0, Qt.ItemDataRole.UserRole)
            if not payload:
                continue
            kind, object_id = (payload[1], payload[2]) if len(payload) == 3 else payload
            if kind in {"atom", "polyhedron", "unit", "block", "connector"}:
                payloads.append((kind, object_id, item))
        return payloads

    def _hide_selected(self) -> None:
        payloads = []
        if getattr(self, "_picked_scene_object", None):
            kind, object_id = self._picked_scene_object
            if kind in {"crystal_layer", "crystal_layer_group"}:
                self._set_document_visibility(self.active_document_id, kind, object_id, False)
                document = self.collection.documents[self.active_document_id]
                self.object_tree.sync_crystal_layers(document)
                return
            document = self.collection.documents.get(self.active_document_id or "")
            native = (
                document is not None
                and document.scientific.crystal_chemistry is not None
            )
            identifiers: tuple[object, ...] = (object_id,)
            if document is not None and kind == "atom" and not native:
                key = site_orbit_key(document.legacy_projection.sites[int(object_id)].label)
                identifiers = tuple(site_orbits(document.legacy_projection).get(key, (object_id,)))
            elif document is not None and kind == "polyhedron" and not native:
                polyhedron = next(
                    item for item in document.hierarchy.polyhedra
                    if item.id == str(object_id)
                )
                key = polyhedron.polyhedron_orbit_id or polyhedron.id
                identifiers = tuple(
                    polyhedron_orbits(document).get(key, (object_id,))
                )
            elif document is not None and kind in {"unit", "block"} and not (native and kind == "block"):
                objects = (
                    document.hierarchy.structural_units
                    if kind == "unit"
                    else document.hierarchy.blocks
                )
                identifiers = next(
                    (
                        tuple(orbit)
                        for orbit in hierarchy_object_orbits(document, tuple(objects))
                        if str(object_id) in orbit
                    ),
                    (object_id,),
                )
            payloads = [(kind, identifier, None) for identifier in identifiers]
        else:
            payloads = self._selected_payloads()
        if not payloads and getattr(self, "_picked_polyhedron_id", None):
            payloads = [("polyhedron", self._picked_polyhedron_id, None)]
        if not payloads:
            self.statusBar().showMessage("Select an atom, polyhedron, unit, block or connector first")
            return
        document = self.collection.documents.get(self.active_document_id or "")
        native = (
            document is not None
            and document.scientific.crystal_chemistry is not None
        )
        hidden_attributes = {
            "atom": "hidden_atom_orbit_ids" if native else "hidden_atom_indices",
            "bond": "hidden_contact_orbit_ids",
            "polyhedron": (
                "hidden_polyhedron_orbit_ids" if native else "hidden_polyhedron_ids"
            ),
            "unit": "hidden_unit_ids",
            "block": "hidden_block_ids",
            "connector": "hidden_connector_ids",
        }
        for kind, object_id, item in payloads:
            if native and kind == "block":
                from craft.presentation.block_state import set_block_visibility
                set_block_visibility(document.visual, document.inorganic_presentation(), object_id, False)
            self.viewer.hide_object(kind, object_id, redraw=False)
            if document is not None:
                attribute = hidden_attributes.get(kind)
                if kind == "bond" and not isinstance(object_id, str):
                    attribute = "hidden_bond_families"
                if attribute is not None:
                    value = (
                        int(object_id)
                        if kind == "atom" and not native
                        else (
                            str(object_id)
                            if isinstance(object_id, str)
                            else tuple(object_id)
                        )
                        if kind == "bond"
                        else str(object_id)
                    )
                    getattr(document.visual, attribute).add(value)
            if item is not None:
                font = item.font(0)
                font.setStrikeOut(True)
                item.setFont(0, font)
        self._picked_polyhedron_id = None
        self._picked_scene_object = None
        if document is not None and hasattr(self, "sites_panel"):
            self.sites_panel.set_document(document)
        self.viewer.redraw(reset_camera=False)
        self.statusBar().showMessage(f"Hidden from scene: {len(payloads)} object(s) · CIF unchanged")

    def _polyhedron_picked(self, polyhedron_id: str) -> None:
        self._picked_polyhedron_id = polyhedron_id
        if self.active_document_id is not None:
            self._hierarchy_object_selected(
                self.active_document_id,
                "polyhedron",
                polyhedron_id,
            )
        self.statusBar().showMessage(
            f"Selected {polyhedron_id} · press Delete or Hide to remove it from the scene"
        )

    def _scene_object_picked(self, kind: str, object_id: object) -> None:
        self._picked_scene_object = (kind, object_id)
        self._picked_polyhedron_id = str(object_id) if kind == "polyhedron" else None
        self.viewer.edit_default_kind = kind
        if "object_tree" in self.__dict__:
            self.object_tree.clearSelection()
        self.sites_panel.select_object(kind, object_id)
        collection = getattr(self, "collection", None)
        document = (
            collection.documents.get(getattr(self, "active_document_id", "") or "")
            if collection is not None
            else None
        )
        native = (
            document is not None
            and document.scientific.crystal_chemistry is not None
        )
        if native:
            tree = getattr(self, "object_tree", None)
            finder = getattr(tree, "find_object", None)
            item = finder(document.id, kind, object_id) if finder is not None else None
            if item is not None:
                visible_item = item
                while visible_item.parent() is not None and visible_item.data(0, HierarchyTree.TableDetailRole):
                    visible_item = visible_item.parent()
                blocked = tree.blockSignals(True)
                try:
                    tree.clearSelection()
                    tree.setCurrentItem(visible_item)
                    visible_item.setSelected(True)
                    parent = visible_item.parent()
                    while parent is not None:
                        parent.setExpanded(True)
                        parent = parent.parent()
                    tree.scrollToItem(visible_item)
                finally:
                    tree.blockSignals(blocked)
                self.sites_panel.set_tree_scope(document, item)
            self.statusBar().showMessage(
                f"Selected {kind}: {object_id} · Delete hides · Esc clears"
            )
            return
        if kind == "atom":
            self._analyze_atom(int(object_id))
        elif kind == "polyhedron":
            self._analyze_polyhedron(str(object_id))
        elif kind == "unit":
            self._analyze_unit(str(object_id))
        elif kind == "block":
            self._analyze_block(str(object_id))
        self.statusBar().showMessage(
            f"Selected {kind}: {object_id} · Delete hides · Esc clears"
        )

    def _scene_selection_cleared(self) -> None:
        self._picked_scene_object = None
        self._picked_polyhedron_id = None

    def _discard_scene_selection(self) -> None:
        """Do not carry window-owned targets across document/analysis changes."""
        self.analysis_report = None
        workspace = getattr(self, "analysis_workspace", None)
        clear_report = getattr(workspace, "clear_report", None)
        if clear_report is not None:
            clear_report()
        self._picked_scene_object = None
        self._picked_polyhedron_id = None
        self._focused_molecule_id = None
        viewer = getattr(self, "viewer", None)
        if viewer is not None:
            for name in ("selected_scene_object", "selected_polyhedron_id", "edit_target_kind", "comparison_highlight"):
                if hasattr(viewer, name):
                    setattr(viewer, name, None)
        if hasattr(self, "local_environment"):
            MainWindow._clear_local_environment(self)
        if hasattr(self, "selected_title"):
            self.selected_title.setText("Nothing selected")
            self.selected_analysis.setText("Choose an object in the hierarchy tree.")

    def _scene_edit_context_menu(self, global_position) -> None:
        menu = QMenu(self)
        selected = getattr(self, "_picked_scene_object", None)
        if selected is not None and selected[0] == "crystal_layer":
            self._add_crystal_layer_style_menu(menu)
        hide_action = menu.addAction("Hide selected", self._hide_selected)
        isolate_action = menu.addAction("Isolate selected", self._isolate_selected)
        color_action = menu.addAction("Change color…", self._change_picked_color)
        hide_action.setEnabled(selected is not None)
        isolate_action.setEnabled(selected is not None)
        color_action.setEnabled(
            selected is not None and selected[0] in {"atom", "polyhedron", "unit", "block", "crystal_layer", "crystal_layer_group"}
        )
        menu.addSeparator()
        menu.addAction("Add vacancy…", self._add_vacancy).setEnabled(self.active_document_id is not None)
        menu.addAction("Restore all", self._restore_scene)
        menu.exec(global_position)

    def _add_vacancy(self) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            self.statusBar().showMessage("Open a structure before adding a vacancy")
            return
        self.sites_panel.set_document(document)
        self.sites_panel.set_category("vacancies")
        self.sites_panel.vacancy_table.add_marker()

    def _change_picked_color(self) -> None:
        selected = getattr(self, "_picked_scene_object", None)
        if selected is None:
            return
        kind, _object_id = selected
        if kind in {"crystal_layer", "crystal_layer_group"}:
            document = self.collection.documents.get(self.active_document_id or "")
            keys = tuple(_object_id) if kind == "crystal_layer_group" else (str(_object_id),)
            style = document.visual.crystal_layers.get(keys[0]) if document is not None else None
            if style is not None:
                color = QColorDialog.getColor(QColor(style.color), self, "Layer color")
                if color.isValid():
                    from craft.presentation.layer_state import set_layer_color
                    for key in keys:
                        set_layer_color(document, key, color.name(),
                                        MainWindow._crystal_layer_ancestors(self, document, key))
                    MainWindow._sync_layer_controls(self, document)
                    self.viewer.apply_visual_state(document.visual, redraw=True)
            return
        document = self.collection.documents.get(self.active_document_id or "")
        if document is not None and hasattr(document.structure, "atomic_view") and kind in {"atom", "polyhedron", "block"}:
            state = self.sites_panel._scope_style(kind, str(_object_id))
            if state is None:
                return
            color = QColorDialog.getColor(QColor(state[0]), self, "Object color")
            if color.isValid():
                attribute = {"atom": "atom_orbit_colors", "polyhedron": "polyhedron_orbit_colors",
                             "block": "block_colors"}[kind]
                getattr(document.visual, attribute)[str(_object_id)] = color.name()
                MainWindow._sync_layer_controls(self, document)
                self.viewer.apply_visual_state(document.visual, redraw=True)
            return
        table = self.sites_panel.current_table()
        row = table.currentRow()
        if row < 0 or table.item(row, 1) is None:
            return
        color = QColorDialog.getColor(
            table.item(row, 1).foreground().color(), self, "Object color"
        )
        if not color.isValid():
            return
        key = self.sites_panel._key(table, row)
        {
            "atom": self.sites_panel.set_atom_color,
            "polyhedron": self.sites_panel.set_polyhedron_color,
            "unit": self.sites_panel.set_unit_color,
            "block": self.sites_panel.set_block_color,
        }[kind](key, color.name())

    def _isolate_selected(self) -> None:
        payloads = []
        if getattr(self, "_picked_scene_object", None):
            kind, object_id = self._picked_scene_object
            payloads = [(kind, object_id, None)]
        else:
            payloads = self._selected_payloads()
        if not payloads:
            self.statusBar().showMessage("Select one hierarchy object to isolate")
            return
        kind, object_id, _item = payloads[0]
        if kind in {"crystal_layer", "crystal_layer_group"}:
            document = self.collection.documents.get(self.active_document_id or "")
            if document is not None:
                keys = set(object_id) if kind == "crystal_layer_group" else {str(object_id)}
                if not keys <= document.visual.crystal_layers.keys():
                    self.statusBar().showMessage("Selected layer is unavailable in the current structure")
                    return
                document.visual.crystal_layers = {
                    key: replace(style, visible=(key in keys))
                    for key, style in document.visual.crystal_layers.items()
                }
                document.visual.crystal_layers_enabled = True
                self.viewer.apply_visual_state(document.visual, redraw=True)
                MainWindow._sync_layer_controls(self, document)
            return
        if self.viewer.isolate_object(kind, object_id) is False:
            self.statusBar().showMessage("Selected object is unavailable in the current scene")
            return
        document = self.collection.documents.get(self.active_document_id or "")
        if document is not None:
            document.visual.copy_visibility_from(read_viewer_state(self.viewer))
            document.visual.crystal_layers_enabled = False
            self.sites_panel.set_document(document)
        self.statusBar().showMessage(f"Isolated {object_id} · CIF unchanged")

    def _restore_scene(self) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is not None:
            document.visual.reset_visibility()
            document.visual.crystal_layers_enabled = False
            document.visual.crystal_layers = {key: replace(style, visible=False, hidden_member_orbit_ids=frozenset())
                                             for key, style in document.visual.crystal_layers.items()}
            self.object_tree.sync_crystal_layers(document)
            document.visual.organic_active_view = None
            document.visual.organic_active_object_id = None
            document.visual.organic_view_user_selected = False
            self.sites_panel.set_document(document)
            if getattr(document.scientific.molecular, "result", None) is not None:
                self._focused_molecule_id = None
                self._apply_organic_view(
                    default_organic_view(document).value,
                    user_selected=False,
                )
            elif getattr(self, "_focused_molecule_id", None) is not None:
                self._focused_molecule_id = None
                self._rebuild_scene(reset_camera=True)
            else:
                self.viewer.apply_visual_state(document.visual, redraw=True)
        else:
            self.viewer.reset_visibility(redraw=True)

        def restore_item(item: QTreeWidgetItem) -> None:
            font = item.font(0)
            font.setStrikeOut(False)
            item.setFont(0, font)
            for child_index in range(item.childCount()):
                restore_item(item.child(child_index))

        for index in range(self.object_tree.topLevelItemCount()):
            restore_item(self.object_tree.topLevelItem(index))
        self.statusBar().showMessage("All hidden hierarchy objects restored")

    def _show_level(self, level: HierarchyLevel) -> None:
        if self.comparison_mode_stack.currentWidget() in (
            self.morphology_workspace,
            self.analysis_workspace,
        ):
            self.comparison_mode_stack.setCurrentWidget(self.comparison_visual_page)
            self._set_comparison_tabs_visible(self.collection.visual_pair() is not None)
        if self.dual_viewer is not None and self.viewer_stack.currentWidget() is self.dual_viewer:
            self.dual_viewer.set_level(level)
        else:
            document = self.collection.documents.get(self.active_document_id or "")
            if document is not None:
                document.visual.level = level
                document.visual.crystal_layers_enabled = False
                self.viewer.crystal_layers_enabled = False
            self.viewer.set_level(level)
        MainWindow._sync_hierarchy_controls(self, level, force_tab=True)

    def _sync_hierarchy_controls(self, level: HierarchyLevel, *, force_tab: bool = False) -> None:
        """Reflect a document's level without invoking commands that reset its layers."""
        for name in ("representation_combo", "toolbar_view_combo"):
            combo = getattr(self, name, None)
            if combo is not None:
                index = combo.findData(level.value)
                with QSignalBlocker(combo):
                    combo.setCurrentIndex(max(0, index))
        tabs = getattr(self, "view_tabs", None)
        if tabs is None:
            return
        if not force_tab and tabs.tabData(tabs.currentIndex()) in {"report", "morphology"}:
            return
        values = [tabs.tabData(index) for index in range(tabs.count())]
        with QSignalBlocker(tabs):
            tabs.setCurrentIndex(values.index(level.value) if level.value in values else 0)

    def _representation_changed(self, index: int) -> None:
        self._show_level(HierarchyLevel(self.representation_combo.itemData(index)))

    def _sites_state_changed(self) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            return
        if getattr(self.sites_panel, "_category", None) == "vacancies":
            item = self.object_tree.find_object(document.id, "category", "vacancies")
            if item is not None:
                item.setText(0, f"Vacancies ({len(document.visual.vacancy_markers)})")
                item.setData(0, self.object_tree.SearchTextRole, item.text(0))
        MainWindow._sync_layer_controls(self, document)
        if getattr(self.sites_panel, "_category", None) == "hierarchy_scope":
            self._rebuild_scene(reset_camera=False)
            return
        self.viewer.apply_visual_state(document.visual, redraw=True)

    def _organic_object_activated(self, category: str, identifier: str) -> None:
        """Apply the selected organic presentation object to the 3D scene."""
        MainWindow._apply_organic_view(
            self,
            category,
            identifier=identifier,
            user_selected=True,
        )

    def _apply_organic_view(
        self,
        category: str,
        *,
        identifier: str | None = None,
        user_selected: bool = True,
    ) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            return
        native_molecular = getattr(document.scientific.molecular, "result", None)
        if native_molecular is not None:
            document.visual.crystal_layers_enabled = False
            category = str(category)
            mode = organic_scene_mode(category)
            scene = build_organic_scene(
                document,
                mode,
                selected_object_id=identifier,
            )
            available = scene.net_nodes if mode is OrganicSceneMode.NET else scene.molecule_instances
            if not available:
                self.statusBar().showMessage(
                    "Native organic representation is not available"
                )
                return
            document.visual.organic_active_view = category
            document.visual.organic_active_object_id = scene.selected_object_id or identifier
            if user_selected:
                document.visual.organic_view_user_selected = True
            chosen = scene.molecule_instances[0] if scene.molecule_instances else None
            self._focused_molecule_id = chosen.molecule_id if chosen is not None else None
            self.viewer.set_document(document, reset_camera=True, scene=scene)
            if mode is OrganicSceneMode.PACKING:
                self.statusBar().showMessage("Showing crystal packing · CIF unchanged")
            elif mode is OrganicSceneMode.CONTACTS:
                self.statusBar().showMessage(
                    "Showing native intermolecular contacts · CIF unchanged"
                )
            elif mode is OrganicSceneMode.RING:
                self.statusBar().showMessage(
                    "Showing native molecular ring · CIF unchanged"
                )
            elif mode is OrganicSceneMode.SBU:
                self.statusBar().showMessage("Showing native SBU · CIF unchanged")
            elif mode is OrganicSceneMode.LINKER:
                self.statusBar().showMessage("Showing native linker · CIF unchanged")
            elif mode is OrganicSceneMode.NET:
                self.statusBar().showMessage(
                    "Showing native reticular net · CIF unchanged"
                )
            else:
                self.statusBar().showMessage(
                    "Showing one complete molecule · CIF unchanged · "
                    "Restore returns to the crystal"
                )
            return
        self.statusBar().showMessage("Organic representation is still calculating")

    def _view_tab_changed(self, index: int) -> None:
        value = self.view_tabs.tabData(index)
        if value == "morphology":
            self._show_morphology()
            return
        if value == "report":
            self._show_report()
            return
        self._show_level(HierarchyLevel(value))

    def _show_report(self) -> None:
        if self.structure is None:
            self.statusBar().showMessage("Open a CIF structure before opening the report")
            return
        MainWindow._ensure_analysis_report(self)
        self.central_stack.setCurrentWidget(self.structure_workspace)
        self._set_comparison_tabs_visible(False)
        self.comparison_mode_stack.setCurrentWidget(self.analysis_workspace)
        collection = getattr(self, "collection", None)
        document = (
            collection.documents.get(getattr(self, "active_document_id", "") or "")
            if collection is not None
            else None
        )
        if document is not None and getattr(self, "analysis_report", None) is not None:
            recommendation = self.analysis_workspace.build_recommendation(
                has_polyhedra=bool(document.hierarchy.polyhedra),
                has_rings=bool(
                    getattr(getattr(document, "ring_motifs", None), "ring_orbits", ())
                ),
                has_topology=bool(
                    document.inorganic_topology is not None
                    or getattr(document.scientific.reticular_net, "result", None)
                    is not None
                ),
                has_morphology=document.morphology_state is not None,
            )
            self.analysis_workspace.set_recommendation(recommendation)
        self.statusBar().showMessage("Structural analysis report")

    def _report_draft_changed(self, draft) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            return
        document.report_draft = draft
        self.sites_panel.set_document(document)
        self._fill_hierarchy_tree()

    def _snapshot_for_report(self) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            self.statusBar().showMessage("Open a structure before taking a report snapshot")
            return
        if MainWindow._ensure_analysis_report(self) is None:
            self.statusBar().showMessage("The active structure report is still loading")
            return
        from craft.analysis.reporting.automatic import append_report_view
        workspace = getattr(self, "morphology_workspace", None)
        stack = getattr(self, "comparison_mode_stack", None)
        if workspace is not None and stack is not None and stack.currentWidget() is workspace:
            if workspace.current_model is None:
                self.statusBar().showMessage("No valid morphology model to add")
                return
            figure = capture_morphology_report_figure(document, workspace)
        else:
            figure = capture_automatic_report_figure(document, self.viewer,
                selected_object=getattr(self, "_picked_scene_object", None))
        draft = document.report_draft
        if draft is None:
            draft = ensure_report_draft(document, self.analysis_report)
        updated = append_report_view(draft, figure, self.analysis_report)
        self._report_draft_changed(updated)
        self.analysis_workspace.set_report(self.analysis_report, document.report_draft)
        self.analysis_workspace.select_section("preview")
        self.statusBar().showMessage("View added to report with description and tables" if len(updated.figures) > len(draft.figures)
                                   else "This view is already in the report")

    def _standard_overview_for_report(self, label_mode: str) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None or MainWindow._ensure_analysis_report(self) is None:
            return
        manifest = standard_overview_manifest(
            document,
            label_mode=LabelMode(label_mode),
        )
        preview = render_manifest_preview(document, self.viewer, manifest)
        figure = ReportFigure(
            id="standard-overview",
            kind=FigureKind.STANDARD_OVERVIEW,
            title="Standard crystallographic overview",
            caption=(
                "Standard crystallographic setting with independent "
                + ("polyhedron" if manifest.label_mode is LabelMode.POLYHEDRON_ORBITS else "atom")
                + " labels."
            ),
            recommendation_reason="Required overview for the current structure.",
            manifest=manifest,
            preview_png=preview,
        )
        draft = document.report_draft or ensure_report_draft(
            document, self.analysis_report
        )
        draft = draft.with_figure(figure).move_figure(figure.id, 0)
        self._report_draft_changed(draft)
        self.analysis_workspace.set_report(self.analysis_report, document.report_draft)
        self.analysis_workspace.select_section("figures")
        if manifest.diagnostics:
            self.statusBar().showMessage(
                "Polyhedra unavailable; standard overview uses independent atom labels"
            )
        else:
            self.statusBar().showMessage("Standard overview added to the report")

    def _show_morphology(self) -> None:
        document = self.collection.documents.get(self.active_document_id)
        if document is None:
            self.statusBar().showMessage("Open a CIF structure before calculating morphology")
            return
        self.central_stack.setCurrentWidget(self.structure_workspace)
        self._set_comparison_tabs_visible(False)
        self.comparison_mode_stack.setCurrentWidget(self.morphology_workspace)
        self.morphology_workspace.set_document(document)
        update_actions = getattr(self, "_update_morphology_actions", None)
        if update_actions is not None:
            update_actions()
        self.statusBar().showMessage("BFDH morphology workspace")

    def _visualization_changed(self, _value=None, *, redraw: bool = True) -> None:
        self.viewer.topology_nodes = self.topology_node_combo.currentData()
        self.viewer.topology_node_scale = self.topology_node_size_slider.value() / 100.
        self.viewer.set_render_style(self.render_style_combo.currentText())
        self.viewer.radius_model = self.radius_combo.currentData()
        self.viewer.show_cell = self.cell_check.isChecked()
        periodic_grid = getattr(self, "periodic_grid_check", None)
        self.viewer.show_periodic_cell_grid = (
            periodic_grid.isChecked() if periodic_grid is not None else False
        )
        self.viewer.show_axes = self.axes_check.isChecked()
        self.viewer.show_cell_dimensions = self.cell_dimensions_check.isChecked()
        self.viewer.cell_line_width = self.cell_line_slider.value() / 10.0
        self.viewer.axes_size = self.axes_size_slider.value() / 100.0
        self.viewer.legend_scale = self.legend_scale_slider.value() / 100.0
        self.viewer.atom_scale = self.atom_scale.value() / 100.0
        self.viewer.bond_radius = self.bond_radius_slider.value() / 100.0
        self.viewer.bond_style = self.bond_style_combo.currentData()
        self.viewer.polyhedron_opacity = self.poly_opacity.value() / 100.0
        self.viewer.polyhedron_edge_radius = self.poly_edge_slider.value() / 1000.0
        self.viewer.show_polyhedron_edges = self.poly_edges_check.isChecked()
        self.viewer.show_polyhedron_spokes = self.spokes_check.isChecked()
        self.viewer.color_by = self.color_combo.currentText().lower().replace(" ", "_")
        self.sites_panel.set_color_mode(self.viewer.color_by)
        self.viewer.show_labels = self.labels_check.isChecked()
        self.viewer.split_mixed_occupancies = self.split_occupancy_check.isChecked()
        self.viewer.show_vacancy_sectors = self.vacancy_sector_check.isChecked()
        self.viewer.show_connector_labels = self.pivot_labels_check.isChecked()
        self.viewer.show_legend = self.legend_check.isChecked()
        self.viewer.show_atoms = self.show_checks["atoms"].isChecked()
        self.viewer.show_bonds = self.show_checks["bonds"].isChecked()
        self.viewer.show_polyhedra = self.show_checks["polyhedra"].isChecked()
        self.viewer.show_centers = self.show_checks["centers"].isChecked()
        self.viewer.show_connectors = self.show_checks["connectors"].isChecked()
        if redraw:
            self.viewer.redraw(reset_camera=False)
        if self.dual_viewer is not None and self.viewer_stack.currentWidget() is self.dual_viewer:
            MainWindow._apply_dual_label_settings(self, self.dual_viewer)

    def _schedule_scene_rebuild(self, _value=None) -> None:
        """Coalesce spin-box changes so rendering cannot queue extra arrow repeats."""
        self.scene_rebuild_timer.start()

    def _rebuild_scene(self, _value=None, reset_camera: bool = False) -> None:
        if not self.structure:
            return
        if hasattr(self, "cell_min_spins"):
            bounds = tuple(
                (minimum.value(), maximum.value())
                for minimum, maximum in zip(
                    self.cell_min_spins, self.cell_max_spins, strict=True
                )
            )
            if any(minimum >= maximum for minimum, maximum in bounds):
                self.statusBar().showMessage(
                    "Cell bounds require Min < Max for every axis"
                )
                return
            settings = {"bounds": bounds}
        else:
            settings = {"repeat": tuple(spin.value() for spin in self.repeat_spins)}
        settings.update({
            "include_bonds": True,
            "complete_boundary": self.boundary_atoms_check.isChecked(),
        })
        document = self.collection.documents.get(self.active_document_id or "")
        active_document_matches_structure = (
            document is not None and document.legacy_projection is self.structure
        )
        native = (
            active_document_matches_structure
            and document.scientific.crystal_chemistry is not None
            and (
                document.profile_decision is None
                or document.profile_decision.resolved is ResolvedProfile.INORGANIC
            )
        )
        organic = (active_document_matches_structure
                   and document.scientific.molecular is not None
                   and document.scientific.packing is not None)
        layered = (active_document_matches_structure and document.visual.crystal_layers_enabled
                   and document.scientific.polyhedra is not None)
        if organic and not layered:
            category = document.visual.organic_active_view or default_organic_view(document).value
            scene = build_organic_scene(document, organic_scene_mode(category),
                                        selected_object_id=document.visual.organic_active_object_id)
        elif native or layered:
            scene = document.inorganic_scene_data(
                settings.get("bounds", ((0.0, 1.0),) * 3),
                include_contacts=settings["include_bonds"],
                complete_boundary=settings["complete_boundary"],
                include_expanded_grid=getattr(
                    self.viewer, "show_periodic_cell_grid", False
                ),
            )
        elif active_document_matches_structure:
            scene = document.scene_data(**settings)
        else:
            scene = build_scene(self.structure, **settings)
        if active_document_matches_structure:
            molecules = scene.molecule_instances if isinstance(scene, OrganicSceneData) else ()
            self._focused_molecule_id = molecules[0].molecule_id if molecules else None
            self.viewer.set_document(
                document,
                reset_camera=reset_camera,
                scene=scene,
            )
            MainWindow._sync_hierarchy_controls(self, document.visual.level)
        else:
            self.viewer.set_data(
                self.structure,
                scene,
                self.hierarchy,
                reset_camera=reset_camera,
            )

    def _fill_cell(self) -> None:
        cell = self.structure.cell
        self.cell_summary.setText(
            f"Space group: {self.structure.space_group or 'unknown'}\n"
            f"a = {cell.a:.5f} Å   α = {cell.alpha:.3f}°\n"
            f"b = {cell.b:.5f} Å   β = {cell.beta:.3f}°\n"
            f"c = {cell.c:.5f} Å   γ = {cell.gamma:.3f}°\n"
            f"V = {cell.volume:.4f} Å³"
        )
        document = self.collection.documents.get(self.active_document_id or "")
        requested = (
            document.requested_profile
            if document is not None
            else RequestedProfile.AUTO
        )
        combo = getattr(self, "compound_type_combo", None)
        if combo is not None:
            combo.blockSignals(True)
            index = combo.findData(requested.value)
            combo.setCurrentIndex(max(0, index))
            combo.blockSignals(False)
        contact_limit = getattr(self, "contact_limit", None)
        if contact_limit is not None and document is not None:
            blocked = contact_limit.blockSignals(True)
            contact_limit.setValue(document.native_settings.shell_policy.candidate_rho_max)
            contact_limit.blockSignals(blocked)
        result = getattr(self, "compound_type_result", None)
        if result is None:
            return
        decision = document.profile_decision if document is not None else None
        if decision is None:
            result.setText("Detected: not analyzed")
            result.setToolTip("")
            return
        names = {
            ResolvedProfile.INORGANIC: "Inorganic",
            ResolvedProfile.MOLECULAR: "Molecular organic",
            ResolvedProfile.RETICULAR: "MOF / reticular",
        }
        provisional = decision.basis == "composition"
        prefix = "Candidate" if provisional else "Detected"
        result.setText(f"{prefix}: {names[decision.resolved]} · {decision.confidence.value} confidence")
        evidence = ["Evidence:", *(f"• {item}" for item in decision.reasons)]
        if provisional:
            evidence.extend(("", "Based on composition; structural confirmation is required."))
        if decision.warnings:
            evidence.extend(("", "Warnings:", *(f"• {item}" for item in decision.warnings)))
        result.setToolTip("\n".join(evidence))

    def _profile_requested_changed(self, index: int) -> None:
        document = self.collection.documents.get(self.active_document_id or "")
        combo = getattr(self, "compound_type_combo", None)
        if document is None or combo is None or index < 0:
            return
        try:
            requested = RequestedProfile(str(combo.itemData(index)))
        except ValueError:
            return
        if (
            requested is document.requested_profile
            and document.profile_decision is not None
        ):
            return
        document.begin_reanalysis(requested)
        MainWindow._discard_scene_selection(self)
        self.structure = document.legacy_projection
        self.hierarchy = document.hierarchy
        generation = getattr(self, "_structure_load_generation", 0) + 1
        self._structure_load_generation = generation
        source_path = document.source.source_path
        signature = (generation, "profile", requested.value, str(source_path))
        self._active_structure_load_signature = signature
        self._structure_load_document_ids = {(signature, 0): document.id}
        self._rebuild_scene(reset_camera=False)
        self._refresh_loading_models(document)
        labels = {
            RequestedProfile.AUTO: "automatic detection",
            RequestedProfile.INORGANIC: "inorganic",
            RequestedProfile.ORGANIC_METAL_ORGANIC: "organic / metal-organic",
        }
        self.statusBar().showMessage(f"Reanalyzing as {labels[requested]}…")
        updates = iter_reanalysis_updates(document, requested)

        def work(progressed) -> None:
            for update in updates:
                progressed(update)

        manager = getattr(self, "_structure_load_requests", None)
        if manager is None:
            for update in updates:
                MainWindow._structure_load_progress(self, signature, update)
            MainWindow._structure_load_ready(self, signature)
        else:
            manager.request(signature, work)

    def _contact_limit_changed(self, value: float) -> None:
        """Request a scientific CrIStMa recalculation for a new rho limit."""
        document = self.collection.documents.get(self.active_document_id or "")
        if document is None:
            return
        document.native_settings = document.native_settings.with_contact_limit(float(value))
        document.begin_reanalysis(document.requested_profile)
        MainWindow._discard_scene_selection(self)
        self.structure = document.legacy_projection
        self.hierarchy = document.hierarchy
        generation = getattr(self, "_structure_load_generation", 0) + 1
        self._structure_load_generation = generation
        signature = (
            generation,
            "contact-limit",
            round(float(value), 6),
            str(document.source.source_path),
        )
        self._active_structure_load_signature = signature
        self._structure_load_document_ids = {(signature, 0): document.id}
        self._rebuild_scene(reset_camera=False)
        self._refresh_loading_models(document)
        self.statusBar().showMessage("Recalculating CrIStMa contacts…")
        updates = iter_reanalysis_updates(document, document.requested_profile)

        def work(progressed) -> None:
            for update in updates:
                progressed(update)

        manager = getattr(self, "_structure_load_requests", None)
        if manager is None:
            for update in updates:
                MainWindow._structure_load_progress(self, signature, update)
            MainWindow._structure_load_ready(self, signature)
        else:
            manager.request(signature, work)

    def _fill_dashboard(self) -> None:
        collection = getattr(self, "collection", None)
        document = (
            collection.documents.get(getattr(self, "active_document_id", "") or "")
            if collection is not None
            else None
        )
        source = (
            document
            if document is not None and document.legacy_projection is self.structure
            else self.structure
        )
        passport = build_structural_passport(
            source,
            self.hierarchy,
        )

        def count(value: int | None) -> str:
            return "—" if value is None else str(value)

        self.dashboard_values["hierarchy"].setText(
            "<table cellspacing='5'><tr>"
            f"<td><b style='font-size:18px'>{count(passport.atoms)}</b><br><small>Atom types</small></td>"
            f"<td><b style='font-size:18px'>{count(passport.polyhedra)}</b><br><small>Polyhedra</small></td>"
            f"<td><b style='font-size:18px'>{count(passport.structural_units)}</b><br><small>Units</small></td>"
            f"<td><b style='font-size:18px'>{count(passport.rigid_blocks)}</b><br><small>Blocks</small></td>"
            f"<td><b style='font-size:18px'>{count(passport.connectors)}</b><br><small>Connections</small></td>"
            "</tr></table>"
        )
        self.dashboard_values["rigidity"].setText("Not calculated")
        self.dashboard_values["mechanism"].setText(passport.dominant_mechanism)
        self.dashboard_values["flexibility"].setText(passport.predicted_flexibility)
        self.dashboard_values["nte"].setText(passport.nte_mechanism)

    def _fill_dynamics(self) -> None:
        if not self.series_report:
            return
        report = self.series_report
        block_lines = [
            f"{item.block_id}: rotation {item.motion.rotation_degrees:+.3f}°, "
            f"translation {item.motion.translation:.4f} Å, distortion {item.motion.distortion_percent:.3f}%"
            for item in report.blocks
        ]
        connector_lines = [
            f"{item.connector_id}: {item.start_angle:.3f}° → {item.end_angle:.3f}° "
            f"(Δ {item.angle_change:+.3f}°)"
            for item in report.connectors
        ]
        text = f"{report.start_label} → {report.end_label}\n\nBLOCK MOTION\n" + "\n".join(block_lines)
        text += "\n\nCONNECTOR / HINGE MOTION\n" + ("\n".join(connector_lines) or "No connectors")
        self.console.setPlainText(text)

    def _fill_output(self) -> None:
        collection = getattr(self, "collection", None)
        document = (
            collection.documents.get(getattr(self, "active_document_id", "") or "")
            if collection is not None
            else None
        )
        source = (
            document
            if document is not None and document.legacy_projection is self.structure
            else self.structure
        )
        passport = build_structural_passport(source, self.hierarchy)

        def count(value: int | None) -> str:
            return "not calculated" if value is None else str(value)

        self.output.setPlainText(
            "Structural analysis snapshot.\n"
            f"Atom types: {passport.atoms}\n"
            f"Polyhedra: {count(passport.polyhedra)}\n"
            f"Structural units: {count(passport.structural_units)}\n"
            f"Structural blocks: {count(passport.rigid_blocks)}\n"
            f"Connections: {count(passport.connectors)}\n"
            f"Topology: {passport.topology}\n"
            "Ready."
        )
        self.history.appendPlainText(f"Opened {self.current_path}")

    def save_screenshot(self) -> None:
        if self.comparison_mode_stack.currentWidget() is self.morphology_workspace:
            self.export_morphology_image()
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save snapshot", "crystal-mechanics.png", "PNG image (*.png)")
        if path:
            self._command_viewer().save_screenshot(path)

    def dragEnterEvent(self, event: QDragEnterEvent) -> None:
        paths = [url.toLocalFile() for url in event.mimeData().urls()]
        if any(is_supported_structure_path(path) for path in paths):
            event.acceptProposedAction()

    def _load_dropped_cifs(self, paths) -> None:
        for path in paths:
            self.load_path(path)

    def dropEvent(self, event: QDropEvent) -> None:
        paths = [
            url.toLocalFile()
            for url in event.mimeData().urls()
            if is_supported_structure_path(url.toLocalFile())
        ]
        MainWindow._load_dropped_cifs(self, paths)
        if paths:
            event.acceptProposedAction()
