"""MolecFast GUI: set up, run and inspect Molecfit telluric corrections for many spectra.

Covers the ESO Reflex molecfit windows (model, calctrans, correct) in one window:
fit regions drawn on the spectrum, molecules, every recipe parameter, best-fit results,
transmission and corrected spectrum, plus batch runs and telluric-standard mode.
"""
import copy
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from astropy.io import fits
from astropy.table import Table
from PySide6 import QtCore, QtGui, QtWidgets
from PySide6.QtCore import Qt

from . import molecfit as mf
from .params import RECIPES, defaults, eso_params

# the Reflex "Experienced" group: the settings most fits need, shown up front
FIT_SETTINGS = {
    "Continuum": ["FIT_CONTINUUM", "CONTINUUM_N", "CONTINUUM_CONST"],
    "Wavelength correction": ["FIT_WLC", "WLC_N", "WLC_CONST", "WLC_REF"],
    "Resolution kernel": ["FIT_RES_BOX", "RES_BOX", "FIT_RES_GAUSS", "RES_GAUSS",
                          "FIT_RES_LORENTZ", "RES_LORENTZ", "KERNMODE", "KERNFAC", "VARKERN"],
    "Telescope background": ["FIT_TELESCOPE_BACKGROUND", "TELESCOPE_BACKGROUND_CONST"],
}
REGION_PARAMS = {"include": "WAVE_INCLUDE", "exclude": "WAVE_EXCLUDE", "pixel": "PIXEL_EXCLUDE"}
REGION_COLOURS = {"include": (60, 170, 60, 60), "exclude": (230, 140, 0, 70), "pixel": (200, 0, 200, 90)}
MANAGED = {"TELLURICCORR_PATH"}  # set by MolecFast to pick the LBLRTM build
STEPS = {"model": "fitting model", "calctrans": "computing transmission", "correct": "correcting"}
ATLAS = mf.CALIB / "molecule_atlas_UVB-MIR_XSHOOTER_fixed-wlstep.fits"
MOLECULE_COLOURS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#8c564b", "#e377c2", "#17becf", "#bcbd22"]


# ---------------------------------------------------------------- parameter helpers

def recipe_of(name):
    return next(r for r in RECIPES if name in eso_params(r))


def is_bool(value):
    return value.upper() in ("TRUE", "FALSE")


def pairs(text, cast = float):
    """'a,b,c,d' -> [(a, b), (c, d)]; NULL or empty -> []."""
    if not text.strip() or text.strip().upper() == "NULL":
        return []
    values = [cast(float(v)) for v in text.split(",")]
    return list(zip(values[::2], values[1::2]))


def unpairs(ranges, fmt = repr):
    return ",".join(fmt(v) for r in ranges for v in r) or "NULL"


def arm_tables(arm):
    """The arm's ESO tables as explicit molecfit_model parameters (what molecfit reads when these are NULL)."""
    mol = Table.read(mf.calib(arm, "molecules"))
    inc = Table.read(mf.calib(arm, "range_wl_inc"))
    pix = mf.calib(arm, "range_pix_exc")
    return {
        "LIST_MOLEC": ",".join(str(m).strip() for m in mol["LIST_MOLEC"]),
        "FIT_MOLEC": ",".join(str(int(v)) for v in mol["FIT_MOLEC"]),
        "REL_COL": ",".join(repr(float(v)) for v in mol["REL_COL"]),
        "WAVE_INCLUDE": unpairs(zip(map(float, inc["LOWER_LIMIT"]), map(float, inc["UPPER_LIMIT"]))),
        "PIXEL_EXCLUDE": unpairs([(int(a), int(b)) for a, b in Table.read(pix).iterrows()], str)
                         if pix.exists() else "NULL",
    }


def vac_to_air(lam_um):
    """IAU standard (Morton 2000) vacuum -> air wavelength, microns in and out."""
    s2 = (1 / lam_um) ** 2
    return lam_um / (1 + 8.34254e-5 + 2.406147e-2 / (130 - s2) + 1.5998e-4 / (38.9 - s2))


def table_or_none(hdus, name):
    return Table.read(hdus[name]) if name in hdus else None


def recorded_source(product):
    """The input spectrum a MolecFast output records it was made from; None if it has no record."""
    with fits.open(product) as hdus:
        if "MOLECFAST_PARAMETERS" not in hdus:
            return None
        for row in hdus["MOLECFAST_PARAMETERS"].data:
            if row["recipe"].strip() == "molecfit_correct" and row["parameter"].strip() == "SOF SCIENCE":
                return row["value"].strip()
    return None


# ---------------------------------------------------------------- one spectrum

class Job:
    def __init__(self, path):
        self.path = Path(path).resolve()
        with fits.open(self.path) as hdus:
            self.header = hdus[0].header.copy()
            self.arm = mf.xshooter_arm(self.header, self.path.name)
            data = hdus[1].data
            self.wave = np.asarray(data["WAVE"][0], float)
            self.flux = np.asarray(data["FLUX"][0], float)
            self.qual = np.asarray(data["QUAL"][0])
        self.object = str(self.header.get("OBJECT", ""))
        self.scale = np.nanmedian(self.flux)
        # what MolecFast runs with when nothing is changed: .rc defaults, arm tables, slit from the header
        self.base = {r: defaults(r) for r in RECIPES}
        self.base["molecfit_model"].update(arm_tables(self.arm))
        self.base["molecfit_model"]["SLIT_WIDTH_VALUE"] = self.header[mf.SLIT_KEYWORDS[self.arm]].split("x")[0]
        self.values = copy.deepcopy(self.base)
        self.standard = None
        self.status, self.seconds, self.error, self.future, self.started = "ready", None, None, None, None
        self.step = None  # molecfit step running, set from the worker thread
        self.run_dir = None  # output folder of the latest run (the field can change while it runs)
        self.result = None
        self.output = None
        self.fitted_on = None  # standard the shown result's model was fitted on

    def get(self, name):
        return self.values[recipe_of(name)][name]

    def set(self, name, value):
        self.values[recipe_of(name)][name] = value

    def run_params(self):
        """Only what differs from the .rc defaults goes on the command line."""
        rc = {r: defaults(r) for r in RECIPES}
        return {r: {k: v for k, v in self.values[r].items() if v != rc[r].get(k) and k not in MANAGED}
                for r in RECIPES}

    def micron(self):
        return float(self.get("WLG_TO_MICRON"))

    def load_result(self, path):
        with fits.open(path) as hdus:
            self.result = {name: table_or_none(hdus, name) for name in
                           ("TELLURIC_DATA", "BEST_FIT_MODEL", "BEST_FIT_PARAMETERS", "MOLECFAST_PARAMETERS")}
            self.result["corrected"] = np.asarray(hdus["SPECTRUM"].data["FLUX"][0], float)
            self.fitted_on = hdus[0].header.get("MOLECFAST STANDARD")
        self.output = Path(path)


# ---------------------------------------------------------------- plot

class RegionViewBox(pg.ViewBox):
    """Left-drag draws a new region when a region mode is active; otherwise pans as usual."""

    def __init__(self, window):
        super().__init__()
        self.window, self.rubber = window, None

    def mouseDragEvent(self, ev, axis = None):
        kind = self.window.draw_mode()
        if kind is None or ev.button() != Qt.MouseButton.LeftButton:
            return super().mouseDragEvent(ev, axis)
        ev.accept()
        x0 = self.mapSceneToView(ev.buttonDownScenePos()).x()
        x1 = self.mapSceneToView(ev.scenePos()).x()
        if self.rubber is None:
            self.rubber = pg.LinearRegionItem(brush = pg.mkBrush(*REGION_COLOURS[kind]), movable = False)
            self.addItem(self.rubber)
        self.rubber.setRegion(sorted((x0, x1)))
        if ev.isFinish():
            self.removeItem(self.rubber)
            self.rubber = None
            if abs(x1 - x0) > 0:
                self.window.add_region(kind, sorted((x0, x1)))


class Plots(pg.GraphicsLayoutWidget):
    def __init__(self, window):
        super().__init__()
        self.setBackground("w")
        self.flux = self.addPlot(row = 0, col = 0, viewBox = RegionViewBox(window))
        self.resid = self.addPlot(row = 1, col = 0)
        self.trans = self.addPlot(row = 2, col = 0)
        for plot, label in ((self.flux, "flux / median"), (self.resid, "residual"), (self.trans, "transmission")):
            plot.setLabel("left", label)
            plot.showGrid(x = True, y = True, alpha = 0.15)
            plot.addLegend(offset = (-10, 10), labelTextSize = "9pt", labelTextColor = "#222",
                           brush = pg.mkBrush(255, 255, 255, 210), pen = pg.mkPen("#bbb"))
            plot.getAxis("bottom").enableAutoSIPrefix(False)
            plot.getAxis("left").enableAutoSIPrefix(False)
        self.trans.setLabel("bottom", "wavelength (nm)")
        self.resid.setXLink(self.flux)
        self.trans.setXLink(self.flux)
        self.ci.layout.setRowStretchFactor(0, 5)
        self.ci.layout.setRowStretchFactor(1, 1)
        self.ci.layout.setRowStretchFactor(2, 2)


# ---------------------------------------------------------------- main window

class Window(QtWidgets.QMainWindow):
    def __init__(self, files = (), out_dir = None):
        super().__init__()
        self.setWindowTitle("MolecFast")
        self.jobs, self.job, self.updating = [], None, False
        self.pool, self.pool_jobs = None, 0
        self.region_items, self.atlas = [], None
        self.out_dir = Path(out_dir or Path.cwd() / "molecfast_output")

        self.plots = Plots(self)
        self.setCentralWidget(self.plots)
        self.build_toolbar()
        self.build_files()
        self.build_params()
        self.build_log()
        self.status_label = QtWidgets.QLabel()
        self.statusBar().addPermanentWidget(self.status_label)
        self.progress = QtWidgets.QProgressBar(maximum = 1000, minimumWidth = 320, visible = False)
        self.statusBar().addPermanentWidget(self.progress)
        self.batch, self.durations = [], {}  # durations: last run time per arm, for the estimate

        self.timer = QtCore.QTimer(self, interval = 1000, timeout = self.poll)
        self.timer.start()
        self.add_files(files)
        self.resize(1600, 950)

    # ---- layout

    def build_toolbar(self):
        bar = self.addToolBar("Run")
        bar.setMovable(False)
        bar.addAction("Add spectra…", self.ask_files)
        bar.addAction("Remove", self.remove_selected)
        bar.addSeparator()
        bar.addWidget(QtWidgets.QLabel(" Output: "))
        self.out_edit = QtWidgets.QLineEdit(str(self.out_dir))
        self.out_edit.setMinimumWidth(260)
        self.out_edit.editingFinished.connect(lambda: setattr(self, "out_dir", Path(self.out_edit.text())))
        bar.addWidget(self.out_edit)
        bar.addAction("…", self.ask_out_dir)
        bar.addSeparator()
        bar.addWidget(QtWidgets.QLabel(" LBLRTM: "))
        self.lblrtm = QtWidgets.QComboBox()
        self.lblrtm.addItems(["FasterLBLRTM", "ESO stock"])
        self.lblrtm.setToolTip("FasterLBLRTM matches stock LBLRTM to ~1e-8 in transmission and is 4-5x faster.\n"
                               "Stock is there to cross-check results.")
        bar.addWidget(self.lblrtm)
        bar.addWidget(QtWidgets.QLabel(" Parallel: "))
        self.jobs_spin = QtWidgets.QSpinBox(minimum = 0, maximum = 64, specialValueText = "auto")
        self.jobs_spin.setToolTip("Spectra run at once. Auto picks from CPUs, free memory and free disk space.")
        bar.addWidget(self.jobs_spin)
        bar.addSeparator()
        bar.addAction("Run selected", lambda: self.run(self.selected_jobs()))
        bar.addAction("Run all", lambda: self.run(self.jobs))
        bar.addAction("Cancel queued", self.cancel)
        bar.addAction("Export plot…", self.export_plot)
        bar.addSeparator()
        bar.addWidget(QtWidgets.QLabel(" Drag on plot adds: "))
        self.mode = QtWidgets.QComboBox()
        self.mode.addItems(["nothing (pan/zoom)", "include region", "exclude region", "pixel exclusion"])
        self.mode.setToolTip("Left-drag on the spectrum to add a region of this kind.\n"
                             "Drag a region's body or edges to change it; right-click it to delete it.")
        bar.addWidget(self.mode)

    def build_files(self):
        self.files = QtWidgets.QTableWidget(0, 6)
        self.files.setHorizontalHeaderLabels(["Spectrum", "Object", "Arm", "Standard", "Status", "Time"])
        self.files.verticalHeader().hide()
        self.files.setMinimumHeight(170)
        self.files.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.files.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.files.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.files.itemSelectionChanged.connect(self.select_job)
        self.files.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.files.customContextMenuRequested.connect(self.files_menu)
        self.files_dock = QtWidgets.QDockWidget("Spectra (right-click: standard star, failure log)", self)
        self.files_dock.setWidget(self.files)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, self.files_dock)

    def build_params(self):
        tabs = QtWidgets.QTabWidget()
        tabs.addTab(self.build_setup_tab(), "Fit setup")
        tabs.addTab(self.build_all_tab(), "All parameters")
        tabs.addTab(self.build_results_tab(), "Results")
        tabs.addTab(self.build_display_tab(), "Display")

        buttons = QtWidgets.QGridLayout()
        for i, (label, slot, tip) in enumerate([
            ("Reset to defaults", self.reset_params, "MolecFast defaults and the ESO tables for this arm."),
            ("Start from best fit", self.from_best_fit,
             "Use the last fit's resolution, molecular columns and wavelength shift as starting values."),
            ("Parameters of last run", self.from_last_run, "Exactly the parameters the last output was made with."),
            ("Copy to…", self.copy_menu, "Copy these parameters to other spectra."),
            ("Save…", self.save_params, "Save these parameters to a JSON file (e.g. to share or reuse)."),
            ("Load…", self.load_params, "Load parameters from a JSON file."),
        ]):
            button = QtWidgets.QPushButton(label)
            button.setToolTip(tip)
            button.clicked.connect(slot)
            buttons.addWidget(button, i // 3, i % 3)
        box = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(box)
        layout.addWidget(tabs)
        layout.addLayout(buttons)
        dock = QtWidgets.QDockWidget("Parameters", self)
        dock.setWidget(box)
        dock.setMinimumWidth(470)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

    def build_setup_tab(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)

        layout.addWidget(QtWidgets.QLabel("<b>Molecules</b>"))
        self.molecules = QtWidgets.QTableWidget(0, 5)
        self.molecules.setHorizontalHeaderLabels(["Molecule", "Include", "Fit", "Rel. column", "Show"])
        self.molecules.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.molecules.verticalHeader().hide()
        self.molecules.itemChanged.connect(self.molecule_edited)
        self.molecules.setToolTip("Include: molecule is in the model. Fit: its column is fitted.\n"
                                  "Rel. column: starting column relative to the atmospheric profile.\n"
                                  "Show: plot its absorption (ESO molecule atlas, smoothed to the spectrum's resolution).")
        layout.addWidget(self.molecules, 3)

        layout.addWidget(QtWidgets.QLabel("<b>Regions</b> (wavelengths in nm; pixels are 1-based)"))
        self.regions = QtWidgets.QTableWidget(0, 3)
        self.regions.setHorizontalHeaderLabels(["Kind", "From", "To"])
        self.regions.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.regions.verticalHeader().hide()
        self.regions.itemChanged.connect(self.region_edited)
        self.regions.itemSelectionChanged.connect(self.region_selected)
        layout.addWidget(self.regions, 2)
        row = QtWidgets.QHBoxLayout()
        for label, slot in (("Delete region", self.delete_selected_regions),
                            ("Suggest from atlas", self.suggest_regions)):
            button = QtWidgets.QPushButton(label)
            button.clicked.connect(slot)
            row.addWidget(button)
        layout.addLayout(row)

        self.setting_widgets = {}
        form_box = QtWidgets.QWidget()
        form = QtWidgets.QFormLayout(form_box)
        for group, names in FIT_SETTINGS.items():
            form.addRow(QtWidgets.QLabel(f"<b>{group}</b>"))
            for name in names:
                if not any(name in eso_params(r) for r in RECIPES):
                    continue  # not in this molecfit version
                widget = self.param_widget(name)
                label = QtWidgets.QLabel(name)
                label.setToolTip(eso_params(recipe_of(name))[name][1])
                widget.setToolTip(label.toolTip())
                form.addRow(label, widget)
                self.setting_widgets[name] = (label, widget)
        scroll = QtWidgets.QScrollArea(widgetResizable = True)
        scroll.setWidget(form_box)
        layout.addWidget(scroll, 4)
        return page

    def param_widget(self, name):
        if is_bool(defaults(recipe_of(name))[name]):
            widget = QtWidgets.QCheckBox()
            widget.toggled.connect(lambda on: self.param_edited(name, "TRUE" if on else "FALSE"))
        else:
            widget = QtWidgets.QLineEdit()
            widget.editingFinished.connect(lambda: self.param_edited(name, widget.text().strip()))
        return widget

    def build_all_tab(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        self.filter = QtWidgets.QLineEdit(placeholderText = "Filter parameters (name or description)…")
        self.filter.textChanged.connect(self.filter_tree)
        layout.addWidget(self.filter)
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["Parameter", "Value"])
        self.tree.itemChanged.connect(self.tree_edited)
        self.tree.currentItemChanged.connect(self.tree_current)
        self.tree_items = {}
        for recipe in RECIPES:
            top = QtWidgets.QTreeWidgetItem([recipe])
            self.tree.addTopLevelItem(top)
            for name, (_, doc) in sorted(eso_params(recipe).items()):
                item = QtWidgets.QTreeWidgetItem([name, ""])
                item.setToolTip(0, doc)
                item.setData(0, Qt.ItemDataRole.UserRole, (recipe, name))
                if name not in MANAGED:
                    item.setFlags(item.flags() | Qt.ItemFlag.ItemIsEditable)
                top.addChild(item)
                self.tree_items[recipe, name] = item
            top.setExpanded(recipe == "molecfit_model")
        self.tree.header().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        layout.addWidget(self.tree, 3)
        self.doc = QtWidgets.QTextBrowser()
        self.doc.setMaximumHeight(140)
        layout.addWidget(self.doc)
        reset = QtWidgets.QPushButton("Reset selected parameter")
        reset.clicked.connect(self.reset_current)
        layout.addWidget(reset)
        note = QtWidgets.QLabel("Bold = changed from default. Values are passed to esorex as written. "
                                "TELLURICCORR_PATH is set by the LBLRTM choice.")
        note.setWordWrap(True)
        layout.addWidget(note)
        return page

    def build_results_tab(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        self.summary = QtWidgets.QLabel("No result yet.")
        self.summary.setWordWrap(True)
        self.summary.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self.summary)
        self.bfp = QtWidgets.QTableWidget(0, 3)
        self.bfp.setHorizontalHeaderLabels(["Best-fit parameter", "Value", "± uncertainty"])
        self.bfp.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.bfp.verticalHeader().hide()
        self.bfp.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        layout.addWidget(self.bfp)
        row = QtWidgets.QHBoxLayout()
        for label, slot in (("Copy table", self.copy_bfp), ("Open output folder", self.open_output)):
            button = QtWidgets.QPushButton(label)
            button.clicked.connect(slot)
            row.addWidget(button)
        layout.addLayout(row)
        return page

    def build_display_tab(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        self.toggles = {}
        for key, label, on in [
            ("input", "Input spectrum", True),
            ("model", "Best-fit model (fitted spectrum and model)", True),
            ("continuum", "Fitted continuum (model / transmission)", False),
            ("corrected", "Telluric-corrected spectrum", True),
            ("residuals", "Residuals (fitted spectrum - model)", True),
            ("trans", "Transmission on the data wavelengths (includes wavelength correction)", True),
            ("mtrans_mlambda", "Transmission on the model wavelengths (no wavelength correction)", False),
            ("default_regions", "ESO default include regions (yellow)", False),
            ("bad", "Mark bad pixels (QUAL != 0)", False),
            ("wca", "Molecule atlas curves include continuum absorption", False),
        ]:
            box = QtWidgets.QCheckBox(label, checked = on)
            box.toggled.connect(self.replot)
            layout.addWidget(box)
            self.toggles[key] = box
        layout.addWidget(QtWidgets.QLabel("<b>Display normalisation</b> (display only, never changes the fit)"))
        row = QtWidgets.QHBoxLayout()
        self.norm = QtWidgets.QCheckBox("Divide by a Chebyshev continuum of degree")
        self.norm.toggled.connect(self.replot)
        self.norm_degree = QtWidgets.QSpinBox(minimum = 0, maximum = 30, value = 5)
        self.norm_degree.valueChanged.connect(self.replot)
        row.addWidget(self.norm)
        row.addWidget(self.norm_degree)
        layout.addLayout(row)
        self.resid_full = QtWidgets.QCheckBox("Full residual range (default: 1st-99th percentile, clipping noted)")
        self.resid_full.toggled.connect(self.replot)
        layout.addWidget(self.resid_full)
        row = QtWidgets.QHBoxLayout()
        self.mask = QtWidgets.QCheckBox("Hide corrected flux where transmission <", checked = True)
        self.mask.setToolTip("Display only: dividing by a near-zero transmission gives huge spikes. "
                             "The saved product keeps every pixel.")
        self.mask.toggled.connect(self.replot)
        self.mask_below = QtWidgets.QDoubleSpinBox(minimum = 0, maximum = 0.9, value = 0.1, singleStep = 0.05)
        self.mask_below.valueChanged.connect(self.replot)
        row.addWidget(self.mask)
        row.addWidget(self.mask_below)
        layout.addLayout(row)
        layout.addStretch()
        return page

    def build_log(self):
        self.log = QtWidgets.QPlainTextEdit(readOnly = True)
        self.log.setMaximumBlockCount(5000)
        dock = QtWidgets.QDockWidget("Log", self)
        dock.setWidget(self.log)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)
        self.splitDockWidget(self.files_dock, dock, Qt.Orientation.Horizontal)
        self.resizeDocks([self.files_dock, dock], [620, 500], Qt.Orientation.Horizontal)
        self.resizeDocks([self.files_dock], [260], Qt.Orientation.Vertical)
        self.say(f"{mf.cpus()} CPUs; ESO install {mf.ESO}; calibration {mf.CALIB.name}")

    def say(self, text):
        self.log.appendPlainText(time.strftime("%H:%M:%S  ") + text)

    # ---- files

    def ask_files(self):
        names, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "Add spectra", "", "FITS (*.fits *.fit *.fits.gz)")
        self.add_files(names)

    def ask_out_dir(self):
        name = QtWidgets.QFileDialog.getExistingDirectory(self, "Output folder", str(self.out_dir))
        if name:
            self.out_dir = Path(name)
            self.out_edit.setText(name)

    def add_files(self, names):
        for name in names:
            if any(job.path == Path(name).resolve() for job in self.jobs):
                continue
            try:
                job = Job(name)
            except Exception as error:
                self.say(f"skipped {Path(name).name}: {error}")
                continue
            existing = mf.output_path(job.path, self.out_dir)
            if existing.exists():
                source = recorded_source(existing)
                if source in (None, str(job.path)):
                    job.load_result(existing)
                    job.status = "done (earlier)" if source else "done (earlier, source not recorded)"
                else:
                    self.say(f"{existing.name} in the output folder was made from {source}, "
                             f"not {job.path}: not shown, and a run here needs confirmation to replace it")
            self.jobs.append(job)
            self.files.insertRow(self.files.rowCount())
            self.update_row(job)
        if self.jobs and not self.files.selectedItems():
            self.files.selectRow(0)

    def update_row(self, job):
        row = self.jobs.index(job)
        seconds = f"{job.seconds:.0f} s" if job.seconds else (
            f"{time.time() - job.started:.0f} s…" if job.status == "running" else "")
        for col, text in enumerate([job.path.name, job.object, job.arm,
                                    job.standard.name if job.standard else (job.fitted_on or ""),
                                    f"running: {STEPS.get(job.step, 'starting')}" if job.status == "running"
                                    else job.status, seconds]):
            item = self.files.item(row, col)
            if item is None:
                self.files.setItem(row, col, QtWidgets.QTableWidgetItem(text))
            elif item.text() != text:
                item.setText(text)
        tip = str(job.error) if job.error else str(job.path)
        self.files.item(row, 0).setToolTip(tip)
        self.files.item(row, 4).setToolTip(tip)

    def selected_jobs(self):
        return [self.jobs[i] for i in sorted({index.row() for index in self.files.selectedIndexes()})]

    def remove_selected(self):
        for job in self.selected_jobs():
            if job.status in ("running", "queued"):
                self.say(f"{job.path.name} is {job.status}; not removed")
                continue
            row = self.jobs.index(job)
            self.jobs.pop(row)
            self.files.removeRow(row)

    def files_menu(self, pos):
        menu = QtWidgets.QMenu(self)
        menu.addAction("Fit the telluric model on a standard star…", self.ask_standard)
        menu.addAction("Fit the telluric model on the spectrum itself", lambda: self.set_standard(None))
        menu.addSeparator()
        menu.addAction("Show failure log", self.show_failure)
        menu.exec(self.files.viewport().mapToGlobal(pos))

    def ask_standard(self):
        name, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Telluric standard star (same arm)", "",
                                                        "FITS (*.fits *.fit *.fits.gz)")
        if name:
            self.set_standard(Path(name))

    def set_standard(self, standard):
        for job in self.selected_jobs():
            if standard is not None:
                arm = mf.xshooter_arm(fits.getheader(standard), standard.name)
                if arm != job.arm:
                    self.say(f"{standard.name} is {arm}, {job.path.name} is {job.arm}: not set")
                    continue
            job.standard = standard
            self.update_row(job)

    def show_failure(self):
        for job in self.selected_jobs():
            log = (job.run_dir or self.out_dir) / f"{job.path.stem}.failed.log"
            if log.exists():
                view = QtWidgets.QPlainTextEdit(log.read_text(), readOnly = True)
                view.setWindowTitle(log.name)
                view.resize(1000, 600)
                view.show()
                self._failure_view = view  # keep it alive

    def select_job(self):
        jobs = self.selected_jobs()
        self.job = jobs[0] if jobs else None
        self.atlas = None
        self.refresh_params()
        self.refresh_results()
        self.replot(autorange = True)

    # ---- running

    def run(self, jobs):
        jobs = [job for job in jobs if job.status not in ("running", "queued")]
        if not jobs:
            return
        self.out_dir = out_dir = Path(self.out_edit.text()).resolve()
        # same output file twice (same file name, or already queued/running there): refuse the batch
        taken = {mf.output_path(j.path, j.run_dir): j for j in self.jobs if j.status in ("running", "queued")}
        clashes = []
        for job in jobs:
            out = mf.output_path(job.path, out_dir)
            if out in taken:
                clashes.append(f"{out.name}:\n  {taken[out].path}\n  {job.path}")
            taken[out] = job
        if clashes:
            QtWidgets.QMessageBox.warning(self, "Same output file", "These would write the same output file; "
                                          "run them into different output folders:\n\n" + "\n".join(clashes))
            return
        existing = [mf.output_path(j.path, out_dir).name for j in jobs if mf.output_path(j.path, out_dir).exists()]
        if existing and QtWidgets.QMessageBox.question(
                self, "Replace results?", f"{len(existing)} output file(s) in {out_dir} already exist and will be "
                "replaced:\n\n" + "\n".join(existing[:15]) + ("\n…" if len(existing) > 15 else "")
        ) != QtWidgets.QMessageBox.StandardButton.Yes:
            return
        n = self.jobs_spin.value() or mf.default_jobs(len(jobs), out_dir)
        if self.pool is None or self.pool_jobs != n:
            if self.pool is not None:
                self.pool.shutdown(wait = False)
            self.pool, self.pool_jobs = ThreadPoolExecutor(n), n
        prefix = None if self.lblrtm.currentIndex() == 0 else mf.ESO
        threads = mf.lblrtm_threads()
        self.say(f"running {len(jobs)} spectra, {n} at a time, {threads} LBLRTM threads each, "
                 f"{self.lblrtm.currentText()}, output {self.out_dir}")
        self.batch = [job for job in self.batch if job.status in ("running", "queued")] + jobs
        for job in jobs:
            job.status, job.error, job.seconds, job.step, job.run_dir = "queued", None, None, None, out_dir
            job.future = self.pool.submit(self.run_one, job, out_dir, prefix, threads, job.run_params(),
                                          job.standard, mf.output_path(job.path, out_dir).name in existing)
            self.update_row(job)

    def run_one(self, job, out_dir, prefix, threads, params, standard, overwrite):
        job.status, job.started = "running", time.time()
        return mf.run_molecfit(job.path, out_dir, prefix, threads = threads, params = params, standard = standard,
                               progress = lambda step: setattr(job, "step", step), overwrite = overwrite)

    def cancel(self):
        for job in self.jobs:
            if job.status == "queued" and job.future.cancel():
                job.status = "cancelled"
                self.update_row(job)

    def poll(self):
        busy = 0
        for job in self.jobs:
            if job.status in ("running", "queued"):
                busy += 1
                if job.future.done():
                    job.seconds = time.time() - (job.started or time.time())
                    try:
                        job.load_result(job.future.result())
                        job.status = "done"
                        self.durations[job.arm] = job.seconds
                        self.say(f"{job.path.name}: done in {job.seconds:.0f} s -> {job.output}")
                    except Exception as error:
                        job.status, job.error = "failed", error
                        self.say(f"{job.path.name}: FAILED: {error} (right-click > Show failure log)")
                    if job is self.job:
                        self.refresh_results()
                        self.replot()
                self.update_row(job)
        self.show_progress()
        self.status_label.setText(f"{busy} queued/running · {mf.cpus()} CPUs · "
                                  f"{mf.lblrtm_threads()} LBLRTM threads per run")

    def fraction(self, job):
        """Estimated share of job done: time against the last run of its arm, else by molecfit step."""
        if job.status in ("done", "failed", "cancelled"):
            return 1.0
        if job.status != "running":
            return 0.0
        expected = self.durations.get(job.arm)
        if expected:
            return min(0.99, (time.time() - job.started) / expected)
        return list(STEPS).index(job.step) / len(STEPS) if job.step in STEPS else 0.0

    def show_progress(self):
        if not self.batch:
            return
        done = sum(job.status in ("done", "failed", "cancelled") for job in self.batch)
        share = sum(self.fraction(job) for job in self.batch)
        self.progress.setVisible(True)
        self.progress.setValue(round(1000 * share / len(self.batch)))
        text = f"{done}/{len(self.batch)} spectra"
        left = [(1 - self.fraction(job)) * self.durations[job.arm] for job in self.batch
                if job.status in ("running", "queued") and job.arm in self.durations]
        busy = sum(job.status in ("running", "queued") for job in self.batch)
        if busy and len(left) == busy:
            # shortcut: assumes the queued work spreads evenly over the parallel slots
            text += f" · ~{sum(left) / max(1, self.pool_jobs):.0f} s left"
        elif busy:
            text += " · estimate after the first run of each arm"
        self.progress.setFormat(text)

    # ---- parameters

    def refresh_params(self):
        self.updating = True
        job = self.job
        for name, (label, widget) in self.setting_widgets.items():
            value = job.get(name) if job else ""
            if isinstance(widget, QtWidgets.QCheckBox):
                widget.setChecked(value.upper() == "TRUE")
            else:
                widget.setText(value)
            changed = job is not None and value != job.base[recipe_of(name)][name]
            font = label.font()
            font.setBold(changed)
            label.setFont(font)
            widget.setEnabled(job is not None)
        for (recipe, name), item in self.tree_items.items():
            value = job.values[recipe][name] if job else ""
            item.setText(1, value)
            font = item.font(0)
            font.setBold(job is not None and value != job.base[recipe][name])
            item.setFont(0, font)
            item.setFont(1, font)
        self.refresh_molecules()
        self.refresh_regions_table()
        self.updating = False

    def param_edited(self, name, value):
        if self.updating or self.job is None or self.job.get(name) == value:
            return
        self.job.set(name, value)
        self.after_param_change(name)

    def tree_edited(self, item, column):
        data = item.data(0, Qt.ItemDataRole.UserRole)
        if self.updating or column != 1 or not data or self.job is None:
            return
        recipe, name = data
        if self.job.values[recipe][name] != item.text(1).strip():
            self.job.values[recipe][name] = item.text(1).strip()
            self.after_param_change(name)

    def after_param_change(self, name):
        self.refresh_params()
        if name in REGION_PARAMS.values() or name in ("LIST_MOLEC", "REL_COL", "WLG_TO_MICRON"):
            self.replot()

    def tree_current(self, item, _):
        data = item.data(0, Qt.ItemDataRole.UserRole) if item else None
        if data and self.job:
            recipe, name = data
            self.doc.setHtml(f"<b>{name}</b> ({recipe})<br>{eso_params(recipe)[name][1]}<br>"
                             f"<i>default:</i> {self.job.base[recipe][name]}")

    def filter_tree(self, text):
        text = text.lower()
        for (recipe, name), item in self.tree_items.items():
            item.setHidden(bool(text) and text not in name.lower() and text not in item.toolTip(0).lower())

    def reset_current(self):
        item = self.tree.currentItem()
        data = item.data(0, Qt.ItemDataRole.UserRole) if item else None
        if data and self.job:
            recipe, name = data
            self.job.values[recipe][name] = self.job.base[recipe][name]
            self.after_param_change(name)

    def reset_params(self):
        if self.job:
            self.job.values = copy.deepcopy(self.job.base)
            self.refresh_params()
            self.replot()

    def from_best_fit(self):
        job = self.job
        bfp = job.result and job.result["BEST_FIT_PARAMETERS"]
        if bfp is None:
            return self.say("no best fit for this spectrum yet")
        fit = {str(row["parameter"]).strip(): float(row["value"]) for row in bfp if row["parameter"]}
        for key, name in (("boxfwhm", "RES_BOX"), ("gaussfwhm", "RES_GAUSS"), ("lorentzfwhm", "RES_LORENTZ")):
            if key in fit:
                job.set(name, repr(fit[key]))
        molecules = job.get("LIST_MOLEC").split(",")
        cols = job.get("REL_COL").split(",")
        for i, molecule in enumerate(molecules):
            if f"rel_mol_col_{molecule}" in fit:
                cols[i] = repr(fit[f"rel_mol_col_{molecule}"])
        job.set("REL_COL", ",".join(cols))
        wlc = [v for k, v in fit.items() if k.startswith("chip ") and k.endswith("coef 0")]
        if wlc:  # Reflex uses the mean constant term over chips
            job.set("WLC_CONST", repr(float(np.mean(wlc))))
        self.say(f"{job.path.name}: starting values set from the best fit")
        self.refresh_params()

    def from_last_run(self):
        job = self.job
        used = job.result and job.result["MOLECFAST_PARAMETERS"]
        if used is None:
            return self.say("no MolecFast output with a parameter record for this spectrum")
        self.apply_values(job, [(str(row[c]).strip() for c in ("recipe", "parameter", "value")) for row in used])
        self.say(f"{job.path.name}: parameters set to those of {job.output.name}")

    def apply_values(self, job, rows):
        """Set (recipe, parameter, value) rows this recipe version knows; MolecFast-managed ones are skipped."""
        for recipe, name, value in rows:
            if recipe in job.values and name in job.values[recipe] and name not in MANAGED:
                job.values[recipe][name] = value
        self.refresh_params()
        self.replot()

    def copy_menu(self):
        if not self.job:
            return
        menu = QtWidgets.QMenu(self)
        menu.addAction("All spectra of the same arm", lambda: self.copy_to(lambda j: j.arm == self.job.arm))
        menu.addAction("Same object and arm",
                       lambda: self.copy_to(lambda j: j.arm == self.job.arm and j.object == self.job.object))
        menu.addAction("Selected spectra", lambda: self.copy_to(lambda j: j in self.selected_jobs()))
        menu.exec(QtGui.QCursor.pos())

    def copy_to(self, which):
        targets = [j for j in self.jobs if j is not self.job and which(j)]
        for job in targets:
            if job.arm != self.job.arm:
                continue  # molecules and ranges are arm specific
            job.values = copy.deepcopy(self.job.values)
            job.values["molecfit_model"]["SLIT_WIDTH_VALUE"] = job.base["molecfit_model"]["SLIT_WIDTH_VALUE"]
        self.say(f"parameters of {self.job.path.name} copied to {len(targets)} spectra (slit widths kept per file)")

    def save_params(self):
        if not self.job:
            return
        name, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save parameters", f"{self.job.path.stem}_params.json",
                                                        "JSON (*.json)")
        if name:
            Path(name).write_text(json.dumps({"arm": self.job.arm, "parameters": self.job.values}, indent = 1))
            self.say(f"saved {name}")

    def load_params(self):
        if not self.job:
            return
        name, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Load parameters", "", "JSON (*.json)")
        if not name:
            return
        saved = json.loads(Path(name).read_text())
        if saved.get("arm") != self.job.arm:
            self.say(f"{Path(name).name} is for {saved.get('arm')}, this spectrum is {self.job.arm}; loaded anyway")
        self.apply_values(self.job, [(recipe, key, value) for recipe, values in saved["parameters"].items()
                                     for key, value in values.items()])

    # ---- molecules

    def atlas_molecules(self):
        with fits.open(ATLAS, memmap = True) as hdus:
            names = [c.name for c in hdus[1].columns]
        return [n for n in names if n != "mlambda" and "_" not in n and n != "rayl"]

    def refresh_molecules(self):
        table = self.molecules
        table.setRowCount(0)
        if not self.job:
            return
        listed = self.job.get("LIST_MOLEC").split(",") if self.job.get("LIST_MOLEC") != "NULL" else []
        fit = dict(zip(listed, self.job.get("FIT_MOLEC").split(",")))
        col = dict(zip(listed, self.job.get("REL_COL").split(",")))
        if not hasattr(self, "_atlas_names"):
            self._atlas_names = self.atlas_molecules()
        shown = getattr(self, "_shown_molecules", set())
        for molecule in listed + [m for m in self._atlas_names if m not in listed]:
            row = table.rowCount()
            table.insertRow(row)
            name = QtWidgets.QTableWidgetItem(molecule)
            name.setFlags(Qt.ItemFlag.ItemIsEnabled)
            table.setItem(row, 0, name)
            for c, on in ((1, molecule in listed), (2, fit.get(molecule) == "1"), (4, molecule in shown)):
                item = QtWidgets.QTableWidgetItem()
                item.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
                table.setItem(row, c, item)
            table.setItem(row, 3, QtWidgets.QTableWidgetItem(col.get(molecule, "1.0")))

    def molecule_edited(self, item):
        if self.updating or not self.job:
            return
        listed, fit, cols, shown = [], [], [], set()
        for row in range(self.molecules.rowCount()):
            molecule = self.molecules.item(row, 0).text()
            if self.molecules.item(row, 4) and self.molecules.item(row, 4).checkState() == Qt.CheckState.Checked:
                shown.add(molecule)
            if self.molecules.item(row, 1) and self.molecules.item(row, 1).checkState() == Qt.CheckState.Checked:
                listed.append(molecule)
                fit.append("1" if self.molecules.item(row, 2).checkState() == Qt.CheckState.Checked else "0")
                cols.append(self.molecules.item(row, 3).text().strip() or "1.0")
        self._shown_molecules = shown
        for name, value in (("LIST_MOLEC", listed), ("FIT_MOLEC", fit), ("REL_COL", cols)):
            self.job.set(name, ",".join(value) or "NULL")
        self.updating = True
        for (recipe, name), tree_item in self.tree_items.items():
            if name in ("LIST_MOLEC", "FIT_MOLEC", "REL_COL"):
                tree_item.setText(1, self.job.values[recipe][name])
        self.updating = False
        if item.column() == 4 or item.column() == 3:
            self.replot()

    def atlas_curve(self, molecule):
        """Molecule transmission from the ESO atlas, smoothed to the spectrum's resolving power,
        on the spectrum's wavelengths, raised to the relative column."""
        if self.atlas is None:
            with fits.open(ATLAS, memmap = True) as hdus:
                lam = self.to_data_frame(np.asarray(hdus[1].data["mlambda"][0])) / self.job.micron()
                keep = (lam > self.job.wave.min()) & (lam < self.job.wave.max())
                self.atlas = {"lam": lam[keep], "keep": keep, "cols": {}}
        wca = self.toggles["wca"].isChecked()
        key = (molecule, wca)
        if key not in self.atlas["cols"]:
            with fits.open(ATLAS, memmap = True) as hdus:
                column = f"{molecule}_wca" if wca and f"{molecule}_wca" in hdus[1].columns.names else molecule
                trans = np.asarray(hdus[1].data[column][0])[self.atlas["keep"]]
            lam = self.atlas["lam"]
            power = float(self.job.header.get("SPEC_RES", 5000))
            sigma = np.median(lam) / power / 2.355 / np.median(np.diff(lam))
            half = int(4 * sigma) + 1
            kernel = np.exp(-0.5 * (np.arange(-half, half + 1) / max(sigma, 1e-3)) ** 2)
            smooth = np.convolve(trans, kernel / kernel.sum(), mode = "same")
            self.atlas["cols"][key] = np.interp(self.job.wave, lam, smooth)
        listed = self.job.get("LIST_MOLEC").split(",")
        cols = self.job.get("REL_COL").split(",")
        rel = float(cols[listed.index(molecule)]) if molecule in listed else 1.0
        return np.clip(self.atlas["cols"][key], 0, 1) ** rel

    # ---- regions

    def draw_mode(self):
        return [None, "include", "exclude", "pixel"][self.mode.currentIndex()]

    def region_list(self, kind):
        """[(from, to)] in nm for wavelength regions, in 1-based pixels for pixel exclusions."""
        job = self.job
        if kind == "pixel":
            return pairs(job.get("PIXEL_EXCLUDE"), int)
        return [(a / job.micron(), b / job.micron()) for a, b in pairs(job.get(REGION_PARAMS[kind]))]

    def set_region_list(self, kind, ranges):
        job = self.job
        if kind == "pixel":
            value = unpairs([(int(round(a)), int(round(b))) for a, b in ranges], str)
        else:
            value = unpairs([(round(a * job.micron(), 9), round(b * job.micron(), 9)) for a, b in ranges])
        job.set(REGION_PARAMS[kind], value)
        self.refresh_params()
        self.replot()

    def pixel_to_nm(self, a, b):
        n = len(self.job.wave)
        return self.job.wave[min(max(a, 1), n) - 1], self.job.wave[min(max(b, 1), n) - 1]

    def nm_to_pixel(self, x):
        return int(np.searchsorted(self.job.wave, x)) + 1

    def add_region(self, kind, span):
        if not self.job:
            return
        ranges = self.region_list(kind)
        if kind == "pixel":
            span = (self.nm_to_pixel(span[0]), self.nm_to_pixel(span[1]))
        self.set_region_list(kind, ranges + [tuple(span)])

    def region_moved(self, kind, index, item):
        a, b = item.getRegion()
        ranges = self.region_list(kind)
        ranges[index] = (self.nm_to_pixel(a), self.nm_to_pixel(b)) if kind == "pixel" else (a, b)
        self.set_region_list(kind, ranges)

    def region_menu(self, kind, index, ev):
        if ev.button() != Qt.MouseButton.RightButton:
            return
        ev.accept()
        menu = QtWidgets.QMenu(self)
        menu.addAction(f"Delete this {kind} region",
                       lambda: QtCore.QTimer.singleShot(0, lambda: self.delete_region(kind, index)))
        menu.exec(QtGui.QCursor.pos())

    def delete_region(self, kind, index):
        ranges = self.region_list(kind)
        ranges.pop(index)
        self.set_region_list(kind, ranges)

    def refresh_regions_table(self):
        table = self.regions
        table.setRowCount(0)
        if not self.job:
            return
        for kind in REGION_PARAMS:
            for i, (a, b) in enumerate(self.region_list(kind)):
                row = table.rowCount()
                table.insertRow(row)
                label = QtWidgets.QTableWidgetItem(kind)
                label.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable)
                label.setData(Qt.ItemDataRole.UserRole, (kind, i))
                label.setBackground(QtGui.QColor(*REGION_COLOURS[kind][:3], 60))
                table.setItem(row, 0, label)
                fmt = str if kind == "pixel" else (lambda v: f"{v:.4f}")
                table.setItem(row, 1, QtWidgets.QTableWidgetItem(fmt(a)))
                table.setItem(row, 2, QtWidgets.QTableWidgetItem(fmt(b)))

    def region_edited(self, item):
        if self.updating or not self.job or item.column() == 0:
            return
        kind, index = self.regions.item(item.row(), 0).data(Qt.ItemDataRole.UserRole)
        try:
            a, b = (float(self.regions.item(item.row(), c).text()) for c in (1, 2))
        except ValueError:
            return self.refresh_params()
        ranges = self.region_list(kind)
        ranges[index] = tuple(sorted((a, b)))
        self.set_region_list(kind, ranges)

    def region_selected(self):
        rows = {i.row() for i in self.regions.selectedIndexes()}
        if len(rows) == 1:
            kind, index = self.regions.item(rows.pop(), 0).data(Qt.ItemDataRole.UserRole)
            a, b = self.region_list(kind)[index]
            if kind == "pixel":
                a, b = self.pixel_to_nm(a, b)
            pad = max(b - a, 1.0)
            self.plots.flux.setXRange(a - pad, b + pad)

    def delete_selected_regions(self):
        doomed = {}
        for row in {i.row() for i in self.regions.selectedIndexes()}:
            kind, index = self.regions.item(row, 0).data(Qt.ItemDataRole.UserRole)
            doomed.setdefault(kind, set()).add(index)
        for kind, indices in doomed.items():
            self.set_region_list(kind, [r for i, r in enumerate(self.region_list(kind)) if i not in indices])

    def suggest_regions(self):
        """Reflex auto_molecule: include the atlas's strong-absorption ranges of the listed molecules
        that lie inside the spectrum (1% margin), padded by 5% of their span... merged where they overlap."""
        job = self.job
        if not job:
            return
        table = Table.read(next(mf.CALIB.glob("auto_molecules-XSHOOTER-*.fits")))
        listed = set(job.get("LIST_MOLEC").split(","))
        lo, hi = job.wave.min() * job.micron(), job.wave.max() * job.micron()
        margin = 0.01 * (hi - lo)
        ranges = sorted([float(a), float(b)] for m, (a, b) in zip(table["molecule"], table["wl_range"])
                        if m.strip() in listed and lo + margin < a and b < hi - margin)
        merged = []
        for a, b in ranges:
            if merged and a <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])
        if not merged:
            return self.say("the atlas has no strong ranges of the listed molecules in this spectrum")
        answer = QtWidgets.QMessageBox.question(
            self, "Suggest include regions",
            f"Replace the {len(self.region_list('include'))} include regions with {len(merged)} ranges "
            f"of strong {', '.join(sorted(listed))} absorption from the ESO atlas?")
        if answer == QtWidgets.QMessageBox.StandardButton.Yes:
            self.set_region_list("include", [(a / job.micron(), b / job.micron()) for a, b in merged])

    # ---- results

    def refresh_results(self):
        self.bfp.setRowCount(0)
        job = self.job
        if not job or not job.result:
            self.summary.setText("No result yet for this spectrum." if job else "")
            return
        bfp = job.result["BEST_FIT_PARAMETERS"]
        fit = {str(r["parameter"]).strip(): (float(r["value"]), float(r["uncertainty"])) for r in bfp if r["parameter"]}
        get = lambda k: fit.get(k, (float("nan"),))[0]
        header = fits.getheader(job.output)
        lblrtm, standard = header.get("MOLECFAST LBLRTM", "unknown"), header.get("MOLECFAST STANDARD")
        self.summary.setText(
            f"<b>{job.output.name}</b><br>"
            f"χ² {get('best_chi2'):.6g} (reduced {get('reduced_chi2'):.4g}), {get('iterations'):.0f} iterations, "
            f"{get('lblrtm_calls'):.0f} LBLRTM calls ({lblrtm}), status {get('status'):.0f}<br>"
            f"H₂O column {get('h2o_col_mm'):.4g} ± {fit.get('h2o_col_mm', (0, 0))[1]:.2g} mm"
            + (f"<br>model fitted on standard <b>{standard}</b>" if standard else ""))
        for row in bfp:
            if not row["parameter"]:
                continue
            r = self.bfp.rowCount()
            self.bfp.insertRow(r)
            value, error = float(row["value"]), float(row["uncertainty"])
            for c, text in enumerate([str(row["parameter"]).strip(), f"{value:.10g}",
                                      f"{error:.3g}" if error >= 0 else "fixed / n.a."]):
                self.bfp.setItem(r, c, QtWidgets.QTableWidgetItem(text))

    def copy_bfp(self):
        rows = ["\t".join(self.bfp.item(r, c).text() for c in range(3)) for r in range(self.bfp.rowCount())]
        QtWidgets.QApplication.clipboard().setText("parameter\tvalue\tuncertainty\n" + "\n".join(rows))

    def open_output(self):
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(self.out_dir)))

    # ---- plotting

    def pixel_wave(self, table):
        """molecfit's tables give vacuum (model-frame) wavelengths with one row per data pixel:
        plot them on the data's own wavelengths, the frame the fit regions are given in."""
        if len(table) == len(self.job.wave):
            return self.job.wave
        return self.to_data_frame(np.asarray(table["lambda"])) / self.job.micron()  # not one chip: convert

    def to_data_frame(self, lam_um):
        """Model-frame (vacuum, topocentric) microns -> the data's frame: the exact ratio from a result
        if there is one (covers air and any RV shift), else air from WAVELENGTH_FRAME."""
        data = self.job.result and self.job.result["TELLURIC_DATA"]
        if data is not None and len(data) == len(self.job.wave):
            return lam_um / np.median(np.asarray(data["lambda"]) / (self.job.wave * self.job.micron()))
        return vac_to_air(lam_um) if self.job.get("WAVELENGTH_FRAME").upper().startswith("AIR") else lam_um

    def scale_residuals(self, values):
        """1st-99th percentile y range, so single outliers do not flatten the rest; says when it clips."""
        if self.resid_full.isChecked() or values.size == 0:
            return
        low, high = np.percentile(values, [1, 99])
        pad = 0.25 * (high - low) or abs(high) or 1.0
        low, high = low - pad, high + pad
        clipped = int(((values < low) | (values > high)).sum())
        self.plots.resid.setYRange(low, high, padding = 0)
        if clipped:
            # in the axis label, not a plot title: a pyqtgraph title errors on interpreter exit
            self.plots.resid.setLabel("left", f"residual ({clipped} clipped)", color = "#a00")
            self.plots.resid.getAxis("left").setToolTip(
                f"{clipped} of {values.size} residuals are outside this 1st-99th percentile view. "
                "Display › Full residual range shows all.")

    def export_plot(self):
        stem = self.job.path.stem if self.job else "molecfast"
        name, kind = QtWidgets.QFileDialog.getSaveFileName(self, "Export plot", f"{stem}_plot.pdf",
                                                           "PDF, vector (*.pdf);;PNG (*.png)")
        if not name:
            return
        if not name.lower().endswith((".pdf", ".png")):
            name += ".png" if "png" in kind.lower() else ".pdf"
        if name.lower().endswith(".png"):
            ok = self.plots.grab().save(name)
        else:
            size = self.plots.size()
            writer = QtGui.QPdfWriter(name)
            writer.setPageSize(QtGui.QPageSize(QtCore.QSizeF(size.width(), size.height()), QtGui.QPageSize.Unit.Point))
            writer.setPageMargins(QtCore.QMarginsF(0, 0, 0, 0))
            writer.setResolution(72)  # 1 widget pixel = 1 pt
            painter = QtGui.QPainter(writer)
            self.plots.render(painter)
            ok = painter.end()
        self.say(f"plot saved to {name}" if ok else f"could not write {name}")

    def replot(self, *_, autorange = False):
        plots = self.plots
        plots.resid.setLabel("left", "residual")
        plots.resid.getAxis("left").setToolTip("")
        plots.resid.enableAutoRange(axis = "y")
        for plot in (plots.flux, plots.resid, plots.trans):
            plot.clear()
            plot.legend.clear() if plot.legend else None
        self.region_items = []
        job = self.job
        if not job:
            return
        show = {k: box.isChecked() for k, box in self.toggles.items()}
        wave, flux = job.wave, job.flux / job.scale
        norm = np.ones_like(flux)
        if self.norm.isChecked():
            ok = np.isfinite(flux) & (job.qual == 0)
            fit = np.polynomial.Chebyshev.fit(wave[ok], flux[ok], self.norm_degree.value())
            norm = fit(wave)
        pen = lambda colour, width = 1, style = Qt.PenStyle.SolidLine: pg.mkPen(colour, width = width, style = style)

        result = job.result
        # before = light grey behind, after = dark blue on top, so the two read apart at a glance
        if show["input"]:
            plots.flux.plot(wave, flux / norm, pen = pen("#b4b4b4"), name = "input (before)")
        if result and result["TELLURIC_DATA"] is not None and show["corrected"]:
            corrected = result["corrected"] / job.scale / norm
            name = "corrected (after)"
            trans = np.asarray(result["TELLURIC_DATA"]["mtrans"], float)
            if self.mask.isChecked() and len(trans) == len(wave):
                corrected = np.where(trans >= self.mask_below.value(), corrected, np.nan)
                name += f", T ≥ {self.mask_below.value():g}"
            plots.flux.plot(wave, corrected, pen = pen("#0b3d91", 1.3), name = name, connect = "finite")
        if show["bad"]:
            bad = job.qual != 0
            plots.flux.plot(wave[bad], (flux / norm)[bad], pen = None, symbol = "x", symbolSize = 4,
                            symbolPen = "#999", name = "QUAL != 0")
        if result:
            model = result["BEST_FIT_MODEL"]
            data = result["TELLURIC_DATA"]
            if model is not None:
                lam = self.pixel_wave(model)
                mflux = np.where(np.asarray(model["mflux"]) > 0, model["mflux"], np.nan)
                used = np.asarray(model["mweight"]) > 0
                fitted_norm = np.interp(lam, wave, norm)
                if show["model"]:
                    if job.fitted_on:
                        plots.flux.plot(lam, np.asarray(model["flux"]) / fitted_norm, pen = pen("#888"),
                                        name = "standard (fitted)")
                    plots.flux.plot(lam, mflux / fitted_norm, pen = pen("#d62728", 1.5), name = "best-fit model")
                if show["continuum"]:
                    mtr = np.asarray(model["mtrans"])
                    cont = np.where((mtr > 0.05) & used, mflux / np.where(mtr > 0, mtr, 1), np.nan)
                    plots.flux.plot(lam, cont / fitted_norm, pen = pen("#ff7f0e", 1, Qt.PenStyle.DashLine),
                                    name = "fitted continuum", connect = "finite")
                if show["residuals"]:
                    res = np.where(used, np.asarray(model["flux"]) - mflux, np.nan)
                    plots.resid.plot(lam, res / fitted_norm, pen = pen("#2ca02c"), name = "fitted - model",
                                     connect = "finite")
                    plots.resid.addLine(y = 0, pen = pen("#999"))
                    self.scale_residuals((res / fitted_norm)[np.isfinite(res)])
            if data is not None:
                if show["trans"]:
                    plots.trans.plot(self.pixel_wave(data), data["mtrans"], pen = pen("#9467bd", 1.2),
                                     name = "transmission (λ)")
                if show["mtrans_mlambda"]:
                    plots.trans.plot(self.pixel_wave(data) * np.asarray(data["mlambda"]) / np.asarray(data["lambda"]),
                                     data["mtrans"],
                                     pen = pen("#8c564b", 1, Qt.PenStyle.DashLine), name = "transmission (mλ)")

        for i, molecule in enumerate(sorted(getattr(self, "_shown_molecules", set()))):
            try:
                plots.trans.plot(wave, self.atlas_curve(molecule), name = f"{molecule} (atlas)",
                                 pen = pen(MOLECULE_COLOURS[i % len(MOLECULE_COLOURS)], 1))
            except Exception as error:
                self.say(f"no atlas curve for {molecule}: {error}")

        if show["default_regions"]:
            for a, b in pairs(job.base["molecfit_model"]["WAVE_INCLUDE"]):
                band = pg.LinearRegionItem((a / job.micron(), b / job.micron()), movable = False,
                                           brush = pg.mkBrush(255, 220, 0, 50), pen = pg.mkPen(200, 170, 0))
                band.setZValue(-20)
                plots.flux.addItem(band)
        for kind in REGION_PARAMS:
            for i, span in enumerate(self.region_list(kind)):
                if kind == "pixel":
                    span = self.pixel_to_nm(*span)
                band = pg.LinearRegionItem(span, brush = pg.mkBrush(*REGION_COLOURS[kind]),
                                           pen = pg.mkPen(*REGION_COLOURS[kind][:3]))
                band.setZValue(-10)
                band.setToolTip(f"{kind} region {i + 1}: drag to move or resize, right-click to delete")
                # deferred: the handlers rebuild every region item, including the one emitting
                band.sigRegionChangeFinished.connect(
                    lambda item, k = kind, n = i: QtCore.QTimer.singleShot(0, lambda: self.region_moved(k, n, item)))
                band.mouseClickEvent = lambda ev, k = kind, n = i: self.region_menu(k, n, ev)
                plots.flux.addItem(band)
                self.region_items.append(band)
        if autorange:
            # from the input only: corrected flux spikes where the transmission is ~0
            good = np.isfinite(flux) & (job.qual == 0)
            low, high = np.percentile((flux / norm)[good], [0.5, 99.5])
            plots.flux.setXRange(wave.min(), wave.max(), padding = 0.01)
            plots.flux.setYRange(min(low, 0), high * 1.15, padding = 0)
            plots.trans.setYRange(0, 1.05)


def main():
    import argparse
    parser = argparse.ArgumentParser(prog = "molecfast-gui", description = "MolecFast graphical interface.")
    parser.add_argument("spectra", nargs = "*", help = "X-shooter VIS/NIR spectra to open")
    parser.add_argument("-o", "--output", help = "output folder (default ./molecfast_output)")
    args = parser.parse_args()
    pg.setConfigOptions(antialias = True)
    app = QtWidgets.QApplication(sys.argv)
    window = Window(args.spectra, args.output)
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
