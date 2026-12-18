"""Tools > General > LocalSTA panel."""

import os

from chimerax.core.tools import ToolInstance


class LocalSTATool(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = False

    _STAR = "STAR file..."
    help = "help:user/tools/localsta.html"

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        from chimerax.ui import MainToolWindow
        self.tool_window = tw = MainToolWindow(self)
        self.job = None
        self._auto_name = ""
        self._detected_for = None
        self._build(tw.ui_area)
        from chimerax.core import models as cxm
        t = session.triggers
        self._handlers = [t.add_handler(getattr(cxm, name), self._models_changed)
                          for name in ("ADD_MODELS", "REMOVE_MODELS", "MODEL_NAME_CHANGED")
                          if hasattr(cxm, name)]
        try:
            from chimerax.core.selection import SELECTION_CHANGED
            self._handlers.append(t.add_handler(SELECTION_CHANGED, self._selection_changed))
        except Exception:
            pass
        self._fill_menus()
        tw.manage(placement="side")

    # --- layout -------------------------------------------------------------

    def _build(self, parent):
        from Qt.QtWidgets import (QVBoxLayout, QHBoxLayout, QGridLayout, QLineEdit, QFrame,
                                  QPushButton, QComboBox, QSpinBox, QDoubleSpinBox, QCheckBox,
                                  QProgressBar, QLabel, QWidget, QSizePolicy)
        lay = QVBoxLayout(parent)
        lay.setContentsMargins(4, 4, 4, 4)
        lay.setSpacing(4)

        def num(lo, hi, val, step=1.0, dec=None, width=70):
            if dec is not None:
                w = QDoubleSpinBox()
                w.setDecimals(dec)
                w.setRange(float(lo), float(hi))
                w.setSingleStep(float(step))
                w.setValue(float(val))
            else:
                w = QSpinBox()
                w.setRange(int(lo), int(hi))
                w.setSingleStep(int(step))
                w.setValue(int(val))
            w.setKeyboardTracking(False)
            w.setMaximumWidth(width)
            return w

        # --- input: one narrow column ---
        g = QGridLayout()
        g.setContentsMargins(2, 0, 2, 0)
        g.setVerticalSpacing(3)
        g.setColumnStretch(1, 1)

        def full_row(r, label, w):
            g.addWidget(QLabel(label), r, 0)
            g.addWidget(w, r, 1, 1, 2)

        self.particles_menu = QComboBox()
        full_row(0, "Particles", self.particles_menu)
        self.selected_only = QCheckBox("Selected particles only")
        self.selected_only.setToolTip("Use only the particles selected in ArtiaX")
        g.addWidget(self.selected_only, 1, 1, 1, 2)
        self.star_row = QWidget()
        hs = QHBoxLayout(self.star_row)
        hs.setContentsMargins(0, 0, 0, 0)
        self.star_edit = QLineEdit()
        self.star_edit.setPlaceholderText("particles.star")
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse_star)
        hs.addWidget(self.star_edit, 1)
        hs.addWidget(b)
        g.addWidget(self.star_row, 2, 1, 1, 2)

        self.tomo_menu = QComboBox()
        full_row(3, "Tomogram", self.tomo_menu)
        g.addWidget(QLabel("Voxel size (Å)"), 4, 0)
        self.voxel_spin = num(0.0001, 10000.0, 14.0, 0.1, 4, 80)
        g.addWidget(self.voxel_spin, 4, 1)
        g.addWidget(QLabel("Particle pixel (Å)"), 5, 0)
        self.pixel_spin = num(0.0001, 10000.0, 14.0, 0.1, 4, 80)
        g.addWidget(self.pixel_spin, 5, 1)

        self.ref_menu = QComboBox()
        full_row(6, "Reference", self.ref_menu)
        self.name_edit = QLineEdit()
        self.name_edit.setToolTip("The average is written as <name>.mrc in the current directory")
        full_row(7, "Name", self.name_edit)
        self.keep_iterations = QCheckBox("Keep iterations")
        self.keep_iterations.setToolTip("Also write <name>_it0.mrc, _it1.mrc, ...")
        g.addWidget(self.keep_iterations, 8, 1, 1, 2)
        lay.addLayout(g)

        line = QFrame()
        line.setFrameShape(QFrame.Shape.HLine)
        line.setFrameShadow(QFrame.Shadow.Sunken)
        lay.addWidget(line)

        # --- parameters, two per row ---
        g = QGridLayout()
        g.setContentsMargins(2, 0, 2, 0)
        g.setVerticalSpacing(3)
        g.setHorizontalSpacing(6)
        g.setColumnStretch(1, 1)
        g.setColumnStretch(3, 1)
        self.box = num(16, 512, 48, 2)
        self.bin = num(1, 8, 1)
        self.mask = num(0.1, 1.0, 0.7, 0.05, 2)
        self.mask.setToolTip("Mask diameter as a fraction of the box")
        self.lowpass = num(5, 500, 40, 5, 1)
        self.avg_filter = QComboBox()
        self.avg_filter.setEditable(True)
        for t in ("None", "20", "25", "30", "35", "40", "50", "60"):
            self.avg_filter.addItem(t)
        self.avg_filter.setCurrentText("30")
        self.avg_filter.setMaximumWidth(80)
        self.avg_filter.setToolTip("Low-pass of the written average; None for unfiltered")
        self.iterations = num(1, 20, 2)
        self.ang_range = num(1, 90, 12, 1, 1)
        self.ang_step = num(0.5, 30, 4, 0.5, 1)
        self.ang_step.setToolTip("Step of the rotation search; 3 is about twice as slow as 4")
        self.shift_range = num(0, 20, 2, 0.5, 1)
        self.sym = QLineEdit("C1")
        self.sym.setMaximumWidth(80)
        self.sym.setToolTip("As in RELION: C1, C4, C9, D2, T, O, I (I1-I4)... Cn is about Z.\n"
                            "With Helical: the symmetry around the helix axis (Cn).")
        self.helical = QCheckBox("Helical (axis along Z)")
        self.rise_label, self.rise = QLabel("Rise (Å)"), num(0.1, 10000, 41.0, 0.1, 2)
        self.twist_label, self.twist = QLabel("Twist (°)"), num(-180, 180, 0.0, 0.01, 3)
        self.central_label, self.central = QLabel("Central Z (%)"), num(5, 100, 50, 5)
        cells = [(QLabel("Box size (voxels)"), self.box), (QLabel("Binning"), self.bin),
                 (QLabel("Mask diameter"), self.mask), (QLabel("Iterations"), self.iterations),
                 (QLabel("Align low-pass (Å)"), self.lowpass),
                 (QLabel("Average filter (Å)"), self.avg_filter),
                 (QLabel("Search ± (°)"), self.ang_range), (QLabel("Step (°)"), self.ang_step),
                 (QLabel("Shift ± (voxels)"), self.shift_range), (QLabel("Symmetry"), self.sym)]
        for i, (label, w) in enumerate(cells):
            r, c = divmod(i, 2)
            g.addWidget(label, r, 2 * c)
            g.addWidget(w, r, 2 * c + 1)
        g.addWidget(self.helical, 5, 0, 1, 4)
        g.addWidget(self.rise_label, 6, 0)
        g.addWidget(self.rise, 6, 1)
        g.addWidget(self.twist_label, 6, 2)
        g.addWidget(self.twist, 6, 3)
        g.addWidget(self.central_label, 7, 0)
        g.addWidget(self.central, 7, 1)
        self._helical_widgets = [self.rise_label, self.rise, self.twist_label, self.twist,
                                 self.central_label, self.central]
        self.helical.toggled.connect(self._symmetry_changed)
        self.sym.textEdited.connect(self._refresh_name)
        self.sym.editingFinished.connect(self._check_symmetry)

        wrow = QWidget()
        h = QHBoxLayout(wrow)
        h.setContentsMargins(0, 0, 0, 0)
        self.wedge = QCheckBox("Missing wedge, tilt (°)")
        self.wedge.setChecked(True)
        self.min_tilt = num(-90, 0, -60, 1, 1)
        self.max_tilt = num(0, 90, 60, 1, 1)
        h.addWidget(self.wedge)
        h.addWidget(self.min_tilt)
        h.addWidget(QLabel("to"))
        h.addWidget(self.max_tilt)
        h.addStretch(1)
        self.wedge.toggled.connect(self.min_tilt.setEnabled)
        self.wedge.toggled.connect(self.max_tilt.setEnabled)
        g.addWidget(wrow, 8, 0, 1, 4)
        self.wedge_average = QCheckBox("Missing wedge compensation (adds _mw)")
        self.wedge_average.setToolTip("Weight the written average by how many particles (and "
                                      "symmetry copies) measured each frequency. Best with many "
                                      "particles or symmetry; slower.")
        self.wedge_average.setChecked(True)
        self.wedge_average.toggled.connect(self._refresh_name)
        g.addWidget(self.wedge_average, 9, 0, 1, 4)
        lay.addLayout(g)
        self._symmetry_changed()

        # --- run ---
        h = QHBoxLayout()
        h.setContentsMargins(0, 2, 0, 0)
        self.run_button = QPushButton("Run")
        self.run_button.clicked.connect(lambda: self._run())
        self.avg_button = QPushButton("Average only")
        self.avg_button.setToolTip("Average the particles at their current poses, with the "
                                   "symmetry and missing wedge compensation, without aligning. "
                                   "Adds _noalign to the name.")
        self.avg_button.clicked.connect(lambda: self._run(average_only=True))
        self.stop_button = QPushButton("Stop")
        self.stop_button.setEnabled(False)
        self.stop_button.clicked.connect(self._stop)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1)
        self.bar.setValue(0)
        self.bar.setTextVisible(False)
        h.addWidget(self.run_button)
        h.addWidget(self.avg_button)
        h.addWidget(self.stop_button)
        h.addWidget(self.bar, 1)
        lay.addLayout(h)
        self.status = QLabel("")
        self.status.setWordWrap(True)
        # long messages wrap rather than widen the panel
        self.status.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.status.setMinimumWidth(20)
        lay.addWidget(self.status)
        lay.addStretch(1)
        # long model names must not make the panel wider
        for m in (self.particles_menu, self.tomo_menu, self.ref_menu):
            m.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            m.setMinimumContentsLength(8)
            m.currentTextChanged.connect(lambda text, m=m: m.setToolTip(text))

        self.particles_menu.currentIndexChanged.connect(self._source_changed)
        self.tomo_menu.currentIndexChanged.connect(self._inputs_changed)
        self.star_edit.editingFinished.connect(self._inputs_changed)
        self.selected_only.toggled.connect(self._refresh_name)

    # --- menus ------------------------------------------------------------------

    def _volumes(self):
        from chimerax.map import Volume
        return list(self.session.models.list(type=Volume))

    def _models_changed(self, *args):
        self._fill_menus()

    def _selection_changed(self, *args):
        from Qt.QtCore import QTimer
        QTimer.singleShot(100, self._refresh_name)     # after ArtiaX has seen the selection

    def _fill_menus(self):
        from . import artiax_source
        menu = self.particles_menu
        cur = menu.currentData()
        menu.blockSignals(True)
        menu.clear()
        for pl in artiax_source.particle_lists(self.session):
            menu.addItem("ArtiaX #%s %s (%d)" % (pl.id_string, pl.name, artiax_source.list_size(pl)), pl)
        menu.addItem(self._STAR, self._STAR)
        idx = menu.findData(cur) if cur is not None else -1
        menu.setCurrentIndex(idx if idx >= 0 else 0)
        menu.blockSignals(False)
        vols = self._volumes()
        for menu, none_text in ((self.tomo_menu, None),
                                (self.ref_menu, "None (average at the current poses)")):
            cur = menu.currentData()
            menu.blockSignals(True)
            menu.clear()
            if none_text:
                menu.addItem(none_text, None)
            for v in vols:
                menu.addItem("#%s %s" % (v.id_string, v.name), v)
            idx = menu.findData(cur) if cur is not None else -1
            if idx >= 0:
                menu.setCurrentIndex(idx)
            menu.blockSignals(False)
        self._source_changed()

    def _source_changed(self, *args):
        from_file = self.particles_menu.currentData() == self._STAR
        self.star_row.setVisible(from_file)
        self.selected_only.setVisible(not from_file)
        self.selected_only.setEnabled(not from_file)
        if from_file:
            self.selected_only.setChecked(False)
        self._inputs_changed()

    def _inputs_changed(self, *args):
        self._detect_sizes()
        self._refresh_name()

    def _browse_star(self):
        from Qt.QtWidgets import QFileDialog
        start = os.path.dirname(self.star_edit.text()) or os.getcwd()
        path, _ = QFileDialog.getOpenFileName(self.tool_window.ui_area, "Particle STAR file", start,
                                              "STAR files (*.star);;All files (*)")
        if path:
            self.star_edit.setText(path)
            self._inputs_changed()

    # --- pixel sizes ------------------------------------------------------------

    def _star_blocks(self, path):
        from . import star as starmod
        try:
            key = (path, os.path.getmtime(path))
        except OSError:
            return None
        if getattr(self, "_star_cache", (None,))[0] != key:
            try:
                self._star_cache = (key, starmod.read_star(path))
            except Exception:
                self._star_cache = (key, None)
        return self._star_cache[1]

    def _set_spin(self, spin, value):
        spin.blockSignals(True)
        spin.setValue(value)
        spin.blockSignals(False)

    def _detect_sizes(self):
        """Fill in the voxel and pixel sizes when the tomogram or particles change; values the
        user edited are kept otherwise (e.g. when new models open)."""
        from . import artiax_source, core
        vol = self.tomo_menu.currentData()
        src = self.particles_menu.currentData()
        if vol is None:
            return
        key = (id(vol), id(src), self.star_edit.text().strip() if src == self._STAR else None)
        if key == self._detected_for:
            return
        self._detected_for = key
        V = float(vol.data.step[0])
        if artiax_source.is_unset(V):
            V = artiax_source.DEFAULT_PIXEL
            self.voxel_spin.setToolTip("The map header says 1 Å (not set): using the default "
                                       "%g Å" % V)
        else:
            self.voxel_spin.setToolTip("From the map: %.4g Å" % V)
        self._set_spin(self.voxel_spin, V)
        self.pixel_spin.setEnabled(True)
        how = ""
        if src not in (None, self._STAR):
            P = artiax_source.list_pixel_size(src)
            if artiax_source.is_unset(P):
                P = artiax_source.DEFAULT_PIXEL
                how = ("The ArtiaX list has its default of 1 Å (not set): using the default "
                       "%g Å" % P)
            else:
                how = "From the ArtiaX list"
            self._set_spin(self.pixel_spin, P)
        elif src == self._STAR:
            blocks = self._star_blocks(self.star_edit.text().strip())
            if blocks is not None:
                try:
                    P, how = core.detect_coord_pixel(blocks, V)
                except Exception as e:
                    P, how = V, "Could not read the STAR: %s" % e
                if P is None:
                    self.pixel_spin.setEnabled(False)
                else:
                    self._set_spin(self.pixel_spin, P)
                how = how[0].upper() + how[1:]
        self.pixel_spin.setToolTip(how)

    # --- symmetry ---------------------------------------------------------------

    def _say(self, text):
        self.status.setText(text)
        self.status.setToolTip(text)

    def _is_helical(self):
        return self.helical.isChecked()

    def _check_symmetry(self):
        """Tidy the typed symmetry (c4 -> C4) and say at once if it is not a known group."""
        from .symmetry import parse
        text = self.sym.text().strip() or "C1"
        try:
            name = parse(text)[0]
        except ValueError as e:
            self._say(str(e))
            return
        if name != self.sym.text():
            self.sym.setText(name)
        self._refresh_name()

    def _symmetry_changed(self, *args):
        hel = self._is_helical()
        for w in self._helical_widgets:
            w.setVisible(hel)
        self._refresh_name()

    def _name_suffix(self):
        parts = [self._symmetry_label()]
        if self.wedge_average.isChecked():
            parts.append("mw")
        return "_".join(p for p in parts if p)

    def _symmetry_label(self):
        from .symmetry import Symmetry
        try:
            return Symmetry(self.sym.text(), self._is_helical(), 1.0, 0.0, 0.5).label
        except Exception:
            return ""

    # --- name -------------------------------------------------------------------

    def _refresh_name(self, *args):
        """Suggest a name from the tomogram, the selection and the particle count, unless the
        user typed their own."""
        from . import artiax_source, naming, runner
        vol = self.tomo_menu.currentData()
        src = self.particles_menu.currentData()
        if vol is None or src is None:
            return
        prefix = runner.output_prefix(vol)
        sel = self.selected_only.isChecked()
        try:
            if src != self._STAR:
                n = artiax_source.chosen_count(src, sel)
                tubes = artiax_source.tube_ids(src, sel) if sel else None
                all_tubes = artiax_source.tube_ids(src, False) if tubes else None
                name = naming.default_name(prefix, n, sel, tubes, all_tubes, self._name_suffix())
            else:
                blocks = self._star_blocks(self.star_edit.text().strip())
                if blocks is None:
                    return
                from .star import find_particle_block
                name = naming.default_name(prefix, len(find_particle_block(blocks).rows), False,
                                           suffix=self._name_suffix())
        except Exception:
            return
        cur = self.name_edit.text().strip()
        if not cur or cur == self._auto_name:
            self.name_edit.setText(name)
        self._auto_name = name

    # --- running ----------------------------------------------------------------

    def _avg_filter_value(self):
        import re
        m = re.search(r"\d+(\.\d*)?", self.avg_filter.currentText())
        v = float(m.group(0)) if m else 0.0   # None, empty or unreadable: unfiltered
        return v if v > 0 else 0.0

    def _options(self):
        from . import core
        return core.Options(box=self.box.value(), bin=self.bin.value(),
                            mask_fraction=self.mask.value(), lowpass=self.lowpass.value(),
                            avg_lowpass=self._avg_filter_value(),
                            ang_range=self.ang_range.value(), ang_step=self.ang_step.value(),
                            shift_range=self.shift_range.value(), iterations=self.iterations.value(),
                            wedge=self.wedge.isChecked(), min_tilt=self.min_tilt.value(),
                            max_tilt=self.max_tilt.value(),
                            symmetry=self.sym.text().strip() or "C1", helical=self._is_helical(),
                            helical_rise=self.rise.value(), helical_twist=self.twist.value(),
                            helical_central=self.central.value() / 100.0,
                            wedge_average=self.wedge_average.isChecked())

    def _voxel_override(self, vol):
        V = self.voxel_spin.value()
        return None if abs(V - float(vol.data.step[0])) < 1e-6 * max(V, 1.0) else V

    def _run(self, average_only=False):
        from . import runner
        src = self.particles_menu.currentData()
        plist = None if src == self._STAR else src
        star = self.star_edit.text().strip() if plist is None else None
        vol = self.tomo_menu.currentData()
        if plist is None and (not star or not os.path.isfile(star)):
            self._say("Choose an existing STAR file.")
            return
        if vol is None:
            self._say("Open the tomogram first, then choose it.")
            return
        ref = None if average_only else self.ref_menu.currentData()
        if ref is vol:
            self._say("The reference cannot be the tomogram itself.")
            return
        options = self._options()
        name = self.name_edit.text().strip() or None
        if average_only:
            options.iterations = 0
            if name and name == self._auto_name:
                name += "_noalign"
        self.run_button.setEnabled(False)
        self.avg_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        self._say("Reading the tomogram...")
        self.bar.setRange(0, 0)
        try:
            self.job = runner.Job(
                self.session, vol, star, options, reference=ref, name=name,
                keep_iterations=self.keep_iterations.isChecked(),
                on_progress=self._progress, on_finish=self._finished, particle_list=plist,
                selected_only=self.selected_only.isChecked(),
                voxel_size=self._voxel_override(vol),
                pixel_size=self.pixel_spin.value() if self.pixel_spin.isEnabled() else None).start()
        except Exception as e:
            self._finished(False, "Error: %s" % e)

    def _stop(self):
        if self.job:
            self.job.cancel()
            self._say("Stopping...")

    def _progress(self, text, done, total):
        self.bar.setRange(0, max(total, 1))
        self.bar.setValue(done)
        self._say("%s %d/%d" % (text, done, total) if total > 1 else text)

    def _finished(self, ok, msg):
        self.run_button.setEnabled(True)
        self.avg_button.setEnabled(True)
        self.stop_button.setEnabled(False)
        self.bar.setRange(0, 1)
        self.bar.setValue(1 if ok else 0)
        if ok and self.job is not None:
            msg = "Wrote %s in %s" % (os.path.basename(self.job.output), self.job.folder)
        self._say(msg)

    def delete(self):
        if self.job:
            self.job.cancel()
        for hd in self._handlers:
            self.session.triggers.remove_handler(hd)
        super().delete()
