"""Tools > General > LocalSTA panel."""

import os

from chimerax.core.tools import ToolInstance


class LocalSTATool(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = False

    _STAR = "STAR file..."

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

        # --- input: three rows ---
        # columns: label | menu (stretches) | label | spin | label | spin | button
        g = QGridLayout()
        g.setContentsMargins(2, 0, 2, 0)
        g.setVerticalSpacing(3)
        g.setColumnStretch(1, 1)

        g.addWidget(QLabel("Particles"), 0, 0)
        self.particles_menu = QComboBox()
        g.addWidget(self.particles_menu, 0, 1)
        row = QWidget()
        h = QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        self.selected_only = QCheckBox("Selected particles only")
        self.selected_only.setToolTip("Use only the particles selected in ArtiaX")
        h.addWidget(self.selected_only)
        self.star_row = QWidget()
        hs = QHBoxLayout(self.star_row)
        hs.setContentsMargins(0, 0, 0, 0)
        self.star_edit = QLineEdit()
        self.star_edit.setPlaceholderText("particles.star")
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse_star)
        hs.addWidget(self.star_edit, 1)
        hs.addWidget(b)
        h.addWidget(self.star_row, 1)
        g.addWidget(row, 0, 2, 1, 5)

        g.addWidget(QLabel("Tomogram"), 1, 0)
        self.tomo_menu = QComboBox()
        g.addWidget(self.tomo_menu, 1, 1)
        g.addWidget(QLabel("Voxel size (Å)"), 1, 2)
        self.voxel_spin = num(0.0001, 10000.0, 1.0, 0.1, 4, 80)
        g.addWidget(self.voxel_spin, 1, 3)
        g.addWidget(QLabel("Particle origin pixel size (Å)"), 1, 4)
        self.pixel_spin = num(0.0001, 10000.0, 1.0, 0.1, 4, 80)
        g.addWidget(self.pixel_spin, 1, 5)
        self.use_voxel = QPushButton("= voxel")
        self.use_voxel.setToolTip("Coordinates are in pixels of this tomogram")
        self.use_voxel.clicked.connect(lambda: self.pixel_spin.setValue(self.voxel_spin.value()))
        g.addWidget(self.use_voxel, 1, 6)

        g.addWidget(QLabel("Reference"), 2, 0)
        self.ref_menu = QComboBox()
        g.addWidget(self.ref_menu, 2, 1)
        g.addWidget(QLabel("Name"), 2, 2)
        self.name_edit = QLineEdit()
        self.name_edit.setToolTip("The average is written as <name>.mrc in the current directory")
        g.addWidget(self.name_edit, 2, 3, 1, 3)
        self.keep_iterations = QCheckBox("Keep iterations")
        self.keep_iterations.setToolTip("Also write <name>_it0.mrc, _it1.mrc, ...")
        g.addWidget(self.keep_iterations, 2, 6)
        lay.addLayout(g)

        line = QFrame()
        line.setFrameShape(QFrame.Shape.HLine)
        line.setFrameShadow(QFrame.Shadow.Sunken)
        lay.addWidget(line)

        # --- parameters, four per row ---
        g = QGridLayout()
        g.setContentsMargins(2, 0, 2, 0)
        g.setVerticalSpacing(3)
        g.setHorizontalSpacing(6)
        for c in (1, 3, 5, 7):
            g.setColumnStretch(c, 1)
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
        self.sym = QComboBox()
        self.sym.setEditable(True)
        for t in ("C1", "C2", "C3", "C9", "D2", "D7", "T", "O", "I", "Helical"):
            self.sym.addItem(t)
        self.sym.setMaximumWidth(90)
        self.sym.setToolTip("Cn, Dn, T, O, I (I1-I4) in RELION's axes (Cn about Z), "
                            "or Helical (axis along Z)")
        cells = [("Box size (voxels)", self.box), ("Binning", self.bin),
                 ("Mask diameter", self.mask), ("Iterations", self.iterations),
                 ("Align low-pass (Å)", self.lowpass), ("Average filter (Å)", self.avg_filter),
                 ("Search ± (°)", self.ang_range), ("Step (°)", self.ang_step),
                 ("Shift ± (voxels)", self.shift_range), ("Symmetry", self.sym)]
        for i, (text, w) in enumerate(cells):
            r, c = divmod(i, 4)
            g.addWidget(QLabel(text), r, 2 * c)
            g.addWidget(w, r, 2 * c + 1)
        # helical: rise and twist finish the symmetry row, then one more row
        self.rise_label, self.rise = QLabel("Rise (Å)"), num(0.1, 10000, 41.0, 0.1, 2)
        self.twist_label, self.twist = QLabel("Twist (°)"), num(-180, 180, 0.0, 0.01, 3)
        g.addWidget(self.rise_label, 2, 4)
        g.addWidget(self.rise, 2, 5)
        g.addWidget(self.twist_label, 2, 6)
        g.addWidget(self.twist, 2, 7)
        self.central_label, self.central = QLabel("Central Z (%)"), num(5, 100, 50, 5)
        self.hpoint_label = QLabel("Point symmetry")
        self.hpoint = QComboBox()
        self.hpoint.setEditable(True)
        for t in ("C1", "C2", "C3"):
            self.hpoint.addItem(t)
        self.hpoint.setMaximumWidth(70)
        self.hpoint.setToolTip("Cn around the helix axis (Z)")
        g.addWidget(self.central_label, 3, 0)
        g.addWidget(self.central, 3, 1)
        g.addWidget(self.hpoint_label, 3, 2)
        g.addWidget(self.hpoint, 3, 3)
        self._helical_widgets = [self.rise_label, self.rise, self.twist_label, self.twist,
                                 self.central_label, self.central, self.hpoint_label, self.hpoint]
        self.sym.currentTextChanged.connect(self._symmetry_changed)
        self.hpoint.currentTextChanged.connect(self._refresh_name)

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
        h.addSpacing(16)
        self.wedge_average = QCheckBox("Missing wedge compensation")
        self.wedge_average.setToolTip("Weight the written average by how many particles (and "
                                      "symmetry copies) measured each frequency. Best with many "
                                      "particles or symmetry; slower.")
        h.addWidget(self.wedge_average)
        h.addStretch(1)
        self.wedge.toggled.connect(self.min_tilt.setEnabled)
        self.wedge.toggled.connect(self.max_tilt.setEnabled)
        g.addWidget(wrow, 4, 0, 1, 8)
        lay.addLayout(g)
        self._symmetry_changed()

        # --- run: buttons, progress and status on one row ---
        h = QHBoxLayout()
        h.setContentsMargins(0, 2, 0, 0)
        self.run_button = QPushButton("Run")
        self.run_button.clicked.connect(self._run)
        self.stop_button = QPushButton("Stop")
        self.stop_button.setEnabled(False)
        self.stop_button.clicked.connect(self._stop)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1)
        self.bar.setValue(0)
        self.bar.setTextVisible(False)
        self.bar.setFixedWidth(140)
        self.status = QLabel("")
        # long messages are cut, not allowed to widen the panel; the tooltip has them whole
        self.status.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.status.setMinimumWidth(20)
        h.addWidget(self.run_button)
        h.addWidget(self.stop_button)
        h.addWidget(self.bar)
        h.addWidget(self.status, 1)
        lay.addLayout(h)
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
        self._set_spin(self.voxel_spin, V)
        self.voxel_spin.setToolTip("From the map: %.4g Å" % V)
        self.pixel_spin.setEnabled(True)
        self.use_voxel.setEnabled(True)
        how = ""
        if src not in (None, self._STAR):
            P = artiax_source.list_pixel_size(src)
            self._set_spin(self.pixel_spin, P if P else V)
            how = "From the ArtiaX list"
            if P is not None and abs(P - 1.0) < 1e-9 and abs(V - 1.0) > 1e-6:
                how += " (ArtiaX's default of 1 Å: probably not set)"
                self._say("ArtiaX pixel size is its default 1 Å: press '= voxel' if the "
                          "particles were picked on this tomogram.")
        elif src == self._STAR:
            blocks = self._star_blocks(self.star_edit.text().strip())
            if blocks is not None:
                try:
                    P, how = core.detect_coord_pixel(blocks, V)
                except Exception as e:
                    P, how = V, "Could not read the STAR: %s" % e
                if P is None:
                    self.pixel_spin.setEnabled(False)
                    self.use_voxel.setEnabled(False)
                else:
                    self._set_spin(self.pixel_spin, P)
                how = how[0].upper() + how[1:]
        self.pixel_spin.setToolTip(how)

    # --- symmetry ---------------------------------------------------------------

    def _say(self, text):
        self.status.setText(text)
        self.status.setToolTip(text)

    def _is_helical(self):
        return self.sym.currentText().strip().lower() == "helical"

    def _symmetry_changed(self, *args):
        hel = self._is_helical()
        for w in self._helical_widgets:
            w.setVisible(hel)
        self._refresh_name()

    def _symmetry_label(self):
        from .symmetry import Symmetry
        try:
            if self._is_helical():
                return Symmetry("helical", 1.0, 0.0, 0.5, self.hpoint.currentText()).label
            return Symmetry(self.sym.currentText()).label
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
                name = naming.default_name(prefix, n, sel, tubes, all_tubes, self._symmetry_label())
            else:
                blocks = self._star_blocks(self.star_edit.text().strip())
                if blocks is None:
                    return
                from .star import find_particle_block
                name = naming.default_name(prefix, len(find_particle_block(blocks).rows), False,
                                           suffix=self._symmetry_label())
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
                            symmetry="helical" if self._is_helical() else self.sym.currentText(),
                            helical_rise=self.rise.value(), helical_twist=self.twist.value(),
                            helical_central=self.central.value() / 100.0,
                            helical_point=self.hpoint.currentText(),
                            wedge_average=self.wedge_average.isChecked())

    def _voxel_override(self, vol):
        V = self.voxel_spin.value()
        return None if abs(V - float(vol.data.step[0])) < 1e-6 * max(V, 1.0) else V

    def _run(self):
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
        ref = self.ref_menu.currentData()
        if ref is vol:
            self._say("The reference cannot be the tomogram itself.")
            return
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        self._say("Reading the tomogram...")
        self.bar.setRange(0, 0)
        try:
            self.job = runner.Job(
                self.session, vol, star, self._options(), reference=ref,
                name=self.name_edit.text().strip() or None,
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
