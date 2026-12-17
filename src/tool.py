"""Tools > Volume Data > LocalSTA panel."""

import os

from chimerax.core.tools import ToolInstance


class LocalSTATool(ToolInstance):

    SESSION_ENDURING = False
    SESSION_SAVE = False

    def __init__(self, session, tool_name):
        super().__init__(session, tool_name)
        from chimerax.ui import MainToolWindow
        self.tool_window = tw = MainToolWindow(self)
        self.job = None
        self._build(tw.ui_area)
        from chimerax.core import models as cxm
        t = session.triggers
        self._handlers = [t.add_handler(getattr(cxm, name), self._models_changed)
                          for name in ("ADD_MODELS", "REMOVE_MODELS", "MODEL_NAME_CHANGED")
                          if hasattr(cxm, name)]
        self._fill_volume_menus()
        tw.manage(placement="side")

    # --- layout -------------------------------------------------------------

    def _build(self, parent):
        from Qt.QtWidgets import (QVBoxLayout, QHBoxLayout, QFormLayout, QGroupBox, QLineEdit,
                                  QPushButton, QComboBox, QSpinBox, QDoubleSpinBox, QCheckBox,
                                  QProgressBar, QLabel, QWidget)
        lay = QVBoxLayout(parent)
        lay.setContentsMargins(6, 6, 6, 6)

        inp = QGroupBox("Input")
        f = QFormLayout(inp)
        self.particles_menu = QComboBox()
        f.addRow("Particles", self.particles_menu)
        self.star_row = row = QWidget()
        h = QHBoxLayout(row)
        h.setContentsMargins(0, 0, 0, 0)
        self.star_edit = QLineEdit()
        self.star_edit.setPlaceholderText("particles.star")
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse_star)
        h.addWidget(self.star_edit, 1)
        h.addWidget(b)
        f.addRow("STAR file", row)
        self.star_label = f.labelForField(row)
        self.displayed_only = QCheckBox("Displayed particles only")
        self.displayed_only.setChecked(True)
        f.addRow("", self.displayed_only)
        self.tomo_menu = QComboBox()
        f.addRow("Tomogram", self.tomo_menu)

        def size_row(spin, label, button=None):
            w = QWidget()
            hh = QHBoxLayout(w)
            hh.setContentsMargins(0, 0, 0, 0)
            hh.addWidget(spin)
            if button is not None:
                hh.addWidget(button)
            hh.addWidget(label, 1)
            return w

        def apix_spin():
            w = QDoubleSpinBox()
            w.setDecimals(4)
            w.setRange(0.0001, 10000.0)
            w.setSingleStep(0.1)
            w.setSuffix(" A")
            w.setKeyboardTracking(False)
            return w

        self.voxel_spin = apix_spin()
        self.voxel_src = QLabel("")
        f.addRow("Tomogram voxel size", size_row(self.voxel_spin, self.voxel_src))
        self.pixel_spin = apix_spin()
        self.pixel_src = QLabel("")
        self.pixel_src.setWordWrap(True)
        self.use_voxel = QPushButton("= voxel size")
        self.use_voxel.setToolTip("Particle coordinates are in pixels of this tomogram")
        self.use_voxel.clicked.connect(lambda: self.pixel_spin.setValue(self.voxel_spin.value()))
        f.addRow("Particle pixel size", size_row(self.pixel_spin, self.pixel_src, self.use_voxel))
        self.check_label = QLabel("")
        self.check_label.setWordWrap(True)
        f.addRow("", self.check_label)
        self.ref_menu = QComboBox()
        f.addRow("Reference", self.ref_menu)
        self.tomo_name = QLineEdit()
        self.tomo_name.setPlaceholderText("only if the STAR holds several tomograms")
        f.addRow("rlnTomoName", self.tomo_name)
        lay.addWidget(inp)

        par = QGroupBox("Parameters")
        f = QFormLayout(par)

        def spin(lo, hi, val, step=1, dec=None, suffix=""):
            w = QDoubleSpinBox() if dec is not None else QSpinBox()
            if dec is not None:
                w.setDecimals(dec)
            w.setRange(lo, hi)
            w.setSingleStep(step)
            w.setValue(val)
            if suffix:
                w.setSuffix(suffix)
            return w

        self.box = spin(16, 512, 48, 2, suffix=" voxels")
        self.bin = spin(1, 8, 1)
        self.diameter = spin(0, 5000, 0, 10, 0, " A")
        self.diameter.setSpecialValueText("auto (70% of box)")
        self.lowpass = spin(5, 500, 40, 5, 1, " A")
        self.ang_range = spin(1, 90, 12, 1, 1, " deg")
        self.ang_step = spin(0.5, 30, 3, 0.5, 1, " deg")
        self.shift_range = spin(0, 20, 2, 0.5, 1, " voxels")
        self.iterations = spin(1, 20, 3)
        f.addRow("Box size", self.box)
        f.addRow("Binning", self.bin)
        f.addRow("Mask diameter", self.diameter)
        f.addRow("Alignment low-pass", self.lowpass)
        f.addRow("Angular search +-", self.ang_range)
        f.addRow("Angular step", self.ang_step)
        f.addRow("Shift search +-", self.shift_range)
        f.addRow("Iterations", self.iterations)
        self.avg_filter = QComboBox()
        self.avg_filter.setEditable(True)
        for t in ("None", "20", "25", "30", "35", "40", "50", "60"):
            self.avg_filter.addItem(t)
        self.avg_filter.setCurrentText("30")
        self.avg_filter.setToolTip("Low-pass (A) applied to the saved averages; "
                                   "type another value, or None for unfiltered")
        f.addRow("Average filter (A)", self.avg_filter)
        wrow = QWidget()
        h = QHBoxLayout(wrow)
        h.setContentsMargins(0, 0, 0, 0)
        self.wedge = QCheckBox("tilt range")
        self.wedge.setChecked(True)
        self.min_tilt = spin(-90, 0, -60, 1, 1, " deg")
        self.max_tilt = spin(0, 90, 60, 1, 1, " deg")
        h.addWidget(self.wedge)
        h.addWidget(self.min_tilt)
        h.addWidget(QLabel("to"))
        h.addWidget(self.max_tilt)
        self.wedge.toggled.connect(self.min_tilt.setEnabled)
        self.wedge.toggled.connect(self.max_tilt.setEnabled)
        f.addRow("Missing wedge", wrow)
        lay.addWidget(par)

        self.out_label = QLabel("Output: <tomogram>_ave001.mrc, _ave002.mrc, ... next to the tomogram")
        self.out_label.setWordWrap(True)
        lay.addWidget(self.out_label)

        brow = QWidget()
        h = QHBoxLayout(brow)
        h.setContentsMargins(0, 0, 0, 0)
        self.run_button = QPushButton("Run")
        self.run_button.clicked.connect(self._run)
        self.stop_button = QPushButton("Stop")
        self.stop_button.setEnabled(False)
        self.stop_button.clicked.connect(self._stop)
        h.addWidget(self.run_button)
        h.addWidget(self.stop_button)
        lay.addWidget(brow)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1)
        self.bar.setValue(0)
        self.status = QLabel("")
        lay.addWidget(self.bar)
        lay.addWidget(self.status)
        lay.addStretch(1)
        self.tomo_menu.currentIndexChanged.connect(self._update_output_label)
        self.tomo_menu.currentIndexChanged.connect(self._detect_sizes)
        self.star_edit.textChanged.connect(self._update_output_label)
        self.star_edit.editingFinished.connect(self._detect_sizes)
        self.particles_menu.currentIndexChanged.connect(self._source_changed)
        self.voxel_spin.valueChanged.connect(self._recount)
        self.pixel_spin.valueChanged.connect(self._recount)
        self.displayed_only.toggled.connect(self._recount)
        self.tomo_name.editingFinished.connect(self._recount)

    # --- volume menus ---------------------------------------------------------

    def _volumes(self):
        from chimerax.map import Volume
        return [m for m in self.session.models.list(type=Volume)]

    def _models_changed(self, *args):
        self._fill_volume_menus()

    _STAR = "STAR file..."

    def _fill_particles_menu(self):
        from . import artiax_source
        menu = self.particles_menu
        cur = menu.currentData()
        menu.blockSignals(True)
        menu.clear()
        for pl in artiax_source.particle_lists(self.session):
            menu.addItem("ArtiaX #%s %s (%d particles)" % (pl.id_string, pl.name,
                                                          artiax_source.list_size(pl)), pl)
        menu.addItem(self._STAR, self._STAR)
        idx = menu.findData(cur) if cur is not None else -1
        menu.setCurrentIndex(idx if idx >= 0 else 0)
        menu.blockSignals(False)
        self._source_changed()

    def _source_changed(self, *args):
        from_file = self.particles_menu.currentData() == self._STAR
        self.star_row.setVisible(from_file)
        if self.star_label is not None:
            self.star_label.setVisible(from_file)
        self.displayed_only.setVisible(not from_file)
        self._update_output_label()
        self._detect_sizes()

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

    def _detect_sizes(self, *args):
        """Fill in the detected voxel and pixel sizes for the chosen tomogram and particles."""
        from . import artiax_source, core
        vol = self.tomo_menu.currentData()
        src = self.particles_menu.currentData()
        if vol is None:
            self.voxel_src.setText("")
            self.check_label.setText("")
            return
        # only re-detect when the choice changed, so edited values survive new models
        # (e.g. averages) being opened
        key = (id(vol), id(src), self.star_edit.text().strip() if src == self._STAR else None)
        if key == getattr(self, "_detected_for", None):
            self._recount()
            return
        self._detected_for = key
        V = float(vol.data.step[0])
        self._set_spin(self.voxel_spin, V)
        self.voxel_src.setText("from the map")
        self.pixel_spin.setEnabled(True)
        self.use_voxel.setEnabled(True)
        if src is None:
            self.pixel_src.setText("")
        elif src != self._STAR:
            P = artiax_source.list_pixel_size(src)
            self._set_spin(self.pixel_spin, P if P else V)
            note = "from the ArtiaX list"
            if P is not None and abs(P - 1.0) < 1e-9 and abs(V - 1.0) > 1e-6:
                note += " (ArtiaX's default of 1 A: probably not set)"
            self.pixel_src.setText(note)
        else:
            blocks = self._star_blocks(self.star_edit.text().strip())
            if blocks is None:
                self.pixel_src.setText("choose a STAR file")
            else:
                try:
                    P, how = core.detect_coord_pixel(blocks, V)
                except Exception as e:
                    P, how = V, "could not read the STAR: %s" % e
                if P is None:
                    self.pixel_spin.setEnabled(False)
                    self.use_voxel.setEnabled(False)
                else:
                    self._set_spin(self.pixel_spin, P)
                plain = P is None or how.startswith(("not", "could"))
                self.pixel_src.setText(how if plain else "from " + how)
        self._recount()

    def _recount(self, *args):
        """Show how many particles fall inside the tomogram with the current sizes."""
        from . import artiax_source, core
        vol = self.tomo_menu.currentData()
        src = self.particles_menu.currentData()
        if vol is None or src is None:
            return
        V, P = self.voxel_spin.value(), self.pixel_spin.value()
        try:
            if src != self._STAR:
                vox, dims = artiax_source.particle_voxels(src, vol, P, V, self.displayed_only.isChecked())
            else:
                blocks = self._star_blocks(self.star_edit.text().strip())
                if blocks is None:
                    self.check_label.setText("")
                    return
                shape = tuple(int(x) for x in vol.data.size)[::-1]
                vox, dims = core.star_voxels(blocks, shape, V,
                                             P if self.pixel_spin.isEnabled() else None,
                                             self.tomo_name.text().strip() or None)
        except Exception as e:
            self.check_label.setText(str(e))
            self.check_label.setStyleSheet("color: #b35c00")
            return
        text, ok = core.placement_report(vox, dims)
        self.check_label.setText(text)
        self.check_label.setStyleSheet("color: %s" % ("#2e7d32" if ok else "#b35c00"))

    def _fill_volume_menus(self):
        self._fill_particles_menu()
        vols = self._volumes()
        for menu, none_text in ((self.tomo_menu, None),
                                (self.ref_menu, "None (average of the particles at the STAR poses)")):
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
        self._update_output_label()
        self._detect_sizes()

    def _update_output_label(self, *args):
        from . import runner
        v = self.tomo_menu.currentData()
        if v is None:
            return
        star = self.star_edit.text().strip() if self.particles_menu.currentData() == self._STAR else None
        try:
            folder = runner.output_folder(v, star or None)
            self.out_label.setText("Output: %s_aveNNN.mrc (+ .star) in %s"
                                   % (runner.output_prefix(v), folder))
        except Exception:
            pass

    def _browse_star(self):
        from Qt.QtWidgets import QFileDialog
        start = os.path.dirname(self.star_edit.text()) or os.getcwd()
        path, _ = QFileDialog.getOpenFileName(self.tool_window.ui_area, "Particle STAR file", start,
                                              "STAR files (*.star);;All files (*)")
        if path:
            self.star_edit.setText(path)

    # --- running ----------------------------------------------------------------

    def _options(self):
        from . import core
        return core.Options(box=self.box.value(), bin=self.bin.value(),
                            diameter=self.diameter.value() or None, lowpass=self.lowpass.value(),
                            ang_range=self.ang_range.value(), ang_step=self.ang_step.value(),
                            shift_range=self.shift_range.value(), iterations=self.iterations.value(),
                            wedge=self.wedge.isChecked(), min_tilt=self.min_tilt.value(),
                            max_tilt=self.max_tilt.value(),
                            tomo_name=self.tomo_name.text().strip() or None,
                            avg_lowpass=self._avg_filter_value())

    def _avg_filter_value(self):
        import re
        m = re.search(r"\d+(\.\d*)?", self.avg_filter.currentText())
        v = float(m.group(0)) if m else 0.0   # None, empty or unreadable: unfiltered
        return v if v > 0 else 0.0

    def _run(self):
        from . import runner
        src = self.particles_menu.currentData()
        plist = None if src == self._STAR else src
        star = self.star_edit.text().strip() if plist is None else None
        vol = self.tomo_menu.currentData()
        if plist is None and (not star or not os.path.isfile(star)):
            self.status.setText("Choose an existing STAR file.")
            return
        if vol is None:
            self.status.setText("Open the tomogram first, then choose it.")
            return
        ref = self.ref_menu.currentData()
        if ref is vol:
            self.status.setText("The reference cannot be the tomogram itself.")
            return
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        self.status.setText("Reading the tomogram...")
        self.bar.setRange(0, 0)
        try:
            self.job = runner.Job(self.session, vol, star, self._options(), reference=ref,
                                  on_progress=self._progress, on_finish=self._finished,
                                  particle_list=plist,
                                  displayed_only=self.displayed_only.isChecked(),
                                  voxel_size=self._voxel_override(vol),
                                  pixel_size=self.pixel_spin.value() if self.pixel_spin.isEnabled()
                                  else None).start()
        except Exception as e:
            self._finished(False, "Error: %s" % e)

    def _voxel_override(self, vol):
        V = self.voxel_spin.value()
        return None if abs(V - float(vol.data.step[0])) < 1e-6 * max(V, 1.0) else V

    def _stop(self):
        if self.job:
            self.job.cancel()
            self.status.setText("Stopping...")

    def _progress(self, text, done, total):
        self.bar.setRange(0, max(total, 1))
        self.bar.setValue(done)
        self.status.setText("%s %d/%d" % (text, done, total) if total > 1 else text)

    def _finished(self, ok, msg):
        self.run_button.setEnabled(True)
        self.stop_button.setEnabled(False)
        self.bar.setRange(0, 1)
        self.bar.setValue(1 if ok else 0)
        if ok and self.job and self.job.written:
            msg += ": " + ", ".join(os.path.basename(p) for p in self.job.written if p.endswith(".mrc"))
        self.status.setText(msg)

    def delete(self):
        if self.job:
            self.job.cancel()
        for hd in self._handlers:
            self.session.triggers.remove_handler(hd)
        super().delete()
