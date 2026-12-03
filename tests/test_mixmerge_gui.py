from __future__ import annotations

import tkinter as tk
from pathlib import Path
from unittest.mock import patch

import numpy as np

from gui.gui import MergeProfilesDialog, NeutronSLDDialog, SANSApplication, XRaySLDDialog
from gui.models import SASProfile
from gui.sld_mixture import VOLUME_FRACTION


def _profile(name: str, qmin: float, qmax: float, *, technique: str) -> SASProfile:
    q = np.geomspace(qmin, qmax, 30)
    intensity = 0.02 + 1e-4 * q ** -2
    return SASProfile(
        name=name,
        q=q,
        intensity=intensity,
        d_intensity=0.03 * intensity,
        d_q=np.full_like(q, np.nan),
        technique=technique,
        intensity_scale="Absolute",
    )


def _write_profile(path: Path, qmin: float, qmax: float) -> None:
    q = np.geomspace(qmin, qmax, 30)
    intensity = 0.02 + 1e-4 * q ** -2
    dint = 0.03 * intensity
    path.write_text(
        "\n".join(f"{qi:.12g} {ii:.12g} {di:.12g}" for qi, ii, di in zip(q, intensity, dint)),
        encoding="utf-8",
    )


def test_sld_calculator_starts_with_plain_tabs_and_plain_total() -> None:
    root = tk.Tk()
    root.withdraw()
    dialog = XRaySLDDialog.__new__(XRaySLDDialog)
    tk.Toplevel.__init__(dialog, root)
    try:
        host = tk.Frame(dialog)
        host.pack()
        dialog.body(host)
        assert [dialog.sld_notebook.tab(i, "text") for i in range(2)] == ["Pure material", "Mixture"]
        assert int(dialog.sld_notebook.grid_info()["row"]) == 0
        assert str(dialog.sld_notebook.cget("style")) == "SLD.TNotebook"
        # The dialog title already names the calculator: no duplicate probe heading label.
        top_labels = [
            child.cget("text")
            for child in host.winfo_children()
            if isinstance(child, tk.Label)
        ]
        assert dialog.probe_name not in top_labels
        assert isinstance(dialog.mixture_total_label, tk.Label)
        assert dialog.mixture_total_label.cget("background") == dialog.mixture_tab.cget("background")
        help_text = dialog._help_text()
        assert "Mass input is converted to volume" in help_text
        assert "homogeneous average" in help_text
        assert len(dialog._mixture_rows) == 2
        assert dialog.mixture_basis_var.get() == VOLUME_FRACTION
        dialog.calculate_mixture()
        assert "Effective SAXS SLD" in dialog.mixture_result_var.get()
        assert "Quartz" in dialog.mixture_result_var.get()
    finally:
        dialog.destroy()
        root.destroy()


def test_neutron_mixture_tab_uses_same_library_and_neutron_physics() -> None:
    root = tk.Tk()
    root.withdraw()
    dialog = NeutronSLDDialog.__new__(NeutronSLDDialog)
    tk.Toplevel.__init__(dialog, root)
    try:
        host = tk.Frame(dialog)
        host.pack()
        dialog.body(host)
        first = dialog._mixture_rows[0]
        second = dialog._mixture_rows[1]
        first["material"].set("Water")
        first["density"].set("0.997")
        first["fraction"].set("0.5")
        second["material"].set("Heavy water")
        second["density"].set("1.106")
        second["fraction"].set("0.5")
        dialog.calculate_mixture()
        assert "Effective SANS SLD" in dialog.mixture_result_var.get()
        assert "Heavy water" in dialog.mixture_result_var.get()
    finally:
        dialog.destroy()
        root.destroy()


def test_merge_profiles_button_is_shared_across_all_three_main_tabs() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        collections = [
            app.two_phase_tab.collection,
            app.three_phase_tab.collection,
            app.two_phase_models_tab.collection,
        ]
        for collection in collections:
            assert collection.merge_profiles_button.cget("text") == "Merge profiles"
            assert collection.merge_profiles_button.winfo_manager() == "pack"
    finally:
        app.destroy()


def test_merge_window_opens_without_preloaded_data_profiles() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        collection = app.two_phase_tab.collection
        assert collection.profiles == []
        with patch("gui.gui.MergeProfilesDialog") as merge_dialog:
            collection.open_merge_profiles()
        merge_dialog.assert_called_once()
        assert merge_dialog.call_args.args[1] == []
        manual = app._model_manual_supplement()
        assert "self-contained and batch-capable" in manual
        assert "Add sample" in manual
        assert "Data → Properties → Analysis" in manual
    finally:
        app.destroy()


def test_merge_dialog_imports_profiles_inside_window_and_sends_to_data(tmp_path, monkeypatch) -> None:
    root = tk.Tk()
    root.withdraw()
    sent: list[SASProfile] = []
    low = tmp_path / "sample_USANS.dat"
    high = tmp_path / "sample_SANS.dat"
    _write_profile(low, 1e-5, 4e-3)
    _write_profile(high, 1e-3, 0.2)
    answers = iter((str(low), str(high)))
    monkeypatch.setattr("gui.gui.filedialog.askopenfilename", lambda **_kwargs: next(answers))

    dialog = MergeProfilesDialog(root, [], "SANS", sent.append)
    try:
        root.update_idletasks()
        assert dialog.profiles == []
        assert dialog.import_a_button.cget("text") == "Import profile"
        assert dialog.import_b_button.cget("text") == "Import profile"
        dialog._import_profile("A")
        dialog._import_profile("B")
        assert len(dialog.profiles) == 2
        assert "sample_USANS" in dialog.profile_a_var.get()
        assert "sample_SANS" in dialog.profile_b_var.get()
        dialog.preview_merge()
        assert dialog._merge_result is not None
        assert "Overlap:" in dialog.diagnostics_var.get()
        dialog.send_merge()
        assert len(sent) == 1
        assert sent[0].reduction_state == "merged_reduced_1d"
    finally:
        if dialog.winfo_exists():
            dialog.destroy()
        root.destroy()


def test_merge_dialog_batches_selected_samples_and_matches_visualisation_rules(tmp_path, monkeypatch) -> None:
    root = tk.Tk()
    root.withdraw()
    sent: list[SASProfile] = []
    files = []
    for sample, factor in (("alpha", 1.0), ("beta", 1.2)):
        low = tmp_path / f"{sample}_USANS.dat"
        high = tmp_path / f"{sample}_SANS.dat"
        _write_profile(low, 1e-5, 4e-3)
        _write_profile(high, 1e-3, 0.2)
        if factor != 1.0:
            text = high.read_text(encoding="utf-8")
            rows = []
            for line in text.splitlines():
                q, intensity, dint = (float(value) for value in line.split())
                rows.append(f"{q:.12g} {intensity / factor:.12g} {dint / factor:.12g}")
            high.write_text("\n".join(rows), encoding="utf-8")
        files.extend((str(low), str(high)))
    answers = iter(files)
    monkeypatch.setattr("gui.gui.filedialog.askopenfilename", lambda **_kwargs: next(answers))

    dialog = MergeProfilesDialog(root, [], "SANS", sent.append)
    try:
        root.update_idletasks()
        first = dialog._pair_rows[0]
        second = dialog._add_sample_row()
        dialog._import_profile("A", first)
        dialog._import_profile("B", first)
        dialog._import_profile("A", second)
        dialog._import_profile("B", second)

        assert dialog.merge_button.cget("text") == "Merge"
        assert dialog.merge_button.cget("foreground") == "#3D6F9E"
        assert dialog.insert_button.cget("text") == "Insert"
        assert dialog.export_button.cget("text") == "Export"
        assert str(dialog.insert_button.cget("state")) == "disabled"
        assert str(dialog.export_button.cget("state")) == "disabled"
        assert not dialog.wm_transient()
        assert dialog.resizable() == (1, 1)
        assert dialog.shell.cget("background") == dialog.cget("background")
        assert dialog.settings_frame.cget("background") == dialog.cget("background")
        assert dialog.preview_host.cget("background") == "#FCFDFE"
        labels = [
            child.cget("text")
            for row in dialog._pair_rows
            for child in row["frame"].winfo_children()
            if isinstance(child, tk.Label)
        ]
        assert "Instrument mode" not in labels
        assert str(dialog.help_button.cget("image"))

        dialog.merge_selected()
        assert len(dialog._merge_results) == 2
        assert str(dialog.insert_button.cget("state")) == "normal"
        assert str(dialog.export_button.cget("state")) == "normal"
        assert dialog.preview_axes.get_xscale() == "log"
        assert dialog.preview_axes.get_yscale() == "log"
        assert dialog.preview_axes.get_xlabel() == "Q (Å⁻¹)"
        assert dialog.preview_axes.get_ylabel() == "I (cm⁻¹)"
        assert "Merged 2 selected samples" in dialog.diagnostics_var.get()

        dialog.insert_merged()
        assert len(sent) == 2
        assert {profile.name for profile in sent} == {"alpha_merged", "beta_merged"}
        assert all(profile.reduction_state == "merged_reduced_1d" for profile in sent)
        assert str(dialog.insert_button.cget("state")) == "disabled"
        assert "Data → Properties → Analysis" in dialog.diagnostics_var.get()

        export_dir = tmp_path / "exports"
        export_dir.mkdir()
        destinations = iter((export_dir / "alpha.csv", export_dir / "beta.xlsx"))
        save_calls = []

        def _save_as(**kwargs):
            save_calls.append(kwargs)
            return str(next(destinations))

        monkeypatch.setattr("gui.gui.filedialog.asksaveasfilename", _save_as)
        dialog.export_merge()
        assert (export_dir / "alpha.csv").exists()
        assert (export_dir / "beta.xlsx").exists()
        assert len(save_calls) == 2
        assert save_calls[0]["defaultextension"] == ".dat"
        assert save_calls[1]["defaultextension"] == ".dat"
        assert any(label == "CSV profile" for label, _pattern in save_calls[0]["filetypes"])
        assert any(label == "Excel workbook" for label, _pattern in save_calls[0]["filetypes"])

        help_text = dialog._help_text()
        assert "Add one row per sample" in help_text
        assert "original writable source format" in help_text
        assert "Save As" in help_text
        assert "Data table" in help_text
    finally:
        dialog.destroy()
        root.destroy()


def test_merge_dialog_compact_samples_scroll_and_native_window_controls() -> None:
    from types import SimpleNamespace

    root = tk.Tk()
    root.withdraw()
    dialog = MergeProfilesDialog(root, [], "SANS", lambda _profile: None)
    try:
        root.update_idletasks()
        first = dialog._pair_rows[0]
        # Sample name and fixed Profile A/B displays use the same widened
        # field width. Profile A/B are read-only rectangular entries rather
        # than combobox selectors and use the plain dialog background.
        assert int(first["sample_entry"].cget("width")) == 34
        assert int(first["profile_a_field"].cget("width")) == 34
        assert int(first["profile_b_field"].cget("width")) == 34
        assert isinstance(first["profile_a_field"], tk.Entry)
        assert isinstance(first["profile_b_field"], tk.Entry)
        assert str(first["profile_a_field"].cget("state")) == "readonly"
        assert str(first["profile_b_field"].cget("state")) == "readonly"
        assert first["sample_entry"].cget("background") == "#FFFFFF"
        assert str(first["sample_entry"].cget("state")) == "normal"
        assert first["profile_a_field"].cget("readonlybackground") == dialog.cget("background")
        assert first["profile_b_field"].cget("readonlybackground") == dialog.cget("background")
        assert first["sample_entry"].grid_info()["sticky"] == "w"
        assert first["profile_a_field"].grid_info()["sticky"] == "w"
        assert first["profile_b_field"].grid_info()["sticky"] == "w"

        # Samples and Merge settings are boxed while their headings are outside
        # the boxes on the plain workbench. Help is on the Samples header line.
        assert int(dialog.samples_section.cget("highlightthickness")) == 1
        assert dialog.samples_section.cget("background") == dialog.cget("background")
        assert dialog.samples_title.master is dialog.samples_header
        assert dialog.samples_title.master is not dialog.samples_section
        assert dialog.help_button.master is dialog.samples_header
        assert int(dialog.settings_section.cget("highlightthickness")) == 1
        assert dialog.settings_section.cget("background") == dialog.cget("background")
        assert dialog.settings_title.master is dialog.shell
        assert dialog.settings_title.master is not dialog.settings_section

        # Merge settings are compact, tightly grouped and aligned on one row.
        # Compact comboboxes still use the full-value popdown helper.
        assert tuple(dialog.reference_combo.cget("values")) == ("Profile A", "Profile B")
        assert dialog.reference_var.get() == "Profile B"
        assert int(dialog.reference_combo.cget("width")) == 10
        assert int(dialog.scaling_combo.cget("width")) == 15
        assert int(dialog.overlap_combo.cget("width")) == 15
        assert getattr(dialog.reference_combo, "_matsas_full_dropdown", False)
        assert getattr(dialog.scaling_combo, "_matsas_full_dropdown", False)
        assert getattr(dialog.overlap_combo, "_matsas_full_dropdown", False)
        assert int(dialog.reference_combo.master.grid_info()["row"]) == 0
        assert int(dialog.scaling_combo.master.grid_info()["row"]) == 0
        assert int(dialog.manual_factor_entry.master.grid_info()["row"]) == 0
        assert int(dialog.overlap_combo.master.grid_info()["row"]) == 0
        assert int(dialog.transition_entry.master.grid_info()["row"]) == 0
        assert dialog.reference_combo.pack_info()["anchor"] == "w"
        assert dialog.scaling_combo.pack_info()["anchor"] == "w"
        assert dialog.overlap_combo.pack_info()["anchor"] == "w"

        # Initial top-level width is deliberately balanced rather than the old
        # wide merge layout; native resize/maximise remain available.
        assert dialog.winfo_width() <= 820

        # No export-format selector remains in Merge settings; format choice is
        # made by the Save As dialog opened by Export.
        assert not hasattr(dialog, "export_format_combo")
        assert not hasattr(dialog, "export_format_var")

        first_height = int(float(dialog.sample_canvas.cget("height")))
        assert 1 < first_height < 178
        dialog._add_sample_row()
        root.update_idletasks()
        second_height = int(float(dialog.sample_canvas.cget("height")))
        assert second_height > first_height
        for _ in range(4):
            dialog._add_sample_row()
        root.update_idletasks()
        assert int(float(dialog.sample_canvas.cget("height"))) == 178

        dialog.sample_canvas.yview_moveto(0.0)
        root.update_idletasks()
        before = dialog.sample_canvas.yview()[0]
        event = SimpleNamespace(
            x_root=dialog.sample_canvas.winfo_rootx() + 5,
            y_root=dialog.sample_canvas.winfo_rooty() + 5,
            delta=-120,
            num=None,
        )
        assert dialog._on_sample_mousewheel(event) == "break"
        after = dialog.sample_canvas.yview()[0]
        assert after > before

        # Native title-bar controls remain available: no modal grab and no
        # application-imposed maximum size below the desktop working area.
        assert dialog.grab_current() is None
        max_width, max_height = dialog.maxsize()
        assert max_width > dialog.winfo_width()
        assert max_height > dialog.winfo_height()
        assert dialog.resizable() == (1, 1)

        # Bottom actions are permanently packed independently of preview growth
        # and all three have exactly the same requested dimensions.
        assert dialog.actions_frame.winfo_manager() == "pack"
        assert dialog.merge_button.winfo_manager() == "pack"
        assert dialog.insert_button.winfo_manager() == "pack"
        assert dialog.export_button.winfo_manager() == "pack"
        widths = {int(widget.cget("width")) for widget in (dialog.merge_button, dialog.insert_button, dialog.export_button)}
        heights = {int(widget.cget("height")) for widget in (dialog.merge_button, dialog.insert_button, dialog.export_button)}
        assert widths == {10}
        assert heights == {1}
        assert len({widget.winfo_reqwidth() for widget in (dialog.merge_button, dialog.insert_button, dialog.export_button)}) == 1
        assert len({widget.winfo_reqheight() for widget in (dialog.merge_button, dialog.insert_button, dialog.export_button)}) == 1

        # Notes requested for removal are kept only as internal diagnostics; no
        # diagnostics label is packed below Preview and the advisory settings
        # note is absent from direct shell children.
        shell_label_texts = [
            child.cget("text")
            for child in dialog.shell.winfo_children()
            if isinstance(child, tk.Label) and "text" in child.keys()
        ]
        assert not any("complementary q ranges" in str(text) for text in shell_label_texts)
        assert not any("Select one or more sample rows" in str(text) for text in shell_label_texts)
    finally:
        if dialog.winfo_exists():
            dialog.destroy()
        root.destroy()
