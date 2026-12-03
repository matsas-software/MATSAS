from __future__ import annotations

import gc
import os
import sys
import tkinter as tk
from pathlib import Path
from tkinter import ttk

import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from PIL import Image as PILImage

if sys.platform.startswith("linux") and not os.environ.get("DISPLAY"):
    pytest.skip(
        "Tk GUI tests require a display; run with xvfb-run on headless Linux.",
        allow_module_level=True,
    )

from gui import gui
from gui.gui import CompactNavigationToolbar, ThreePhaseTab, TwoPhaseTab
from gui.io import read_profile_file

DEMO = Path(__file__).resolve().parents[1] / "examples" / "demo_data"


@pytest.fixture
def root(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)
    window = tk.Tk()
    window.withdraw()
    yield window
    window.destroy()
    plt.close("all")
    gc.collect()


def test_two_phase_multiselection_metadata_and_analysis(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    first = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    second = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    first.name = "dry_1"
    second.name = "dry_2"
    for profile in (first, second):
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 0.0

    tab.collection.set_profiles([first, second], [0, 1])
    tab.collection.tree.selection_set(("0", "1"))
    tab.collection._selection_changed()
    assert len(tab.collection._metadata_rows) == 0
    tab.collection.apply_selection_to_properties()
    assert len(tab.collection._metadata_rows) == 2

    for pressure, row in enumerate(tab.collection._metadata_rows.values(), start=1):
        row["vars"]["pressure"].set(str(pressure))
    tab.collection.apply_metadata()
    assert first.pressure_mpa == 1.0
    assert second.pressure_mpa == 2.0

    tab.analyze_selected()
    assert first.analysis is not None
    assert second.analysis is not None


def test_three_phase_multiselection_analysis(root: tk.Tk) -> None:
    tab = ThreePhaseTab(root)
    reference = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    reference.sld1_1e6_a2 = 4.17
    reference.sld2_1e6_a2 = 0.0
    reference.is_reference = True
    tab.reference_frame.set_reference(reference, True)

    profiles = []
    for filename, pressure in (
        ("sandstone_2.4MPa.csv", 2.4),
        ("sandstone_1.5MPa.csv", 1.5),
        ("sandstone_0.7MPa.csv", 0.7),
    ):
        profile = read_profile_file(DEMO / filename)
        profile.pressure_mpa = pressure
        profile.temperature_c = 50.0
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 6.20
        profile.sld3_1e6_a2 = 0.30
        profiles.append(profile)

    tab.collection.set_profiles(profiles, [0, 1, 2])
    tab.collection.tree.selection_set(("0", "1", "2"))
    tab.collection._selection_changed()
    assert len(tab.collection._metadata_rows) == 0
    tab.collection.apply_selection_to_properties()
    assert len(tab.collection._metadata_rows) == 3

    tab.analyze_selected()
    assert all(profile.analysis is not None for profile in profiles)
    recovered = [
        profile.analysis.results["phase3_volume_fraction"] for profile in profiles
    ]
    assert recovered == pytest.approx([0.02, 0.06, 0.10], abs=3e-4)


def test_toolbar_order(root: tk.Tk) -> None:
    figure = Figure()
    axis = figure.add_subplot(111)
    axis.plot([1.0, 2.0], [1.0, 4.0])
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    assert list(toolbar._buttons) == [
        "fit_options",
        "range_labels",
        "legend",
        "logo",
        "home",
        "back",
        "forward",
        "pan",
        "zoom_rect",
        "zoom_in",
        "zoom_out",
        "axes",
        "titles",
        "style",
        "save_data",
        "save_figure",
    ]
    original_limits = axis.get_xlim()
    toolbar.zoom_in()
    zoomed_limits = axis.get_xlim()
    assert zoomed_limits != original_limits
    toolbar.back()
    assert axis.get_xlim() == pytest.approx(original_limits)
    toolbar.forward()
    assert axis.get_xlim() == pytest.approx(zoomed_limits)


def test_display_all_keeps_plot_and_properties_selection_independent(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    profiles = []
    for index in range(3):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = f"sample_{index + 1}"
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 0.0
        profiles.append(profile)
    tab.collection.set_profiles(profiles)
    tab.collection.restore_selection([])
    tab.collection.display_all()
    assert not hasattr(tab.collection, "show_all_button")
    assert len(tab.collection.displayed_profiles()) == 3
    assert len(tab.collection.selected_profiles()) == 0
    assert len(tab.collection._metadata_rows) == 0
    assert tab.collection.tree.heading("plot", "text") == "□"
    tab.collection.toggle_select_all()
    assert tab.collection.tree.heading("plot", "text") == "■"
    assert len(tab.collection.displayed_profiles()) == 3
    assert all(
        tab.collection.tree.set(item, "plot") == "■"
        for item in tab.collection.tree.get_children()
    )
    tab.collection.apply_selection_to_properties()
    assert len(tab.collection.selected_profiles()) == 3
    assert len(tab.collection._metadata_rows) == 3


def test_analysis_actions_are_at_bottom(root: tk.Tk) -> None:
    two_phase = TwoPhaseTab(root)
    three_phase = ThreePhaseTab(root)
    assert two_phase.analysis_action_bar.pack_info()["side"] == "bottom"
    assert three_phase.analysis_action_bar.pack_info()["side"] == "bottom"


def test_all_displayed_profiles_show_their_fit_curves(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    profiles = []
    for index in range(2):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = f"fit_sample_{index + 1}"
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 0.0
        profiles.append(profile)

    tab.collection.set_profiles(profiles, [0, 1])
    tab.collection.tree.selection_set(("0", "1"))
    tab.analyze_selected()
    tab.plot_panel.show_profiles(profiles)

    labels = tab.plot_panel.corrected_axis.get_legend_handles_labels()[1]
    for profile in profiles:
        assert profile.name in labels
        assert f"{profile.name} · Guinier" in labels
        assert f"{profile.name} · Fractal" in labels
        assert f"{profile.name} · Porod" in labels


def test_plot_checkboxes_create_additive_batch_selection(root: tk.Tk) -> None:
    from types import SimpleNamespace

    tab = TwoPhaseTab(root)
    tab.pack(fill="both", expand=True)
    profiles = []
    for index in range(2):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = f"checkbox_{index + 1}"
        profiles.append(profile)
    tab.collection.set_profiles(profiles)
    tab.collection.restore_selection([])
    root.deiconify()
    root.update_idletasks()
    root.update()

    for item in ("0", "1"):
        x, y, width, height = tab.collection.tree.bbox(item, "plot")
        result = tab.collection._tree_click(
            SimpleNamespace(x=x + width // 2, y=y + height // 2)
        )
        assert result == "break"

    assert len(tab.collection.displayed_profiles()) == 2
    assert len(tab.collection.selected_profiles()) == 0
    assert len(tab.collection._metadata_rows) == 0
    tab.collection.toggle_select_all()
    tab.collection.apply_selection_to_properties()
    assert len(tab.collection.selected_profiles()) == 2
    assert len(tab.collection._metadata_rows) == 2
    root.withdraw()


def test_three_phase_show_all_populates_every_data_row(root: tk.Tk) -> None:
    tab = ThreePhaseTab(root)
    profiles = []
    for index, filename in enumerate(
        ("sandstone_2.4MPa.csv", "sandstone_1.5MPa.csv", "sandstone_0.7MPa.csv"),
        start=1,
    ):
        profile = read_profile_file(DEMO / filename)
        profile.name = f"three_phase_{index}"
        profiles.append(profile)
    tab.collection.set_profiles(profiles)
    tab.collection.restore_selection([])
    assert tab.inspector_tabs.tab(1, "text") == "Data"
    assert tab.collection.sample_title.cget("text") == "Three-phase samples"
    tab.collection.display_all()
    assert tab.collection.sample_count.cget("text") == "No samples selected"
    assert len(tab.collection.displayed_profiles()) == 3
    assert len(tab.collection.selected_profiles()) == 0
    assert len(tab.collection._metadata_rows) == 0
    tab.collection.toggle_select_all()
    tab.collection.apply_selection_to_properties()
    assert len(tab.collection.selected_profiles()) == 3
    assert len(tab.collection._metadata_rows) == 3


def test_analyze_selected_automatically_displays_selected_batch(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    profiles = []
    for index in range(2):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = f"auto_display_{index + 1}"
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 0.0
        profiles.append(profile)
    tab.collection.set_profiles(profiles)
    tab.collection.tree.selection_set(("0", "1"))
    tab.collection._selection_changed()
    assert tab.collection.displayed_profiles() == []

    tab.analyze_selected()

    assert tab.collection.displayed_profiles() == profiles
    labels = tab.plot_panel.corrected_axis.get_legend_handles_labels()[1]
    assert "auto_display_1 · Guinier" in labels
    assert "auto_display_2 · Guinier" in labels


def test_toolbar_groups_use_visual_separators_and_local_tooltips(root: tk.Tk) -> None:
    figure = Figure()
    axis = figure.add_subplot(111)
    axis.plot([1.0, 2.0], [1.0, 4.0])
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    assert (
        sum(isinstance(child, ttk.Separator) for child in toolbar.winfo_children()) == 3
    )
    assert len(toolbar._tooltips) == 16


def test_formatted_help_viewer_renders_structure_and_equation(root: tk.Tk) -> None:
    from gui.gui import FormattedHelpWindow

    markdown = """# Manual\n\n## Equation\n\n#### Detailed model\n\nInline \\(R_g\\) is formatted.\n\n$$\nQ = 2\\pi^2 \\phi_1 \\phi_2 (\\rho_1-\\rho_2)^2\n$$\n\n- First item\n"""
    viewer = FormattedHelpWindow(root, "Manual", markdown)
    root.update_idletasks()
    assert viewer.toc.exists("1")
    assert viewer.toc.exists("2")
    assert viewer.toc.exists("3")
    assert viewer.toc.parent("2") == "1"
    assert viewer.toc.parent("3") == "2"
    assert viewer.viewer.index(viewer._heading_marks["1"]) != viewer.viewer.index(
        viewer._heading_marks["2"]
    )
    assert len(viewer._images) >= 2
    rendered_text = viewer.viewer.get("1.0", "end")
    assert "####" not in rendered_text
    assert r"\(" not in rendered_text
    viewer.destroy()


def test_application_title_shows_only_matsas_2_brand(root: tk.Tk) -> None:
    from gui.gui import SANSApplication

    app = SANSApplication()
    app.withdraw()
    assert app.title().startswith("MATSAS ·")
    assert "2.6.0" not in app.title()
    app.destroy()


def test_samples_tabs_headers_counts_and_drag_sort(root: tk.Tk) -> None:
    from types import SimpleNamespace

    tab = TwoPhaseTab(root)
    tab.pack(fill="both", expand=True)
    profiles = []
    for name in ("alpha", "beta", "gamma"):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = name
        profiles.append(profile)
    tab.collection.set_profiles(profiles)
    assert tab.inspector_tabs.tab(0, "text") == "Data"
    assert tab.collection.sample_title.cget("text") == "Two-phase samples"
    assert str(tab.collection.tree.heading("plot", "anchor")) == "center"
    assert str(tab.collection.tree.heading("name", "anchor")) == "w"
    assert str(tab.collection.tree.heading("points", "anchor")) == "w"

    tab.collection.tree.selection_set(("0", "1"))
    tab.collection._selection_changed()
    assert tab.collection.sample_count.cget("text") == "2 selected"
    assert tab.collection.metadata_count.cget("text") == "No samples applied"
    tab.collection.apply_selection_to_properties()
    assert tab.collection.metadata_count.cget("text") == "2 applied"
    tab.inspector_tabs.select(0)

    root.deiconify()
    # A full update (not only idle tasks) so the table is mapped and laid out before
    # row positions are read; on Windows it is still unmapped after idle tasks.
    root.update()
    # Press on row 0, then scroll row 2 into view before dragging onto it, as the
    # table autoscrolls for a user. This keeps the test independent of how many
    # rows fit on screen at the display's resolution and scaling.
    tree = tab.collection.tree
    tree.see("0")
    root.update()
    x0, y0, w0, h0 = tree.bbox("0", "name")
    tab.collection._tree_press(SimpleNamespace(x=x0 + w0 // 2, y=y0 + h0 // 2))
    tree.see("2")
    root.update()
    x2, y2, w2, h2 = tree.bbox("2", "name")
    tab.collection._tree_drag(SimpleNamespace(x=x2 + w2 // 2, y=y2 + h2 // 2))
    tab.collection._tree_release(SimpleNamespace())
    assert [profile.name for profile in tab.collection.profiles] == [
        "beta",
        "gamma",
        "alpha",
    ]
    root.withdraw()


def test_data_clipboard_round_trip_and_bottom_actions(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch
) -> None:
    tab = TwoPhaseTab(root)
    first = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    second = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    first.name, second.name = "one", "two"
    first.sld1_1e6_a2 = second.sld1_1e6_a2 = 4.17
    first.sld2_1e6_a2 = second.sld2_1e6_a2 = 0.0
    tab.collection.set_profiles([first, second])
    tab.collection.tree.selection_set(("0", "1"))
    tab.collection._selection_changed()
    tab.collection.copy_metadata_to_clipboard()
    copied = tab.collection.clipboard_get()
    assert "pressure_MPa" in copied
    assert "one" in copied and "two" in copied
    assert len(tab.collection._data_icon_images) == 3

    updated = "name\tpressure_MPa\ttemperature_C\tSLD1\tSLD2\none\t3\t50\t4.17\t0\ntwo\t4\t50\t4.17\t0\n"
    tab.collection.clipboard_clear()
    tab.collection.clipboard_append(updated)
    tab.collection.paste_metadata_from_clipboard()
    assert first.pressure_mpa == 3.0
    assert second.pressure_mpa == 4.0


def test_plot_display_options_control_fits_labels_and_legend(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    profile.name = "display_options"
    profile.sld1_1e6_a2 = 4.17
    profile.sld2_1e6_a2 = 0.0
    tab.collection.set_profiles([profile], [0])
    tab.collection.tree.selection_set("0")
    tab.analyze_selected()
    tab.plot_panel.show_profiles([profile])

    labels = tab.plot_panel.corrected_axis.get_legend_handles_labels()[1]
    assert "display_options · Guinier" in labels
    assert tab.plot_panel.corrected_axis.get_legend() is not None
    assert len(tab.plot_panel.corrected_axis.texts) >= 1

    tab.plot_panel.fit_vars["Guinier"].set(False)
    tab.plot_panel.range_label_vars["Guinier"].set(False)
    tab.plot_panel.legend_on.set(False)
    tab.plot_panel._redraw_display_options()
    labels = tab.plot_panel.corrected_axis.get_legend_handles_labels()[1]
    assert "display_options · Guinier" not in labels
    assert tab.plot_panel.corrected_axis.get_legend() is None


def test_results_and_help_zoom_percentages_update(root: tk.Tk) -> None:
    from gui.gui import FormattedHelpWindow, PlotResultsPanel

    panel = PlotResultsPanel(root)
    panel._change_result_font(0.1)
    assert panel.result_zoom_var.get() == "110%"
    panel._change_result_font(-0.2)
    assert panel.result_zoom_var.get() == "90%"

    viewer = FormattedHelpWindow(root, "Manual", "# Manual\n\nText")
    viewer._change_font(0.1)
    assert viewer.zoom_var.get() == "110%"
    viewer._reset_font()
    assert viewer.zoom_var.get() == "100%"
    viewer.destroy()


def test_focus_elements_removed_from_buttons_and_tabs(root: tk.Tk) -> None:
    from gui.gui import SANSApplication

    app = SANSApplication()
    app.withdraw()
    style = ttk.Style(app)

    def elements(layout):
        found = []
        for element, options in layout:
            found.append(element)
            found.extend(elements(options.get("children", [])))
        return found

    assert not any(
        name.lower().endswith(".focus") for name in elements(style.layout("TButton"))
    )
    assert not any(
        name.lower().endswith(".focus")
        for name in elements(style.layout("Inspector.TNotebook.Tab"))
    )
    app.destroy()


def test_save_data_uses_active_view_content(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    tab = TwoPhaseTab(root)
    profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    profile.name = "save_view"
    profile.sld1_1e6_a2 = 4.17
    profile.sld2_1e6_a2 = 0.0
    tab.collection.set_profiles([profile], [0])
    tab.collection.tree.selection_set("0")
    tab.analyze_selected()
    tab.plot_panel.show_profiles([profile])

    measured = tmp_path / "measured.txt"
    monkeypatch.setattr(
        gui.filedialog, "asksaveasfilename", lambda **kwargs: str(measured)
    )
    tab.plot_panel.save_visible_data("measured")
    text = measured.read_text(encoding="utf-8")
    assert "I_measured_cm-1" in text
    assert "I_analysed_cm-1" not in text

    analysed = tmp_path / "analysed.txt"
    monkeypatch.setattr(
        gui.filedialog, "asksaveasfilename", lambda **kwargs: str(analysed)
    )
    tab.plot_panel.save_visible_data("analysed")
    text = analysed.read_text(encoding="utf-8")
    assert "I_analysed_cm-1" in text
    assert "I_guinier_fit_cm-1" in text
    assert "I_measured_cm-1" not in text


def test_toolbar_status_area_is_coordinate_only(root: tk.Tk) -> None:
    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    toolbar.set_message("pan/zoom")
    assert toolbar._message_label.cget("text") == ""
    toolbar.set_message("x=0.01 y=12.3")
    assert toolbar._message_label.cget("text") == "x=0.01 y=12.3"


def test_project_round_trip_preserves_sample_order(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gui.gui import SANSApplication

    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)
    first = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    second = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    first.name, second.name = "second_in_order", "first_in_order"

    app = SANSApplication()
    app.withdraw()
    app.two_phase_tab.collection.set_profiles([first, second], [0])
    project = tmp_path / "ordered.matsas"
    assert app._write_project(project)
    app.destroy()

    restored = SANSApplication()
    restored.withdraw()
    monkeypatch.setattr(
        gui.filedialog, "askopenfilename", lambda **kwargs: str(project)
    )
    restored.open_project()
    assert [profile.name for profile in restored.two_phase_tab.collection.profiles] == [
        "second_in_order",
        "first_in_order",
    ]
    restored.destroy()


def _descendants(widget: tk.Misc):
    for child in widget.winfo_children():
        yield child
        yield from _descendants(child)


def test_release_26_labels_controls_and_black_plot_boxes(root: tk.Tk) -> None:
    from gui.gui import (
        APP_NAME,
        APP_RELEASE,
        APP_VERSION,
        CHECKED,
        UNCHECKED,
    )

    assert APP_NAME == "MATSAS"
    assert APP_VERSION == "2026.1.0"
    assert APP_RELEASE == "R2026.1"
    assert CHECKED == "■"
    assert UNCHECKED == "□"

    two = TwoPhaseTab(root)
    three = ThreePhaseTab(root)
    assert [two.inspector_tabs.tab(i, "text") for i in range(3)] == [
        "Data",
        "Properties",
        "Analysis",
    ]
    assert [three.inspector_tabs.tab(i, "text") for i in range(4)] == [
        "Reference",
        "Data",
        "Properties",
        "Analysis",
    ]

    two_button_texts = [
        child.cget("text")
        for child in _descendants(two)
        if isinstance(child, ttk.Button)
    ]
    three_button_texts = [
        child.cget("text")
        for child in _descendants(three)
        if isinstance(child, ttk.Button)
    ]
    assert "Insert profile" in two_button_texts
    assert "Merge profiles" in two_button_texts
    assert "Insert properties" in two_button_texts
    assert two_button_texts.count("Analyse") == 1
    assert (
        "Analyse selected" not in two_button_texts
        and "Analyse all" not in two_button_texts
    )
    assert "Insert reference" in three_button_texts
    assert three_button_texts.count("Analyse") == 1
    assert "Analyse reference + all" not in three_button_texts


def test_sample_and_properties_counts_are_opposed_and_columns_fit(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    tab.pack(fill="both", expand=True)
    profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    tab.collection.set_profiles([profile])
    root.deiconify()
    root.geometry("900x650")
    root.update_idletasks()
    root.update()

    tab.collection.tree.selection_set("0")
    tab.collection._selection_changed()
    assert tab.collection.sample_title.pack_info()["side"] == "left"
    assert tab.collection.sample_count.pack_info()["side"] == "right"
    assert tab.collection.metadata_count.pack_info()["side"] == "right"

    tree_width = tab.collection.tree.winfo_width()
    used = sum(
        int(tab.collection.tree.column(column, "width"))
        for column in ("plot", "name", "points")
    )
    assert used <= tree_width + 3
    root.withdraw()


def test_black_checkbox_widget_and_popup_toggle(root: tk.Tk) -> None:
    from gui.gui import BlackCheckbutton

    variable = tk.BooleanVar(master=root, value=False)
    control = BlackCheckbutton(root, text="Option", variable=variable)
    assert control.indicator.cget("text") == "□"
    control._toggle()
    assert variable.get() is True
    assert control.indicator.cget("text") == "■"

    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    toolbar._show_fit_popup()
    assert toolbar._popup is not None
    assert toolbar._popup_owner == "fit_options"
    popup_labels = [
        child.cget("text")
        for child in _descendants(toolbar._popup)
        if isinstance(child, ttk.Label)
    ]
    assert "Fitted curves" not in popup_labels
    assert any(
        isinstance(child, BlackCheckbutton) for child in _descendants(toolbar._popup)
    )
    toolbar._show_fit_popup()
    assert toolbar._popup is None

    toolbar._show_legend_popup()
    assert toolbar._popup is not None
    combos = [
        child
        for child in _descendants(toolbar._popup)
        if isinstance(child, ttk.Combobox)
    ]
    assert len(combos) == 1
    combos[0].set("Right top")
    combos[0].event_generate("<<ComboboxSelected>>")
    assert toolbar.legend_location.get() == "Right top"
    assert toolbar._popup is not None
    toolbar._close_popup()


def test_toolbar_tooltips_are_brief_and_icons_are_24px(root: tk.Tk) -> None:
    from PIL import Image

    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    assert [tip.text for tip in toolbar._tooltips] == [
        "Plot elements",
        "Label",
        "Legend",
        "MATSAS logo",
        "Reset",
        "Backward",
        "Forward",
        "Move",
        "Zoom",
        "Zoom in",
        "Zoom out",
        "Axes",
        "Titles",
        "Style",
        "Save data",
        "Save figure",
    ]
    assets = Path(__file__).resolve().parents[1] / "assets"
    for filename in (
        "toolbar_fits.png",
        "toolbar_labels.png",
        "toolbar_legend.png",
        "toolbar_logo.png",
        "toolbar_axes.png",
        "toolbar_titles.png",
        "toolbar_style.png",
        "data_copy.png",
        "data_paste.png",
        "data_save_text.png",
        "results_increase.png",
        "results_decrease.png",
        "results_save.png",
    ):
        assert Image.open(assets / filename).size == (24, 24)


def test_manual_zoom_entry_and_result_zoom_entry_clamp(root: tk.Tk) -> None:
    from gui.gui import FormattedHelpWindow, PlotResultsPanel

    panel = PlotResultsPanel(root)
    panel.result_zoom_var.set("240%")
    panel._apply_result_zoom()
    assert panel.result_zoom_var.get() == "200%"
    panel.result_zoom_var.set("45")
    panel._apply_result_zoom()
    assert panel.result_zoom_var.get() == "50%"
    panel.result_zoom_var.set("135%")
    panel._apply_result_zoom()
    assert panel.result_zoom_var.get() == "135%"

    viewer = FormattedHelpWindow(root, "Manual", "# Manual\n\nText")
    viewer.zoom_var.set("250")
    viewer._apply_zoom()
    assert viewer.zoom_var.get() == "200%"
    viewer.zoom_var.set("40%")
    viewer._apply_zoom()
    assert viewer.zoom_var.get() == "50%"
    viewer.zoom_var.set("125")
    viewer._apply_zoom()
    assert viewer.zoom_var.get() == "125%"
    viewer.destroy()


def test_export_results_uses_user_chosen_folder_and_data_initialdir(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    tab = TwoPhaseTab(root)
    profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    profile.sld1_1e6_a2 = 4.17
    profile.sld2_1e6_a2 = 0.0
    tab.collection.set_profiles([profile])
    tab.collection.tree.selection_set("0")
    tab.analyze_selected()

    destination = tmp_path / "chosen"
    destination.mkdir()
    captured = {}

    def choose(**kwargs):
        captured.update(kwargs)
        return str(destination)

    monkeypatch.setattr(gui.filedialog, "askdirectory", choose)
    tab.export_reports()
    assert Path(captured["initialdir"]) == profile.source_path.parent
    assert (destination / "two_phase_batch_summary.csv").exists()


def test_windows_app_identity_helper_is_present(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import ctypes

    from gui import gui as gui_module

    calls = []

    class Shell:
        def SetCurrentProcessExplicitAppUserModelID(self, value):
            calls.append(value)

    class Windll:
        shell32 = Shell()

    monkeypatch.setattr(gui_module.sys, "platform", "win32")
    monkeypatch.setattr(ctypes, "windll", Windll(), raising=False)
    gui_module._set_windows_app_user_model_id()
    assert calls == ["AmirsamanRezaeyan.MATSAS"]


def test_release_27_fit_labels_are_single_per_type_and_larger(root: tk.Tk) -> None:
    tab = TwoPhaseTab(root)
    profiles = []
    for index in range(2):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = f"label_{index}"
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 0.0
        profiles.append(profile)
    tab.collection.set_profiles(profiles, [0, 1])
    tab.collection.tree.selection_set(("0", "1"))
    tab.analyze_selected()
    tab.plot_panel.show_profiles(profiles)
    texts = [text.get_text() for text in tab.plot_panel.corrected_axis.texts]
    assert texts.count("Guinier") <= 1
    assert texts.count("Fractal") <= 1
    assert texts.count("Porod") <= 1
    label_artists = [
        text
        for text in tab.plot_panel.corrected_axis.texts
        if text.get_text() in {"Guinier", "Fractal", "Porod"}
    ]
    assert all(text.get_fontsize() >= 8.0 for text in label_artists)
    # Fit-title boxes remain legible; transparency applies to the shaded fit ranges.
    assert all(text.get_bbox_patch().get_alpha() >= 0.80 for text in label_artists)
    shaded_ranges = [
        patch
        for patch in tab.plot_panel.corrected_axis.patches
        if patch.get_label() == "_nolegend_"
    ]
    assert shaded_ranges
    assert all(patch.get_alpha() == pytest.approx(0.03) for patch in shaded_ranges)


def test_release_27_popup_controls_and_graph_editor(root: tk.Tk) -> None:
    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    graph_options = {
        "x_label": tk.StringVar(master=root, value="Q"),
        "y_label": tk.StringVar(master=root, value="I"),
        "x_scale": tk.StringVar(master=root, value="Log"),
        "y_scale": tk.StringVar(master=root, value="Log"),
        "title_measured": tk.StringVar(master=root, value="Measured"),
        "title_analysed": tk.StringVar(master=root, value="Analysed"),
        "title_compare_measured": tk.StringVar(master=root, value="Measured"),
        "title_compare_analysed": tk.StringVar(master=root, value="Analysed"),
        "grid_major": tk.BooleanVar(master=root, value=True),
        "grid_minor": tk.BooleanVar(master=root, value=True),
        "font_family": tk.StringVar(master=root, value="Segoe UI"),
        "font_size": tk.StringVar(master=root, value="8"),
        "title_size": tk.StringVar(master=root, value="9"),
        "line_width": tk.StringVar(master=root, value="0.9"),
        "marker_size": tk.StringVar(master=root, value="2.4"),
        "palette": tk.StringVar(master=root, value="Automatic"),
    }
    toolbar = CompactNavigationToolbar(
        canvas, root, lambda: None, graph_options=graph_options
    )
    toolbar._show_fit_popup()
    root.update()
    assert toolbar._popup is not None
    toolbar._show_fit_popup()
    assert toolbar._popup is None
    toolbar._show_axis_popup()
    assert toolbar._popup_owner == "axes"
    toolbar._show_titles_popup()
    assert toolbar._popup_owner == "titles"
    toolbar._show_style_popup()
    assert toolbar._popup_owner == "style"
    toolbar._close_popup()


def test_release_27_denoising_controls_and_plain_fit_headers(root: tk.Tk) -> None:
    frame = gui.AnalysisSettingsFrame(root)
    labels = [
        child.cget("text")
        for child in _descendants(frame)
        if isinstance(child, ttk.Label)
    ]
    assert "Q min" in labels and "Q max" in labels
    assert "Qₘᵢₙ" not in labels and "Qₘₐₓ" not in labels
    frame.denoise_enabled.set(True)
    frame.denoise_qmin.set("0.02")
    frame.denoise_qmax.set("0.08")
    frame.denoise_strength.set("55")
    settings = frame.get_settings()
    assert settings.denoise_enabled is True
    assert settings.denoise_qmin == pytest.approx(0.02)
    assert settings.denoise_qmax == pytest.approx(0.08)
    assert settings.denoise_strength == pytest.approx(55.0)


def test_release_2026_2_cutoff_note_and_denoising_entries_are_active(
    root: tk.Tk,
) -> None:
    frame = gui.AnalysisSettingsFrame(root)
    labels = [
        child.cget("text")
        for child in _descendants(frame)
        if isinstance(child, ttk.Label)
    ]
    assert "Only retained Q data are corrected, fitted and integrated." in labels
    assert "Apply local polynomial smoothing" in labels
    assert "Local polynomial smoothing." not in labels
    assert str(frame.denoise_qmin_entry.cget("state")) == "normal"
    assert str(frame.denoise_qmax_entry.cget("state")) == "normal"
    frame.denoise_qmin_entry.insert(0, "0.015")
    frame.denoise_qmax_entry.insert(0, "0.095")
    assert frame.denoise_qmin.get() == "0.015"
    assert frame.denoise_qmax.get() == "0.095"


def test_empty_and_unanalysed_axes_use_initial_limits_without_constraining_measured_data(
    root: tk.Tk,
) -> None:
    panel = gui.PlotResultsPanel(root)

    for axis in panel._all_axes:
        assert axis.get_xlim() == pytest.approx((1e-3, 1e0))
        assert axis.get_ylim() == pytest.approx((1e0, 1e3))

    profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    panel.show_profiles([profile])

    q = profile.q[(profile.q > 0)]
    intensity = profile.intensity[(profile.intensity > 0)]
    for axis in (panel.compare_original_axis, panel.original_axis):
        x_min, x_max = axis.get_xlim()
        y_min, y_max = axis.get_ylim()
        assert x_min <= float(q.min())
        assert x_max >= float(q.max())
        assert y_min <= float(intensity.min())
        assert y_max >= float(intensity.max())

    for axis in (panel.compare_corrected_axis, panel.corrected_axis):
        assert axis.get_xlim() == pytest.approx((1e-3, 1e0))
        assert axis.get_ylim() == pytest.approx((1e0, 1e3))


def test_release_2026_2_popup_is_embedded_and_anchored_below_icon(root: tk.Tk) -> None:
    root.deiconify()
    root.geometry("1100x700+10+10")
    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    toolbar.pack(fill="x")
    root.update_idletasks()
    root.update()
    toolbar._show_range_label_popup()
    root.update_idletasks()
    root.update()
    assert toolbar._popup is not None
    assert toolbar._popup.winfo_toplevel() is root
    button = toolbar._buttons["range_labels"]
    expected_y = button.winfo_rooty() - root.winfo_rooty() + button.winfo_height()
    assert toolbar._popup.winfo_y() >= expected_y - 2
    assert toolbar._popup.winfo_x() >= 0
    assert (
        toolbar._popup.winfo_x() + toolbar._popup.winfo_width()
        <= root.winfo_width() + 2
    )
    assert (
        toolbar._popup.winfo_y() + toolbar._popup.winfo_height()
        <= root.winfo_height() + 2
    )
    toolbar._close_popup()
    root.withdraw()


def test_release_2026_3_range_transparency_and_advanced_style_options(
    root: tk.Tk,
) -> None:
    panel = gui.PlotResultsPanel(root)
    assert len(gui.COMMON_FONTS) >= 20
    panel.graph_options["range_transparency"].set("70")
    assert 1.0 - panel._graph_alpha("range_transparency", 97.0) == pytest.approx(0.30)
    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(
        canvas, root, lambda: None, graph_options=panel.graph_options
    )
    toolbar._show_style_popup()
    root.update_idletasks()
    assert toolbar._popup is not None
    notebook_widgets = [
        child
        for child in _descendants(toolbar._popup)
        if isinstance(child, ttk.Notebook)
    ]
    assert notebook_widgets
    notebook = notebook_widgets[0]
    assert [notebook.tab(index, "text") for index in range(notebook.index("end"))] == [
        "Text",
        "Data & fits",
        "Grid & canvas",
        "Legend & labels",
    ]
    assert "marker_style" in panel.graph_options
    assert "major_grid_color" in panel.graph_options
    assert "legend_font_color" in panel.graph_options
    assert "label_box_face_color" in panel.graph_options
    toolbar._close_popup()


def test_release_2026_3_about_and_label_popup_wording(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch
) -> None:
    from gui.gui import SANSApplication

    captured: dict[str, str] = {}
    app = SANSApplication()
    app.withdraw()
    monkeypatch.setattr(
        app,
        "_show_text_window",
        lambda title, text: captured.update(title=title, text=text),
    )
    app._show_about()
    assert captured["title"] == "About MATSAS"
    assert captured["text"].startswith("MATSAS\nRelease R2026.1\nNov 2026\n")
    app.destroy()

    figure = Figure()
    figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    toolbar.pack(fill="x")
    toolbar._show_range_label_popup()
    root.update_idletasks()
    labels = [
        str(child.cget("text"))
        for child in _descendants(toolbar._popup)
        if isinstance(child, ttk.Label)
    ]
    assert "Transparency %" in labels
    assert not any(
        "opaque" in label.lower() or "transparent" in label.lower() for label in labels
    )
    toolbar._close_popup()


def test_release_2026_2_official_logo_assets_are_embedded() -> None:
    from PIL import Image

    assets = Path(__file__).resolve().parents[1] / "assets"
    logo = Image.open(assets / "matsas_logo.png")
    icon_png = Image.open(assets / "matsas_icon.png")
    assert logo.size == (512, 512)
    assert icon_png.size == (256, 256)
    assert (assets / "matsas_icon.ico").stat().st_size > 10000


def test_release_2026_2_project_preserves_graph_style(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gui.gui import SANSApplication

    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)

    app = SANSApplication()
    app.withdraw()
    options = app.two_phase_tab.plot_panel.graph_options
    options["range_transparency"].set("72")
    options["marker_style"].set("Diamond")
    options["title_font_family"].set("Cambria")
    project = tmp_path / "styled.matsas"
    assert app._write_project(project)
    app.destroy()

    restored = SANSApplication()
    restored.withdraw()
    monkeypatch.setattr(
        gui.filedialog, "askopenfilename", lambda **kwargs: str(project)
    )
    restored.open_project()
    restored_options = restored.two_phase_tab.plot_panel.graph_options
    assert restored_options["range_transparency"].get() == "72"
    assert restored_options["marker_style"].get() == "Diamond"
    assert restored_options["title_font_family"].get() == "Cambria"
    restored.destroy()


def test_results_graph_tab_and_report_tab_are_professional_workspace_views(
    root: tk.Tk,
) -> None:
    panel = gui.PlotResultsPanel(root)
    assert [
        panel.workspace.tab(index, "text")
        for index in range(panel.workspace.index("end"))
    ] == [
        "Compare",
        "Measured",
        "Analysed",
        "Results",
        "Report",
    ]
    assert tuple(panel.result_source_combo.cget("values")) == (
        "Two-phase Invariant",
        "Three-phase Invariant",
        "Scattering Models",
    )
    assert "Phase 2 volume fraction" in tuple(panel.result_metric_combo.cget("values"))
    assert "Pressure (MPa)" in tuple(panel.result_property_combo.cget("values"))
    assert panel.results_selector_icon.winfo_exists()
    assert list(panel.results_toolbar._buttons) == list(panel.compare_toolbar._buttons)
    assert (
        sum(
            isinstance(child, ttk.Separator)
            for child in panel.results_toolbar.winfo_children()
        )
        == 4
    )


def test_results_graph_plots_selected_result_against_selected_property(
    root: tk.Tk,
) -> None:
    from gui.analysis import AnalysisSettings, analyze_two_phase

    panel = gui.PlotResultsPanel(root)
    profiles = []
    for index, pressure in enumerate((1.0, 2.0, 3.0), start=1):
        profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
        profile.name = f"result_{index}"
        profile.pressure_mpa = pressure
        profile.temperature_c = 50.0
        profile.sld1_1e6_a2 = 4.17
        profile.sld2_1e6_a2 = 0.0
        analyze_two_phase(profile, AnalysisSettings())
        profiles.append(profile)

    panel.set_results_data_provider(
        lambda source: profiles if source == "Two-phase Invariant" else []
    )
    panel.result_source_var.set("Two-phase Invariant")
    panel.result_metric_var.set("Phase 2 volume fraction")
    panel.result_property_var.set("Pressure (MPa)")
    panel._result_selector_changed()

    assert [row["x"] for row in panel._results_graph_rows] == pytest.approx(
        [1.0, 2.0, 3.0]
    )
    assert all(float(row["y"]) > 0 for row in panel._results_graph_rows)
    assert panel.results_axis.get_xlabel() == "Pressure (MPa)"
    assert panel.results_axis.get_ylabel() == "Phase 2 volume fraction"
    assert panel.results_axis.lines

    panel.result_source_var.set("Three-phase Invariant")
    panel._result_source_changed()
    assert "Phase 3 volume fraction" in tuple(panel.result_metric_combo.cget("values"))
    assert "SLD phase 3 (10⁻⁶ Å⁻²)" in tuple(panel.result_property_combo.cget("values"))


def test_live_graph_coordinates_are_visible_at_toolbar_right(root: tk.Tk) -> None:
    from types import SimpleNamespace

    figure = Figure()
    axis = figure.add_subplot(111)
    canvas = FigureCanvasTkAgg(figure, master=root)
    toolbar = CompactNavigationToolbar(canvas, root, lambda: None)
    toolbar._show_live_coordinates(
        SimpleNamespace(inaxes=axis, xdata=0.0125, ydata=42.0)
    )
    message = toolbar._message_label.cget("text")
    assert toolbar._message_label.winfo_manager() == "pack"
    assert "x=" in message and "y=" in message


def test_results_selectors_are_compact_but_keep_full_choice_labels(root: tk.Tk) -> None:
    panel = gui.PlotResultsPanel(root)
    assert panel.result_source_combo._display_variable.get() == "Two-phase Invariant"
    assert (
        panel.result_metric_combo._display_variable.get() == "Phase 2 volume fraction"
    )
    assert panel.result_property_combo._display_variable.get() == "Pressure (MPa)"
    assert panel.result_source_combo.cget("width") == 12
    assert int(panel.result_source_combo._display_button.cget("font").split()[-1]) == 8
    assert panel.result_source_combo._arrow_button.winfo_exists()
    assert tuple(panel.result_source_combo.cget("values")) == (
        "Two-phase Invariant",
        "Three-phase Invariant",
        "Scattering Models",
    )
    assert panel.result_source_combo._values == (
        "Two-phase Invariant",
        "Three-phase Invariant",
        "Scattering Models",
    )


def test_results_toolbar_uses_responsive_overflow_for_hidden_tools(root: tk.Tk) -> None:
    panel = gui.PlotResultsPanel(root)
    toolbar = panel.results_toolbar
    toolbar._layout_responsive_actions(720)
    assert toolbar._hidden_action_keys
    assert "save_figure" in toolbar._hidden_action_keys
    assert toolbar._overflow_menu.index("end") is not None

    toolbar._layout_responsive_actions(5000)
    assert toolbar._hidden_action_keys == []


def test_results_origin_style_annotation_ribbon_and_persistent_annotations(
    root: tk.Tk,
) -> None:
    panel = gui.PlotResultsPanel(root)
    assert set(panel._results_annotation_buttons) == {
        "select",
        "move",
        "text",
        "equation",
        "line_group",
        "arrow_group",
        "filled_shape_group",
        "shape_group",
        "reference_group",
    }
    assert len(gui.RESULT_LINE_TOOLS) >= 5
    assert len(gui.RESULT_ARROW_TOOLS) >= 5
    assert len(gui.RESULT_FILLED_SHAPE_TOOLS) >= 7
    assert len(gui.RESULT_SHAPE_TOOLS) >= 7
    assert panel.results_annotation_mode.get() == "select"
    line_owner = panel._results_annotation_buttons["line_group"]
    panel._show_results_mode_menu(line_owner, gui.RESULT_LINE_TOOLS)
    root.update_idletasks()
    assert panel._results_tool_palette is not None
    palette_buttons = [
        child
        for frame in panel._results_tool_palette.winfo_children()
        for child in frame.winfo_children()
        if isinstance(child, tk.Button)
    ]
    assert len(palette_buttons) == len(gui.RESULT_LINE_TOOLS)
    panel._show_results_mode_menu(line_owner, gui.RESULT_LINE_TOOLS)
    assert panel._results_tool_palette is None

    panel._results_annotation_specs = [
        {
            "kind": "line",
            "x1": 0.1,
            "y1": 0.2,
            "x2": 0.8,
            "y2": 0.7,
            "color": "#273746",
            "linewidth": 1.2,
            "fontsize": 9.0,
        },
        {
            "kind": "text",
            "x": 0.3,
            "y": 0.6,
            "text": "Result note",
            "color": "#273746",
            "linewidth": 1.2,
            "fontsize": 9.0,
        },
    ]
    panel._selected_annotation_index = 0
    panel._redraw_results_graph()
    assert len(panel._results_annotation_artists) == 2
    state = panel.export_state()["results_graph"]
    assert state["annotations"][1]["text"] == "Result note"


def test_workspace_graph_tabs_restore_original_compact_headers() -> None:
    app = gui.SANSApplication()
    app.withdraw()
    style = ttk.Style(app)
    normal_padding = tuple(
        int(value)
        for value in app.tk.splitlist(
            style.lookup("Workspace.TNotebook.Tab", "padding")
        )
    )
    selected_padding = tuple(
        int(value)
        for value in app.tk.splitlist(
            style.lookup("Workspace.TNotebook.Tab", "padding", ("selected",))
        )
    )
    assert normal_padding == (10, 4)
    assert selected_padding == (6, 4, 6, 2)
    app.destroy()


def test_results_origin_assets_and_vertical_overflow_are_compact() -> None:
    from PIL import Image

    assets = Path(__file__).resolve().parents[1] / "assets"
    for filename in (
        "origin_select.png",
        "origin_move.png",
        "origin_text.png",
        "origin_line.png",
        "origin_curve.png",
        "origin_arrow.png",
        "origin_double_arrow.png",
        "origin_box.png",
        "origin_rectangle.png",
        "origin_square.png",
        "origin_ellipse.png",
        "origin_circle.png",
        "origin_hline.png",
        "origin_vline.png",
        "origin_color.png",
        "origin_width.png",
        "origin_font_size.png",
        "origin_delete.png",
        "origin_clear.png",
        "origin_line_group.png",
        "origin_arrow_group.png",
        "origin_arrow_elbow_double.png",
        "origin_arrow_style.png",
        "origin_filled_shape_group.png",
        "origin_shape_group.png",
        "origin_reference_group.png",
        "origin_equation_group.png",
        "origin_font_family.png",
        "origin_font_color.png",
        "origin_text_background.png",
        "origin_greek.png",
        "origin_superscript.png",
        "origin_subscript.png",
        "origin_fill_color.png",
        "origin_line_style.png",
        "origin_send_back.png",
        "origin_backward.png",
        "origin_forward.png",
        "origin_bring_front.png",
    ):
        assert Image.open(assets / filename).size == (18, 18)
    assert Image.open(assets / "toolbar_overflow_vertical.png").size == (10, 22)
    assert Image.open(assets / "toolbar_overflow_horizontal.png").size == (24, 8)
    assert Image.open(assets / "toolbar_logo.png").size == (24, 24)


def test_shared_axes_titles_legend_and_logo_controls_are_advanced(root: tk.Tk) -> None:
    from matplotlib.offsetbox import AnnotationBbox

    panel = gui.PlotResultsPanel(root)
    toolbar = panel.results_toolbar
    for key in (
        "x_min",
        "x_max",
        "y_min",
        "y_max",
        "x_number_format",
        "y_number_format",
        "x_number_precision",
        "y_number_precision",
        "legend_transparency",
        "logo_on",
        "logo_location",
        "logo_transparency",
        "logo_size",
    ):
        assert key in panel.results_graph_options

    panel.results_graph_options["x_min"].set("0.1")
    panel.results_graph_options["x_max"].set("10")
    panel.results_graph_options["y_min"].set("1")
    panel.results_graph_options["y_max"].set("100")
    panel.results_graph_options["x_number_format"].set("Scientific")
    panel.results_graph_options["x_number_precision"].set("3")
    panel.results_graph_options["title_results"].set("")
    panel.results_graph_options["logo_on"].set(True)
    panel.results_graph_options["logo_location"].set("Left top")
    panel.results_graph_options["logo_transparency"].set("25")
    panel._redraw_results_graph()
    assert panel.results_axis.get_xlim() == pytest.approx((0.1, 10.0))
    assert panel.results_axis.get_ylim() == pytest.approx((1.0, 100.0))
    assert panel.results_axis.title.get_visible() is False
    assert panel.results_axis.get_title() == ""
    panel.result_property_var.set("Temperature (°C)")
    panel._result_selector_changed()
    assert panel.results_graph_options["title_results"].get() == ""
    assert panel.results_axis.title.get_visible() is False
    assert any(
        isinstance(artist, AnnotationBbox) for artist in panel.results_axis.artists
    )

    toolbar._show_axis_popup()
    assert toolbar._popup_owner == "axes"
    assert (
        len([w for w in _descendants(toolbar._popup) if isinstance(w, ttk.Notebook)])
        == 1
    )
    toolbar._close_popup()
    toolbar._show_legend_popup()
    labels = [
        w.cget("text") for w in _descendants(toolbar._popup) if isinstance(w, ttk.Label)
    ]
    assert "Area transparency %" in labels
    assert any(
        isinstance(w, gui.BlackCheckbutton) and w.label.cget("text") == "Show outline"
        for w in _descendants(toolbar._popup)
    )
    toolbar._close_popup()
    toolbar._show_logo_popup()
    labels = [
        w.cget("text") for w in _descendants(toolbar._popup) if isinstance(w, ttk.Label)
    ]
    assert "Transparency %" in labels and "Size %" in labels
    toolbar._close_popup()


def test_results_vertical_ribbon_uses_horizontal_overflow_for_hidden_tools(
    root: tk.Tk,
) -> None:
    panel = gui.PlotResultsPanel(root)
    panel._layout_results_ribbon(250)
    assert panel._results_ribbon_overflow_button is not None
    assert panel._results_ribbon_overflow_button.winfo_manager() == "pack"
    assert panel._results_ribbon_overflow_menu is not None
    assert panel._results_ribbon_overflow_menu.index("end") is not None
    panel._layout_results_ribbon(5000)
    assert panel._results_ribbon_overflow_button.winfo_manager() == ""


def test_results_coordinates_overlay_icons_without_reducing_toolbar_capacity(
    root: tk.Tk,
) -> None:
    from types import SimpleNamespace

    panel = gui.PlotResultsPanel(root)
    toolbar = panel.results_toolbar
    toolbar._layout_responsive_actions(1400)
    assert toolbar._hidden_action_keys == []
    toolbar._show_live_coordinates(
        SimpleNamespace(
            inaxes=panel.results_axis, xdata=123456789.0, ydata=1.23456789e-12
        )
    )
    assert toolbar._message_label.winfo_manager() == "place"
    assert "x=" in toolbar.message.get()
    assert "\ny=" in toolbar.message.get()
    toolbar._show_live_coordinates(SimpleNamespace(inaxes=None, xdata=None, ydata=None))
    assert toolbar._message_label.winfo_manager() == ""


def test_results_text_is_entered_directly_at_graph_click(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch
) -> None:
    from types import SimpleNamespace

    monkeypatch.setattr(
        gui.simpledialog,
        "askstring",
        lambda *args, **kwargs: (_ for _ in ()).throw(
            AssertionError("dialog must not open")
        ),
    )
    panel = gui.PlotResultsPanel(root)
    panel._set_results_annotation_mode("text")
    event = SimpleNamespace(
        inaxes=panel.results_axis,
        xdata=0.4,
        ydata=0.6,
        guiEvent=None,
    )
    panel._results_annotation_press(event)
    assert panel._inline_text_entry is not None
    panel._inline_text_entry.insert(0, "c")
    panel._insert_annotation_token("_{i}")
    panel._commit_inline_text_editor()
    assert panel._results_annotation_specs[-1]["kind"] == "text"
    assert panel._results_annotation_specs[-1]["text"] == "$c_{i}$"
    assert panel._results_annotation_specs[-1]["x"] == pytest.approx(0.4)


def test_results_equations_styles_and_annotation_layering(root: tk.Tk) -> None:
    panel = gui.PlotResultsPanel(root)
    panel._activate_equation_template(r"\frac{Q}{2\pi^2}")
    assert panel.results_annotation_mode.get() == "equation"
    panel._results_annotation_specs = [
        {
            "kind": "filled_triangle",
            "x1": 0.1,
            "y1": 0.1,
            "x2": 0.8,
            "y2": 0.8,
            "color": "#273746",
            "fill_color": "#DCEAF6",
            "linestyle": "--",
            "linewidth": 1.5,
            "zorder": 10.0,
        }
    ]
    panel._selected_annotation_index = 0
    panel._send_annotation_to_back()
    assert panel._results_annotation_specs[0]["zorder"] == pytest.approx(1.5)
    panel._bring_annotation_to_front()
    assert panel._results_annotation_specs[0]["zorder"] >= 100.0
    panel._set_results_fill_colour("none")
    panel._set_results_line_style(":")
    assert panel._results_annotation_specs[0]["fill_color"] == "none"
    assert panel._results_annotation_specs[0]["linestyle"] == ":"
    panel._redraw_results_graph()
    assert len(panel._results_annotation_artists) == 1


def test_project_round_trip_restores_completed_analysis_and_workspace_state(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    from gui.analysis import AnalysisSettings, analyze_two_phase
    from gui.gui import SANSApplication

    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)

    profile = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    profile.name = "persisted_analysis"
    profile.pressure_mpa = 2.5
    profile.temperature_c = 50.0
    profile.sld1_1e6_a2 = 4.17
    profile.sld2_1e6_a2 = 0.0
    analyze_two_phase(profile, AnalysisSettings())
    assert profile.analysis is not None
    expected_corrected = profile.analysis.corrected_intensity.copy()
    expected_results = dict(profile.analysis.results)

    app = SANSApplication()
    app.withdraw()
    app.two_phase_tab.collection.set_profiles([profile], [0])
    app.two_phase_tab.collection.restore_selection([0])
    app.two_phase_tab.inspector_tabs.select(2)
    app.two_phase_tab.plot_panel.workspace.select(3)
    app.two_phase_tab.plot_panel.results_annotation_mode.set("circle")
    app.two_phase_tab.plot_panel.results_annotation_fill_color.set("#ABCDEF")
    app.two_phase_tab.plot_panel.results_annotation_line_style.set("--")
    app.two_phase_tab.plot_panel.results_annotation_font_family.set("Cambria")
    app.two_phase_tab.plot_panel._results_annotation_specs = [
        {
            "kind": "circle",
            "x1": 1.0,
            "y1": 0.1,
            "x2": 2.0,
            "y2": 0.2,
            "color": "#273746",
            "linewidth": 1.5,
            "fontsize": 10.0,
        }
    ]
    app.two_phase_tab.plot_panel.original_axis.set_xlim(1.0e-4, 0.4)
    app.two_phase_tab.plot_panel.original_axis.set_ylim(0.2, 5000.0)
    project = tmp_path / "complete_state.matsas"
    assert app._write_project(project)
    app.destroy()

    restored = SANSApplication()
    restored.withdraw()
    monkeypatch.setattr(
        gui.filedialog, "askopenfilename", lambda **kwargs: str(project)
    )
    restored.open_project()
    restored_profile = restored.two_phase_tab.collection.profiles[0]
    assert restored_profile.analysis is not None
    assert np.allclose(
        restored_profile.analysis.corrected_intensity,
        expected_corrected,
        equal_nan=True,
    )
    assert restored_profile.analysis.results == expected_results
    assert restored.two_phase_tab.collection.selected_indices() == [0]
    assert (
        restored.two_phase_tab.inspector_tabs.index(
            restored.two_phase_tab.inspector_tabs.select()
        )
        == 2
    )
    assert (
        restored.two_phase_tab.plot_panel.workspace.index(
            restored.two_phase_tab.plot_panel.workspace.select()
        )
        == 3
    )
    assert restored.two_phase_tab.plot_panel.results_annotation_mode.get() == "circle"
    assert (
        restored.two_phase_tab.plot_panel._results_annotation_specs[0]["kind"]
        == "circle"
    )
    assert (
        restored.two_phase_tab.plot_panel.results_annotation_fill_color.get()
        == "#ABCDEF"
    )
    assert restored.two_phase_tab.plot_panel.results_annotation_line_style.get() == "--"
    assert (
        restored.two_phase_tab.plot_panel.results_annotation_font_family.get()
        == "Cambria"
    )
    assert restored.two_phase_tab.plot_panel.original_axis.get_xlim() == pytest.approx(
        (1.0e-4, 0.4)
    )
    assert restored.two_phase_tab.plot_panel.original_axis.get_ylim() == pytest.approx(
        (0.2, 5000.0)
    )
    report = restored.two_phase_tab.plot_panel.result_text.get("1.0", "end-1c")
    assert "Loaded but not analysed" not in report
    assert "persisted_analysis" in report
    restored.destroy()


def test_project_round_trip_preserves_reference_analysis(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    from gui.analysis import AnalysisSettings, analyze_two_phase
    from gui.gui import SANSApplication

    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)

    reference = read_profile_file(DEMO / "sandstone_dry_reference.csv")
    reference.name = "saved_reference"
    reference.sld1_1e6_a2 = 4.17
    reference.sld2_1e6_a2 = 0.0
    reference.is_reference = True
    analyze_two_phase(reference, AnalysisSettings())
    assert reference.analysis is not None

    app = SANSApplication()
    app.withdraw()
    app.three_phase_tab.reference_frame.set_reference(
        reference,
        display=True,
        preserve_analysis=True,
    )
    project = tmp_path / "reference_analysis.matsas"
    assert app._write_project(project)
    app.destroy()

    restored = SANSApplication()
    restored.withdraw()
    monkeypatch.setattr(
        gui.filedialog, "askopenfilename", lambda **kwargs: str(project)
    )
    restored.open_project()
    restored_reference = restored.three_phase_tab.reference_frame.reference
    assert restored_reference is not None
    assert restored_reference.analysis is not None
    assert restored_reference.analysis.q_total == pytest.approx(
        reference.analysis.q_total
    )
    restored.destroy()


def test_overflow_menus_show_icons_before_tool_names(root: tk.Tk) -> None:
    panel = gui.PlotResultsPanel(root)

    panel.results_toolbar._layout_responsive_actions(720)
    menu = panel.results_toolbar._overflow_menu
    assert menu is not None and menu.index("end") is not None
    command_entries = [
        index
        for index in range(int(menu.index("end")) + 1)
        if menu.type(index) == "command"
    ]
    assert command_entries
    assert all(str(menu.entrycget(index, "image")) for index in command_entries)
    assert all(menu.entrycget(index, "compound") == "left" for index in command_entries)

    panel._layout_results_ribbon(250)
    ribbon_menu = panel._results_ribbon_overflow_menu
    assert ribbon_menu is not None and ribbon_menu.index("end") is not None
    ribbon_entries = [
        index
        for index in range(int(ribbon_menu.index("end")) + 1)
        if ribbon_menu.type(index) == "command"
    ]
    assert ribbon_entries
    assert all(str(ribbon_menu.entrycget(index, "image")) for index in ribbon_entries)
    assert all(
        ribbon_menu.entrycget(index, "compound") == "left" for index in ribbon_entries
    )


def test_arrow_tools_are_complete_functional_and_style_selectable(root: tk.Tk) -> None:
    from matplotlib.patches import FancyArrowPatch

    panel = gui.PlotResultsPanel(root)
    assert [item[0] for item in gui.RESULT_ARROW_TOOLS] == [
        "arrow",
        "double_arrow",
        "elbow_arrow",
        "elbow_double_arrow",
        "curved_arrow",
        "curved_double_arrow",
    ]
    panel._results_annotation_specs = []
    for index, (kind, _filename, _label) in enumerate(gui.RESULT_ARROW_TOOLS):
        panel._results_annotation_specs.append(
            {
                "kind": kind,
                "x1": 0.1,
                "y1": 0.1 + index * 0.08,
                "x2": 0.8,
                "y2": 0.15 + index * 0.08,
                "color": "#273746",
                "linewidth": 1.2,
                "linestyle": "-",
                "arrow_style": "Open",
                "zorder": 10.0,
            }
        )
    panel._redraw_results_graph()
    assert len(panel._results_annotation_artists) == 6
    assert all(
        isinstance(artist, FancyArrowPatch)
        for artist in panel._results_annotation_artists
    )

    panel._selected_annotation_index = 0
    panel._set_results_arrow_style("Fancy")
    assert panel.results_annotation_arrow_style.get() == "Fancy"
    assert panel._results_annotation_specs[0]["arrow_style"] == "Fancy"


def test_annotation_ribbons_are_available_on_compare_measured_and_analysed(
    root: tk.Tk,
) -> None:
    panel = gui.PlotResultsPanel(root)
    controllers = (
        panel.compare_annotations,
        panel.measured_annotations,
        panel.analysed_annotations,
    )
    assert all(controller.parent.winfo_exists() for controller in controllers)
    assert all("arrow_group" in controller.buttons for controller in controllers)

    panel.compare_annotations.specs = [
        {
            "kind": "elbow_double_arrow",
            "axis_index": 1,
            "x1": 0.01,
            "y1": 2.0,
            "x2": 0.1,
            "y2": 20.0,
            "color": "#273746",
            "linewidth": 1.2,
            "linestyle": "-",
            "arrow_style": "Triangle",
            "zorder": 10.0,
        }
    ]
    panel.measured_annotations.specs = [
        {
            "kind": "text",
            "axis_index": 0,
            "x": 0.01,
            "y": 10.0,
            "text": "Measured note",
            "font_color": "#273746",
            "fontsize": 9.0,
            "fontfamily": "Segoe UI",
            "text_background": "none",
            "zorder": 10.0,
        }
    ]
    panel.analysed_annotations.specs = [
        {
            "kind": "line",
            "axis_index": 0,
            "x1": 0.01,
            "y1": 2.0,
            "x2": 0.1,
            "y2": 20.0,
            "color": "#273746",
            "linewidth": 1.2,
            "linestyle": "--",
            "zorder": 10.0,
        }
    ]
    panel.show_profiles([])
    assert len(panel.compare_annotations.artists) == 1
    assert len(panel.measured_annotations.artists) == 1
    assert len(panel.analysed_annotations.artists) == 1

    state = panel.export_state()
    restored = gui.PlotResultsPanel(root)
    restored.import_state(state)
    assert restored.compare_annotations.specs[0]["kind"] == "elbow_double_arrow"
    assert restored.measured_annotations.specs[0]["text"] == "Measured note"
    assert restored.analysed_annotations.specs[0]["linestyle"] == "--"


def test_gui5_results_clipboard_actions_support_native_text_and_images(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch
) -> None:
    panel = gui.PlotResultsPanel(root)
    panel._results_annotation_specs = [
        {
            "kind": "text",
            "x": 0.2,
            "y": 0.3,
            "text": "editable",
            "zorder": 10.0,
        }
    ]
    panel._selected_annotation_index = 0
    panel._results_context_point = (0.7, 0.8)

    panel._copy_selected_results_annotation()
    assert gui._read_annotation_clipboard(panel)["text"] == "editable"
    panel._cut_selected_results_annotation()
    assert panel._results_annotation_specs == []
    panel._paste_results()
    assert len(panel._results_annotation_specs) == 1
    pasted = panel._results_annotation_specs[0]
    assert pasted["x"] == pytest.approx(0.7)
    assert pasted["y"] == pytest.approx(0.8)

    panel.clipboard_clear()
    panel.clipboard_append("clipboard text")
    panel.update_idletasks()
    panel._results_context_point = (0.4, 0.5)
    panel._paste_results()
    text_spec = panel._results_annotation_specs[-1]
    assert text_spec["kind"] == "text"
    assert text_spec["text"] == "clipboard text"
    assert text_spec["x"] == pytest.approx(0.4)
    assert text_spec["y"] == pytest.approx(0.5)

    image_payload = gui._encode_clipboard_image(PILImage.new("RGBA", (8, 6), "white"))
    monkeypatch.setattr(gui, "_read_clipboard_payload", lambda _owner: ("image", image_payload))
    panel._results_context_point = (0.25, 0.35)
    panel._paste_results()
    image_spec = panel._results_annotation_specs[-1]
    assert image_spec["kind"] == "clipboard_image"
    assert image_spec["x"] == pytest.approx(0.25)
    assert image_spec["y"] == pytest.approx(0.35)
    assert image_spec["image_png_base64"] == image_payload
    assert panel._results_annotation_artists

    panel._duplicate_selected_results_annotation()
    assert len(panel._results_annotation_specs) >= 4
    panel._delete_selected_results_annotation()
    panel.destroy()


def test_gui5_compare_measured_analysed_clipboard_actions_support_text_and_images(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch
) -> None:
    panel = gui.PlotResultsPanel(root)
    ribbon = panel.measured_annotations
    ribbon.specs = [
        {
            "kind": "line",
            "axis_index": 0,
            "x1": 0.1,
            "y1": 0.2,
            "x2": 0.3,
            "y2": 0.4,
            "zorder": 10.0,
        }
    ]
    ribbon.selected_index = 0
    ribbon._context_axis_index = 0
    ribbon._context_point = (0.6, 0.7)

    ribbon.copy_selected()
    ribbon.cut_selected()
    assert ribbon.specs == []
    ribbon.paste()
    assert len(ribbon.specs) == 1
    pasted = ribbon.specs[0]
    assert pasted["axis_index"] == 0
    assert 0.5 * (pasted["x1"] + pasted["x2"]) == pytest.approx(0.6)
    assert 0.5 * (pasted["y1"] + pasted["y2"]) == pytest.approx(0.7)

    panel.clipboard_clear()
    panel.clipboard_append("external note")
    panel.update_idletasks()
    ribbon._context_point = (0.2, 0.25)
    ribbon.paste()
    text_spec = ribbon.specs[-1]
    assert text_spec["kind"] == "text"
    assert text_spec["text"] == "external note"
    assert text_spec["axis_index"] == 0

    image_payload = gui._encode_clipboard_image(PILImage.new("RGB", (5, 7), "white"))
    monkeypatch.setattr(gui, "_read_clipboard_payload", lambda _owner: ("image", image_payload))
    ribbon._context_point = (0.3, 0.4)
    ribbon.paste()
    image_spec = ribbon.specs[-1]
    assert image_spec["kind"] == "clipboard_image"
    assert image_spec["axis_index"] == 0
    assert image_spec["image_png_base64"] == image_payload
    assert ribbon.artists
    panel.destroy()

