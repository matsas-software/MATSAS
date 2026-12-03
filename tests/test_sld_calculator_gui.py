from __future__ import annotations

from pathlib import Path

from gui.gui import SANSApplication

ROOT = Path(__file__).resolve().parents[1]


def test_probe_matched_sld_buttons_switch_with_project_technique() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        collection = app.two_phase_models_tab.collection
        collection.refresh_probe_labels()
        assert collection.neutron_sld_button.winfo_manager() == "pack"
        assert collection.xray_sld_button.winfo_manager() == ""
        app.set_scattering_technique("SAXS")
        collection.refresh_probe_labels()
        assert collection.neutron_sld_button.winfo_manager() == ""
        assert collection.xray_sld_button.winfo_manager() == "pack"
    finally:
        app.destroy()


def test_calculator_help_asset_exists() -> None:
    assert (ROOT / "assets" / "inspector_help.png").is_file()


def test_manual_lists_complete_shared_library() -> None:
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "Material name or formula" in manual
    assert "Write hydrates with a middle dot" in manual
    assert manual.count("| Mineral |") >= 40
    assert manual.count("| Fluid |") >= 4
    assert manual.count("| Material |") >= 10
    assert manual.count("| Gas |") >= 8
    assert "Carbon dioxide" in manual
    assert "Deuterium" in manual
    assert "25 °C and 1 atm" in manual


def test_calculator_dialog_defaults_and_gas_choices() -> None:
    import tkinter as tk
    from gui.gui import XRaySLDDialog

    root = tk.Tk()
    root.withdraw()
    try:
        dialog = XRaySLDDialog.__new__(XRaySLDDialog)
        tk.Toplevel.__init__(dialog, root)
        host = tk.Frame(dialog)
        host.pack()
        dialog.body(host)
        values = set(dialog.material_combo.cget("values"))
        assert {"Carbon dioxide", "Methane", "Hydrogen", "Deuterium", "Nitrogen", "Oxygen", "Helium", "Argon"}.issubset(values)
        assert dialog.result_var.get() == "Calculated SLD and related quantities will appear here."
        caption_widgets = [w for w in dialog.pure_tab.grid_slaves() if isinstance(w, tk.Label)]
        captions = {w.cget("text"): w for w in caption_widgets}
        assert captions["Material name or formula"].cget("background") == dialog.pure_tab.cget("background")
        assert captions["Density (g/cm³)"].cget("background") == dialog.pure_tab.cget("background")
        dialog.material_var.set("Carbon dioxide")
        dialog._material_selected()
        dialog.calculate()
        assert "Calculated SLD and related quantities will appear here." not in dialog.result_var.get()
        assert "CO2" in dialog.result_var.get()
    finally:
        try:
            dialog.destroy()
        except Exception:
            pass
        root.destroy()
