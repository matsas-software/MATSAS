import tkinter as tk

from gui.gui import PDSPAnalysisSettingsFrame
from gui.porous_registry import PORES_AND_PARTICLES
from gui.shape_models import ANALYTICAL_SPHERE


def test_model_family_selector_preserves_qualified_default():
    root = tk.Tk()
    root.withdraw()
    frame = PDSPAnalysisSettingsFrame(root, lambda: None)
    assert frame.family_name.get() == PORES_AND_PARTICLES
    assert frame.model_name.get() == ANALYTICAL_SPHERE
    assert tuple(frame.model_combo.cget("values"))
    frame.destroy()
    root.destroy()


def test_old_settings_restore_without_family_field():
    root = tk.Tk()
    root.withdraw()
    frame = PDSPAnalysisSettingsFrame(root, lambda: None)
    frame.import_state({"model_name": ANALYTICAL_SPHERE, "bins": "80"})
    assert frame.family_name.get() == PORES_AND_PARTICLES
    assert frame.model_name.get() == ANALYTICAL_SPHERE
    assert frame.bins.get() == "80"
    frame.destroy()
    root.destroy()
