from __future__ import annotations

import base64
import csv
import io
import json
import math
import re
import sys
import tkinter as tk
import webbrowser
import zipfile
from collections.abc import Callable, Iterable
from dataclasses import asdict, is_dataclass
from io import BytesIO
from pathlib import Path
from tkinter import (
    colorchooser,
    filedialog,
    messagebox,
    simpledialog,
    ttk,
)
from tkinter import (
    font as tkfont,
)

import numpy as np
from ._lazy import LazyModule
from matplotlib import image as mpl_image
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import (
    Ellipse,
    FancyArrowPatch,
    FancyBboxPatch,
    PathPatch,
    Polygon,
    Rectangle,
)
from matplotlib.path import Path as MplPath
from matplotlib.ticker import (
    EngFormatter,
    FormatStrFormatter,
    LogFormatterSciNotation,
    ScalarFormatter,
)
from matplotlib.transforms import Affine2D
from PIL import Image as PILImage
from PIL import ImageGrab

from .aggregate_fractal import COMBINED_FRACTAL_ID, MASS_FRACTAL_ID
from .analysis import AnalysisSettings, analyze_three_phase_profile, analyze_two_phase
from .composite_fit import fit_composite_profiles, write_composite_reports
from .composite_media import (
    ALLOWED_KINDS,
    MAX_COMPONENTS,
    TEMPLATE_MATRIX_FRACTURE,
    TEMPLATE_OPTIONS,
    template_graph,
)
from .core_shell_fit import fit_core_shell_profiles, write_core_shell_reports
from .core_shell_media import (
    CORE_SHELL_CYLINDER_ID,
    CORE_SHELL_SPHEROID_ID,
    DISTRIBUTION_MODES,
    TOTAL_SIZE_MODE,
)
from .fractal_media import DIFFUSE_INTERFACE_ID, SURFACE_FRACTAL_ID
from .hierarchical_fit import fit_hierarchical_profiles, write_hierarchical_reports
from .hierarchical_media import TEUBNER_STREY_ID, UNIFIED_ID
from .interaction_fit import fit_interaction_profiles, write_interaction_reports
from .interaction_media import SCREENED_CHARGE_ID, SQUARE_WELL_ID, STICKY_SPHERE_ID
from .io import (
    profile_from_pasted_text,
    read_profile_file,
    read_sas_profile_file,
    sas_profile_from_pasted_text,
)
from .layered_fit import (
    fit_layered_profiles,
    fit_swelling_series,
    write_layered_reports,
)
from .layered_media import CAILLE_ID, LAMELLA_ID
from .models import (
    FitResult,
    PDSPAnalysis,
    ProfileAnalysis,
    SANSProfile,
    SASProfile,
)
from .sas import IntensityScale, SASContext, ScatteringTechnique
from .xray_sld import calculate_xray_sld
from .neutron_sld import calculate_neutron_sld
from .material_library import find_material, material_names, resolve_material_or_formula
from .sld_mixture import (
    MASS_FRACTION,
    MASS_PERCENT,
    MIXTURE_BASIS_OPTIONS,
    VOLUME_FRACTION,
    VOLUME_PERCENT,
    calculate_mixture_sld,
)
from .profile_merge import (
    CUT_MIDPOINT,
    FIT_MULTIPLICATIVE,
    KEEP_SCALES,
    MANUAL_FACTOR,
    MANUAL_TRANSITION,
    OVERLAP_OPTIONS,
    PREFER_HIGHER_Q,
    PREFER_LOWER_Q,
    SCALING_OPTIONS,
    WEIGHTED_BLEND,
    allowed_instrument_modes,
    export_merged_profile,
    merge_profiles,
    overlap_interval,
)
from .multicomponent_fit import fit_contrast_profiles, write_contrast_reports
from .pdsp import (
    DISTRIBUTION_BASIS_DIAMETER,
    DISTRIBUTION_BASIS_OPTIONS,
    DISTRIBUTION_BASIS_RADIUS,
    INITIAL_DISTRIBUTION_OPTIONS,
    PDSPFitSettings,
    PDSPModelSettings,
    PDSPPreprocessingSettings,
    PreparedPDSPData,
    distribution_area_density_per_nm,
    distribution_differential_volume_per_nm,
    distribution_size_centres_nm,
    fit_pdsp_profiles,
    prepare_pdsp_data,
    write_pdsp_batch_summary,
    write_pdsp_profile_reports,
)
from .pdsp_classic import classic_matsas_outputs, write_classic_matsas_report
from .porous_fit import (
    fit_aggregate_fractal_profiles,
    fit_interface_profiles,
    fit_random_profiles,
    write_aggregate_fractal_reports,
    write_interface_reports,
    write_random_batch_summary,
    write_random_profile_reports,
)
from .porous_registry import (
    COMPOSITE_MEDIA,
    CONTRAST_MEDIA,
    CORE_SHELL_LAYERS,
    FRACTAL_INTERFACES,
    HIERARCHICAL_BICONTINUOUS,
    INTERACTIONS,
    LAYERED_CLAY,
    PORES_AND_PARTICLES,
    PT_FAMILIES,
    RANDOM_MEDIA,
    REALSPACE_MEDIA,
    all_family_display_names,
    migrate_family_state,
    model_display_names,
    resolve_model,
)
from .pt_fit import fit_pt_profiles, write_pt_reports
from .pt_media import GAS_LAYER_ID, GAS_OPTIONS, parse_co2_density_entry
from .random_media import ABSOLUTE_MODE, NORMALIZATION_MODES, RELATIVE_MODE
from .realspace_fit import fit_realspace_profiles, write_realspace_reports
from .realspace_media import FINITE_IFT_ID
from .reports import summary_items, write_batch_summary, write_profile_reports
from .report_schema import intensity_csv_suffix, sas_report_metadata
from .shape_models import (
    ANALYTICAL_SPHERE,
    CLASSIC_SPHERE,
    CYLINDER,
    SHALE_PORE,
    SPHEROID,
    TRIAXIAL,
    normalize_model_name,
    recommended_orientation_orders,
)
from .shape_models import (
    MODEL_OPTIONS as SHAPE_MODEL_OPTIONS,
)

# SciPy/pandas load on first use to keep application start-up fast.
pd = LazyModule("pandas")

APP_NAME = "MATSAS"
APP_VERSION = "2026.1.0"
APP_RELEASE = "R2026.1"
APP_RELEASE_DATE = "Nov 2026"
APP_DEVELOPER = "Amirsaman Rezaeyan"
PROJECT_EXTENSION = ".matsas"
GUI_INTERFACE_REVISION = "2026-08-25.1"
AUTOSAVE_INTERVAL_MS = 60_000

COMMON_FONTS = (
    "Segoe UI",
    "Segoe UI Semibold",
    "Arial",
    "Arial Narrow",
    "Calibri",
    "Cambria",
    "Candara",
    "Century Gothic",
    "Consolas",
    "Constantia",
    "Corbel",
    "Courier New",
    "Franklin Gothic Medium",
    "Garamond",
    "Georgia",
    "Helvetica",
    "Lucida Console",
    "Lucida Sans Unicode",
    "Microsoft Sans Serif",
    "Palatino Linotype",
    "Tahoma",
    "Times New Roman",
    "Trebuchet MS",
    "Verdana",
    "Book Antiqua",
    "Baskerville",
    "Gill Sans MT",
)

LINE_STYLE_MAP = {
    "Solid": "-",
    "Dashed": "--",
    "Dotted": ":",
    "Dash-dot": "-.",
    "None": "None",
}

MARKER_STYLE_MAP = {
    "Point": ".",
    "Circle": "o",
    "Square": "s",
    "Triangle up": "^",
    "Triangle down": "v",
    "Diamond": "D",
    "Cross": "x",
    "Plus": "+",
    "Star": "*",
    "None": "",
}

# Axis-title, tick, title and legend sizes used before R2026.3.12; projects saved with
# exactly these values are moved to the current, more legible defaults on load.
LEGACY_GRAPH_FONT_DEFAULTS = {
    "font_size": "8",
    "tick_font_size": "7",
    "title_size": "9",
    "legend_font_size": "7",
}


def _upgrade_legacy_graph_fonts(graph_state: dict) -> dict:
    if all(
        str(graph_state.get(key, value)) == value
        for key, value in LEGACY_GRAPH_FONT_DEFAULTS.items()
    ):
        for key in LEGACY_GRAPH_FONT_DEFAULTS:
            if key in graph_state:
                graph_state[key] = GRAPH_OPTION_DEFAULTS[key]
    return graph_state


GRAPH_OPTION_DEFAULTS: dict[str, str | bool] = {
    "x_label": "Q (Å⁻¹)",
    "y_label": "I (cm⁻¹)",
    "x_scale": "Log",
    "y_scale": "Log",
    "x_min": "",
    "x_max": "",
    "y_min": "",
    "y_max": "",
    "x_number_format": "General",
    "y_number_format": "General",
    "x_number_precision": "6",
    "y_number_precision": "6",
    "title_measured": "Measured data",
    "title_analysed": "Analysed data",
    "title_compare_measured": "Measured",
    "title_compare_analysed": "Analysed",
    "title_results": "Results",
    "grid_major": True,
    "grid_minor": True,
    "font_family": "Segoe UI",
    "font_size": "11",
    "font_color": "#273746",
    "tick_font_family": "Segoe UI",
    "tick_font_size": "10",
    "tick_font_color": "#667684",
    "title_font_family": "Segoe UI Semibold",
    "title_size": "11",
    "title_font_color": "#273746",
    "legend_font_family": "Segoe UI",
    "legend_font_size": "9",
    "legend_font_color": "#273746",
    "label_font_family": "Segoe UI Semibold",
    "label_font_size": "10",
    "label_font_color": "#273746",
    "label_box_face_color": "#F5F7F9",
    "label_box_edge_color": "#D9E0E5",
    "label_box_edge_width": "0.5",
    # Retained for backward compatibility with projects saved before Release 2026.3.
    "label_transparency": "45",
    "range_span_alpha": "3",
    # Percentage transparency of the shaded fitting ranges: 0 = opaque, 100 = invisible.
    "range_transparency": "97",
    "line_style": "Solid",
    "line_width": "0.9",
    "line_alpha": "100",
    "line_color_mode": "Series",
    "line_color": "#1F77B4",
    "marker_style": "Point",
    "marker_size": "2.4",
    "marker_color_mode": "Series",
    "marker_color": "#1F77B4",
    "marker_edge_color": "#1F77B4",
    "marker_edge_width": "0",
    "fit_line_width": "1.1",
    "fit_alpha": "95",
    "fit_color_mode": "Series",
    "fit_color": "#1F77B4",
    "guinier_style": "Dashed",
    "fractal_style": "Dotted",
    "porod_style": "Dash-dot",
    "major_grid_color": "#DDE3E8",
    "major_grid_style": "Solid",
    "major_grid_width": "0.55",
    "minor_grid_color": "#EEF1F4",
    "minor_grid_style": "Solid",
    "minor_grid_width": "0.4",
    "spine_color": "#C9D1D8",
    "spine_width": "0.7",
    "axes_background": "#FCFDFE",
    "figure_background": "#FCFDFE",
    "legend_frame": True,
    "legend_frame_alpha": "94",
    "legend_transparency": "6",
    "legend_face_color": "#FFFFFF",
    "legend_edge_color": "#C9D1D8",
    "legend_columns": "Auto",
    "logo_on": False,
    "logo_location": "Right bottom",
    "logo_transparency": "15",
    "logo_size": "100",
    "palette": "Automatic",
}


def _contrast_text_colour(hex_colour: str) -> str:
    try:
        value = hex_colour.lstrip("#")
        red, green, blue = (int(value[index : index + 2], 16) for index in (0, 2, 4))
        luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue
        return "#111111" if luminance > 150 else "#FFFFFF"
    except Exception:  # noqa: BLE001
        return "#111111"


FILE_TYPES = [
    ("Supported SAS files", "*.txt *.dat *.asc *.ascii *.csv *.xlsx *.xls"),
    ("Text files", "*.txt *.dat *.asc *.ascii *.csv"),
    ("Excel files", "*.xlsx *.xls"),
    ("All files", "*.*"),
]

PALETTE = {
    "workbench": "#E9EDF1",
    "surface": "#F5F7F9",
    "panel": "#FFFFFF",
    "panel_alt": "#F8FAFB",
    "text": "#273746",
    "muted": "#667684",
    "border": "#C9D1D8",
    "border_soft": "#DDE3E8",
    "primary": "#3D6F9E",
    "primary_hover": "#315F89",
    "selection": "#DCEAF6",
    "danger": "#A24E55",
    "success": "#44765D",
    "plot_bg": "#FCFDFE",
}

CHECKED = "■"
UNCHECKED = "□"

INSPECTOR_WIDTH = 375
INSPECTOR_MIN_WIDTH = 325
INSPECTOR_MAX_WIDTH = 425
COMPACT_FIELD_WIDTH = 12
COMPACT_COMBO_WIDTH = 18
MODEL_SELECTOR_WIDTH = 24
INSPECTOR_TEXT_WRAP = 330
ANNOTATION_CLIPBOARD_PREFIX = "MATSAS_ANNOTATION_V1:"


def _configure_full_dropdown(combo: ttk.Combobox) -> ttk.Combobox:
    """Keep a combobox compact while expanding only its opened value list."""

    def values() -> tuple[str, ...]:
        try:
            raw_values = combo.cget("values")
            items = tuple(str(value) for value in combo.tk.splitlist(raw_values))
        except (tk.TclError, TypeError):
            items = tuple(str(value) for value in combo.cget("values"))
        current = combo.get().strip()
        if current and current not in items:
            items = (*items, current)
        return items

    def resize_popdown(attempt: int = 0) -> None:
        items = values()
        if not items:
            return
        try:
            popdown = str(combo.tk.call("ttk::combobox::PopdownWindow", str(combo)))
            listbox = f"{popdown}.f.l"
            geometry = str(combo.tk.call("wm", "geometry", popdown))
            match = re.fullmatch(r"(\d+)x(\d+)\+(-?\d+)\+(-?\d+)", geometry)
            mapped = bool(int(combo.tk.call("winfo", "ismapped", popdown)))
            if not mapped or match is None or int(match.group(1)) <= 1:
                if attempt < 4:
                    combo.after(4, lambda: resize_popdown(attempt + 1))
                return
            font_spec = combo.tk.call(listbox, "cget", "-font")
            font = tkfont.Font(root=combo, font=font_spec)
            content_width = max(font.measure(item) for item in items) + 38
            requested_width = max(int(combo.winfo_width()), int(content_width))
            screen_width = max(120, int(combo.winfo_screenwidth()))
            popup_width = min(requested_width, max(120, screen_width - 16))
            height = int(match.group(2))
            x = int(match.group(3))
            y = int(match.group(4))
            x = max(8, min(x, screen_width - popup_width - 8))
            combo.tk.call(
                "wm",
                "geometry",
                popdown,
                f"{popup_width}x{height}+{x}+{y}",
            )
        except (tk.TclError, ValueError):
            if attempt < 2:
                combo.after(5, lambda: resize_popdown(attempt + 1))

    def widen_popdown() -> None:
        # Establish the width synchronously while ttk::combobox::Post is running.
        # A delayed resize alone is vulnerable to GUI scheduler load and can leave
        # the visible pop-down clipped to the compact control width.
        items = values()
        if items:
            try:
                popdown = str(combo.tk.call("ttk::combobox::PopdownWindow", str(combo)))
                listbox = f"{popdown}.f.l"
                font_spec = combo.tk.call(listbox, "cget", "-font")
                font = tkfont.Font(root=combo, font=font_spec)
                content_width = max(font.measure(item) for item in items) + 38
                requested_width = max(int(combo.winfo_width()), int(content_width))
                screen_width = max(120, int(combo.winfo_screenwidth()))
                popup_width = min(requested_width, max(120, screen_width - 16))
                combo.tk.call("wm", "minsize", popdown, popup_width, 1)
            except (tk.TclError, ValueError):
                pass
        # Refine x-position and exact geometry after Tk maps the pop-down.
        combo.after_idle(resize_popdown)
        combo.after(8, resize_popdown)

    combo.configure(postcommand=widen_popdown)
    setattr(combo, "_matsas_full_dropdown", True)
    return combo


def _store_annotation_clipboard(owner: tk.Misc, spec: dict[str, object]) -> None:
    payload = dict(spec)
    setattr(owner, "_matsas_annotation_clipboard", payload)
    try:
        owner.clipboard_clear()
        owner.clipboard_append(
            ANNOTATION_CLIPBOARD_PREFIX
            + json.dumps(payload, separators=(",", ":"), ensure_ascii=False)
        )
        owner.update_idletasks()
    except tk.TclError:
        pass


def _read_clipboard_text(owner: tk.Misc) -> str | None:
    try:
        value = owner.clipboard_get()
    except tk.TclError:
        return None
    text = str(value)
    return text if text else None


def _read_annotation_clipboard(owner: tk.Misc) -> dict[str, object] | None:
    # The system clipboard is authoritative.  This prevents a previously
    # copied MATSAS object from shadowing newer text/image content copied in a
    # different application.
    text = _read_clipboard_text(owner)
    if text is not None:
        if not text.startswith(ANNOTATION_CLIPBOARD_PREFIX):
            return None
        try:
            decoded = json.loads(text[len(ANNOTATION_CLIPBOARD_PREFIX) :])
        except (json.JSONDecodeError, TypeError):
            return None
        return dict(decoded) if isinstance(decoded, dict) else None
    internal = getattr(owner, "_matsas_annotation_clipboard", None)
    return dict(internal) if isinstance(internal, dict) else None


def _encode_clipboard_image(image: PILImage.Image) -> str:
    prepared = image.copy()
    if prepared.mode not in {"RGB", "RGBA"}:
        prepared = prepared.convert("RGBA")
    prepared.thumbnail((1600, 1600), PILImage.Resampling.LANCZOS)
    buffer = BytesIO()
    prepared.save(buffer, format="PNG", optimize=True)
    return base64.b64encode(buffer.getvalue()).decode("ascii")


def _read_clipboard_image_payload() -> str | None:
    try:
        payload = ImageGrab.grabclipboard()
    except (OSError, NotImplementedError):
        return None
    image: PILImage.Image | None = None
    if isinstance(payload, PILImage.Image):
        image = payload
    elif isinstance(payload, list):
        for candidate in payload:
            try:
                path = Path(str(candidate))
                if not path.is_file():
                    continue
                with PILImage.open(path) as opened:
                    image = opened.copy()
                break
            except (OSError, ValueError):
                continue
    if image is None:
        return None
    try:
        return _encode_clipboard_image(image)
    finally:
        image.close()


def _read_clipboard_payload(owner: tk.Misc) -> tuple[str, object] | None:
    text = _read_clipboard_text(owner)
    if text is not None:
        if text.startswith(ANNOTATION_CLIPBOARD_PREFIX):
            try:
                decoded = json.loads(text[len(ANNOTATION_CLIPBOARD_PREFIX) :])
            except (json.JSONDecodeError, TypeError):
                decoded = None
            if isinstance(decoded, dict):
                return "annotation", dict(decoded)
        return "text", text
    image_png = _read_clipboard_image_payload()
    if image_png:
        return "image", image_png
    return None


def _clipboard_spec_at_point(
    owner: tk.Misc,
    point: tuple[float, float],
    *,
    axis_index: int | None = None,
) -> dict[str, object] | None:
    payload = _read_clipboard_payload(owner)
    if payload is None:
        return None
    kind, value = payload
    if kind == "annotation" and isinstance(value, dict):
        return _annotation_at_point(value, point, axis_index=axis_index)
    if kind == "text":
        spec: dict[str, object] = {
            "kind": "text",
            "x": point[0],
            "y": point[1],
            "text": str(value),
            "color": PALETTE["text"],
            "font_color": PALETTE["text"],
            "fontfamily": "Segoe UI",
            "fontsize": 9.0,
            "text_background": "#FFFFFF",
            "zorder": 20.0,
        }
        if axis_index is not None:
            spec["axis_index"] = axis_index
        return spec
    if kind == "image" and isinstance(value, str):
        spec = {
            "kind": "clipboard_image",
            "x": point[0],
            "y": point[1],
            "image_png_base64": value,
            "zoom": 0.35,
            "zorder": 20.0,
        }
        if axis_index is not None:
            spec["axis_index"] = axis_index
        return spec
    return None


def _clipboard_image_artist(axis, spec: dict[str, object], *, selected: bool):
    encoded = str(spec.get("image_png_base64", ""))
    try:
        raw = base64.b64decode(encoded, validate=True)
        array = mpl_image.imread(BytesIO(raw), format="png")
    except (ValueError, TypeError, OSError):
        array = np.zeros((8, 8, 4), dtype=float)
    image_box = OffsetImage(array, zoom=float(spec.get("zoom", 0.35)))
    edge_colour = PALETTE["primary"] if selected else PALETTE["border"]
    artist = AnnotationBbox(
        image_box,
        (float(spec.get("x", 0.0)), float(spec.get("y", 0.0))),
        frameon=True,
        pad=0.12,
        bboxprops={
            "facecolor": "#FFFFFF",
            "edgecolor": edge_colour,
            "linewidth": 1.3 if selected else 0.6,
            "alpha": 0.98,
        },
        zorder=float(spec.get("zorder", 20.0)),
    )
    artist.set_picker(True)
    axis.add_artist(artist)
    return artist


def _annotation_at_point(
    source: dict[str, object],
    point: tuple[float, float],
    *,
    axis_index: int | None = None,
) -> dict[str, object]:
    """Return a copied canvas object translated so its anchor/centre reaches point."""

    spec = dict(source)
    kind = str(spec.get("kind", "line"))
    if axis_index is not None:
        spec["axis_index"] = axis_index
    if kind in {"text", "equation", "clipboard_image"} and "x" in spec and "y" in spec:
        spec["x"], spec["y"] = point
    elif kind == "hline":
        spec["value"] = point[1]
    elif kind == "vline":
        spec["value"] = point[0]
    elif all(key in spec for key in ("x1", "x2", "y1", "y2")):
        centre_x = 0.5 * (float(spec["x1"]) + float(spec["x2"]))
        centre_y = 0.5 * (float(spec["y1"]) + float(spec["y2"]))
        dx = point[0] - centre_x
        dy = point[1] - centre_y
        spec["x1"] = float(spec["x1"]) + dx
        spec["x2"] = float(spec["x2"]) + dx
        spec["y1"] = float(spec["y1"]) + dy
        spec["y2"] = float(spec["y2"]) + dy
    spec["zorder"] = float(spec.get("zorder", 10.0)) + 0.25
    return spec


# Responsive toolbar/ribbon layouts are debounced with a short timer rather
# than after_idle: every re-pack fires <Configure> again, and idle callbacks are
# flushed by each update_idletasks(), which at start-up cascaded into hundreds
# of nested layouts and figure redraws.
_LAYOUT_DEBOUNCE_MS = 40


class DeferredDrawCanvas(FigureCanvasTkAgg):
    """Tk canvas that postpones rendering while it is not on screen.

    Each application tab carries several plot canvases, and rendering one
    figure takes close to a second on slower machines. Canvases on hidden tabs
    are only marked as stale; they are rendered when their tab is shown (see
    ``flush_deferred_canvas_draws``).
    """

    _pending: "set[DeferredDrawCanvas]" = set()

    def draw(self):
        widget = self.get_tk_widget()
        try:
            viewable = bool(widget.winfo_viewable())
        except tk.TclError:
            return
        if not viewable:
            DeferredDrawCanvas._pending.add(self)
            return
        DeferredDrawCanvas._pending.discard(self)
        super().draw()


def flush_deferred_canvas_draws(_event=None) -> None:
    """Render deferred canvases that have become visible."""
    for canvas in list(DeferredDrawCanvas._pending):
        try:
            widget = canvas.get_tk_widget()
            if not widget.winfo_exists():
                DeferredDrawCanvas._pending.discard(canvas)
            elif widget.winfo_viewable():
                canvas.draw()
        except tk.TclError:
            DeferredDrawCanvas._pending.discard(canvas)


class InspectorResizeHandle(tk.Frame):
    """Shared bounded drag handle for all main-tab inspector panels."""

    def __init__(self, master: tk.Misc, inspector: ttk.Frame):
        super().__init__(
            master,
            width=7,
            background=PALETTE["workbench"],
            cursor="sb_h_double_arrow",
            borderwidth=0,
            highlightthickness=0,
            takefocus=False,
        )
        self.inspector = inspector
        self._drag_origin_x = 0
        self._drag_origin_width = INSPECTOR_WIDTH
        self.pack_propagate(False)
        tk.Frame(
            self,
            width=1,
            background=PALETTE["border"],
            borderwidth=0,
            highlightthickness=0,
        ).pack(fill="y", expand=True, padx=3)
        self.bind("<ButtonPress-1>", self._start_drag, add="+")
        self.bind("<B1-Motion>", self._drag, add="+")
        self.bind("<Double-Button-1>", lambda _event: self.set_width(INSPECTOR_WIDTH), add="+")

        top = self.winfo_toplevel()
        registry = getattr(top, "_matsas_inspector_registry", None)
        if registry is None:
            registry = []
            setattr(top, "_matsas_inspector_registry", registry)
        registry.append(inspector)
        shared_width = int(getattr(top, "_matsas_inspector_width", INSPECTOR_WIDTH))
        self.set_width(shared_width)

    @staticmethod
    def _bounded(width: int | float) -> int:
        return max(INSPECTOR_MIN_WIDTH, min(INSPECTOR_MAX_WIDTH, int(round(width))))

    def set_width(self, width: int | float) -> int:
        bounded = self._bounded(width)
        top = self.winfo_toplevel()
        setattr(top, "_matsas_inspector_width", bounded)
        registry = list(getattr(top, "_matsas_inspector_registry", []))
        alive: list[ttk.Frame] = []
        for panel in registry:
            try:
                if panel.winfo_exists():
                    panel.configure(width=bounded)
                    alive.append(panel)
            except tk.TclError:
                continue
        setattr(top, "_matsas_inspector_registry", alive)
        return bounded

    def _start_drag(self, event: tk.Event) -> str:
        self._drag_origin_x = int(event.x_root)
        try:
            self._drag_origin_width = int(self.inspector.winfo_width())
        except tk.TclError:
            self._drag_origin_width = INSPECTOR_WIDTH
        return "break"

    def _drag(self, event: tk.Event) -> str:
        delta = int(event.x_root) - self._drag_origin_x
        self.set_width(self._drag_origin_width + delta)
        return "break"

RESULT_SOURCE_OPTIONS = (
    "Two-phase Invariant",
    "Three-phase Invariant",
    "Scattering Models",
)

RESULT_PROPERTY_SPECS: dict[str, dict[str, object]] = {
    "Sample sequence": {
        "attribute": None,
        "axis": "Sample sequence",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "Pressure (MPa)": {
        "attribute": "pressure_mpa",
        "axis": "Pressure (MPa)",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "Temperature (°C)": {
        "attribute": "temperature_c",
        "axis": "Temperature (°C)",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "SLD phase 1 (10⁻⁶ Å⁻²)": {
        "attribute": "sld1_1e6_a2",
        "axis": "SLD phase 1 (10⁻⁶ Å⁻²)",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "SLD phase 2 (10⁻⁶ Å⁻²)": {
        "attribute": "sld2_1e6_a2",
        "axis": "SLD phase 2 (10⁻⁶ Å⁻²)",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "SLD phase 3 (10⁻⁶ Å⁻²)": {
        "attribute": "sld3_1e6_a2",
        "axis": "SLD phase 3 (10⁻⁶ Å⁻²)",
        "sources": ("Three-phase Invariant", "Scattering Models"),
    },
    "Density phase 1 (g cm⁻³)": {
        "attribute": "density1_g_cm3",
        "axis": "Density phase 1 (g cm⁻³)",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "Density phase 2 (g cm⁻³)": {
        "attribute": "density2_g_cm3",
        "axis": "Density phase 2 (g cm⁻³)",
        "sources": RESULT_SOURCE_OPTIONS,
    },
    "Density phase 3 (g cm⁻³)": {
        "attribute": "density3_g_cm3",
        "axis": "Density phase 3 (g cm⁻³)",
        "sources": ("Three-phase Invariant", "Scattering Models"),
    },
    "Equivalent-volume radius (nm)": {
        "attribute": None,
        "axis": "Equivalent-volume radius (nm)",
        "sources": ("Scattering Models",),
        "curve_axis": True,
    },
    "Equivalent-volume diameter (nm)": {
        "attribute": None,
        "axis": "Equivalent-volume diameter (nm)",
        "sources": ("Scattering Models",),
        "curve_axis": True,
    },
    "Q (Å⁻¹)": {
        "attribute": None,
        "axis": "Q (Å⁻¹)",
        "sources": ("Scattering Models",),
        "curve_axis": True,
    },
}

RESULT_METRIC_SPECS: dict[str, dict[str, object]] = {
    "Phase 1 volume fraction": {
        "kind": "result",
        "key": "phase1_volume_fraction",
        "uncertainty": "phase1_volume_fraction_uncertainty",
        "axis": "Phase 1 volume fraction",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Phase 2 volume fraction": {
        "kind": "result",
        "key": "phase2_volume_fraction",
        "uncertainty": "phase2_volume_fraction_uncertainty",
        "axis": "Phase 2 volume fraction",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Phase 3 volume fraction": {
        "kind": "result",
        "key": "phase3_volume_fraction",
        "uncertainty": "phase3_volume_fraction_uncertainty",
        "axis": "Phase 3 volume fraction",
        "sources": ("Three-phase Invariant",),
    },
    "Phase 2 saturation": {
        "kind": "result",
        "key": "phase2_saturation",
        "uncertainty": "phase2_saturation_uncertainty",
        "axis": "Phase 2 saturation",
        "sources": ("Three-phase Invariant",),
    },
    "Phase 3 saturation": {
        "kind": "result",
        "key": "phase3_saturation",
        "uncertainty": "phase3_saturation_uncertainty",
        "axis": "Phase 3 saturation",
        "sources": ("Three-phase Invariant",),
    },
    "Normalized invariant": {
        "kind": "result",
        "key": "normalized_invariant",
        "uncertainty": "normalized_invariant_uncertainty",
        "axis": "Normalized invariant",
        "sources": ("Two-phase Invariant",),
    },
    "Total invariant (Å⁻⁴)": {
        "kind": "analysis",
        "key": "q_total",
        "uncertainty": "q_total_uncertainty",
        "axis": "Total invariant (Å⁻⁴)",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Measured invariant (Å⁻⁴)": {
        "kind": "analysis",
        "key": "q_measured",
        "uncertainty": "q_measured_uncertainty",
        "axis": "Measured invariant (Å⁻⁴)",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Guinier invariant (Å⁻⁴)": {
        "kind": "analysis",
        "key": "q_guinier",
        "uncertainty": "q_guinier_uncertainty",
        "axis": "Guinier invariant (Å⁻⁴)",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Porod invariant (Å⁻⁴)": {
        "kind": "analysis",
        "key": "q_porod",
        "uncertainty": "q_porod_uncertainty",
        "axis": "Porod invariant (Å⁻⁴)",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Background (cm⁻¹)": {
        "kind": "analysis",
        "key": "background",
        "uncertainty": "background_uncertainty",
        "axis": "Background (cm⁻¹)",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Guinier radius Rg (Å)": {
        "kind": "fit",
        "fit": "guinier_fit",
        "key": "Rg_A",
        "axis": "Guinier radius Rg (Å)",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Fractal exponent": {
        "kind": "fit",
        "fit": "fractal_fit",
        "key": "exponent",
        "axis": "Fractal exponent",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Porod exponent": {
        "kind": "fit",
        "fit": "porod_fit",
        "key": "exponent",
        "axis": "Porod exponent",
        "sources": ("Two-phase Invariant", "Three-phase Invariant"),
    },
    "Invariant change from two-phase baseline (Å⁻⁴)": {
        "kind": "result",
        "key": "delta_invariant_A-4",
        "axis": "Invariant change from two-phase baseline (Å⁻⁴)",
        "sources": ("Three-phase Invariant",),
    },
    "Current two-phase baseline invariant (Å⁻⁴)": {
        "kind": "result",
        "key": "current_two_phase_baseline_invariant_A-4",
        "axis": "Current two-phase baseline invariant (Å⁻⁴)",
        "sources": ("Three-phase Invariant",),
    },
    "Phase 2 volume fraction / porosity": {
        "kind": "model_result",
        "key": "porosity",
        "uncertainty": "porosity_uncertainty",
        "axis": "Phase 2 volume fraction / porosity",
        "sources": ("Scattering Models",),
    },
    "Model phase 1 volume fraction": {
        "kind": "model_result",
        "key": "phase1_volume_fraction",
        "uncertainty": "phase1_volume_fraction_uncertainty",
        "axis": "Phase 1 volume fraction",
        "sources": ("Scattering Models",),
    },
    "Specific surface area phase 1 (m² g⁻¹)": {
        "kind": "model_result",
        "key": "specific_surface_area_m2_g_phase1",
        "uncertainty": "specific_surface_area_m2_g_phase1_uncertainty",
        "axis": "Specific surface area (m² g⁻¹ phase 1)",
        "sources": ("Scattering Models",),
    },
    "Specific surface area phase 2 (m² g⁻¹)": {
        "kind": "model_result",
        "key": "specific_surface_area_m2_g_phase2",
        "uncertainty": "specific_surface_area_m2_g_phase2_uncertainty",
        "axis": "Specific surface area (m² g⁻¹ phase 2)",
        "sources": ("Scattering Models",),
    },
    "Pore volume (cm³ g⁻¹ phase 1)": {
        "kind": "model_result",
        "key": "pore_volume_cm3_g_phase1",
        "uncertainty": "pore_volume_cm3_g_phase1_uncertainty",
        "axis": "Pore volume (cm³ g⁻¹ phase 1)",
        "sources": ("Scattering Models",),
    },
    "Interfacial area density (m² cm⁻³)": {
        "kind": "model_result",
        "key": "interfacial_area_density_m2_cm3_bulk",
        "uncertainty": "interfacial_area_density_m2_cm3_bulk_uncertainty",
        "axis": "Interfacial area density (m² cm⁻³ bulk)",
        "sources": ("Scattering Models",),
    },
    "IQ(0) (cm⁻¹)": {
        "kind": "model_result",
        "key": "IQ0_cm-1",
        "uncertainty": "IQ0_cm-1_uncertainty",
        "axis": "IQ(0) (cm⁻¹)",
        "sources": ("Scattering Models",),
    },
    "Mean radius by volume (nm)": {
        "kind": "model_result",
        "key": "mean_radius_volume_nm",
        "uncertainty": "mean_radius_volume_nm_uncertainty",
        "axis": "Volume-weighted mean radius (nm)",
        "sources": ("Scattering Models",),
    },
    "Mean radius by area (nm)": {
        "kind": "model_result",
        "key": "mean_radius_area_nm",
        "uncertainty": "mean_radius_area_nm_uncertainty",
        "axis": "Area-weighted mean radius (nm)",
        "sources": ("Scattering Models",),
    },
    "Mode radius by volume (nm)": {
        "kind": "model_result",
        "key": "mode_radius_volume_nm",
        "uncertainty": "mode_radius_volume_nm_uncertainty",
        "axis": "Volume-distribution mode radius (nm)",
        "sources": ("Scattering Models",),
    },
    "Mode radius by area (nm)": {
        "kind": "model_result",
        "key": "mode_radius_area_nm",
        "uncertainty": "mode_radius_area_nm_uncertainty",
        "axis": "Area-distribution mode radius (nm)",
        "sources": ("Scattering Models",),
    },
    "Mean equivalent-volume diameter by volume (nm)": {
        "kind": "model_result",
        "key": "mean_equivalent_diameter_volume_nm",
        "uncertainty": "mean_equivalent_diameter_volume_nm_uncertainty",
        "axis": "Volume-weighted mean equivalent-volume diameter (nm)",
        "sources": ("Scattering Models",),
    },
    "Mode equivalent-volume diameter by volume (nm)": {
        "kind": "model_result",
        "key": "mode_equivalent_diameter_volume_nm",
        "uncertainty": "mode_equivalent_diameter_volume_nm_uncertainty",
        "axis": "Volume-distribution mode equivalent-volume diameter (nm)",
        "sources": ("Scattering Models",),
    },
    "Spheroid equatorial diameter by volume (nm)": {
        "kind": "model_result",
        "key": "mean_equatorial_diameter_nm_volume_weighted",
        "axis": "Volume-weighted spheroid equatorial diameter (nm)",
        "sources": ("Scattering Models",),
    },
    "Spheroid polar dimension by volume (nm)": {
        "kind": "model_result",
        "key": "mean_polar_diameter_nm_volume_weighted",
        "axis": "Volume-weighted spheroid polar dimension (nm)",
        "sources": ("Scattering Models",),
    },
    "Cylinder radius by volume (nm)": {
        "kind": "model_result",
        "key": "mean_cylinder_radius_nm_volume_weighted",
        "axis": "Volume-weighted cylinder radius (nm)",
        "sources": ("Scattering Models",),
    },
    "Cylinder diameter by volume (nm)": {
        "kind": "model_result",
        "key": "mean_cylinder_diameter_nm_volume_weighted",
        "axis": "Volume-weighted cylinder diameter (nm)",
        "sources": ("Scattering Models",),
    },
    "Cylinder length by volume (nm)": {
        "kind": "model_result",
        "key": "mean_cylinder_length_nm_volume_weighted",
        "axis": "Volume-weighted cylinder length (nm)",
        "sources": ("Scattering Models",),
    },
    "Triaxial major dimension by volume (nm)": {
        "kind": "model_result",
        "key": "mean_major_dimension_nm_volume_weighted",
        "axis": "Volume-weighted triaxial major dimension (nm)",
        "sources": ("Scattering Models",),
    },
    "Triaxial intermediate dimension by volume (nm)": {
        "kind": "model_result",
        "key": "mean_intermediate_dimension_nm_volume_weighted",
        "axis": "Volume-weighted triaxial intermediate dimension (nm)",
        "sources": ("Scattering Models",),
    },
    "Triaxial minor dimension by volume (nm)": {
        "kind": "model_result",
        "key": "mean_minor_dimension_nm_volume_weighted",
        "axis": "Volume-weighted triaxial minor dimension (nm)",
        "sources": ("Scattering Models",),
    },
    "Prism length by volume (nm)": {
        "kind": "model_result",
        "key": "mean_length_nm_volume_weighted",
        "axis": "Volume-weighted prism length (nm)",
        "sources": ("Scattering Models",),
    },
    "Prism width by volume (nm)": {
        "kind": "model_result",
        "key": "mean_width_nm_volume_weighted",
        "axis": "Volume-weighted prism width (nm)",
        "sources": ("Scattering Models",),
    },
    "Prism aperture by volume (nm)": {
        "kind": "model_result",
        "key": "mean_aperture_nm_volume_weighted",
        "axis": "Volume-weighted prism aperture (nm)",
        "sources": ("Scattering Models",),
    },
    "Fitted fractal dimension": {
        "kind": "model_result",
        "key": "fitted_fractal_dimension",
        "axis": "Fitted fractal dimension",
        "sources": ("Scattering Models",),
    },
    "Model reduced chi-squared": {
        "kind": "model_statistic",
        "key": "reduced_chi_squared",
        "axis": "Reduced chi-squared",
        "sources": ("Scattering Models",),
    },
    "Model R²": {
        "kind": "model_statistic",
        "key": "r_squared",
        "axis": "R²",
        "sources": ("Scattering Models",),
    },
    "Total number density (cm⁻³)": {
        "kind": "model_result",
        "key": "total_number_density_cm-3",
        "axis": "Total number density (cm⁻³)",
        "sources": ("Scattering Models",),
    },
    "Mean particle volume (nm³)": {
        "kind": "model_result",
        "key": "mean_particle_volume_nm3",
        "axis": "Mean particle volume (nm³)",
        "sources": ("Scattering Models",),
    },
    "Mean particle surface area (nm²)": {
        "kind": "model_result",
        "key": "mean_particle_surface_area_nm2",
        "axis": "Mean particle surface area (nm²)",
        "sources": ("Scattering Models",),
    },
    "Bulk density (g cm⁻³)": {
        "kind": "model_result",
        "key": "bulk_density_g_cm3",
        "axis": "Bulk density (g cm⁻³)",
        "sources": ("Scattering Models",),
    },
    "Phase 2 mass fraction": {
        "kind": "model_result",
        "key": "phase2_mass_fraction",
        "axis": "Phase 2 mass fraction",
        "sources": ("Scattering Models",),
    },
    "Number probability f(r)": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "number_probability",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Number probability per size bin",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Number density by size (cm⁻³)": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "number_density_cm3",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Number density by size (cm⁻³)",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Volume fraction by size": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "volume_fraction_bin",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Volume fraction per size bin",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "dΦ/dR (nm⁻¹)": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "differential_volume_fraction_per_nm",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "dΦ/dR_v (nm⁻¹)",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "dΦ/dlog₁₀R": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "logarithmic_volume_distribution",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "dΦ/dlog₁₀R_v",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Area density by size (m² cm⁻³ nm⁻¹)": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "area_density_per_nm",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Area density per R_v",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Area density per log₁₀R": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "logarithmic_area_distribution",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Area density per log₁₀R_v",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Cumulative volume fraction": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "cumulative_volume_fraction",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Cumulative volume fraction",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Cumulative area fraction": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "cumulative_area_fraction",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "Cumulative area fraction",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "IQ(0) contribution by size (cm⁻¹)": {
        "kind": "model_curve",
        "x_attribute": "radius_nm",
        "y_attribute": "iq0_bin_cm1",
        "x_property": "Equivalent-volume radius (nm)",
        "axis": "IQ(0) contribution by size (cm⁻¹)",
        "basis_dynamic": True,
        "sources": ("Scattering Models",),
    },
    "Processed intensity vs Q (cm⁻¹)": {
        "kind": "model_curve",
        "x_attribute": "q",
        "y_attribute": "processed_intensity",
        "x_property": "Q (Å⁻¹)",
        "axis": "Processed intensity (cm⁻¹)",
        "sources": ("Scattering Models",),
    },
    "Fitted intensity vs Q (cm⁻¹)": {
        "kind": "model_curve",
        "x_attribute": "q",
        "y_attribute": "fitted_intensity",
        "x_property": "Q (Å⁻¹)",
        "axis": "Fitted intensity (cm⁻¹)",
        "sources": ("Scattering Models",),
    },
    "Weighted residual vs Q": {
        "kind": "model_curve",
        "x_attribute": "q",
        "y_attribute": "weighted_residuals",
        "x_property": "Q (Å⁻¹)",
        "axis": "Weighted residual",
        "sources": ("Scattering Models",),
    },
}

# Mass-normalised pore metrics, fractal dimensions and distributions (MATSAS 2021 Eqs. 16-18, Table 2;
# gui/pdsp_classic.py), computed on demand from a PDSP-family fit.
_CLASSIC_SCALARS = (
    ("Scattering slope m", "slope_m", "Slope m of log I vs log Q"),
    ("Fractal dimension Df", "Df", "Df = 6 + m"),
    ("Surface fractal dimension Ds", "Ds", "Ds = 6 + m_s"),
    ("Pore fractal dimension Dp", "Dp", "Dp = −m_p"),
    ("f(r) power-law slope", "fr_power_law_slope", "f(r) power-law slope"),
    ("Incoherent background (cm⁻¹)", "incoherent_background_cm1", "Incoherent background (cm⁻¹)"),
    ("Specific surface area per gram grain (m² g⁻¹)", "SSA_eq16_m2_g", "Specific surface area (m² g⁻¹ grain)"),
    ("Specific surface area, macropores (m² g⁻¹)", "SSA_macro_m2_g", "Specific surface area, macropores (m² g⁻¹ grain)"),
    ("Specific surface area, mesopores (m² g⁻¹)", "SSA_meso_m2_g", "Specific surface area, mesopores (m² g⁻¹ grain)"),
    ("Specific surface area, micropores (m² g⁻¹)", "SSA_micro_m2_g", "Specific surface area, micropores (m² g⁻¹ grain)"),
    ("Pore volume per gram grain (cm³ g⁻¹)", "pore_volume_eq18_cm3_g", "Pore volume (cm³ g⁻¹ grain)"),
    ("Pore volume, macropores (cm³ g⁻¹)", "pore_volume_macro_cm3_g", "Pore volume, macropores (cm³ g⁻¹ grain)"),
    ("Pore volume, mesopores (cm³ g⁻¹)", "pore_volume_meso_cm3_g", "Pore volume, mesopores (cm³ g⁻¹ grain)"),
    ("Pore volume, micropores (cm³ g⁻¹)", "pore_volume_micro_cm3_g", "Pore volume, micropores (cm³ g⁻¹ grain)"),
    ("Porosity, macropores", "porosity_macro", "Porosity, macropores"),
    ("Porosity, mesopores", "porosity_meso", "Porosity, mesopores"),
    ("Porosity, micropores", "porosity_micro", "Porosity, micropores"),
    ("Fit SSQ (log₁₀ residuals)", "SSQ_log10", "SSQ (mean squared log₁₀ residual)"),
)
for _label, _key, _axis in _CLASSIC_SCALARS:
    RESULT_METRIC_SPECS[_label] = {
        "kind": "classic_result",
        "key": _key,
        "uncertainty": f"{_key}_uncertainty",
        "axis": _axis,
        "sources": ("Scattering Models",),
    }
_CLASSIC_CURVES = (
    ("f(r) number probability density (nm⁻¹)", "radius_nm", "f_r_per_nm", "Equivalent-volume radius (nm)", "f(r), number probability density (nm⁻¹)"),
    ("Error sensitivity dSSQ/dlog IQ0", "diameter_nm", "error_sensitivity_dSSQ_dlogIQ0", "Equivalent-volume diameter (nm)", "dSSQ/dlog₁₀ IQ0 (dimensionless)"),
    ("Cumulative pore area (m² g⁻¹)", "diameter_nm", "pore_area_cumulative_m2_g", "Equivalent-volume diameter (nm)", "Cumulative pore area (m² g⁻¹)"),
    ("dA/dlog D (m² g⁻¹)", "diameter_nm", "dA_dlogD_m2_g", "Equivalent-volume diameter (nm)", "dA/dlog D (m² g⁻¹)"),
    ("dA/dD (m² g⁻¹ nm⁻¹)", "diameter_nm", "dA_dD_m2_g_nm", "Equivalent-volume diameter (nm)", "dA/dD (m² g⁻¹ nm⁻¹)"),
    ("Incremental pore area (m² g⁻¹)", "diameter_nm", "pore_area_increment_m2_g", "Equivalent-volume diameter (nm)", "Incremental pore area (m² g⁻¹)"),
    ("Cumulative pore volume (cm³ g⁻¹)", "diameter_nm", "pore_volume_cumulative_cm3_g", "Equivalent-volume diameter (nm)", "Cumulative pore volume (cm³ g⁻¹)"),
    ("dV/dlog D (cm³ g⁻¹)", "diameter_nm", "dV_dlogD_cm3_g", "Equivalent-volume diameter (nm)", "dV/dlog D (cm³ g⁻¹)"),
    ("dV/dD (cm³ g⁻¹ nm⁻¹)", "diameter_nm", "dV_dD_cm3_g_nm", "Equivalent-volume diameter (nm)", "dV/dD (cm³ g⁻¹ nm⁻¹)"),
    ("Incremental pore volume (cm³ g⁻¹)", "diameter_nm", "pore_volume_increment_cm3_g", "Equivalent-volume diameter (nm)", "Incremental pore volume (cm³ g⁻¹)"),
)
for _label, _x, _y, _prop, _axis in _CLASSIC_CURVES:
    RESULT_METRIC_SPECS[_label] = {
        "kind": "model_curve",
        "classic": True,
        "x_attribute": _x,
        "y_attribute": _y,
        "x_property": _prop,
        "axis": _axis,
        "sources": ("Scattering Models",),
    }

_CLASSIC_CACHE: dict[int, tuple[object, object]] = {}


def _classic_outputs_for(profile) -> dict | None:
    """MATSAS 2021 outputs for a PDSP-family fit, cached per analysis object (None if not applicable)."""
    analysis = getattr(profile, "model_analysis", None)
    if analysis is None:
        return None
    cached = _CLASSIC_CACHE.get(id(analysis))
    if cached is not None and cached[0] is analysis:
        return cached[1]  # type: ignore[return-value]
    try:
        model = analysis.settings.get("model", {}) if isinstance(analysis.settings, dict) else {}
        if not model.get("model_name"):
            raise ValueError("not a PDSP-family fit")
        out = classic_matsas_outputs(profile, analysis)
    except Exception:  # noqa: BLE001 - only PDSP-family fits with densities have these outputs
        out = None
    _CLASSIC_CACHE[id(analysis)] = (analysis, out)
    return out

RESULT_DEFAULT_METRIC = {
    "Two-phase Invariant": "Phase 2 volume fraction",
    "Three-phase Invariant": "Phase 3 volume fraction",
    "Scattering Models": "Phase 2 volume fraction / porosity",
}

RESULT_LINE_TOOLS = (
    ("line", "origin_line.png", "Straight line"),
    ("elbow_line", "origin_line_elbow.png", "Elbow line"),
    ("curve", "origin_curve.png", "Curved line"),
    ("horizontal_line", "origin_line_horizontal.png", "Horizontal line segment"),
    ("vertical_line", "origin_line_vertical.png", "Vertical line segment"),
)

RESULT_ARROW_TOOLS = (
    ("arrow", "origin_arrow.png", "Straight arrow"),
    ("double_arrow", "origin_double_arrow.png", "Straight double-ended arrow"),
    ("elbow_arrow", "origin_arrow_elbow.png", "Elbow arrow"),
    ("elbow_double_arrow", "origin_arrow_elbow_double.png", "Elbow double-ended arrow"),
    ("curved_arrow", "origin_arrow_curved.png", "Curved arrow"),
    (
        "curved_double_arrow",
        "origin_arrow_curved_double.png",
        "Curved double-ended arrow",
    ),
)

ARROW_STYLE_OPTIONS = (
    ("Open", "->", "<->"),
    ("Triangle", "-|>", "<|-|>"),
    ("Simple", "simple", "<|-|>"),
    ("Fancy", "fancy", "<|-|>"),
    ("Wedge", "wedge", "<|-|>"),
)

RESULT_FILLED_SHAPE_TOOLS = (
    ("filled_rectangle", "origin_filled_rectangle.png", "Filled rectangle"),
    ("filled_square", "origin_filled_square.png", "Filled square"),
    ("filled_ellipse", "origin_filled_ellipse.png", "Filled ellipse"),
    ("filled_circle", "origin_filled_circle.png", "Filled circle"),
    ("filled_triangle", "origin_filled_triangle.png", "Filled triangle"),
    ("filled_diamond", "origin_filled_diamond.png", "Filled diamond"),
    ("filled_roundrect", "origin_filled_roundrect.png", "Filled rounded rectangle"),
)

RESULT_SHAPE_TOOLS = (
    ("rectangle", "origin_rectangle.png", "Rectangle"),
    ("square", "origin_square.png", "Square"),
    ("ellipse", "origin_ellipse.png", "Ellipse"),
    ("circle", "origin_circle.png", "Circle"),
    ("triangle", "origin_triangle.png", "Triangle"),
    ("diamond", "origin_diamond.png", "Diamond"),
    ("roundrect", "origin_roundrect.png", "Rounded rectangle"),
)

RESULT_REFERENCE_TOOLS = (
    ("hline", "origin_hline.png", "Horizontal reference line"),
    ("vline", "origin_vline.png", "Vertical reference line"),
)

RESULT_DRAG_ANNOTATION_MODES = frozenset({"box"}) | frozenset(
    mode
    for group in (
        RESULT_LINE_TOOLS,
        RESULT_ARROW_TOOLS,
        RESULT_FILLED_SHAPE_TOOLS,
        RESULT_SHAPE_TOOLS,
    )
    for mode, _icon, _label in group
)

RESULT_ANNOTATION_MODE_GROUP = {
    "box": "filled_shape_group",  # backward-compatible alias
    **{mode: "line_group" for mode, _icon, _label in RESULT_LINE_TOOLS},
    **{mode: "arrow_group" for mode, _icon, _label in RESULT_ARROW_TOOLS},
    **{mode: "filled_shape_group" for mode, _icon, _label in RESULT_FILLED_SHAPE_TOOLS},
    **{mode: "shape_group" for mode, _icon, _label in RESULT_SHAPE_TOOLS},
    **{mode: "reference_group" for mode, _icon, _label in RESULT_REFERENCE_TOOLS},
}

RESULT_ANNOTATION_MODES = frozenset(
    {"select", "move", "text", "equation", *RESULT_ANNOTATION_MODE_GROUP}
)


def resource_path(relative: str) -> Path:
    bundled = getattr(sys, "_MEIPASS", None)
    candidates = []
    if bundled:
        candidates.append(Path(bundled))
    candidates.extend((Path(__file__).resolve().parent.parent, Path(sys.prefix)))
    for base in candidates:
        candidate = base / relative
        if candidate.exists():
            return candidate
    return candidates[0] / relative


def _set_windows_app_user_model_id() -> None:
    """Give Windows a stable application identity for the taskbar icon."""
    if sys.platform != "win32":
        return
    try:
        import ctypes

        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(
            "AmirsamanRezaeyan.MATSAS"
        )
    except Exception:  # noqa: BLE001, S110
        # The iconbitmap/iconphoto calls remain valid fallbacks.
        pass


def _load_logo(master: tk.Misc, size: int = 48) -> tk.PhotoImage | None:
    try:
        image = tk.PhotoImage(
            master=master, file=str(resource_path("assets/matsas_logo.png"))
        )
        scale = max(1, round(image.width() / size))
        return image.subsample(scale, scale) if scale > 1 else image
    except tk.TclError:
        return None


def _optional_float(text: str, field_name: str) -> float | None:
    stripped = text.strip()
    if not stripped:
        return None
    try:
        return float(stripped)
    except ValueError as exc:
        raise ValueError(f"{field_name} must be numeric or blank.") from exc


def _required_float(text: str, field_name: str) -> float:
    value = _optional_float(text, field_name)
    if value is None:
        raise ValueError(f"{field_name} is required.")
    return value


def _clean_numeric(value: object) -> float | None:
    parsed = pd.to_numeric(value, errors="coerce")
    return None if pd.isna(parsed) else float(parsed)


def _unique_profiles(profiles: Iterable[SANSProfile]) -> list[SANSProfile]:
    result: list[SANSProfile] = []
    seen: set[int] = set()
    for profile in profiles:
        identity = id(profile)
        if identity not in seen:
            seen.add(identity)
            result.append(profile)
    return result


def _mousewheel_units(event: tk.Event) -> int:
    delta = int(getattr(event, "delta", 0) or 0)
    if delta:
        steps = int(-delta / 120)
        return steps if steps else (-1 if delta > 0 else 1)
    button = int(getattr(event, "num", 0) or 0)
    if button == 4:
        return -1
    if button == 5:
        return 1
    return 0


def _bind_vertical_mousewheel(
    widget: tk.Misc,
    scroll_callback: Callable[[int], None],
) -> None:
    """Bind wheel/touchpad scrolling to a widget tree without requiring focus."""

    def handle(event: tk.Event) -> str | None:
        units = _mousewheel_units(event)
        if units:
            scroll_callback(units)
            return "break"
        return None

    def bind_one(current: tk.Misc) -> None:
        if not bool(getattr(current, "_matsas_vertical_wheel_bound", False)):
            current.bind("<MouseWheel>", handle, add="+")
            current.bind("<Button-4>", handle, add="+")
            current.bind("<Button-5>", handle, add="+")
            current._matsas_vertical_wheel_bound = True
        for child in current.winfo_children():
            bind_one(child)

    bind_one(widget)


def _safe_export_stem(name: str) -> str:
    stem = re.sub(r"[^A-Za-z0-9._-]+", "_", str(name).strip()).strip("._")
    return stem or "profile"


def _json_ready(value: object) -> object:
    if is_dataclass(value):
        return _json_ready(asdict(value))
    if isinstance(value, np.ndarray):
        return _json_ready(value.tolist())
    if isinstance(value, np.generic):
        return _json_ready(value.item())
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_json_ready(item) for item in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def _invariant_fit_series(profile: SANSProfile, fit_name: str) -> np.ndarray:
    values = np.full_like(profile.q, np.nan, dtype=float)
    analysis = profile.analysis
    if analysis is None:
        return values
    fit = {
        "Guinier": analysis.guinier_fit,
        "Fractal": analysis.fractal_fit,
        "Porod": analysis.porod_fit,
    }[fit_name]
    if not fit.success or fit.qmin is None or fit.qmax is None:
        return values
    mask = (profile.q >= fit.qmin) & (profile.q <= fit.qmax)
    q_fit = profile.q[mask]
    if not q_fit.size:
        return values
    if fit_name == "Guinier":
        values[mask] = fit.values["I0_cm-1"] * np.exp(
            -((q_fit * fit.values["Rg_A"]) ** 2) / 3.0
        )
    else:
        values[mask] = fit.values["amplitude"] * q_fit ** (-fit.values["exponent"])
    return values


def _write_complete_gui_export(
    profile: SANSProfile,
    output: Path,
    *,
    model: bool,
) -> list[Path]:
    """Write measured arrays, analysed/fitted arrays, and complete machine-readable results."""
    output.mkdir(parents=True, exist_ok=True)
    stem = _safe_export_stem(profile.name)
    created: list[Path] = []

    measured_path = output / f"{stem}_complete_measured_data.csv"
    intensity_suffix = intensity_csv_suffix(profile)
    with measured_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("Q_A-1", f"I_{intensity_suffix}", f"dI_{intensity_suffix}", "dQ_A-1"))
        writer.writerows(
            zip(
                profile.q,
                profile.intensity,
                profile.d_intensity,
                profile.d_q,
                strict=True,
            )
        )
    created.append(measured_path)

    if model and profile.model_analysis is not None:
        analysis = profile.model_analysis
        fit_path = output / f"{stem}_complete_analysed_fit_data.csv"
        fit_columns: list[tuple[str, np.ndarray]] = [
            ("Q_A-1", analysis.q),
            (f"I_measured_{intensity_suffix}", analysis.measured_intensity),
            (f"I_processed_{intensity_suffix}", analysis.processed_intensity),
            (f"dI_processed_{intensity_suffix}", analysis.processed_uncertainty),
            (f"dI_effective_{intensity_suffix}", analysis.effective_uncertainty),
            (f"I_fitted_{intensity_suffix}", analysis.fitted_intensity),
            (f"I_fitted_lower_{intensity_suffix}", analysis.fitted_intensity_lower),
            (f"I_fitted_upper_{intensity_suffix}", analysis.fitted_intensity_upper),
            ("weighted_residual", analysis.weighted_residuals),
        ]
        with fit_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([name for name, _array in fit_columns])
            writer.writerows(zip(*(array for _name, array in fit_columns), strict=True))
        created.append(fit_path)

        distribution_path = output / f"{stem}_complete_distribution_data.csv"
        distribution_columns: list[tuple[str, np.ndarray]] = []
        for name in (
            "radius_nm",
            "number_probability",
            "number_density_cm3",
            "volume_fraction_bin",
            "volume_fraction_lower",
            "volume_fraction_upper",
            "differential_volume_fraction_per_nm",
            "logarithmic_volume_distribution",
            "cumulative_volume_fraction",
            "area_density_per_nm",
            "logarithmic_area_distribution",
            "cumulative_area_fraction",
            "iq0_bin_cm1",
        ):
            array = np.asarray(getattr(analysis, name), dtype=float)
            if array.ndim == 1 and array.size == analysis.radius_nm.size:
                distribution_columns.append((name, array))
        if distribution_columns:
            with distribution_path.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow([name for name, _array in distribution_columns])
                writer.writerows(
                    zip(*(array for _name, array in distribution_columns), strict=True)
                )
            created.append(distribution_path)
        complete_analysis: object = analysis
    elif not model and profile.analysis is not None:
        analysis = profile.analysis
        analysed_path = output / f"{stem}_complete_analysed_fit_data.csv"
        background_corrected = (
            np.asarray(analysis.background_corrected_intensity, dtype=float)
            if analysis.background_corrected_intensity is not None
            else np.full_like(profile.q, np.nan, dtype=float)
        )
        analysed_uncertainty = (
            np.asarray(analysis.analysed_uncertainty, dtype=float)
            if analysis.analysed_uncertainty is not None
            else np.full_like(profile.q, np.nan, dtype=float)
        )
        columns = [
            ("Q_A-1", profile.q),
            (f"I_measured_{intensity_suffix}", profile.intensity),
            (f"dI_measured_{intensity_suffix}", profile.d_intensity),
            ("dQ_A-1", profile.d_q),
            (f"I_background_corrected_{intensity_suffix}", background_corrected),
            (f"I_analysed_{intensity_suffix}", np.asarray(analysis.corrected_intensity, dtype=float)),
            (f"dI_analysed_{intensity_suffix}", analysed_uncertainty),
            (f"I_guinier_fit_{intensity_suffix}", _invariant_fit_series(profile, "Guinier")),
            (f"I_fractal_fit_{intensity_suffix}", _invariant_fit_series(profile, "Fractal")),
            (f"I_porod_fit_{intensity_suffix}", _invariant_fit_series(profile, "Porod")),
        ]
        with analysed_path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([name for name, _array in columns])
            writer.writerows(zip(*(array for _name, array in columns), strict=True))
        created.append(analysed_path)
        complete_analysis = analysis
    else:
        return created

    complete_path = output / f"{stem}_complete_results.json"
    payload = {
        "report_schema": sas_report_metadata(profile, "two-component scattering model" if model else "scattering invariant"),
        "profile": {
            "name": profile.name,
            "source_path": str(profile.source_path) if profile.source_path else None,
            "pressure_mpa": profile.pressure_mpa,
            "temperature_c": profile.temperature_c,
            "sld1_1e6_a2": profile.sld1_1e6_a2,
            "sld2_1e6_a2": profile.sld2_1e6_a2,
            "sld3_1e6_a2": profile.sld3_1e6_a2,
            "density1_g_cm3": profile.density1_g_cm3,
            "density2_g_cm3": profile.density2_g_cm3,
            "density3_g_cm3": profile.density3_g_cm3,
            "is_reference": profile.is_reference,
            "technique": profile.technique.value,
            "intensity_scale": profile.intensity_scale.value,
            "sample_metadata": _json_ready(profile.sample_metadata),
            "contrast_metadata": _json_ready(profile.contrast_metadata),
            "acquisition_metadata": _json_ready(profile.acquisition_metadata),
            "wavelength_a": profile.wavelength_a,
            "xray_energy_kev": profile.xray_energy_kev,
            "source_provenance": profile.source_provenance,
            "reduction_state": profile.reduction_state,
        },
        "analysis_kind": "two_phase_model" if model else "invariant",
        "analysis": _json_ready(complete_analysis),
    }
    complete_path.write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    created.append(complete_path)
    return created


def _make_graph_options(
    master: tk.Misc,
    existing: dict[str, tk.Variable] | None = None,
) -> dict[str, tk.Variable]:
    result = existing if existing is not None else {}
    for key, default in GRAPH_OPTION_DEFAULTS.items():
        if key in result:
            continue
        if isinstance(default, bool):
            result[key] = tk.BooleanVar(master=master, value=default)
        else:
            result[key] = tk.StringVar(master=master, value=default)
    return result


class PasteProfileDialog(simpledialog.Dialog):
    def body(self, master: tk.Misc) -> tk.Widget:
        self.resizable(True, True)
        self._help_popup: tk.Toplevel | None = None

        tk.Label(
            master,
            text="Profile name",
            background=master.cget("background"),
            foreground=PALETTE["text"],
            font=("Segoe UI", 9),
            borderwidth=0,
            highlightthickness=0,
            relief="flat",
            padx=0,
            pady=0,
        ).grid(
            row=0,
            column=0,
            sticky="w",
        )

        self.name_var = tk.StringVar()

        name_entry = ttk.Entry(
            master,
            textvariable=self.name_var,
            width=42,
        )
        name_entry.grid(
            row=0,
            column=1,
            sticky="ew",
            padx=(8, 6),
        )

        self.help_button = HelpIconButton(
            master,
            self._toggle_help,
        )
        self.help_button.configure(
            background=master.cget("background"),
            activebackground=master.cget("background"),
            borderwidth=0,
            highlightthickness=0,
            relief="flat",
        )
        self.help_button.grid(
            row=0,
            column=2,
            sticky="e",
        )

        text_frame = ttk.Frame(master)
        text_frame.grid(
            row=1,
            column=0,
            columnspan=3,
            sticky="nsew",
            pady=(6, 0),
        )

        self.text = tk.Text(
            text_frame,
            width=78,
            height=22,
            wrap="none",
            undo=True,
        )

        y_scroll = ttk.Scrollbar(
            text_frame,
            orient="vertical",
            command=self.text.yview,
        )

        x_scroll = ttk.Scrollbar(
            text_frame,
            orient="horizontal",
            command=self.text.xview,
        )

        self.text.configure(
            yscrollcommand=y_scroll.set,
            xscrollcommand=x_scroll.set,
        )

        self.text.grid(
            row=0,
            column=0,
            sticky="nsew",
        )
        y_scroll.grid(
            row=0,
            column=1,
            sticky="ns",
        )
        x_scroll.grid(
            row=1,
            column=0,
            sticky="ew",
        )

        text_frame.grid_columnconfigure(0, weight=1)
        text_frame.grid_rowconfigure(0, weight=1)

        master.grid_columnconfigure(1, weight=1)
        master.grid_rowconfigure(1, weight=1)

        return name_entry

    def _help_text(self) -> str:
        return (
            "Enter a profile name, then paste the reduced scattering data "
            "into the table area.\n\n"
            "Expected numeric columns:\n"
            "Q, I, dI, dQ\n\n"
            "Q and I are required. dI and dQ may be included when available. "
            "Delimiters and header text are ignored."
        )

    def _toggle_help(self) -> None:
        if self._help_popup is not None:
            try:
                self._help_popup.destroy()
            except tk.TclError:
                pass
            self._help_popup = None
            return

        button = self.help_button

        window = tk.Toplevel(self)
        window.wm_overrideredirect(True)

        try:
            window.attributes("-topmost", True)
        except tk.TclError:
            pass

        frame = tk.Frame(
            window,
            background="#FFFFFF",
            highlightbackground="#AEB9C3",
            highlightthickness=1,
            borderwidth=0,
        )
        frame.pack(fill="both", expand=True)

        tk.Label(
            frame,
            text=self._help_text(),
            background="#FFFFFF",
            foreground="#111111",
            justify="left",
            anchor="nw",
            wraplength=360,
            font=("Segoe UI", 9),
            padx=11,
            pady=9,
        ).pack(fill="both", expand=True)

        window.update_idletasks()

        width = max(
            300,
            min(390, int(window.winfo_reqwidth())),
        )
        height = int(window.winfo_reqheight())

        x = int(
            button.winfo_rootx()
            + button.winfo_width()
            - width
        )
        y = int(
            button.winfo_rooty()
            + button.winfo_height()
            + 4
        )

        x = max(
            8,
            min(
                x,
                int(button.winfo_screenwidth()) - width - 8,
            ),
        )

        if y + height > int(button.winfo_screenheight()) - 8:
            y = max(
                8,
                int(button.winfo_rooty() - height - 4),
            )

        window.geometry(
            f"{width}x{height}+{x}+{y}"
        )

        self._help_popup = window
      
    def validate(self) -> bool:
        if not self.text.get("1.0", "end").strip():
            messagebox.showerror(
                "Missing data", "Paste at least two numeric columns.", parent=self
            )
            return False
        return True

    def apply(self) -> None:
        self.result = (
            self.name_var.get().strip() or "pasted_profile",
            self.text.get("1.0", "end"),
        )

    def destroy(self) -> None:
        if self._help_popup is not None:
            try:
                self._help_popup.destroy()
            except tk.TclError:
                pass
            self._help_popup = None

        super().destroy()

class _SLDCalculatorDialog(simpledialog.Dialog):
    """Shared two-tab pure-material / homogeneous-mixture SLD calculator."""

    probe_name = "SLD"
    default_material = "Quartz"
    DIALOG_WIDTH = 460
    DIALOG_HEIGHT = 305
    MIXTURE_ROWS_HEIGHT = 72
    MIXTURE_RESULT_LINES = 5

    def body(self, master: tk.Misc):
        self.material_var = tk.StringVar(value=self.default_material)
        record = find_material(self.default_material)
        self.density_var = tk.StringVar(
            value=f"{record.density_g_cm3:g}" if record is not None else ""
        )
        self.result_var = tk.StringVar(
            value="Calculated SLD and related quantities will appear here."
        )
        self.mixture_result_var = tk.StringVar(
            value="Calculated mixture SLD and component contributions will appear here."
        )
        self._result = None
        self._mixture_result = None
        self._help_popup: tk.Toplevel | None = None
        self._mixture_rows: list[dict[str, object]] = []
        self._result_traces: list[tuple[tk.StringVar, str]] = []

        # Start from one compact geometry, but keep the calculator fully
        # resizable from its native window borders in both directions.
        self.after(0, self._apply_dialog_geometry)
        self.after_idle(lambda: self._tighten_dialog_body(master))

        # The dialog title already identifies the calculator, so start directly
        # with the two tabs.  The custom notebook style removes the default
        # white client rectangle and lets the dialog background remain plain.
        background = master.cget("background")
        notebook_style = ttk.Style(master)

        notebook_style.configure(
            "SLD.TNotebook",
            background=background,
            borderwidth=0,
            relief="flat",
            lightcolor=background,
            darkcolor=background,
        )

        notebook_style.configure(
            "SLD.TNotebook.Tab",
            padding=(12, 5),
            background="#DDE3E8",
            foreground="#465765",
        )

        notebook_style.map(
            "SLD.TNotebook.Tab",
            background=[
                ("selected", background),
                ("active", "#E8EDF1"),
            ],
            foreground=[
                ("selected", PALETTE["primary"]),
            ],
        )

        self.sld_notebook = ttk.Notebook(
            master,
            style="SLD.TNotebook",
        )
        self.sld_notebook.grid(row=0, column=0, sticky="nsew", padx=0, pady=0)
        self.help_button = HelpIconButton(master, self._toggle_help)
        self.help_button.configure(
            background=background,
            activebackground=background,
            borderwidth=0,
            highlightthickness=0,
            relief="flat",
        )
        self.help_button.place(relx=1.0, x=-4, y=3, anchor="ne")
        self.help_button.lift()
        self.pure_tab = tk.Frame(
            self.sld_notebook,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        self.mixture_tab = tk.Frame(
            self.sld_notebook,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        self.sld_notebook.add(self.pure_tab, text="Pure material")
        self.sld_notebook.add(self.mixture_tab, text="Mixture")
        self.sld_notebook.bind(
            "<<NotebookTabChanged>>", self._sld_tab_changed, add="+"
        )

        self._build_pure_tab(self.pure_tab, background)
        self._build_mixture_tab(self.mixture_tab, background)
        master.grid_columnconfigure(0, weight=1)
        master.grid_rowconfigure(0, weight=1)

        return self.material_combo

    def _sld_tab_changed(self, _event=None) -> None:
        try:
            selected = self.sld_notebook.select()
        except tk.TclError:
            return
        if selected != str(getattr(self, "mixture_tab", "")):
            return
        self.after_idle(self._position_mixture_headers)
        result_widget = getattr(self, "mixture_result_label", None)
        refresh = getattr(result_widget, "_matsas_refresh_scrollbar", None)
        if callable(refresh):
            self.after_idle(refresh)

    def _apply_dialog_geometry(self) -> None:
        try:
            self.geometry(f"{self.DIALOG_WIDTH}x{self.DIALOG_HEIGHT}")
            self.minsize(430, 250)
            self.resizable(True, True)
        except tk.TclError:
            pass

    def _tighten_dialog_body(self, master: tk.Misc) -> None:
        # tkinter.simpledialog.Dialog normally adds 5 px around its body.
        # Keep only a minimal native margin so the notebook sits close to all
        # four calculator edges without changing the general dialog styling.
        try:
            master.pack_configure(
                fill="both",
                expand=True,
                padx=4,
                pady=4,
            )
        except tk.TclError:
            pass

    def _caption(self, master: tk.Misc, text: str, background: str) -> tk.Label:
        return tk.Label(
            master,
            text=text,
            background=background,
            foreground=PALETTE["text"],
            font=("Segoe UI", 8),
            borderwidth=0,
            highlightthickness=0,
        )

    def _set_result_text(self, widget: tk.Text, value: str) -> None:
        if not widget.winfo_exists():
            return
        widget.delete("1.0", "end")
        widget.insert("1.0", value)
        widget.mark_set("insert", "1.0")
        widget.see("1.0")

    def _result_keypress(self, event: tk.Event) -> str | None:
        control = bool(int(getattr(event, "state", 0) or 0) & 0x4)
        key = str(getattr(event, "keysym", ""))
        if control and key.lower() == "a":
            widget = event.widget
            if isinstance(widget, tk.Text):
                widget.tag_add("sel", "1.0", "end-1c")
                widget.mark_set("insert", "1.0")
                widget.see("1.0")
            return "break"
        if control and key.lower() == "c":
            return None
        if key in {"Left", "Right", "Up", "Down", "Home", "End", "Prior", "Next"}:
            return None
        return "break"

    def _result_box(
        self,
        master: tk.Misc,
        variable: tk.StringVar,
        background: str,
        *,
        visible_lines: int | None = None,
        scroll_when_needed: bool = False,
    ) -> tuple[tk.Frame, tk.Text]:
        frame = tk.Frame(
            master,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        text = tk.Text(
            frame,
            wrap="word",
            undo=False,
            height=max(1, int(visible_lines or 3)),
            width=1,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            insertbackground=PALETTE["text"],
            selectbackground=PALETTE["selection"],
            relief="flat",
            borderwidth=0,
            highlightthickness=0,
            font=("Segoe UI", 8),
            padx=6,
            pady=4,
            cursor="xterm",
        )
        scrollbar: ttk.Scrollbar | None = None
        if scroll_when_needed:
            # Overlay the conditional scrollbar inside the result frame rather
            # than allocating a new geometry column for it. Longer result text
            # can therefore never widen the notebook/tabs or shift headings.
            scrollbar = ttk.Scrollbar(
                frame,
                orient="vertical",
                command=text.yview,
            )
            text.configure(yscrollcommand=scrollbar.set)
            text.grid(row=0, column=0, sticky="nsew")
            frame.grid_columnconfigure(0, weight=1)
            frame.grid_rowconfigure(0, weight=1)
            _bind_vertical_mousewheel(
                text,
                lambda units: text.yview_scroll(units, "units"),
            )
        else:
            text.pack(fill="both", expand=True)

        text.bind("<KeyPress>", self._result_keypress, add="+")
        text.bind("<<Paste>>", lambda _event: "break", add="+")
        text.bind("<<Cut>>", lambda _event: "break", add="+")

        def refresh_scrollbar() -> None:
            if scrollbar is None or visible_lines is None or not text.winfo_ismapped():
                return
            text.update_idletasks()
            line_count = max(1, int(text.index("end-1c").split(".", 1)[0]))
            _first, last = text.yview()
            needs_scroll = line_count > visible_lines or float(last) < 0.999999
            if needs_scroll:
                scrollbar.place(relx=1.0, x=0, y=0, relheight=1.0, anchor="ne")
                scrollbar.lift()
            else:
                scrollbar.place_forget()
                text.yview_moveto(0.0)

        def sync_result() -> None:
            self._set_result_text(text, variable.get())
            self.after_idle(refresh_scrollbar)

        setattr(text, "_matsas_refresh_scrollbar", refresh_scrollbar)
        sync_result()
        trace_id = variable.trace_add(
            "write",
            lambda *_args: self.after_idle(sync_result),
        )
        self._result_traces.append((variable, trace_id))
        return frame, text

    def _build_pure_tab(self, master: tk.Misc, background: str) -> None:
        self._caption(master, "Material name or formula", background).grid(
            row=0, column=0, sticky="w", padx=1, pady=3
        )
        self.material_combo = ttk.Combobox(
            master,
            textvariable=self.material_var,
            values=material_names(),
            state="normal",
            width=30,
        )
        self.material_combo.grid(
            row=0, column=1, columnspan=2, sticky="ew", padx=1, pady=3
        )
        self.material_combo.bind("<<ComboboxSelected>>", self._material_selected)
        self.material_combo.bind("<FocusOut>", self._material_typed, add="+")

        self._caption(master, "Density (g/cm³)", background).grid(
            row=1, column=0, sticky="w", padx=1, pady=3
        )
        ttk.Entry(master, textvariable=self.density_var, width=18).grid(
            row=1, column=1, columnspan=2, sticky="ew", padx=1, pady=3
        )
        ttk.Button(master, text="Calculate", command=self.calculate).grid(
            row=2, column=0, sticky="w", padx=1, pady=4
        )
        ttk.Button(master, text="Copy SLD", command=self.copy_sld).grid(
            row=2, column=2, sticky="e", padx=1, pady=4
        )

        result_frame, self.result_label = self._result_box(
            master, self.result_var, background
        )
        result_frame.configure(
            borderwidth=0,
            highlightbackground=PALETTE["border"],
            highlightcolor=PALETTE["border"],
            highlightthickness=1,
        )        
        result_frame.grid(
            row=3,
            column=0,
            columnspan=3,
            sticky="nsew",
            padx=0,
            pady=(1, 0),
        )
        master.grid_columnconfigure(1, weight=1)
        master.grid_rowconfigure(3, weight=1)

    def _build_mixture_tab(self, master: tk.Misc, background: str) -> None:
        top = tk.Frame(
            master, background=background, borderwidth=0, highlightthickness=0
        )
        top.pack(fill="x", padx=0, pady=(3, 1))
        self._caption(top, "Composition basis", background).pack(side="left")
        self.mixture_basis_var = tk.StringVar(value=VOLUME_FRACTION)
        self._last_mixture_basis = VOLUME_FRACTION
        self.mixture_basis_combo = ttk.Combobox(
            top,
            textvariable=self.mixture_basis_var,
            values=MIXTURE_BASIS_OPTIONS,
            state="readonly",
            width=17,
        )
        self.mixture_basis_combo.pack(side="left", padx=(8, 0))
        self.mixture_basis_combo.bind(
            "<<ComboboxSelected>>", self._mixture_basis_changed
        )

        # Keep the headings fixed while the component rows scroll. Density and
        # fraction headings are positioned over the actual first-row controls,
        # so their alignment remains exact as the dialog is laid out by Tk.
        self.mixture_header = tk.Frame(
            master,
            height=18,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        self.mixture_header.pack(fill="x", padx=0, pady=(2, 1))
        self.mixture_header.pack_propagate(False)
        self.mixture_component_header = self._caption(
            self.mixture_header, "Component / formula", background
        )
        self.mixture_density_header = self._caption(
            self.mixture_header, "Density (g/cm³)", background
        )
        self.mixture_fraction_header = self._caption(
            self.mixture_header, "Fraction (-)", background
        )

        # Keep the component list at a fixed height. Added components remain
        # inside this viewport instead of increasing the calculator height.
        rows_view = tk.Frame(
            master, background=background, borderwidth=0, highlightthickness=0
        )
        rows_view.pack(fill="x", padx=0)
        self.mixture_rows_canvas = tk.Canvas(
            rows_view,
            height=self.MIXTURE_ROWS_HEIGHT,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        self.mixture_rows_scrollbar = ttk.Scrollbar(
            rows_view,
            orient="vertical",
            command=self.mixture_rows_canvas.yview,
        )
        self.mixture_rows_canvas.configure(
            yscrollcommand=self.mixture_rows_scrollbar.set
        )
        self.mixture_rows_scrollbar.pack(side="right", fill="y")
        self.mixture_rows_canvas.pack(side="left", fill="x", expand=True)
        self.mixture_rows_host = tk.Frame(
            self.mixture_rows_canvas,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        self._mixture_rows_window_id = self.mixture_rows_canvas.create_window(
            (0, 0), window=self.mixture_rows_host, anchor="nw"
        )
        self.mixture_rows_host.bind(
            "<Configure>", self._mixture_rows_configured, add="+"
        )
        self.mixture_rows_canvas.bind(
            "<Configure>", self._mixture_rows_canvas_configured, add="+"
        )
        _bind_vertical_mousewheel(
            self.mixture_rows_canvas,
            lambda units: self.mixture_rows_canvas.yview_scroll(units, "units"),
        )

        self._add_mixture_row("Quartz", "2.65", "0.5")
        self._add_mixture_row("Calcite", "2.71", "0.5")
        self.after_idle(self._position_mixture_headers)

        controls = tk.Frame(
            master, background=background, borderwidth=0, highlightthickness=0
        )
        controls.pack(fill="x", padx=0, pady=(6, 2))
        ttk.Button(
            controls, text="Add component", command=self._add_mixture_row
        ).pack(side="left")
        self.mixture_total_var = tk.StringVar(value="Total: 1")
        self.mixture_total_label = tk.Label(
            controls,
            textvariable=self.mixture_total_var,
            background=background,
            foreground=PALETTE["text"],
            font=("Segoe UI", 8),
            borderwidth=0,
            highlightthickness=0,
        )
        self.mixture_total_label.pack(side="right")

        action_row = tk.Frame(
            master, background=background, borderwidth=0, highlightthickness=0
        )
        action_row.pack(fill="x", padx=0, pady=(1, 4))
        ttk.Button(
            action_row, text="Calculate", command=self.calculate_mixture
        ).pack(side="left")
        ttk.Button(
            action_row, text="Copy SLD", command=self.copy_mixture_sld
        ).pack(side="right")

        result_frame, self.mixture_result_label = self._result_box(
            master,
            self.mixture_result_var,
            background,
            visible_lines=self.MIXTURE_RESULT_LINES,
            scroll_when_needed=True,
        )
        result_frame.configure(
            borderwidth=0,
            highlightbackground=PALETTE["border"],
            highlightcolor=PALETTE["border"],
            highlightthickness=1,
        )        
        result_frame.pack(fill="both", expand=True, padx=0, pady=(1, 1))

    def _mixture_rows_configured(self, _event=None) -> None:
        try:
            bbox = self.mixture_rows_canvas.bbox("all")
            if bbox is not None:
                self.mixture_rows_canvas.configure(scrollregion=bbox)
        except tk.TclError:
            pass

    def _mixture_rows_canvas_configured(self, event: tk.Event) -> None:
        try:
            self.mixture_rows_canvas.itemconfigure(
                self._mixture_rows_window_id,
                width=max(1, int(event.width)),
            )
            self.after_idle(self._position_mixture_headers)
        except tk.TclError:
            pass

    def _position_mixture_headers(self) -> None:
        if not self._mixture_rows:
            return
        try:
            first = self._mixture_rows[0]
            combo = first["combo"]
            density_entry = first["density_entry"]
            fraction_entry = first["fraction_entry"]
            assert isinstance(combo, tk.Misc)
            assert isinstance(density_entry, tk.Misc)
            assert isinstance(fraction_entry, tk.Misc)
            header_root_x = int(self.mixture_header.winfo_rootx())
            component_x = int(combo.winfo_rootx()) - header_root_x
            density_x = (
                int(density_entry.winfo_rootx())
                - header_root_x
                + int(density_entry.winfo_width()) // 2
            )
            fraction_x = (
                int(fraction_entry.winfo_rootx())
                - header_root_x
                + int(fraction_entry.winfo_width()) // 2
            )
            self.mixture_component_header.place(x=component_x, y=0, anchor="nw")
            self.mixture_density_header.place(x=density_x, y=0, anchor="n")
            self.mixture_fraction_header.place(x=fraction_x, y=0, anchor="n")
        except (KeyError, tk.TclError):
            pass

    def _add_mixture_row(
        self,
        material: str = "",
        density: str = "",
        fraction: str = "",
    ) -> None:
        background = self.mixture_rows_host.cget("background")
        row = tk.Frame(
            self.mixture_rows_host,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        row.pack(fill="x", pady=1)
        material_var = tk.StringVar(value=material)
        density_var = tk.StringVar(value=density)
        fraction_var = tk.StringVar(value=fraction)
        combo = ttk.Combobox(
            row,
            textvariable=material_var,
            values=material_names(),
            state="normal",
            width=24,
        )
        combo.grid(row=0, column=0, sticky="ew")
        density_entry = ttk.Entry(row, textvariable=density_var, width=11)
        density_entry.grid(row=0, column=1, padx=(6, 0))
        fraction_entry = ttk.Entry(row, textvariable=fraction_var, width=10)
        fraction_entry.grid(row=0, column=2, padx=(6, 0))
        remove_button = ttk.Button(row, text="Remove", width=7)
        remove_button.grid(row=0, column=3, padx=(6, 0))
        row.grid_columnconfigure(0, weight=1)
        data: dict[str, object] = {
            "frame": row,
            "material": material_var,
            "density": density_var,
            "fraction": fraction_var,
            "combo": combo,
            "density_entry": density_entry,
            "fraction_entry": fraction_entry,
            "remove": remove_button,
        }
        self._mixture_rows.append(data)

        def selected(_event=None, record_data=data) -> None:
            name_var = record_data["material"]
            rho_var = record_data["density"]
            assert isinstance(name_var, tk.StringVar)
            assert isinstance(rho_var, tk.StringVar)
            record = find_material(name_var.get())
            if record is not None:
                rho_var.set(f"{record.density_g_cm3:g}")

        combo.bind("<<ComboboxSelected>>", selected)
        combo.bind("<FocusOut>", selected, add="+")
        fraction_var.trace_add("write", lambda *_args: self._update_mixture_total())
        remove_button.configure(
            command=lambda record_data=data: self._remove_mixture_row(record_data)
        )
        _bind_vertical_mousewheel(
            row,
            lambda units: self.mixture_rows_canvas.yview_scroll(units, "units"),
        )
        self._update_mixture_total()
        self.after_idle(self._position_mixture_headers)
        self.after_idle(self._scroll_mixture_rows_to_bottom)

    def _scroll_mixture_rows_to_bottom(self) -> None:
        try:
            self.mixture_rows_canvas.configure(
                scrollregion=self.mixture_rows_canvas.bbox("all")
            )
            self.mixture_rows_canvas.yview_moveto(1.0)
        except tk.TclError:
            pass

    def _remove_mixture_row(self, data: dict[str, object]) -> None:
        if len(self._mixture_rows) <= 2:
            messagebox.showinfo(
                "Mixture components",
                "A mixture requires at least two component rows.",
                parent=self,
            )
            return
        frame = data.get("frame")
        if isinstance(frame, tk.Misc):
            frame.destroy()
        if data in self._mixture_rows:
            self._mixture_rows.remove(data)
        self._update_mixture_total()
        self.after_idle(self._mixture_rows_configured)

    def _mixture_basis_changed(self, _event=None) -> None:
        basis = self.mixture_basis_var.get()
        previous = getattr(self, "_last_mixture_basis", VOLUME_FRACTION)
        previous_is_percent = previous in {VOLUME_PERCENT, MASS_PERCENT}
        current_is_percent = basis in {VOLUME_PERCENT, MASS_PERCENT}
        if previous_is_percent != current_is_percent:
            scale = 0.01 if previous_is_percent else 100.0
            for row in self._mixture_rows:
                var = row.get("fraction")
                if not isinstance(var, tk.StringVar):
                    continue
                raw = var.get().strip()
                if not raw:
                    continue
                try:
                    var.set(f"{float(raw) * scale:g}")
                except ValueError:
                    continue
        self._last_mixture_basis = basis
        self._update_mixture_total()

    def _update_mixture_total(self) -> None:
        if not hasattr(self, "mixture_total_var"):
            return
        total = 0.0
        for row in self._mixture_rows:
            var = row.get("fraction")
            if isinstance(var, tk.StringVar):
                try:
                    total += float(var.get())
                except ValueError:
                    pass
        basis = (
            self.mixture_basis_var.get()
            if hasattr(self, "mixture_basis_var")
            else VOLUME_FRACTION
        )
        is_percent = basis in {VOLUME_PERCENT, MASS_PERCENT}
        if hasattr(self, "mixture_fraction_header"):
            self.mixture_fraction_header.configure(
                text="Fraction (%)" if is_percent else "Fraction (-)"
            )
        suffix = "%" if is_percent else ""
        self.mixture_total_var.set(f"Total: {total:g}{suffix}")

    def _mixture_entries(self) -> list[tuple[str, float, float]]:
        entries: list[tuple[str, float, float]] = []
        for index, row in enumerate(self._mixture_rows, start=1):
            material_var = row["material"]
            density_var = row["density"]
            fraction_var = row["fraction"]
            assert isinstance(material_var, tk.StringVar)
            assert isinstance(density_var, tk.StringVar)
            assert isinstance(fraction_var, tk.StringVar)
            material = material_var.get().strip()
            density_text = density_var.get().strip()
            fraction_text = fraction_var.get().strip()
            if not material and not density_text and not fraction_text:
                continue
            if not material:
                raise ValueError(
                    f"Enter a material or formula for mixture component {index}."
                )
            record = find_material(material)
            if record is not None and not density_text:
                density_text = f"{record.density_g_cm3:g}"
                density_var.set(density_text)
            entries.append((material, float(density_text), float(fraction_text)))
        return entries

    def calculate_mixture(self) -> None:
        try:
            result = calculate_mixture_sld(
                self._mixture_entries(),
                basis=self.mixture_basis_var.get(),
                technique=self._mixture_technique(),
            )
            self._mixture_result = result
            lines = [
                f"Effective {result.technique.value} SLD: {result.sld_1e6_a2:.6g} ×10⁻⁶ Å⁻²"
            ]
            if result.electron_density_e_a3 is not None:
                lines.append(
                    f"Effective electron density: {result.electron_density_e_a3:.6g} e Å⁻³"
                )
            for component in result.components:
                details = (
                    f"{component.material} · {component.formula}: "
                    f"φ={component.volume_fraction:.6g}, "
                )
                if result.technique is ScatteringTechnique.SANS:
                    neutron = calculate_neutron_sld(
                        component.formula, component.density_g_cm3
                    )
                    details += (
                        f"Coherent b={neutron.coherent_b_fm_per_formula:.6g} fm/formula, "
                    )
                details += f"SLD={component.sld_1e6_a2:.6g}"
                lines.append(details)
            self.mixture_result_var.set("\n".join(lines))
        except Exception as exc:  # noqa: BLE001
            self._mixture_result = None
            self.mixture_result_var.set(str(exc))

    def _mixture_technique(self) -> ScatteringTechnique:
        raise NotImplementedError

    def copy_mixture_sld(self) -> None:
        if self._mixture_result is None:
            self.calculate_mixture()
        if self._mixture_result is None:
            return
        self.clipboard_clear()
        self.clipboard_append(f"{self._mixture_result.sld_1e6_a2:.12g}")
        self.update_idletasks()

    def _material_selected(self, _event=None) -> None:
        record = find_material(self.material_var.get())
        if record is not None:
            self.density_var.set(f"{record.density_g_cm3:g}")

    def _material_typed(self, _event=None) -> None:
        record = find_material(self.material_var.get())
        if record is not None:
            self.density_var.set(f"{record.density_g_cm3:g}")

    def _resolved_input(self) -> tuple[str, float, str | None]:
        formula, record = resolve_material_or_formula(self.material_var.get())
        density_text = self.density_var.get().strip()
        if record is not None and not density_text:
            density_text = f"{record.density_g_cm3:g}"
            self.density_var.set(density_text)
        density = float(density_text)
        return formula, density, record.name if record is not None else None

    def _help_text(self) -> str:
        return (
            "Reference library examples\n\n"
            "Quartz — SiO₂ — 2.65 g/cm³\n"
            "Calcite — CaCO₃ — 2.71 g/cm³\n"
            "Kaolinite — Al₂Si₂O₅(OH)₄ — 2.60 g/cm³\n"
            "Water — H₂O — 0.997 g/cm³\n"
            "Heavy water — D₂O — 1.106 g/cm³\n"
            "CO₂ / CH₄ / H₂ / D₂ / N₂ and other gases are available in the library.\n\n"
            "Pure material accepts a library name or chemical formula. Mixture accepts two or more components "
            "using volume fraction, volume %, mass fraction or mass %. Mass input is converted to volume "
            "fractions using the supplied densities. A mixture SLD is a homogeneous average; spatially separate "
            "scattering domains should be analysed as separate components/models. Reference densities are editable. "
            "See Help → User Manual for the complete library and formula guidance."
        )

    def _toggle_help(self) -> None:
        if self._help_popup is not None:
            try:
                self._help_popup.destroy()
            except tk.TclError:
                pass
            self._help_popup = None
            return
        button = self.help_button
        window = tk.Toplevel(self)
        window.wm_overrideredirect(True)
        try:
            window.attributes("-topmost", True)
        except tk.TclError:
            pass
        frame = tk.Frame(
            window,
            background="#FFFFFF",
            highlightbackground="#AEB9C3",
            highlightthickness=1,
            borderwidth=0,
        )
        frame.pack(fill="both", expand=True)
        tk.Label(
            frame,
            text=self._help_text(),
            background="#FFFFFF",
            foreground="#111111",
            justify="left",
            anchor="nw",
            wraplength=390,
            font=("Segoe UI", 9),
            padx=11,
            pady=9,
        ).pack(fill="both", expand=True)
        window.update_idletasks()
        width = max(320, min(420, int(window.winfo_reqwidth())))
        height = int(window.winfo_reqheight())
        x = int(button.winfo_rootx() + button.winfo_width() - width)
        y = int(button.winfo_rooty() + button.winfo_height() + 4)
        x = max(8, min(x, int(button.winfo_screenwidth()) - width - 8))
        if y + height > int(button.winfo_screenheight()) - 8:
            y = max(8, int(button.winfo_rooty() - height - 4))
        window.geometry(f"{width}x{height}+{x}+{y}")
        self._help_popup = window

    def calculate(self) -> None:
        raise NotImplementedError

    def copy_sld(self) -> None:
        if self._result is None:
            self.calculate()
        if self._result is None:
            return
        self.clipboard_clear()
        self.clipboard_append(f"{self._result.sld_1e6_a2:.12g}")
        self.update_idletasks()

    def buttonbox(self) -> None:
        return

    def destroy(self) -> None:
        if self._help_popup is not None:
            try:
                self._help_popup.destroy()
            except tk.TclError:
                pass
            self._help_popup = None
        for variable, trace_id in getattr(self, "_result_traces", []):
            try:
                variable.trace_remove("write", trace_id)
            except (tk.TclError, ValueError):
                pass
        self._result_traces = []
        super().destroy()


class XRaySLDDialog(_SLDCalculatorDialog):
    """Conventional-SAXS electron-density / SLD calculator."""

    probe_name = "X-ray SLD calculator"

    def _mixture_technique(self) -> ScatteringTechnique:
        return ScatteringTechnique.SAXS

    def calculate(self) -> None:
        try:
            formula, density, material_name = self._resolved_input()
            self._result = calculate_xray_sld(formula, density)
            prefix = f"{material_name} · {formula}\n" if material_name else f"{formula}\n"
            self.result_var.set(
                prefix
                + f"Electron density: {self._result.electron_density_e_a3:.6g} e Å⁻³\n"
                + f"X-ray SLD: {self._result.sld_1e6_a2:.6g} ×10⁻⁶ Å⁻²"
            )
        except Exception as exc:  # noqa: BLE001
            self._result = None
            self.result_var.set(str(exc))


class NeutronSLDDialog(_SLDCalculatorDialog):
    """Coherent-neutron SLD calculator using natural elemental composition."""

    probe_name = "Neutron SLD calculator"

    def _mixture_technique(self) -> ScatteringTechnique:
        return ScatteringTechnique.SANS

    def calculate(self) -> None:
        try:
            formula, density, material_name = self._resolved_input()
            self._result = calculate_neutron_sld(formula, density)
            prefix = f"{material_name} · {formula}\n" if material_name else f"{formula}\n"
            self.result_var.set(
                prefix
                + f"Coherent b: {self._result.coherent_b_fm_per_formula:.6g} fm / formula\n"
                + f"Neutron SLD: {self._result.sld_1e6_a2:.6g} ×10⁻⁶ Å⁻²"
            )
        except Exception as exc:  # noqa: BLE001
            self._result = None
            self.result_var.set(str(exc))


class MergeProfilesDialog(tk.Toplevel):
    """Batch-capable complementary-q profile merge workspace."""

    def __init__(
        self,
        parent: tk.Misc,
        profiles: list[SANSProfile],
        technique: ScatteringTechnique,
        on_send: Callable[[SANSProfile], None],
        *,
        wavelength_a: float | None = None,
        xray_energy_kev: float | None = None,
    ) -> None:
        super().__init__(parent)
        parsed_technique = ScatteringTechnique.parse(technique)
        self.title(f"Merge {parsed_technique.value} profiles")
        # Keep this as a normal resizable top-level window rather than a
        # transient tool window.  Native window managers can therefore expose
        # minimise, maximise/restore, and close controls together.
        self.resizable(True, True)
        #self.configure(background=PALETTE["workbench"])
        screen_w = max(800, int(self.winfo_screenwidth()))
        screen_h = max(650, int(self.winfo_screenheight()))
        # Keep the merge workspace balanced: wide enough for the compact controls
        # and readable plot labels, but not so wide that Samples/Settings carry
        # unused space or the Preview becomes horizontally stretched.
        width = min(580, max(520, screen_w - 320))
        height = min(700, max(600, screen_h - 180))
        self.geometry(f"{width}x{height}")
        self.minsize(min(500, width), min(350, height))
        # Do not cap the top-level size: a native maximise request must be able
        # to use the full working area of the desktop.
        try:
            self.attributes("-toolwindow", False)
        except tk.TclError:
            pass

        self.profiles = list(profiles)
        self.technique = parsed_technique
        self.on_send = on_send
        self.wavelength_a = wavelength_a
        self.xray_energy_kev = xray_energy_kev
        self._profile_labels: list[str] = []
        self._pair_rows: list[dict[str, object]] = []
        self._next_pair_id = 1
        self._merge_results: dict[int, object] = {}
        self._merge_result = None  # backward-compatible singular result alias
        self._inserted_since_merge = False
        self._help_popup: tk.Toplevel | None = None
        self._build()
        self.protocol("WM_DELETE_WINDOW", self.destroy)
        self.after_idle(self._initialise_defaults)
        # Keep the merge workspace modeless.  A modal Tk grab interferes with
        # native minimise/restore behaviour on Windows and some Linux WMs.
        self.after_idle(self.focus_set)

    def _plain_label(
        self,
        master: tk.Misc,
        text: str | None = None,
        *,
        textvariable: tk.Variable | None = None,
        font: tuple | None = None,
        foreground: str | None = None,
        anchor: str = "w",
        justify: str = "left",
        wraplength: int = 0,
    ) -> tk.Label:
        return tk.Label(
            master,
            text=text,
            textvariable=textvariable,
            background=master.cget("background"),
            foreground=foreground or PALETTE["text"],
            borderwidth=0,
            highlightthickness=0,
            font=font or ("Segoe UI", 9),
            anchor=anchor,
            justify=justify,
            wraplength=wraplength,
        )

    def _section_heading(self, master: tk.Misc, text: str) -> tk.Label:
        return self._plain_label(
            master,
            text,
            font=("Segoe UI Semibold", 9),
            foreground=PALETTE["text"],
        )

    def _build(self) -> None:
        background = self.cget("background")
        section_border = PALETTE.get("border", "#AEB9C3")
        shell = tk.Frame(self, background=background, borderwidth=0, highlightthickness=0)
        shell.pack(fill="both", expand=True, padx=10, pady=8)
        self.shell = shell

        # Keep the Samples title/help outside the bordered work area.
        samples_header = tk.Frame(
            shell, background=background, borderwidth=0, highlightthickness=0
        )
        samples_header.pack(fill="x")
        self.samples_header = samples_header
        self.samples_title = self._section_heading(samples_header, "Samples")
        self.samples_title.pack(side="left")
        self.help_button = HelpIconButton(samples_header, self._toggle_help)
        self.help_button.configure(background=background, activebackground=background)
        self.help_button.pack(side="right")
        ttk.Button(
            samples_header, text="Remove selected", command=self._remove_selected_rows
        ).pack(side="right", padx=(5, 5))
        ttk.Button(samples_header, text="Add sample", command=self._add_sample_row).pack(
            side="right"
        )

        # The box contains only the sample-row work area; its title and help are
        # intentionally outside on the header line above.
        samples_section = tk.Frame(
            shell,
            background=background,
            borderwidth=0,
            highlightbackground=section_border,
            highlightthickness=1,
        )
        samples_section.pack(fill="x", pady=(3, 0))
        self.samples_section = samples_section

        sample_host = tk.Frame(
            samples_section, background=background, borderwidth=0, highlightthickness=0
        )
        sample_host.pack(fill="x", padx=8, pady=7)
        self.sample_host = sample_host
        self.sample_canvas = tk.Canvas(
            sample_host,
            height=1,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        sample_scroll = ttk.Scrollbar(sample_host, orient="vertical", command=self.sample_canvas.yview)
        self.sample_canvas.configure(yscrollcommand=sample_scroll.set)
        sample_scroll.pack(side="right", fill="y")
        self.sample_canvas.pack(side="left", fill="both", expand=True)
        self.sample_rows_host = tk.Frame(
            self.sample_canvas, background=background, borderwidth=0, highlightthickness=0
        )
        self._sample_window_id = self.sample_canvas.create_window(
            (0, 0), window=self.sample_rows_host, anchor="nw"
        )
        self.sample_rows_host.bind("<Configure>", self._sample_rows_configured, add="+")
        self.sample_canvas.bind("<Configure>", self._sample_canvas_configured, add="+")
        self.bind("<MouseWheel>", self._on_sample_mousewheel, add="+")
        self.bind("<Button-4>", self._on_sample_mousewheel, add="+")
        self.bind("<Button-5>", self._on_sample_mousewheel, add="+")

        # Keep the Merge settings title outside its bordered plain-background box.
        self.settings_title = self._section_heading(shell, "Merge settings")
        self.settings_title.pack(anchor="w", pady=(7, 0))
        settings_section = tk.Frame(
            shell,
            background=background,
            borderwidth=0,
            highlightbackground=section_border,
            highlightthickness=1,
        )
        settings_section.pack(fill="x", pady=(3, 0))
        self.settings_section = settings_section
        settings = tk.Frame(
            settings_section, background=background, borderwidth=0, highlightthickness=0
        )
        settings.pack(anchor="w", padx=8, pady=7)
        self.settings_frame = settings
        self.reference_var = tk.StringVar(value="Profile B")
        self.scaling_var = tk.StringVar(value=FIT_MULTIPLICATIVE)
        self.manual_factor_var = tk.StringVar(value="1.0")
        self.overlap_var = tk.StringVar(value=WEIGHTED_BLEND)
        self.transition_var = tk.StringVar(value="")
        self.output_name_var = tk.StringVar(value="merged_profile")  # compatibility alias

        def setting_group(column: int, title: str) -> tk.Frame:
            group = tk.Frame(
                settings,
                background=background,
                borderwidth=0,
                highlightthickness=0,
            )
            group.grid(
                row=0,
                column=column,
                sticky="nw",
                padx=(0, 8 if column < 4 else 0),
            )
            self._plain_label(group, title).pack(anchor="w", pady=(0, 2))
            return group

        reference_group = setting_group(0, "Reference scale")
        self.reference_combo = _configure_full_dropdown(
            ttk.Combobox(
                reference_group,
                textvariable=self.reference_var,
                values=("Profile A", "Profile B"),
                state="readonly",
                width=10,
            )
        )
        self.reference_combo.pack(anchor="w")

        scaling_group = setting_group(1, "Scaling")
        self.scaling_combo = _configure_full_dropdown(
            ttk.Combobox(
                scaling_group,
                textvariable=self.scaling_var,
                values=SCALING_OPTIONS,
                state="readonly",
                width=15,
            )
        )
        self.scaling_combo.pack(anchor="w")

        manual_group = setting_group(2, "Manual factor")
        self.manual_factor_entry = ttk.Entry(
            manual_group, textvariable=self.manual_factor_var, width=11
        )
        self.manual_factor_entry.pack(anchor="w")

        overlap_group = setting_group(3, "Overlap handling")
        self.overlap_combo = _configure_full_dropdown(
            ttk.Combobox(
                overlap_group,
                textvariable=self.overlap_var,
                values=OVERLAP_OPTIONS,
                state="readonly",
                width=15,
            )
        )
        self.overlap_combo.pack(anchor="w")

        transition_group = setting_group(4, "Transition q (Å⁻¹)")
        self.transition_entry = ttk.Entry(
            transition_group, textvariable=self.transition_var, width=14
        )
        self.transition_entry.pack(anchor="w")

        self.scaling_combo.bind("<<ComboboxSelected>>", lambda _event: self._settings_changed())
        self.overlap_combo.bind("<<ComboboxSelected>>", lambda _event: self._settings_changed())
        self.reference_combo.bind("<<ComboboxSelected>>", lambda _event: self._invalidate_merge())
        self.manual_factor_var.trace_add("write", lambda *_args: self._invalidate_merge())
        self.transition_var.trace_add("write", lambda *_args: self._invalidate_merge())

        # Reserve the action strip at the bottom before the preview expands.
        # All three buttons use the same widget class and dimensions.
        actions = tk.Frame(shell, background=background, borderwidth=0, highlightthickness=0)
        actions.pack(side="bottom", fill="x", pady=(7, 0))
        self.actions_frame = actions
        action_kwargs = {
            "background": background,
            "activebackground": background,
            "font": ("Segoe UI Semibold", 9),
            "width": 10,
            "height": 1,
            "padx": 8,
            "pady": 2,
            "relief": "raised",
            "borderwidth": 1,
            "cursor": "hand2",
        }
        self.merge_button = tk.Button(
            actions,
            text="Merge",
            command=self.merge_selected,
            foreground=PALETTE["primary"],
            activeforeground=PALETTE["primary"],
            **action_kwargs,
        )
        self.merge_button.pack(side="left")

        self.close_button = tk.Button(
            actions,
            text="Close",
            command=self.destroy,
            **action_kwargs,
        )
        self.close_button.pack(side="right")

        self.export_button = tk.Button(
            actions,
            text="Export",
            command=self.export_merge,
            state="disabled",
            **action_kwargs,
        )
        self.export_button.pack(side="right", padx=(0, 6))

        self.insert_button = tk.Button(
            actions,
            text="Insert",
            command=self.insert_merged,
            state="disabled",
            **action_kwargs,
        )
        self.insert_button.pack(side="right", padx=(0, 6))
        
        # Keep diagnostics as application state for provenance/tests, but do not
        # render a note below the Preview section.
        self.diagnostics_var = tk.StringVar(
            value="Select one or more sample rows, import Profile A and B for each, then select Merge."
        )

        self._section_heading(shell, "Preview").pack(anchor="w", pady=(7, 0))
        preview_host = tk.Frame(
            shell,
            background=PALETTE["plot_bg"],
            borderwidth=0,
            highlightbackground=section_border,
            highlightthickness=1,
        )
        preview_host.pack(fill="both", expand=True, pady=(3, 0))
        self.preview_host = preview_host
        self.preview_figure = Figure(
            figsize=(6.4, 3.35), dpi=100, facecolor=PALETTE["plot_bg"], constrained_layout=True
        )
        self.preview_axes = self.preview_figure.add_subplot(111)
        self.preview_canvas = FigureCanvasTkAgg(self.preview_figure, master=preview_host)
        self.preview_canvas.get_tk_widget().pack(fill="both", expand=True)
        self._draw_empty_preview()
        self._refresh_setting_state()

        self._refresh_profile_choices()
        initial_row = self._add_sample_row()
        self._set_primary_row_aliases(initial_row)

    def _sample_rows_configured(self, _event=None) -> None:
        bbox = self.sample_canvas.bbox("all")
        if bbox is not None:
            self.sample_canvas.configure(scrollregion=bbox)
            # Do not reserve blank room for future rows.  Grow only when rows
            # are actually added, then cap the Samples viewport and scroll.
            content_height = max(1, int(bbox[3] - bbox[1]))
            self.sample_canvas.configure(height=min(178, content_height))

    def _sample_canvas_configured(self, event) -> None:
        self.sample_canvas.itemconfigure(self._sample_window_id, width=max(1, int(event.width)))

    def _on_sample_mousewheel(self, event):
        if not self.sample_canvas.winfo_exists():
            return None
        try:
            x_root = int(event.x_root)
            y_root = int(event.y_root)
            left = self.sample_canvas.winfo_rootx()
            top = self.sample_canvas.winfo_rooty()
            right = left + self.sample_canvas.winfo_width()
            bottom = top + self.sample_canvas.winfo_height()
        except (AttributeError, tk.TclError):
            return None
        if not (left <= x_root < right and top <= y_root < bottom):
            return None
        if getattr(event, "num", None) == 4:
            units = -1
        elif getattr(event, "num", None) == 5:
            units = 1
        else:
            delta = int(getattr(event, "delta", 0) or 0)
            if delta == 0:
                return None
            # Windows normally reports ±120; touch pads and macOS may report
            # smaller deltas, so preserve direction and at least one unit.
            units = -max(1, abs(delta) // 120) if delta > 0 else max(1, abs(delta) // 120)
        self.sample_canvas.yview_scroll(units, "units")
        return "break"

    def _set_primary_row_aliases(self, row: dict[str, object]) -> None:
        self.profile_a_var = row["profile_a_var"]
        self.profile_b_var = row["profile_b_var"]
        self.mode_a_var = row["mode_a_var"]
        self.mode_b_var = row["mode_b_var"]
        # Historical attribute names remain as aliases for scripts/tests, but
        # Profile A/B are now fixed read-only rectangular fields, not selectors.
        self.profile_a_combo = row["profile_a_field"]
        self.profile_b_combo = row["profile_b_field"]
        self.profile_a_field = row["profile_a_field"]
        self.profile_b_field = row["profile_b_field"]
        self.mode_a_combo = row["mode_a_combo"]
        self.mode_b_combo = row["mode_b_combo"]
        self.import_a_button = row["import_a_button"]
        self.import_b_button = row["import_b_button"]

    def _add_sample_row(self) -> dict[str, object]:
        background = self.sample_rows_host.cget("background")
        pair_id = self._next_pair_id
        self._next_pair_id += 1
        frame = tk.Frame(
            self.sample_rows_host, background=background, borderwidth=0, highlightthickness=0
        )
        frame.pack(fill="x", pady=(0, 3))
        selected_var = tk.BooleanVar(master=self, value=True)
        sample_var = tk.StringVar(master=self, value=f"sample_{pair_id}")
        profile_a_var = tk.StringVar(master=self)
        profile_b_var = tk.StringVar(master=self)
        mode_a_var = tk.StringVar(master=self)
        mode_b_var = tk.StringVar(master=self)
        status_var = tk.StringVar(master=self, value="Import two profiles")
        row: dict[str, object] = {
            "id": pair_id,
            "frame": frame,
            "selected_var": selected_var,
            "sample_var": sample_var,
            "profile_a_var": profile_a_var,
            "profile_b_var": profile_b_var,
            "profile_a_profile": None,
            "profile_b_profile": None,
            "mode_a_var": mode_a_var,
            "mode_b_var": mode_b_var,
            "status_var": status_var,
        }
        tk.Checkbutton(
            frame,
            variable=selected_var,
            command=self._invalidate_merge,
            background=background,
            activebackground=background,
            borderwidth=0,
            highlightthickness=0,
            padx=0,
        ).grid(row=0, column=0, rowspan=3, sticky="n", padx=(0, 5))

        field_width = 34
        field_kwargs = {
            "width": field_width,
            "relief": "solid",
            "borderwidth": 1,
            "highlightthickness": 0,
            "foreground": PALETTE["text"],
            "font": ("Segoe UI", 9),
        }

        self._plain_label(frame, "Sample").grid(row=0, column=1, sticky="w")
        sample_entry = tk.Entry(
            frame,
            textvariable=sample_var,
            insertbackground=PALETTE["text"],
            background="#FFFFFF",
            **field_kwargs,
        )
        sample_entry.grid(row=0, column=2, sticky="w", padx=(6, 12))
        self._plain_label(frame, textvariable=status_var, foreground=PALETTE["muted"]).grid(
            row=0, column=3, columnspan=4, sticky="w"
        )

        self._plain_label(frame, "Profile A").grid(row=1, column=1, sticky="w", pady=(3, 0))
        a_field = tk.Entry(
            frame,
            textvariable=profile_a_var,
            state="readonly",
            background=background,
            readonlybackground=background,
            **field_kwargs,
        )
        a_field.grid(row=1, column=2, sticky="w", padx=(6, 12), pady=(3, 0))
        self._plain_label(frame, "Mode A").grid(row=1, column=3, sticky="w", pady=(3, 0))
        mode_a_combo = ttk.Combobox(
            frame,
            textvariable=mode_a_var,
            values=allowed_instrument_modes(self.technique),
            state="readonly",
            width=8,
        )
        mode_a_combo.grid(row=1, column=4, sticky="w", padx=(6, 10), pady=(3, 0))
        import_a = ttk.Button(frame, text="Import profile", command=lambda: self._import_profile("A", row))
        import_a.grid(row=1, column=5, sticky="w", pady=(3, 0))

        self._plain_label(frame, "Profile B").grid(row=2, column=1, sticky="w", pady=(3, 0))
        b_field = tk.Entry(
            frame,
            textvariable=profile_b_var,
            state="readonly",
            background=background,
            readonlybackground=background,
            **field_kwargs,
        )
        b_field.grid(row=2, column=2, sticky="w", padx=(6, 12), pady=(3, 0))
        self._plain_label(frame, "Mode B").grid(row=2, column=3, sticky="w", pady=(3, 0))
        mode_b_combo = ttk.Combobox(
            frame,
            textvariable=mode_b_var,
            values=allowed_instrument_modes(self.technique),
            state="readonly",
            width=8,
        )
        mode_b_combo.grid(row=2, column=4, sticky="w", padx=(6, 10), pady=(3, 0))
        import_b = ttk.Button(frame, text="Import profile", command=lambda: self._import_profile("B", row))
        import_b.grid(row=2, column=5, sticky="w", pady=(3, 0))
        frame.grid_columnconfigure(6, weight=1)
        tk.Frame(
            frame,
            background=PALETTE["border_soft"],
            height=1,
            borderwidth=0,
            highlightthickness=0,
        ).grid(
            row=3,
            column=0,
            columnspan=6,
            sticky="ew",
            pady=(3, 0),
        )
        row.update(
            {
                "sample_entry": sample_entry,
                "profile_a_field": a_field,
                "profile_b_field": b_field,
                # Backward-compatible keys now refer to fixed fields.
                "profile_a_combo": a_field,
                "profile_b_combo": b_field,
                "mode_a_combo": mode_a_combo,
                "mode_b_combo": mode_b_combo,
                "import_a_button": import_a,
                "import_b_button": import_b,
            }
        )
        mode_a_combo.bind("<<ComboboxSelected>>", lambda _event: self._invalidate_merge())
        mode_b_combo.bind("<<ComboboxSelected>>", lambda _event: self._invalidate_merge())
        sample_var.trace_add("write", lambda *_args: self._invalidate_merge())
        self._pair_rows.append(row)
        self.after_idle(lambda: self.sample_canvas.yview_moveto(1.0))
        return row

    def _remove_selected_rows(self) -> None:
        selected = [row for row in self._pair_rows if bool(row["selected_var"].get())]
        if not selected:
            return
        if len(selected) == len(self._pair_rows):
            # Preserve one editable row so the dialog never becomes a dead-end.
            keep = selected[0]
            selected = selected[1:]
            self._clear_row(keep)
        for row in selected:
            row["frame"].destroy()
            self._pair_rows.remove(row)
        if self._pair_rows:
            self._set_primary_row_aliases(self._pair_rows[0])
        self._invalidate_merge()

    def _clear_row(self, row: dict[str, object]) -> None:
        row["sample_var"].set(f"sample_{row['id']}")
        row["profile_a_var"].set("")
        row["profile_b_var"].set("")
        row["profile_a_profile"] = None
        row["profile_b_profile"] = None
        row["mode_a_var"].set("")
        row["mode_b_var"].set("")
        row["status_var"].set("Import two profiles")
        row["selected_var"].set(True)

    def _profile_index(self, value: str) -> int:
        try:
            return int(str(value).split("·", 1)[0].strip()) - 1
        except (TypeError, ValueError):
            return -1

    def _profile_for_value(self, value: str) -> SASProfile:
        # Retained for compatibility with older external automation.
        index = self._profile_index(value)
        if 0 <= index < len(self.profiles):
            return self.profiles[index]
        for profile in self.profiles:
            if profile.name == str(value):
                return profile
        raise ValueError("Import two profiles for every selected sample.")

    def _refresh_profile_choices(self) -> None:
        # Fixed Profile A/B rectangles no longer expose a choice list.
        self._profile_labels = [
            f"{index + 1} · {profile.name}" for index, profile in enumerate(self.profiles)
        ]

    @staticmethod
    def _sample_name_from_profile(profile: SASProfile) -> str:
        text = Path(profile.source_path).stem if profile.source_path is not None else profile.name
        text = re.sub(
            r"(?i)(?:^|[_\-\s])(USANS|VSANS|SANS|USAXS|WSAXS|SAXS)(?=$|[_\-\s])",
            " ",
            text,
        )
        text = re.sub(r"(?i)(?:^|[_\-\s])merged(?=$|[_\-\s])", " ", text)
        text = re.sub(r"[_\-\s]+", "_", text).strip("_")
        return text or profile.name

    def _assign_row_profile(
        self, row: dict[str, object], slot: str, profile: SASProfile
    ) -> None:
        key = slot.upper()
        row[f"profile_{key.lower()}_profile"] = profile
        row[f"profile_{key.lower()}_var"].set(profile.name)

    def _import_profile(self, slot: str, row: dict[str, object] | None = None) -> None:
        target = row or (self._pair_rows[0] if self._pair_rows else self._add_sample_row())
        path = filedialog.askopenfilename(
            parent=self,
            title=f"Import {self.technique.value} profile {slot}",
            filetypes=FILE_TYPES,
        )
        if not path:
            return
        try:
            profile = read_sas_profile_file(
                path,
                technique=self.technique,
                intensity_scale=IntensityScale.UNKNOWN,
                wavelength_a=self.wavelength_a,
                xray_energy_kev=self.xray_energy_kev,
                source_provenance=f"{self.technique.value} reduced 1-D merge import",
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Merge profiles", f"{path}\n\n{exc}", parent=self)
            return
        self.profiles.append(profile)
        self._refresh_profile_choices()
        self._assign_row_profile(target, slot, profile)
        current_sample = str(target["sample_var"].get()).strip()
        if not current_sample or current_sample == f"sample_{target['id']}":
            target["sample_var"].set(self._sample_name_from_profile(profile))
        self._row_selection_changed(target)

    def _profile_pair(self, row: dict[str, object] | None = None) -> tuple[SANSProfile, SANSProfile]:
        target = row or self._pair_rows[0]
        a = target.get("profile_a_profile")
        b = target.get("profile_b_profile")
        if a is None or b is None:
            raise ValueError("Import two profiles for every selected sample.")
        if a is b:
            raise ValueError("Import two different profiles for each sample.")
        return a, b

    def _mode_from_profile(self, profile: SANSProfile, *, lower_q: bool) -> str:
        name = profile.name.upper()
        for mode in sorted(allowed_instrument_modes(self.technique), key=len, reverse=True):
            if mode in name:
                return mode
        if lower_q:
            return "USANS" if self.technique is ScatteringTechnique.SANS else "USAXS"
        return self.technique.value

    def _initialise_defaults(self) -> None:
        if not self._pair_rows or len(self.profiles) < 2:
            return
        row = self._pair_rows[0]
        ordered = sorted(range(len(self.profiles)), key=lambda idx: float(np.min(self.profiles[idx].q)))
        ia, ib = ordered[0], ordered[-1]
        self._assign_row_profile(row, "A", self.profiles[ia])
        self._assign_row_profile(row, "B", self.profiles[ib])
        row["sample_var"].set(self._sample_name_from_profile(self.profiles[ia]))
        self._row_selection_changed(row)

    def _selection_changed(self, _event=None) -> None:
        if self._pair_rows:
            self._row_selection_changed(self._pair_rows[0])

    def _row_selection_changed(self, row: dict[str, object]) -> None:
        try:
            a, b = self._profile_pair(row)
        except ValueError:
            row["status_var"].set("Import two profiles")
            self._invalidate_merge()
            return
        lower_is_a = float(np.min(a.q)) <= float(np.min(b.q))
        row["mode_a_var"].set(self._mode_from_profile(a, lower_q=lower_is_a))
        row["mode_b_var"].set(self._mode_from_profile(b, lower_q=not lower_is_a))
        current_sample = str(row["sample_var"].get()).strip()
        if not current_sample or current_sample == f"sample_{row['id']}":
            row["sample_var"].set(self._sample_name_from_profile(a))
        try:
            qmin, qmax = overlap_interval(a, b)
            row["status_var"].set(f"Overlap {qmin:.4g}–{qmax:.4g} Å⁻¹")
        except ValueError as exc:
            row["status_var"].set(str(exc))
        if len(self._selected_rows()) == 1 and bool(row["selected_var"].get()):
            conventional = self.technique.value
            if row["mode_a_var"].get() == conventional:
                self.reference_var.set("Profile A")
            elif row["mode_b_var"].get() == conventional:
                self.reference_var.set("Profile B")
        self._invalidate_merge(clear_status=False)

    def _selected_rows(self) -> list[dict[str, object]]:
        return [row for row in self._pair_rows if bool(row["selected_var"].get())]

    def _settings_changed(self) -> None:
        self._refresh_setting_state()
        self._invalidate_merge()

    def _refresh_setting_state(self) -> None:
        self.manual_factor_entry.configure(
            state="normal" if self.scaling_var.get() == MANUAL_FACTOR else "disabled"
        )
        self.transition_entry.configure(
            state="normal" if self.overlap_var.get() == MANUAL_TRANSITION else "disabled"
        )

    def _invalidate_merge(self, *, clear_status: bool = True) -> None:
        self._merge_results.clear()
        self._merge_result = None
        self._inserted_since_merge = False
        if hasattr(self, "insert_button"):
            self.insert_button.configure(state="disabled")
            self.export_button.configure(state="disabled")
        if clear_status and hasattr(self, "diagnostics_var"):
            self.diagnostics_var.set("Settings changed. Select Merge to update the selected samples and preview.")

    def _compute_row(self, row: dict[str, object]):
        a, b = self._profile_pair(row)
        manual_factor = None
        if self.scaling_var.get() == MANUAL_FACTOR:
            manual_factor = float(self.manual_factor_var.get())
        transition = None
        if self.overlap_var.get() == MANUAL_TRANSITION:
            transition = float(self.transition_var.get())
        sample_name = str(row["sample_var"].get()).strip() or f"sample_{row['id']}"
        return merge_profiles(
            a,
            b,
            output_name=f"{sample_name}_merged",
            reference="A" if self.reference_var.get() == "Profile A" else "B",
            scaling_method=self.scaling_var.get(),
            manual_factor=manual_factor,
            overlap_method=self.overlap_var.get(),
            transition_q=transition,
            mode_a=str(row["mode_a_var"].get()) or None,
            mode_b=str(row["mode_b_var"].get()) or None,
        )

    def _compute(self):
        if not self._pair_rows:
            raise ValueError("Add a sample row first.")
        result = self._compute_row(self._pair_rows[0])
        self._merge_result = result
        return result

    def _draw_empty_preview(self) -> None:
        self.preview_axes.clear()
        self._style_preview_axes(title="Merged profiles")
        self.preview_axes.set_xlim(1e-3, 1e0)
        self.preview_axes.set_ylim(1e0, 1e3)
        self.preview_axes.text(
            0.5,
            0.5,
            "Merged selected samples appear here",
            transform=self.preview_axes.transAxes,
            ha="center",
            va="center",
            fontsize=8,
            color=PALETTE["muted"],
        )
        self.preview_canvas.draw_idle()

    def _style_preview_axes(self, *, title: str) -> None:
        axis = self.preview_axes
        axis.set_facecolor(PALETTE["plot_bg"])
        axis.set_xscale("log")
        axis.set_yscale("log")
        axis.set_xlabel(GRAPH_OPTION_DEFAULTS["x_label"], fontsize=10)
        axis.set_ylabel(GRAPH_OPTION_DEFAULTS["y_label"], fontsize=10)
        axis.set_title(title, fontsize=10, pad=6)
        axis.tick_params(axis="both", which="both", labelsize=9, colors=PALETTE["muted"], width=0.6)
        axis.grid(
            True,
            which="major",
            color=GRAPH_OPTION_DEFAULTS["major_grid_color"],
            linewidth=float(GRAPH_OPTION_DEFAULTS["major_grid_width"]),
        )
        axis.grid(
            True,
            which="minor",
            color=GRAPH_OPTION_DEFAULTS["minor_grid_color"],
            linewidth=float(GRAPH_OPTION_DEFAULTS["minor_grid_width"]),
        )
        for spine in axis.spines.values():
            spine.set_color(GRAPH_OPTION_DEFAULTS["spine_color"])
            spine.set_linewidth(float(GRAPH_OPTION_DEFAULTS["spine_width"]))

    def _draw_merge_preview(self, rows: list[dict[str, object]]) -> None:
        self.preview_axes.clear()
        self._style_preview_axes(title="Merged profiles")
        multiple = len(rows) > 1
        for row in rows:
            result = self._merge_results[int(row["id"])]
            a, b = self._profile_pair(row)
            d = result.diagnostics
            positive_a = np.isfinite(a.q) & np.isfinite(a.intensity) & (a.q > 0) & (a.intensity * d.scale_a > 0)
            positive_b = np.isfinite(b.q) & np.isfinite(b.intensity) & (b.q > 0) & (b.intensity * d.scale_b > 0)
            positive_m = (
                np.isfinite(result.profile.q)
                & np.isfinite(result.profile.intensity)
                & (result.profile.q > 0)
                & (result.profile.intensity > 0)
            )
            sample_name = str(row["sample_var"].get()).strip() or result.profile.name
            self.preview_axes.plot(
                a.q[positive_a],
                (a.intensity * d.scale_a)[positive_a],
                ".",
                ms=2.2,
                alpha=0.42,
                label="_nolegend_" if multiple else f"A · {a.name}",
            )
            self.preview_axes.plot(
                b.q[positive_b],
                (b.intensity * d.scale_b)[positive_b],
                ".",
                ms=2.2,
                alpha=0.42,
                label="_nolegend_" if multiple else f"B · {b.name}",
            )
            self.preview_axes.plot(
                result.profile.q[positive_m],
                result.profile.intensity[positive_m],
                "-",
                lw=1.2,
                label=f"{sample_name} · merged" if multiple else "Merged",
            )
            if not multiple:
                self.preview_axes.axvspan(d.overlap_qmin, d.overlap_qmax, alpha=0.06)
        self.preview_axes.relim()
        self.preview_axes.autoscale_view()
        self.preview_axes.margins(x=0.04, y=0.08)
        self.preview_axes.legend(loc="best", fontsize=7, frameon=True)
        self.preview_canvas.draw_idle()

    def merge_selected(self) -> None:
        rows = self._selected_rows()
        if not rows:
            messagebox.showerror("Merge profiles", "Select at least one sample row.", parent=self)
            return
        computed: dict[int, object] = {}
        errors: list[str] = []
        for row in rows:
            sample_name = str(row["sample_var"].get()).strip() or f"sample_{row['id']}"
            try:
                computed[int(row["id"])] = self._compute_row(row)
            except Exception as exc:  # noqa: BLE001
                errors.append(f"{sample_name}: {exc}")
        if errors:
            messagebox.showerror(
                "Merge profiles",
                "The selected samples were not merged because one or more pairs are invalid:\n\n"
                + "\n".join(errors),
                parent=self,
            )
            return
        self._merge_results = computed
        self._merge_result = computed[int(rows[0]["id"])]
        self._inserted_since_merge = False
        for row in rows:
            row["status_var"].set("Merged")
        self._draw_merge_preview(rows)
        self.insert_button.configure(state="normal")
        self.export_button.configure(state="normal")
        if len(rows) == 1:
            d = self._merge_result.diagnostics
            mismatch = (
                "not evaluated"
                if not np.isfinite(d.rms_relative_mismatch)
                else f"{100.0 * d.rms_relative_mismatch:.3g}% RMS"
            )
            self.diagnostics_var.set(
                f"Merged 1 selected sample · Overlap: {d.overlap_qmin:.6g}–{d.overlap_qmax:.6g} Å⁻¹ · "
                f"scale A={d.scale_a:.6g}, B={d.scale_b:.6g} · agreement {mismatch} · "
                f"{self._merge_result.profile.q.size} output points."
            )
        else:
            points = sum(result.profile.q.size for result in computed.values())
            self.diagnostics_var.set(
                f"Merged {len(rows)} selected samples successfully · {points} total output points. "
                "Insert sends all merged profiles to Data; Export writes all selected merged profiles."
            )

    def preview_merge(self) -> None:
        self.merge_selected()

    def insert_merged(self) -> None:
        rows = self._selected_rows()
        if not self._merge_results or any(int(row["id"]) not in self._merge_results for row in rows):
            messagebox.showerror("Merge profiles", "Select Merge before Insert.", parent=self)
            return
        if self._inserted_since_merge:
            return
        inserted = 0
        for row in rows:
            self.on_send(self._merge_results[int(row["id"])].profile)
            inserted += 1
        self._inserted_since_merge = True
        self.insert_button.configure(state="disabled")
        self.diagnostics_var.set(
            f"Inserted {inserted} merged profile{'s' if inserted != 1 else ''} into Data. "
            "They now follow the normal Data → Properties → Analysis workflow."
        )

    def send_merge(self) -> None:
        self.insert_merged()

    @staticmethod
    def _safe_export_stem(name: str) -> str:
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", str(name).strip()).strip("._")
        return safe or "merged_profile"

    def _default_export_suffix(self, row: dict[str, object]) -> str:
        try:
            a, b = self._profile_pair(row)
        except ValueError:
            return ".txt"
        suffix_a = a.source_path.suffix.lower() if a.source_path is not None else ""
        suffix_b = b.source_path.suffix.lower() if b.source_path is not None else ""
        writable = {".txt", ".dat", ".asc", ".ascii", ".csv", ".xlsx"}
        if suffix_a == suffix_b and suffix_a in writable:
            return suffix_a
        if suffix_a in writable:
            return suffix_a
        if suffix_b in writable:
            return suffix_b
        # Legacy .xls input remains readable, but modern output defaults to .xlsx.
        if suffix_a == ".xls" or suffix_b == ".xls":
            return ".xlsx"
        return ".txt"

    @staticmethod
    def _export_filetypes(default_suffix: str = ".txt") -> tuple[tuple[str, str], ...]:
        options = [
            ("Text profile", "*.txt", ".txt"),
            ("DAT profile", "*.dat", ".dat"),
            ("ASCII profile", "*.asc *.ascii", ".asc"),
            ("CSV profile", "*.csv", ".csv"),
            ("Excel workbook", "*.xlsx", ".xlsx"),
        ]
        ordered = sorted(options, key=lambda item: item[2] != default_suffix.lower())
        return tuple((label, pattern) for label, pattern, _suffix in ordered) + (("All files", "*.*"),)

    def export_merge(self) -> None:
        rows = self._selected_rows()
        if not self._merge_results or any(int(row["id"]) not in self._merge_results for row in rows):
            messagebox.showerror("Merge profiles", "Select Merge before Export.", parent=self)
            return
        exported: list[Path] = []
        try:
            for index, row in enumerate(rows, start=1):
                result = self._merge_results[int(row["id"])]
                suffix = self._default_export_suffix(row)
                title = "Export merged profile"
                if len(rows) > 1:
                    title = f"Export merged profile {index} of {len(rows)}"
                path = filedialog.asksaveasfilename(
                    parent=self,
                    title=title,
                    defaultextension=suffix,
                    initialfile=f"{self._safe_export_stem(result.profile.name)}{suffix}",
                    filetypes=self._export_filetypes(suffix),
                )
                if not path:
                    if exported:
                        self.diagnostics_var.set(
                            f"Exported {len(exported)} merged profile{'s' if len(exported) != 1 else ''}; remaining export cancelled."
                        )
                    return
                target = Path(path)
                if target.suffix.lower() == ".xls":
                    target = target.with_suffix(".xlsx")
                exported.append(export_merged_profile(result.profile, target))
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Merge profiles", str(exc), parent=self)
            return
        self.diagnostics_var.set(
            f"Exported {len(exported)} merged profile{'s' if len(exported) != 1 else ''}."
        )

    def _help_text(self) -> str:
        return (
            "Merge complementary q-range profiles\n\n"
            "Add one row per sample. Use the Import profile buttons to assign Profile A and Profile B, then tick every sample you want to process. "
            "A/B are fixed read-only name fields rather than dropdown selectors; the mode selectors identify the complementary q-range measurements for A and B.\n\n"
            "Merge computes every selected pair and refreshes the log-log preview using Q (Å⁻¹) and I (cm⁻¹) with automatic limits. "
            "Insert becomes available only after Merge and sends every selected merged profile into the active Data table, where it behaves like newly imported data. "
            "Export also becomes available after Merge and opens a standard Save As window for each selected merged profile. The original writable source format is the default, while the file-type selector allows TXT, DAT, ASCII, CSV, and XLSX.\n\n"
            "Scaling and overlap settings apply to all selected rows. Source profiles are never modified. See Help → User Manual and Help → Technical details for equations, provenance, batch behaviour, and resolution cautions."
        )

    def _toggle_help(self) -> None:
        if self._help_popup is not None:
            try:
                self._help_popup.destroy()
            except tk.TclError:
                pass
            self._help_popup = None
            return
        button = self.help_button
        window = tk.Toplevel(self)
        window.wm_overrideredirect(True)
        try:
            window.attributes("-topmost", True)
        except tk.TclError:
            pass
        frame = tk.Frame(
            window,
            background="#FFFFFF",
            highlightbackground="#AEB9C3",
            highlightthickness=1,
            borderwidth=0,
        )
        frame.pack(fill="both", expand=True)
        tk.Label(
            frame,
            text=self._help_text(),
            background="#FFFFFF",
            foreground="#111111",
            justify="left",
            anchor="nw",
            wraplength=420,
            font=("Segoe UI", 9),
            padx=11,
            pady=9,
        ).pack(fill="both", expand=True)
        window.update_idletasks()
        width = max(340, min(450, int(window.winfo_reqwidth())))
        height = int(window.winfo_reqheight())
        x = int(button.winfo_rootx() + button.winfo_width() - width)
        y = int(button.winfo_rooty() + button.winfo_height() + 4)
        x = max(8, min(x, int(button.winfo_screenwidth()) - width - 8))
        if y + height > int(button.winfo_screenheight()) - 8:
            y = max(8, int(button.winfo_rooty() - height - 4))
        window.geometry(f"{width}x{height}+{x}+{y}")
        self._help_popup = window

    def destroy(self) -> None:
        if self._help_popup is not None:
            try:
                self._help_popup.destroy()
            except tk.TclError:
                pass
            self._help_popup = None
        try:
            self.grab_release()
        except tk.TclError:
            pass
        super().destroy()

def _property_scenario_name(three_phase: bool, include_densities: bool) -> str:
    if include_densities:
        return "Scattering Models"
    if three_phase:
        return "Three-phase Invariant"
    return "Two-phase Invariant"


def _property_column_specs(
    technique: ScatteringTechnique,
    three_phase: bool,
    include_densities: bool,
) -> tuple[tuple[str, str, str, str], ...]:
    """Return key, compact GUI symbol, full description, and text-table header."""

    parsed = ScatteringTechnique.parse(technique)
    specs: list[tuple[str, str, str, str]] = [
        ("name", "Name", "Sample name (Name)", "name"),
        ("pressure", "P", "Pressure (P; MPa)", "pressure_MPa"),
        ("temperature", "T", "Temperature (T; °C)", "temperature_C"),
        (
            "intensity_scale",
            "Scale",
            "Intensity scale (Absolute, Relative or Unknown/unverified)",
            "intensity_scale",
        ),
    ]
    if parsed is ScatteringTechnique.SANS:
        specs.append(
            (
                "wavelength",
                "λₙ",
                "Neutron wavelength (λₙ; Å)",
                "neutron_wavelength_A",
            )
        )
        sld_probe = "neutron"
    else:
        specs.extend(
            (
                ("xray_energy", "Eₓ", "X-ray energy (Eₓ; keV)", "xray_energy_keV"),
                ("wavelength", "λₓ", "X-ray wavelength (λₓ; Å)", "xray_wavelength_A"),
                (
                    "electron_density",
                    "ρₑ",
                    "Electron density (ρₑ; e Å⁻³)",
                    "electron_density_e_A-3",
                ),
            )
        )
        sld_probe = "X-ray"
    specs.extend(
        (
            (
                "sld1",
                "SLD₁",
                f"Phase 1 {sld_probe} scattering length density (SLD₁; 10⁻⁶ Å⁻²)",
                "SLD1_1e-6_A-2",
            ),
            (
                "sld2",
                "SLD₂",
                f"Phase 2 {sld_probe} scattering length density (SLD₂; 10⁻⁶ Å⁻²)",
                "SLD2_1e-6_A-2",
            ),
        )
    )
    has_phase3 = three_phase or include_densities
    if has_phase3:
        optional = "" if three_phase else "; optional"
        specs.append(
            (
                "sld3",
                "SLD₃",
                f"Phase 3 {sld_probe} scattering length density (SLD₃; 10⁻⁶ Å⁻²{optional})",
                "SLD3_1e-6_A-2",
            )
        )
    density_note = "; optional"
    specs.extend(
        (
            ("density1", "ρ₁", f"Phase 1 mass density (ρ₁; g/cm³{density_note})", "density1_g_cm3"),
            ("density2", "ρ₂", f"Phase 2 mass density (ρ₂; g/cm³{density_note})", "density2_g_cm3"),
        )
    )
    if has_phase3:
        specs.append(
            ("density3", "ρ₃", "Phase 3 mass density (ρ₃; g/cm³; optional)", "density3_g_cm3")
        )
    return tuple(specs)


INTENSITY_SCALE_LABELS: tuple[str, ...] = tuple(scale.value for scale in IntensityScale)


def _intensity_scale_cell(text: object, current: IntensityScale) -> IntensityScale:
    """Parse a Properties Scale cell; a blank cell keeps the current scale."""

    value = "" if text is None else str(text).strip()
    if not value or value.lower() == "nan":
        return current
    return IntensityScale.parse(value)


def _pre_scale_property_keys(
    technique: ScatteringTechnique, three_phase: bool, include_densities: bool
) -> list[str]:
    """Full column keys used before the intensity-scale column was added."""

    return [
        spec[0]
        for spec in _property_column_specs(technique, three_phase, include_densities)
        if spec[0] != "intensity_scale"
    ]


def _previous_property_keys(
    technique: ScatteringTechnique, three_phase: bool, include_densities: bool
) -> list[str]:
    """Technique-aware column keys used before per-phase densities were added (R2026.3.11)."""

    keys = [
        spec[0]
        for spec in _property_column_specs(technique, three_phase, include_densities)
        if spec[0] not in {"sld3", "density1", "density2", "density3", "intensity_scale"}
    ]
    if three_phase:
        keys.append("sld3")
    if include_densities:
        keys.extend(("density1", "density2"))
    return keys


class MetadataPasteDialog(simpledialog.Dialog):
    def __init__(
        self,
        parent: tk.Misc,
        three_phase: bool,
        include_densities: bool = False,
        technique: ScatteringTechnique = ScatteringTechnique.SANS,
    ):
        self.three_phase = three_phase
        self.include_densities = include_densities
        self.technique = ScatteringTechnique.parse(technique)
        super().__init__(parent, title="Properties table")

    @staticmethod
    def instruction_text(
        technique: ScatteringTechnique,
        three_phase: bool,
        include_densities: bool = False,
    ) -> str:
        parsed = ScatteringTechnique.parse(technique)
        scenario = _property_scenario_name(three_phase, include_densities)
        descriptions = [
            spec[2]
            for spec in _property_column_specs(
                parsed,
                three_phase,
                include_densities,
            )
        ]
        return (
            f"{scenario} · {parsed.value}\n"
            "Insert comma- or tab-separated property rows in this order: "
            + "; ".join(descriptions)
            + ". A header is optional."
        )

    def body(self, master: tk.Misc) -> tk.Widget:
        self.resizable(True, True)
        background = master.cget("background")
        self.instructions_label = tk.Label(
            master,
            text=self.instruction_text(
                self.technique,
                self.three_phase,
                self.include_densities,
            ),
            background=background,
            foreground=PALETTE["text"],
            justify="left",
            anchor="w",
            wraplength=780,
            font=("Segoe UI", 9),
            borderwidth=0,
            highlightthickness=0,
            padx=0,
            pady=0,
        )
        self.instructions_label.pack(fill="x", anchor="w", pady=(0, 6))
        frame = ttk.Frame(master)
        frame.pack(fill="both", expand=True)
        self.text = tk.Text(frame, width=82, height=20, wrap="none", undo=True)
        y_scroll = ttk.Scrollbar(frame, orient="vertical", command=self.text.yview)
        x_scroll = ttk.Scrollbar(frame, orient="horizontal", command=self.text.xview)
        self.text.configure(yscrollcommand=y_scroll.set, xscrollcommand=x_scroll.set)
        self.text.grid(row=0, column=0, sticky="nsew")
        y_scroll.grid(row=0, column=1, sticky="ns")
        x_scroll.grid(row=1, column=0, sticky="ew")
        frame.grid_columnconfigure(0, weight=1)
        frame.grid_rowconfigure(0, weight=1)
        self.after_idle(
            lambda: _bind_vertical_mousewheel(
                master,
                lambda units: self.text.yview_scroll(units, "units"),
            )
        )
        return self.text

    def validate(self) -> bool:
        return bool(self.text.get("1.0", "end").strip())

    def apply(self) -> None:
        self.result = self.text.get("1.0", "end")


class BlackCheckbutton(ttk.Frame):
    """Compact checkbox rendered as an empty or black-filled square."""

    def __init__(
        self,
        master: tk.Misc,
        *,
        text: str,
        variable: tk.BooleanVar,
        command: Callable[[], None] | None = None,
    ):
        super().__init__(master, style="Panel.TFrame", takefocus=False)
        self.variable = variable
        self.command = command
        self.indicator = tk.Label(
            self,
            text=CHECKED if bool(variable.get()) else UNCHECKED,
            background=PALETTE["panel"],
            foreground="#111111",
            activebackground=PALETTE["panel"],
            activeforeground="#111111",
            font=("Segoe UI Symbol", 10),
            borderwidth=0,
            highlightthickness=0,
            padx=0,
            pady=0,
            cursor="hand2",
        )
        self.indicator.pack(side="left")
        self.label = ttk.Label(self, text=text)
        self.label.pack(side="left", padx=(4, 0))
        for widget in (self, self.indicator, self.label):
            widget.bind("<Button-1>", self._toggle, add="+")
        self._trace_id = variable.trace_add("write", self._sync)

    def _sync(self, *_args) -> None:
        self.indicator.configure(
            text=CHECKED if bool(self.variable.get()) else UNCHECKED
        )

    def _toggle(self, _event=None) -> str:
        self.variable.set(not bool(self.variable.get()))
        if self.command is not None:
            self.command()
        return "break"


class CompactSelectionMenu(tk.Frame):
    """Slim selector with a full-value popup and a narrow vertical arrow strip."""

    def __init__(
        self,
        master: tk.Misc,
        *,
        variable: tk.StringVar,
        values: Iterable[str],
        command: Callable[[object], None] | None = None,
        width: int = 12,
        visible_characters: int = 12,
    ):
        super().__init__(
            master,
            background=PALETTE["border"],
            borderwidth=0,
            highlightthickness=1,
            highlightbackground=PALETTE["border"],
            takefocus=False,
        )
        self.selection_variable = variable
        self._values: tuple[str, ...] = ()
        self._command = command
        self._width = max(4, int(width))
        self._visible_characters = max(3, int(visible_characters))
        self._display_variable = tk.StringVar(master=master)
        self._trace_id = variable.trace_add("write", self._sync_display)
        self._menu = tk.Menu(
            self,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        self._images: list[tk.PhotoImage] = []

        self._display_button = tk.Button(
            self,
            textvariable=self._display_variable,
            command=self._show_menu,
            width=self._width,
            anchor="w",
            justify="left",
            relief="flat",
            borderwidth=0,
            highlightthickness=0,
            background="#FFFFFF",
            activebackground="#FFFFFF",
            foreground=PALETTE["text"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
            padx=4,
            pady=1,
            cursor="hand2",
            takefocus=False,
        )
        self._display_button.pack(side="left", fill="y")

        try:
            arrow_image = tk.PhotoImage(
                master=self,
                file=str(resource_path("assets/toolbar_overflow_vertical.png")),
            )
            self._images.append(arrow_image)
            self._arrow_button = tk.Button(
                self,
                image=arrow_image,
                command=self._show_menu,
                width=10,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                padx=0,
                pady=0,
                cursor="hand2",
                takefocus=False,
            )
        except tk.TclError:
            self._arrow_button = tk.Button(
                self,
                text="▾",
                command=self._show_menu,
                width=1,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                font=("Segoe UI", 5),
                padx=0,
                pady=0,
                cursor="hand2",
                takefocus=False,
            )
        self._arrow_button.pack(side="left", fill="y")
        self._tooltip = ToolTip(self._display_button, "")
        ToolTip(self._arrow_button, "Show full choices")
        self.set_values(values)
        self._sync_display()

    def destroy(self) -> None:
        try:
            self.selection_variable.trace_remove("write", self._trace_id)
        except (tk.TclError, ValueError):
            pass
        try:
            self._menu.unpost()
        except tk.TclError:
            pass
        super().destroy()

    def _abbreviate(self, value: str) -> str:
        # Keep the selector box compact but let Tk clip the complete value to
        # however many characters fit at the normal interface font size.
        return str(value)

    def _sync_display(self, *_args) -> None:
        full_value = self.selection_variable.get()
        self._display_variable.set(self._abbreviate(full_value))
        self._tooltip.text = full_value

    def _choose(self, value: str) -> None:
        self.selection_variable.set(value)
        self._sync_display()
        try:
            self._menu.unpost()
        except tk.TclError:
            pass
        if self._command is not None:
            self._command(None)

    def _show_menu(self) -> None:
        self._menu.delete(0, "end")
        for value in self._values:
            self._menu.add_radiobutton(
                label=value,
                variable=self.selection_variable,
                value=value,
                command=lambda selected=value: self._choose(selected),
            )
        try:
            x = self.winfo_rootx()
            y = self.winfo_rooty() + self.winfo_height()
            self._menu.tk_popup(x, y)
        finally:
            self._menu.grab_release()

    def set_values(self, values: Iterable[str]) -> None:
        self._values = tuple(str(value) for value in values)
        self._sync_display()

    def configure(self, cnf=None, **kwargs):
        values = None
        if isinstance(cnf, dict):
            cnf = dict(cnf)
            values = cnf.pop("values", None)
            if "width" in cnf:
                self._width = int(cnf.pop("width"))
        if "values" in kwargs:
            values = kwargs.pop("values")
        if "width" in kwargs:
            self._width = int(kwargs.pop("width"))
        if kwargs or cnf:
            result = super().configure(cnf, **kwargs)
        else:
            result = None
        self._display_button.configure(width=self._width)
        if values is not None:
            self.set_values(values)
        return result

    config = configure

    def cget(self, key: str):
        if key == "values":
            return self._values
        if key == "width":
            return self._width
        return super().cget(key)


class AnalysisSettingsFrame(ttk.Frame):
    def __init__(self, master: tk.Misc):
        super().__init__(master, style="Page.TFrame")
        self._sas_context_provider: Callable[[], SASContext] = lambda: SASContext()
        canvas_host = ttk.Frame(self, style="Page.TFrame")
        canvas_host.pack(fill="both", expand=True)
        canvas_host.grid_rowconfigure(0, weight=1)
        canvas_host.grid_columnconfigure(0, weight=1)
        self.settings_canvas = tk.Canvas(
            canvas_host,
            background=PALETTE["panel"],
            highlightthickness=0,
            borderwidth=0,
        )
        self.settings_scroll = ttk.Scrollbar(
            canvas_host, orient="vertical", command=self.settings_canvas.yview
        )
        self.settings_canvas.configure(yscrollcommand=self.settings_scroll.set)
        self.settings_canvas.grid(row=0, column=0, sticky="nsew")
        self.settings_scroll.grid(row=0, column=1, sticky="ns")
        self.content = ttk.Frame(self.settings_canvas, style="Page.TFrame", padding=7)
        self.technique_indicator = ttk.Label(
            self.content,
            text="SANS · neutron contrast",
            style="Muted.TLabel",
            font=("Segoe UI Semibold", 8),
        )
        #self.technique_indicator.pack(fill="x", padx=1, pady=(0, 5))
        self._content_window = self.settings_canvas.create_window(
            (0, 0), window=self.content, anchor="nw"
        )
        self.content.bind("<Configure>", self._content_configured, add="+")
        self.settings_canvas.bind("<Configure>", self._canvas_configured, add="+")

        self.background_method = tk.StringVar(value="porod_plus_constant")
        self.manual_background = tk.StringVar()
        self.porod_mode = tk.StringVar(value="fixed_4")
        self.clip_negative = tk.BooleanVar(value=True)
        self.phase2_low = tk.BooleanVar(value=True)
        self.cutoff_qmin = tk.StringVar()
        self.cutoff_qmax = tk.StringVar()
        self.denoise_enabled = tk.BooleanVar(value=False)
        self.denoise_qmin = tk.StringVar()
        self.denoise_qmax = tk.StringVar()
        self.denoise_strength = tk.StringVar(value="35")

        cutoff = ttk.LabelFrame(
            self.content, text="Cut-off", style="ToolGroup.TLabelframe", padding=(6, 4)
        )
        cutoff.pack(fill="x")
        ttk.Label(cutoff, text="Q min").grid(row=0, column=0, sticky="w")
        ttk.Label(cutoff, text="Q max").grid(row=0, column=1, sticky="w")
        ttk.Entry(cutoff, textvariable=self.cutoff_qmin, width=15).grid(
            row=1, column=0, sticky="ew", padx=(0, 6)
        )
        ttk.Entry(cutoff, textvariable=self.cutoff_qmax, width=15).grid(
            row=1, column=1, sticky="ew"
        )
        ttk.Label(
            cutoff,
            text="Only retained Q data are corrected, fitted and integrated.",
            wraplength=INSPECTOR_TEXT_WRAP,
            style="Quiet.TLabel",
        ).grid(row=2, column=0, columnspan=2, sticky="w", pady=(5, 0))
        cutoff.grid_columnconfigure(0, weight=1)
        cutoff.grid_columnconfigure(1, weight=1)

        model = ttk.LabelFrame(
            self.content,
            text="Correction model",
            style="ToolGroup.TLabelframe",
            padding=(6, 4),
        )
        model.pack(fill="x", pady=(4, 0))
        ttk.Label(model, text="Background").grid(row=0, column=0, sticky="w")
        _configure_full_dropdown(
            ttk.Combobox(
                model,
                textvariable=self.background_method,
                values=("porod_plus_constant", "high_q_mean", "manual", "none"),
                state="readonly",
                width=18,
            )
        ).grid(row=1, column=0, sticky="ew", padx=(0, 6))
        ttk.Label(model, text="Manual I").grid(row=0, column=1, sticky="w")
        ttk.Entry(model, textvariable=self.manual_background, width=11).grid(
            row=1, column=1, sticky="ew", padx=(0, 6)
        )
        ttk.Label(model, text="Porod tail").grid(row=0, column=2, sticky="w")
        _configure_full_dropdown(
            ttk.Combobox(
                model,
                textvariable=self.porod_mode,
                values=("fixed_4", "fit_exponent"),
                state="readonly",
                width=15,
            )
        ).grid(row=1, column=2, sticky="ew")
        for column in range(3):
            model.grid_columnconfigure(column, weight=1)

        ranges = ttk.LabelFrame(
            self.content,
            text="Fit ranges",
            style="ToolGroup.TLabelframe",
            padding=(6, 4),
        )
        ranges.pack(fill="x", pady=(4, 0))
        ttk.Label(ranges, text="Q min").grid(row=0, column=1, sticky="w")
        ttk.Label(ranges, text="Q max").grid(row=0, column=2, sticky="w")

        self.range_vars: dict[str, tuple[tk.StringVar, tk.StringVar]] = {}
        for row, (label, key) in enumerate(
            (
                ("Background", "background"),
                ("Guinier", "guinier"),
                ("Fractal", "fractal"),
                ("Porod", "porod"),
            ),
            start=1,
        ):
            ttk.Label(ranges, text=label).grid(
                row=row, column=0, sticky="w", padx=(0, 6), pady=1
            )
            qmin_var = tk.StringVar()
            qmax_var = tk.StringVar()
            self.range_vars[key] = (qmin_var, qmax_var)
            ttk.Entry(ranges, textvariable=qmin_var, width=13).grid(
                row=row, column=1, sticky="ew", padx=(0, 6), pady=1
            )
            ttk.Entry(ranges, textvariable=qmax_var, width=13).grid(
                row=row, column=2, sticky="ew", pady=1
            )
        ranges.grid_columnconfigure(1, weight=1)
        ranges.grid_columnconfigure(2, weight=1)

        denoising = ttk.LabelFrame(
            self.content,
            text="Denoising",
            style="ToolGroup.TLabelframe",
            padding=(6, 4),
        )
        denoising.pack(fill="x", pady=(4, 0))
        BlackCheckbutton(
            denoising,
            text="Apply local polynomial smoothing",
            variable=self.denoise_enabled,
        ).grid(row=0, column=0, columnspan=3, sticky="w")
        ttk.Label(denoising, text="Q min").grid(
            row=1, column=0, sticky="w", pady=(4, 0)
        )
        ttk.Label(denoising, text="Q max").grid(
            row=1, column=1, sticky="w", pady=(4, 0)
        )
        ttk.Label(denoising, text="Strength %").grid(
            row=1, column=2, sticky="w", pady=(4, 0)
        )
        self.denoise_qmin_entry = ttk.Entry(
            denoising,
            textvariable=self.denoise_qmin,
            width=11,
            state="normal",
            takefocus=True,
        )
        self.denoise_qmin_entry.grid(row=2, column=0, sticky="ew", padx=(0, 5))
        self.denoise_qmax_entry = ttk.Entry(
            denoising,
            textvariable=self.denoise_qmax,
            width=11,
            state="normal",
            takefocus=True,
        )
        self.denoise_qmax_entry.grid(row=2, column=1, sticky="ew", padx=(0, 5))
        self.denoise_strength_entry = ttk.Spinbox(
            denoising,
            textvariable=self.denoise_strength,
            from_=0,
            to=100,
            increment=5,
            width=9,
            state="normal",
            takefocus=True,
        )
        self.denoise_strength_entry.grid(row=2, column=2, sticky="ew")
        for column in range(3):
            denoising.grid_columnconfigure(column, weight=1)

        options = ttk.LabelFrame(
            self.content,
            text="Numerical options",
            style="ToolGroup.TLabelframe",
            padding=(6, 4),
        )
        options.pack(fill="x", pady=(4, 0))
        BlackCheckbutton(
            options,
            text="Clip negative analysed intensity only during invariant integration",
            variable=self.clip_negative,
        ).pack(anchor="w")
        BlackCheckbutton(
            options,
            text="Use the phase-2 root below 0.5 in the two-phase inversion",
            variable=self.phase2_low,
        ).pack(anchor="w", pady=(2, 0))
        ttk.Label(
            options,
            text="Blank ranges use automatic bounds; inspect all fitted regions.",
            wraplength=INSPECTOR_TEXT_WRAP,
            style="Quiet.TLabel",
        ).pack(anchor="w", pady=(5, 0))

        self.after_idle(
            lambda: _bind_vertical_mousewheel(
                self.content,
                lambda units: self.settings_canvas.yview_scroll(units, "units"),
            )
        )

    def set_sas_context_provider(self, provider: Callable[[], SASContext]) -> None:
        self._sas_context_provider = provider
        self.refresh_probe_labels()

    def sas_context(self) -> SASContext:
        return self._sas_context_provider()

    def refresh_probe_labels(self) -> None:
        context = self.sas_context()
        if context.technique is ScatteringTechnique.SANS:
            text = "SANS · neutron contrast"
        else:
            text = "SAXS · X-ray contrast"
        self.technique_indicator.configure(text=text)

    def _content_configured(self, _event: object | None = None) -> None:
        self.settings_canvas.configure(scrollregion=self.settings_canvas.bbox("all"))

    def _canvas_configured(self, event: tk.Event) -> None:
        # The inspector owns the width. Controls wrap/reflow inside it rather
        # than making individual Analysis pages widen the left pane.
        self.settings_canvas.itemconfigure(
            self._content_window,
            width=max(1, int(event.width)),
        )

    def get_settings(self) -> AnalysisSettings:
        values: dict[str, float | None] = {}
        for key, (qmin_var, qmax_var) in self.range_vars.items():
            values[f"{key}_qmin"] = _optional_float(qmin_var.get(), f"{key} q min")
            values[f"{key}_qmax"] = _optional_float(qmax_var.get(), f"{key} q max")
        cutoff_qmin = _optional_float(self.cutoff_qmin.get(), "Cut-off Q min")
        cutoff_qmax = _optional_float(self.cutoff_qmax.get(), "Cut-off Q max")
        denoise_qmin = _optional_float(self.denoise_qmin.get(), "Denoising Q min")
        denoise_qmax = _optional_float(self.denoise_qmax.get(), "Denoising Q max")
        denoise_strength = _required_float(
            self.denoise_strength.get(), "Denoising strength"
        )
        if not 0.0 <= denoise_strength <= 100.0:
            raise ValueError("Denoising strength must be between 0 and 100%.")
        if (
            denoise_qmin is not None
            and denoise_qmax is not None
            and denoise_qmin >= denoise_qmax
        ):
            raise ValueError("Denoising Q min must be smaller than Denoising Q max.")
        if (
            cutoff_qmin is not None
            and cutoff_qmax is not None
            and cutoff_qmin >= cutoff_qmax
        ):
            raise ValueError("Cut-off Q min must be smaller than Cut-off Q max.")
        if self.background_method.get() == "manual":
            manual_background = _required_float(
                self.manual_background.get(), "Manual background"
            )
        else:
            manual_background = (
                _optional_float(self.manual_background.get(), "Manual background")
                or 0.0
            )
        return AnalysisSettings(
            background_method=self.background_method.get(),
            manual_background=manual_background,
            cutoff_qmin=cutoff_qmin,
            cutoff_qmax=cutoff_qmax,
            background_qmin=values["background_qmin"],
            background_qmax=values["background_qmax"],
            guinier_qmin=values["guinier_qmin"],
            guinier_qmax=values["guinier_qmax"],
            fractal_qmin=values["fractal_qmin"],
            fractal_qmax=values["fractal_qmax"],
            porod_qmin=values["porod_qmin"],
            porod_qmax=values["porod_qmax"],
            porod_mode=self.porod_mode.get(),
            denoise_enabled=self.denoise_enabled.get(),
            denoise_qmin=denoise_qmin,
            denoise_qmax=denoise_qmax,
            denoise_strength=denoise_strength,
            clip_negative_for_invariant=self.clip_negative.get(),
            phase2_expected_below_half=self.phase2_low.get(),
        )

    def get_aggregate_fractal_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused_model, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "aggregate_fractal":
            raise ValueError("The selected model is not an aggregate-fractal model.")
        values = {
            "mass_dimension": _required_float(
                self.mass_dimension.get(), "Mass-fractal dimension"
            ),
            "amplitude_cm1": _required_float(
                self.aggregate_amplitude_cm1.get(), "Amplitude"
            ),
            "background_cm1": _required_float(
                self.aggregate_background_cm1.get(), "Background"
            ),
        }
        if not 1.0 < values["mass_dimension"] < 3.0:
            raise ValueError("Mass-fractal dimension must satisfy 1 < Dm < 3.")
        if values["amplitude_cm1"] < 0:
            raise ValueError("Amplitude cannot be negative.")
        if record.model_id == MASS_FRACTAL_ID:
            values.update(
                primary_unit_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit size"
                ),
                correlation_length_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Correlation length"
                ),
            )
            if not 0 < values["primary_unit_nm"] < values["correlation_length_nm"]:
                raise ValueError("Require 0 < primary-unit size < correlation length.")
        else:
            values.update(
                surface_dimension=_required_float(
                    self.combined_surface_dimension.get(), "Surface-fractal dimension"
                ),
                primary_unit_rg_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit Rg"
                ),
                aggregate_rg_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Aggregate Rg"
                ),
            )
            if (
                not 2.0 <= values["surface_dimension"] < 3.0
                or values["mass_dimension"] + values["surface_dimension"] >= 6.0
            ):
                raise ValueError(
                    "Combined fractal dimensions are outside the qualified domain."
                )
            if not 0 < values["primary_unit_rg_nm"] < values["aggregate_rg_nm"]:
                raise ValueError("Require 0 < primary-unit Rg < aggregate Rg.")
        return preprocessing, record.model_id, values, fit

    def get_hierarchical_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "hierarchical":
            raise ValueError("The selected model is not hierarchical/bicontinuous.")
        if record.model_id == UNIFIED_ID:
            count = int(self.hierarchy_level_count.get())

            def vals(text, label):
                try:
                    return [float(x.strip()) for x in text.split(";") if x.strip()]
                except ValueError as exc:
                    raise ValueError(
                        f"{label} must be semicolon-separated numbers."
                    ) from exc

            r = vals(self.hierarchy_rgs_nm.get(), "Rg values")
            powers = vals(self.hierarchy_powers.get(), "Power exponents")
            g = vals(self.hierarchy_guinier_cm1.get(), "Guinier scales")
            b = vals(self.hierarchy_power_scales.get(), "Power scales")
            if any(len(x) < count for x in (r, powers, g, b)):
                raise ValueError("Provide values for every selected unified level.")
            initial = {
                "level_count": count,
                "background_cm1": _required_float(
                    self.hierarchy_background_cm1.get(), "Background"
                ),
            }
            for i in range(1, count + 1):
                initial.update(
                    {
                        f"rg{i}_nm": r[i - 1],
                        f"power{i}": powers[i - 1],
                        f"guinier{i}_cm1": g[i - 1],
                        f"power_scale{i}": b[i - 1],
                    }
                )
            if any(
                initial[f"rg{i}_nm"] <= initial[f"rg{i+1}_nm"] for i in range(1, count)
            ):
                raise ValueError("Unified Rg values must be strictly descending.")
        elif record.model_id == TEUBNER_STREY_ID:
            initial = {
                "periodicity_nm": _required_float(
                    self.ts_periodicity_nm.get(), "Periodicity"
                ),
                "correlation_length_nm": _required_float(
                    self.ts_correlation_nm.get(), "Correlation length"
                ),
                "amplitude_cm1": _required_float(
                    self.ts_amplitude_cm1.get(), "Amplitude"
                ),
                "background_cm1": _required_float(
                    self.ts_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["periodicity_nm"] <= 0
                or initial["correlation_length_nm"] <= 0
                or 2
                * math.pi
                * initial["correlation_length_nm"]
                / initial["periodicity_nm"]
                <= 1
            ):
                raise ValueError(
                    "Teubner-Strey inputs are outside the qualified peak domain."
                )
        else:
            initial = {
                "peak_q_a_inv": _required_float(self.peak_q_a_inv.get(), "Peak Q"),
                "correlation_length_nm": _required_float(
                    self.peak_correlation_nm.get(), "Correlation length"
                ),
                "peak_scale_cm1": _required_float(
                    self.peak_scale_cm1.get(), "Peak scale"
                ),
                "porod_scale": _required_float(
                    self.peak_porod_scale.get(), "Porod scale"
                ),
                "background_cm1": _required_float(
                    self.peak_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["peak_q_a_inv"] <= 0
                or initial["correlation_length_nm"] <= 0
                or initial["peak_scale_cm1"] < 0
                or initial["porod_scale"] < 0
            ):
                raise ValueError(
                    "Correlation-peak inputs are outside the qualified domain."
                )
        return preprocessing, record.model_id, initial, fit

    def export_state(self) -> dict[str, object]:
        return {
            "background_method": self.background_method.get(),
            "manual_background": self.manual_background.get(),
            "porod_mode": self.porod_mode.get(),
            "clip_negative": self.clip_negative.get(),
            "phase2_low": self.phase2_low.get(),
            "cutoff_qmin": self.cutoff_qmin.get(),
            "cutoff_qmax": self.cutoff_qmax.get(),
            "denoise_enabled": self.denoise_enabled.get(),
            "denoise_qmin": self.denoise_qmin.get(),
            "denoise_qmax": self.denoise_qmax.get(),
            "denoise_strength": self.denoise_strength.get(),
            "ranges": {
                key: [pair[0].get(), pair[1].get()]
                for key, pair in self.range_vars.items()
            },
        }

    def import_state(self, state: dict[str, object]) -> None:
        self.background_method.set(
            str(state.get("background_method", "porod_plus_constant"))
        )
        self.manual_background.set(str(state.get("manual_background", "")))
        self.porod_mode.set(str(state.get("porod_mode", "fixed_4")))
        self.clip_negative.set(bool(state.get("clip_negative", True)))
        self.phase2_low.set(bool(state.get("phase2_low", True)))
        self.cutoff_qmin.set(str(state.get("cutoff_qmin", "")))
        self.cutoff_qmax.set(str(state.get("cutoff_qmax", "")))
        self.denoise_enabled.set(bool(state.get("denoise_enabled", False)))
        self.denoise_qmin.set(str(state.get("denoise_qmin", "")))
        self.denoise_qmax.set(str(state.get("denoise_qmax", "")))
        self.denoise_strength.set(str(state.get("denoise_strength", "35")))
        ranges = state.get("ranges", {})
        if isinstance(ranges, dict):
            for key, pair in self.range_vars.items():
                values = ranges.get(key, ["", ""])
                if isinstance(values, list) and len(values) >= 2:
                    pair[0].set(str(values[0]))
                    pair[1].set(str(values[1]))


class ToolTip:
    """Small local tooltip shown next to a toolbar control."""

    def __init__(self, widget: tk.Widget, text: str, delay_ms: int = 450):
        self.widget = widget
        self.text = text
        self.delay_ms = delay_ms
        self._after_id: str | None = None
        self._window: tk.Toplevel | None = None
        widget.bind("<Enter>", self._schedule, add="+")
        widget.bind("<Leave>", self._hide, add="+")
        widget.bind("<ButtonPress>", self._hide, add="+")

    def _schedule(self, _event=None) -> None:
        self._cancel()
        self._after_id = self.widget.after(self.delay_ms, self._show)

    def _cancel(self) -> None:
        if self._after_id is not None:
            self.widget.after_cancel(self._after_id)
            self._after_id = None

    def _show(self) -> None:
        self._after_id = None
        if self._window is not None or not self.widget.winfo_exists():
            return
        x = self.widget.winfo_pointerx() + 12
        y = self.widget.winfo_pointery() + 16
        window = tk.Toplevel(self.widget)
        window.wm_overrideredirect(True)
        try:
            window.attributes("-topmost", True)
        except tk.TclError:
            pass
        label = tk.Label(
            window,
            text=self.text,
            background="#FFFFF2",
            foreground=PALETTE["text"],
            relief="solid",
            borderwidth=1,
            font=("Segoe UI", 8),
            padx=6,
            pady=3,
        )
        label.pack()
        window.geometry(f"+{x}+{y}")
        self._window = window

    def _hide(self, _event=None) -> None:
        self._cancel()
        if self._window is not None:
            self._window.destroy()
            self._window = None


class HelpIconButton(tk.Button):
    """Asset-backed inspector help trigger with no hover message."""

    def __init__(
        self,
        master: tk.Misc,
        command: Callable[[], None],
        tooltip: str = "",
    ):
        self._help_image = tk.PhotoImage(
            master=master,
            file=str(resource_path("assets/inspector_help.png")),
        )
        super().__init__(
            master,
            image=self._help_image,
            command=command,
            width=20,
            height=20,
            relief="flat",
            borderwidth=0,
            highlightthickness=0,
            background=PALETTE["panel"],
            activebackground=PALETTE["panel"],
            cursor="hand2",
            takefocus=False,
            padx=0,
            pady=0,
        )
        # `tooltip` is retained only for source/API compatibility.  Inspector
        # help intentionally shows nothing on hover; notes open only on click.
        self.tooltip_text = tooltip


class CompactNavigationToolbar(NavigationToolbar2Tk):
    """MATSAS graphics toolbar with local tooltips and display controls."""

    toolitems: tuple = ()

    def __init__(
        self,
        canvas,
        window,
        save_data_callback: Callable[[], None] | None = None,
        *,
        fit_vars: dict[str, tk.BooleanVar] | None = None,
        range_label_vars: dict[str, tk.BooleanVar] | None = None,
        legend_on: tk.BooleanVar | None = None,
        legend_location: tk.StringVar | None = None,
        graph_options: dict[str, tk.Variable] | None = None,
        options_change_callback: Callable[[], None] | None = None,
        leading_controls_builder: Callable[[tk.Misc], None] | None = None,
        fit_popup_items: tuple[tuple[str, str], ...] | None = None,
        range_label_popup_items: tuple[tuple[str, str], ...] | None = None,
        title_rows: tuple[tuple[str, str], ...] | None = None,
        responsive_overflow: bool = False,
        coordinate_overlay: bool = False,
    ):
        self._save_data_callback = save_data_callback
        self._custom_images: list[tk.PhotoImage] = []
        self._popup: tk.Frame | None = None
        self._popup_owner: str | None = None
        self._popup_anchor: tk.Widget | None = None
        self._outside_bind_id: str | None = None
        self.fit_vars = fit_vars or {
            "Guinier": tk.BooleanVar(master=window, value=True),
            "Fractal": tk.BooleanVar(master=window, value=True),
            "Porod": tk.BooleanVar(master=window, value=True),
        }
        self.range_label_vars = range_label_vars or {
            "Guinier": tk.BooleanVar(master=window, value=True),
            "Fractal": tk.BooleanVar(master=window, value=True),
            "Porod": tk.BooleanVar(master=window, value=True),
        }
        self.legend_on = legend_on or tk.BooleanVar(master=window, value=True)
        self.legend_location = legend_location or tk.StringVar(
            master=window, value="Auto"
        )
        self.graph_options = _make_graph_options(window, graph_options)
        self._options_change_callback = options_change_callback
        self._leading_controls_builder = leading_controls_builder
        self._fit_popup_items = fit_popup_items or (
            ("Guinier", "Guinier fit"),
            ("Porod", "Porod fit"),
            ("Fractal", "Fractal fit"),
        )
        self._range_label_popup_items = range_label_popup_items or (
            ("Guinier", "Guinier"),
            ("Porod", "Porod"),
            ("Fractal", "Fractal"),
        )
        self._title_rows = title_rows or (
            ("Measured tab", "title_measured"),
            ("Analysed tab", "title_analysed"),
            ("Compare measured", "title_compare_measured"),
            ("Compare analysed", "title_compare_analysed"),
        )
        self._responsive_overflow = bool(responsive_overflow)
        self._coordinate_overlay = bool(coordinate_overlay)
        self._hidden_action_keys: list[str] = []
        self._overflow_menu_images: dict[str, tk.PhotoImage] = {}
        self._action_groups: list[list[dict[str, object]]] = []
        self._action_separators: list[ttk.Separator] = []
        self._leading_frame: tk.Frame | None = None
        self._leading_separator: ttk.Separator | None = None
        self._overflow_layout_after_id: str | None = None
        super().__init__(canvas, window, pack_toolbar=False)
        self.configure(
            background=PALETTE["panel_alt"],
            borderwidth=0,
            relief="flat",
            padx=4,
            pady=2,
        )
        for child in self.winfo_children():
            try:
                child.configure(
                    background=PALETTE["panel_alt"], relief="flat", borderwidth=0
                )
            except tk.TclError:
                pass
        for child in self.winfo_children():
            if isinstance(child, tk.Label) and child is not self._message_label:
                try:
                    if "\n" in str(child.cget("text")):
                        child.pack_forget()
                except tk.TclError:
                    pass
        self._message_label.configure(
            background="#FFFFFF" if self._coordinate_overlay else PALETTE["panel_alt"],
            foreground=(
                PALETTE["text"] if self._coordinate_overlay else PALETTE["muted"]
            ),
            font=("Consolas", 7),
            anchor="w" if self._coordinate_overlay else "e",
            justify="left",
            padx=3 if self._coordinate_overlay else 6,
            pady=0,
            relief="solid" if self._coordinate_overlay else "flat",
            borderwidth=1 if self._coordinate_overlay else 0,
        )
        self._message_label.pack_forget()
        if self._coordinate_overlay:
            self._message_label.place_forget()
        else:
            self._message_label.pack(side="right", padx=(8, 2), fill="y")
        self._coordinate_connection = self.canvas.mpl_connect(
            "motion_notify_event", self._show_live_coordinates
        )

        self._buttons: dict[str, tk.Button] = {}
        self._tooltips: list[ToolTip] = []
        if self._leading_controls_builder is not None:
            self._leading_frame = tk.Frame(
                self,
                background=PALETTE["panel_alt"],
                borderwidth=0,
            )
            self._leading_frame.pack(side="left", padx=(0, 3))
            self._leading_controls_builder(self._leading_frame)
            self._leading_separator = ttk.Separator(self, orient="vertical")
            self._leading_separator.pack(side="left", fill="y", padx=4, pady=4)

        action_groups = (
            (
                (
                    "fit_options",
                    "toolbar_fits.png",
                    self._show_fit_popup,
                    "Plot elements",
                ),
                (
                    "range_labels",
                    "toolbar_labels.png",
                    self._show_range_label_popup,
                    "Label",
                ),
                ("legend", "toolbar_legend.png", self._show_legend_popup, "Legend"),
                ("logo", "toolbar_logo.png", self._show_logo_popup, "MATSAS logo"),
            ),
            (
                ("home", "toolbar_home.png", self.home, "Reset"),
                ("back", "toolbar_back.png", self.back, "Backward"),
                ("forward", "toolbar_forward.png", self.forward, "Forward"),
                ("pan", "toolbar_pan.png", self._toggle_hand_pan, "Move"),
                (
                    "zoom_rect",
                    "toolbar_zoom_rectangle.png",
                    self._toggle_rectangle_zoom,
                    "Zoom",
                ),
                ("zoom_in", "toolbar_zoom_in.png", self.zoom_in, "Zoom in"),
                ("zoom_out", "toolbar_zoom_out.png", self.zoom_out, "Zoom out"),
            ),
            (
                ("axes", "toolbar_axes.png", self._show_axis_popup, "Axes"),
                ("titles", "toolbar_titles.png", self._show_titles_popup, "Titles"),
                ("style", "toolbar_style.png", self._show_style_popup, "Style"),
            ),
            (
                ("save_data", "toolbar_save_text.png", self._save_data, "Save data"),
                (
                    "save_figure",
                    "toolbar_save_figure.png",
                    self.save_figure,
                    "Save figure",
                ),
            ),
        )
        for group_index, group_items in enumerate(action_groups):
            group: list[dict[str, object]] = []
            for key, filename, command, tooltip in group_items:
                button = self._icon_button(filename, command, tooltip)
                button.pack(side="left", padx=1)
                self._buttons[key] = button
                group.append(
                    {
                        "key": key,
                        "filename": filename,
                        "command": command,
                        "tooltip": tooltip,
                        "widget": button,
                    }
                )
            self._action_groups.append(group)
            if group_index < len(action_groups) - 1:
                separator = ttk.Separator(self, orient="vertical")
                separator.pack(side="left", fill="y", padx=5, pady=4)
                self._action_separators.append(separator)

        self._overflow_menu: tk.Menu | None = None
        self._overflow_button: tk.Button | None = None
        if self._responsive_overflow:
            self._overflow_menu = tk.Menu(
                self,
                tearoff=False,
                background="#FFFFFF",
                foreground=PALETTE["text"],
                activebackground=PALETTE["selection"],
                activeforeground=PALETTE["text"],
                font=("Segoe UI", 8),
            )
            self._overflow_button = self._overflow_icon_button(
                self._show_overflow_menu,
                "More tools",
            )
            assert self._overflow_button is not None
            self._overflow_button.pack_forget()
            self.bind("<Configure>", self._schedule_overflow_layout, add="+")
            self._overflow_layout_after_id = self.after(
                _LAYOUT_DEBOUNCE_MS,
                self._layout_responsive_actions
            )
        self._sync_mode_buttons()

    def destroy(self) -> None:
        self._close_popup()
        if self._overflow_layout_after_id is not None:
            try:
                self.after_cancel(self._overflow_layout_after_id)
            except tk.TclError:
                pass
            self._overflow_layout_after_id = None
        try:
            self.canvas.mpl_disconnect(self._coordinate_connection)
        except Exception:  # noqa: BLE001, S110
            pass
        super().destroy()

    def _icon_button(
        self, filename: str, command: Callable[[], None], tooltip: str
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self, file=str(resource_path(f"assets/{filename}"))
            )
            self._custom_images.append(image)
            button = tk.Button(
                self,
                image=image,
                command=command,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                padx=3,
                pady=2,
                cursor="hand2",
                takefocus=False,
            )
        except tk.TclError:
            button = tk.Button(
                self,
                text=tooltip,
                command=command,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                foreground=PALETTE["text"],
                font=("Segoe UI", 7),
                padx=4,
                pady=2,
                cursor="hand2",
                takefocus=False,
            )
        self._tooltips.append(ToolTip(button, tooltip))
        return button

    def _overflow_icon_button(
        self,
        command: Callable[[], None],
        tooltip: str,
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self,
                file=str(resource_path("assets/toolbar_overflow_vertical.png")),
            )
            self._custom_images.append(image)
            button = tk.Button(
                self,
                image=image,
                command=command,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                padx=0,
                pady=0,
                cursor="hand2",
                takefocus=False,
            )
        except tk.TclError:
            button = tk.Button(
                self,
                text="▾",
                command=command,
                width=1,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                font=("Segoe UI", 6),
                padx=0,
                pady=0,
                cursor="hand2",
                takefocus=False,
            )
        self._tooltips.append(ToolTip(button, tooltip))
        return button

    def _button_anchor(self, key: str) -> tk.Widget:
        button = self._buttons[key]
        if button.winfo_ismapped():
            return button
        if self._overflow_button is not None:
            return self._overflow_button
        return button

    def _schedule_overflow_layout(self, _event=None) -> None:
        if not self._responsive_overflow:
            return
        if self._overflow_layout_after_id is not None:
            try:
                self.after_cancel(self._overflow_layout_after_id)
            except tk.TclError:
                pass
        self._overflow_layout_after_id = self.after(
            _LAYOUT_DEBOUNCE_MS,
            self._layout_responsive_actions
        )

    def _action_width(self, item: dict[str, object]) -> int:
        widget = item["widget"]
        assert isinstance(widget, tk.Widget)
        return max(26, widget.winfo_reqwidth() + 4)

    def _layout_responsive_actions(self, available_width: int | None = None) -> None:
        self._overflow_layout_after_id = None
        if not self._responsive_overflow or not self.winfo_exists():
            return
        try:
            # Re-packing the actions fires <Configure> again. Skip the costly
            # update_idletasks() flush when the toolbar size has not changed,
            # which otherwise cascades into hundreds of redraws at start-up.
            layout_key = (
                int(available_width or self.winfo_width()),
                sum(len(group) for group in self._action_groups),
            )
            if layout_key[0] <= 1:
                # Not sized yet (e.g. on a hidden tab). The <Configure> binding
                # re-runs this layout once the toolbar gets a real size.
                return
            if layout_key == getattr(self, "_responsive_layout_key", None):
                return
            self.update_idletasks()
            toolbar_width = int(available_width or self.winfo_width())
            if toolbar_width <= 1:
                self.after(20, self._layout_responsive_actions)
                return
            self._responsive_layout_key = (toolbar_width, layout_key[1])

            for group in self._action_groups:
                for item in group:
                    widget = item["widget"]
                    assert isinstance(widget, tk.Widget)
                    widget.pack_forget()
            for separator in self._action_separators:
                separator.pack_forget()
            assert self._overflow_button is not None
            self._overflow_button.pack_forget()

            leading_width = 0
            if self._leading_frame is not None:
                measured = self._leading_frame.winfo_width()
                leading_width += max(measured, self._leading_frame.winfo_reqwidth()) + 5
            if self._leading_separator is not None:
                leading_width += self._leading_separator.winfo_reqwidth() + 5

            # Toolbar commands take priority. Live coordinates are overlaid temporarily
            # on the far-right controls and therefore reserve no permanent width.
            usable = max(40, toolbar_width - leading_width - 5)
            all_items = [item for group in self._action_groups for item in group]
            separator_width = 12 * max(0, len(self._action_groups) - 1)
            all_width = (
                sum(self._action_width(item) for item in all_items) + separator_width
            )
            hidden_keys: set[str] = set()
            if all_width > usable:
                usable = max(
                    40, usable - max(12, self._overflow_button.winfo_reqwidth() + 2)
                )
                current_width = all_width
                for item in reversed(all_items):
                    if current_width <= usable:
                        break
                    key = str(item["key"])
                    hidden_keys.add(key)
                    current_width -= self._action_width(item)

            visible_groups = [
                [item for item in group if str(item["key"]) not in hidden_keys]
                for group in self._action_groups
            ]
            nonempty_group_indices = [
                index for index, group in enumerate(visible_groups) if group
            ]
            for visible_position, group_index in enumerate(nonempty_group_indices):
                if visible_position > 0:
                    separator_index = group_index - 1
                    if 0 <= separator_index < len(self._action_separators):
                        self._action_separators[separator_index].pack(
                            side="left", fill="y", padx=4, pady=4
                        )
                for item in visible_groups[group_index]:
                    widget = item["widget"]
                    assert isinstance(widget, tk.Widget)
                    widget.pack(side="left", padx=1)

            self._hidden_action_keys = [
                str(item["key"])
                for item in all_items
                if str(item["key"]) in hidden_keys
            ]
            self._rebuild_overflow_menu()
            if self._hidden_action_keys:
                self._overflow_button.pack(side="left", padx=(1, 0), pady=1)
        except tk.TclError:
            return

    def _rebuild_overflow_menu(self) -> None:
        if self._overflow_menu is None:
            return
        self._overflow_menu.delete(0, "end")
        hidden = set(self._hidden_action_keys)
        previous_group_had_item = False
        for group in self._action_groups:
            hidden_items = [item for item in group if str(item["key"]) in hidden]
            if not hidden_items:
                continue
            if previous_group_had_item:
                self._overflow_menu.add_separator()
            for item in hidden_items:
                filename = str(item.get("filename", ""))
                image = self._overflow_menu_images.get(filename)
                if image is None and filename:
                    try:
                        image = tk.PhotoImage(
                            master=self,
                            file=str(resource_path(f"assets/{filename}")),
                        )
                        self._overflow_menu_images[filename] = image
                        self._custom_images.append(image)
                    except tk.TclError:
                        image = None
                self._overflow_menu.add_command(
                    label=str(item["tooltip"]),
                    image=image,
                    compound="left",
                    command=item["command"],
                )
            previous_group_had_item = True

    def _show_overflow_menu(self) -> None:
        if (
            not self._hidden_action_keys
            or self._overflow_button is None
            or self._overflow_menu is None
        ):
            return
        try:
            x = self._overflow_button.winfo_rootx()
            y = (
                self._overflow_button.winfo_rooty()
                + self._overflow_button.winfo_height()
            )
            self._overflow_menu.tk_popup(x, y)
        finally:
            self._overflow_menu.grab_release()

    def _close_popup(self) -> None:
        if self._popup is not None:
            try:
                self._popup.destroy()
            except tk.TclError:
                pass
            self._popup = None
        self._popup_owner = None
        self._popup_anchor = None
        if self._outside_bind_id is not None:
            try:
                self.winfo_toplevel().unbind("<Button-1>", self._outside_bind_id)
            except tk.TclError:
                pass
            self._outside_bind_id = None

    @staticmethod
    def _is_descendant(widget: tk.Misc, ancestor: tk.Misc) -> bool:
        current: tk.Misc | None = widget
        while current is not None:
            if current is ancestor:
                return True
            try:
                parent_name = current.winfo_parent()
                current = current._nametowidget(parent_name) if parent_name else None
            except (KeyError, tk.TclError):
                current = None
        return False

    def _outside_click(self, event: tk.Event) -> None:
        if self._popup is None:
            return
        owner_button = self._buttons.get(self._popup_owner or "")
        widget = event.widget
        if owner_button is not None and self._is_descendant(widget, owner_button):
            return
        if self._is_descendant(widget, self._popup):
            return
        self._close_popup()

    def _bind_outside_click(self) -> None:
        if self._popup is None or self._outside_bind_id is not None:
            return
        self._outside_bind_id = self.winfo_toplevel().bind(
            "<Button-1>", self._outside_click, add="+"
        )

    def _position_popup(self) -> None:
        popup = self._popup
        button = self._popup_anchor
        if popup is None or button is None:
            return
        try:
            root = self.winfo_toplevel()
            root.update_idletasks()
            popup.update_idletasks()
            root_x = root.winfo_rootx()
            root_y = root.winfo_rooty()
            x = button.winfo_rootx() - root_x
            y = button.winfo_rooty() - root_y + button.winfo_height() + 2
            popup_width = popup.winfo_reqwidth()
            popup_height = popup.winfo_reqheight()
            root_width = max(1, root.winfo_width())
            root_height = max(1, root.winfo_height())
            x = max(3, min(x, max(3, root_width - popup_width - 4)))
            y = max(3, min(y, max(3, root_height - popup_height - 4)))
            popup.place(x=x, y=y)
            popup.lift()
        except tk.TclError:
            self._close_popup()

    def _create_popup(self, button: tk.Widget, owner: str) -> ttk.Frame:
        self._close_popup()
        root = self.winfo_toplevel()
        popup = tk.Frame(
            root, background=PALETTE["border"], padx=1, pady=1, takefocus=False
        )
        outer = tk.Frame(popup, background=PALETTE["border"], padx=1, pady=1)
        outer.pack(fill="both", expand=True)
        frame = ttk.Frame(outer, style="Panel.TFrame", padding=(9, 7))
        frame.pack(fill="both", expand=True)
        self._popup = popup
        self._popup_owner = owner
        self._popup_anchor = button
        popup.bind("<Escape>", lambda _event: self._close_popup())
        self._bind_outside_click()
        self.after_idle(self._position_popup)
        return frame

    def _notify_options_changed(self) -> None:
        if self._options_change_callback is not None:
            self._options_change_callback()

    def _show_fit_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "fit_options":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("fit_options"), "fit_options")
        for key, text in self._fit_popup_items:
            BlackCheckbutton(
                frame,
                text=text,
                variable=self.fit_vars[key],
                command=self._notify_options_changed,
            ).pack(anchor="w", pady=1)

    def _show_range_label_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "range_labels":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("range_labels"), "range_labels")
        for key, text in self._range_label_popup_items:
            BlackCheckbutton(
                frame,
                text=text,
                variable=self.range_label_vars[key],
                command=self._notify_options_changed,
            ).pack(anchor="w", pady=1)
        ttk.Separator(frame, orient="horizontal").pack(fill="x", pady=(5, 4))
        transparency_row = ttk.Frame(frame, style="Panel.TFrame")
        transparency_row.pack(fill="x")
        ttk.Label(transparency_row, text="Transparency %").pack(side="left")
        transparency = ttk.Spinbox(
            transparency_row,
            textvariable=self.graph_options["range_transparency"],
            from_=0,
            to=100,
            increment=5,
            width=7,
            justify="center",
            state="normal",
            command=self._notify_options_changed,
        )
        transparency.pack(side="right", padx=(8, 0))
        self._entry_apply(transparency)

    def _show_legend_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "legend":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("legend"), "legend")
        BlackCheckbutton(
            frame,
            text="Legend on",
            variable=self.legend_on,
            command=self._notify_options_changed,
        ).pack(anchor="w", pady=(0, 3))
        BlackCheckbutton(
            frame,
            text="Show outline",
            variable=self.graph_options["legend_frame"],
            command=self._notify_options_changed,
        ).pack(anchor="w", pady=(0, 5))
        ttk.Label(frame, text="Location", style="Quiet.TLabel").pack(anchor="w")
        combo = _configure_full_dropdown(
            ttk.Combobox(
                frame,
                textvariable=self.legend_location,
                values=(
                    "Auto",
                    "Left top",
                    "Right top",
                    "Left bottom",
                    "Right bottom",
                    "Centre",
                ),
                state="readonly",
                width=16,
                takefocus=False,
            )
        )
        combo.pack(fill="x", pady=(2, 5))
        combo.bind(
            "<<ComboboxSelected>>", lambda _event: self._notify_options_changed()
        )
        row = ttk.Frame(frame, style="Panel.TFrame")
        row.pack(fill="x")
        ttk.Label(row, text="Area transparency %").pack(side="left")
        control = ttk.Spinbox(
            row,
            textvariable=self.graph_options["legend_transparency"],
            from_=0,
            to=100,
            increment=5,
            width=7,
            justify="center",
            command=self._notify_options_changed,
        )
        control.pack(side="right", padx=(8, 0))
        self._entry_apply(control)

    def _show_logo_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "logo":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("logo"), "logo")
        BlackCheckbutton(
            frame,
            text="Show MATSAS logo",
            variable=self.graph_options["logo_on"],
            command=self._notify_options_changed,
        ).pack(anchor="w", pady=(0, 5))
        ttk.Label(frame, text="Location", style="Quiet.TLabel").pack(anchor="w")
        location = _configure_full_dropdown(
            ttk.Combobox(
                frame,
                textvariable=self.graph_options["logo_location"],
                values=(
                    "Auto",
                    "Left top",
                    "Right top",
                    "Left bottom",
                    "Right bottom",
                    "Centre",
                ),
                state="readonly",
                width=16,
                takefocus=False,
            )
        )
        location.pack(fill="x", pady=(2, 5))
        location.bind(
            "<<ComboboxSelected>>", lambda _event: self._notify_options_changed()
        )
        for label, key, low, high, step in (
            ("Transparency %", "logo_transparency", 0, 100, 5),
            ("Size %", "logo_size", 40, 200, 10),
        ):
            row = ttk.Frame(frame, style="Panel.TFrame")
            row.pack(fill="x", pady=1)
            ttk.Label(row, text=label).pack(side="left")
            control = ttk.Spinbox(
                row,
                textvariable=self.graph_options[key],
                from_=low,
                to=high,
                increment=step,
                width=7,
                justify="center",
                command=self._notify_options_changed,
            )
            control.pack(side="right", padx=(8, 0))
            self._entry_apply(control)

    def _entry_apply(self, widget: tk.Widget) -> None:
        widget.bind("<Return>", lambda _event: self._notify_options_changed())
        widget.bind("<FocusOut>", lambda _event: self._notify_options_changed())

    def _clear_axis_limits(self, prefix: str | None = None) -> None:
        prefixes = (prefix,) if prefix in {"x", "y"} else ("x", "y")
        for name in prefixes:
            self.graph_options[f"{name}_min"].set("")
            self.graph_options[f"{name}_max"].set("")
        self._notify_options_changed()

    def _show_axis_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "axes":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("axes"), "axes")
        notebook = ttk.Notebook(frame, style="Inspector.TNotebook", takefocus=False)
        notebook.pack(fill="both", expand=True)
        for prefix, tab_text in (("x", "X axis"), ("y", "Y axis")):
            tab = ttk.Frame(notebook, style="Panel.TFrame", padding=(8, 6))
            notebook.add(tab, text=tab_text)
            rows = (
                ("Title", f"{prefix}_label", "entry"),
                ("Scale", f"{prefix}_scale", "scale"),
                ("Minimum", f"{prefix}_min", "entry"),
                ("Maximum", f"{prefix}_max", "entry"),
                ("Number format", f"{prefix}_number_format", "format"),
                ("Precision", f"{prefix}_number_precision", "precision"),
            )
            for row_index, (label, key, kind) in enumerate(rows):
                ttk.Label(tab, text=label, style="Quiet.TLabel").grid(
                    row=row_index, column=0, sticky="w", pady=2
                )
                if kind == "scale":
                    widget = _configure_full_dropdown(
                        ttk.Combobox(
                            tab,
                            textvariable=self.graph_options[key],
                            values=("Log", "Linear"),
                            state="readonly",
                            width=15,
                        )
                    )
                    widget.bind(
                        "<<ComboboxSelected>>",
                        lambda _event: self._notify_options_changed(),
                    )
                elif kind == "format":
                    widget = _configure_full_dropdown(
                        ttk.Combobox(
                            tab,
                            textvariable=self.graph_options[key],
                            values=("General", "Scientific", "Fixed", "Engineering"),
                            state="readonly",
                            width=15,
                        )
                    )
                    widget.bind(
                        "<<ComboboxSelected>>",
                        lambda _event: self._notify_options_changed(),
                    )
                elif kind == "precision":
                    widget = ttk.Spinbox(
                        tab,
                        textvariable=self.graph_options[key],
                        from_=0,
                        to=12,
                        increment=1,
                        width=8,
                        command=self._notify_options_changed,
                    )
                    self._entry_apply(widget)
                else:
                    widget = ttk.Entry(
                        tab, textvariable=self.graph_options[key], width=20
                    )
                    self._entry_apply(widget)
                widget.grid(row=row_index, column=1, sticky="ew", padx=(8, 0), pady=2)
            ttk.Button(
                tab,
                text="Automatic limits",
                command=lambda name=prefix: self._clear_axis_limits(name),
                style="Small.TButton",
                takefocus=False,
            ).grid(row=len(rows), column=0, columnspan=2, sticky="e", pady=(6, 0))
            tab.grid_columnconfigure(1, weight=1)

    def _show_titles_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "titles":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("titles"), "titles")
        for row, (label, key) in enumerate(self._title_rows):
            ttk.Label(frame, text=label, style="Quiet.TLabel").grid(
                row=row, column=0, sticky="w", pady=2
            )
            entry = ttk.Entry(frame, textvariable=self.graph_options[key], width=24)
            entry.grid(row=row, column=1, sticky="ew", padx=(7, 0), pady=2)
            self._entry_apply(entry)

    def _font_values(self) -> tuple[str, ...]:
        try:
            installed = set(tkfont.families(self.winfo_toplevel()))
        except tk.TclError:
            installed = set()
        values: list[str] = list(COMMON_FONTS)
        values.extend(sorted(font for font in installed if font not in values))
        return tuple(values)

    def _style_combo(
        self,
        parent: tk.Misc,
        row: int,
        label: str,
        variable: tk.Variable,
        values: Iterable[str],
        *,
        width: int = 19,
    ) -> ttk.Combobox:
        ttk.Label(parent, text=label, style="Quiet.TLabel").grid(
            row=row, column=0, sticky="w", pady=2
        )
        widget = _configure_full_dropdown(
            ttk.Combobox(
                parent,
                textvariable=variable,
                values=tuple(values),
                state="readonly",
                width=width,
            )
        )
        widget.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=2)
        widget.bind(
            "<<ComboboxSelected>>", lambda _event: self._notify_options_changed()
        )
        return widget

    def _style_entry(
        self,
        parent: tk.Misc,
        row: int,
        label: str,
        variable: tk.Variable,
        *,
        width: int = 12,
    ) -> ttk.Entry:
        ttk.Label(parent, text=label, style="Quiet.TLabel").grid(
            row=row, column=0, sticky="w", pady=2
        )
        widget = ttk.Entry(parent, textvariable=variable, width=width)
        widget.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=2)
        self._entry_apply(widget)
        return widget

    def _style_colour(
        self,
        parent: tk.Misc,
        row: int,
        label: str | None,
        variable: tk.StringVar,
        *,
        label_column: int = 0,
        button_column: int = 1,
    ) -> tk.Button:
        if label:
            ttk.Label(parent, text=label, style="Quiet.TLabel").grid(
                row=row, column=label_column, sticky="w", pady=2
            )

        def choose() -> None:
            title_label = label or "colour"
            colour = colorchooser.askcolor(
                color=variable.get(),
                parent=self.winfo_toplevel(),
                title=f"Choose {title_label.lower()}",
            )[1]
            if colour:
                variable.set(colour.upper())
                button.configure(
                    background=colour,
                    activebackground=colour,
                    foreground=_contrast_text_colour(colour),
                )
                self._notify_options_changed()

        colour = variable.get() or "#FFFFFF"
        button = tk.Button(
            parent,
            textvariable=variable,
            command=choose,
            width=12,
            relief="solid",
            borderwidth=1,
            highlightthickness=0,
            background=colour,
            activebackground=colour,
            foreground=_contrast_text_colour(colour),
            cursor="hand2",
            takefocus=False,
            font=("Consolas", 7),
            padx=3,
            pady=1,
        )
        button.grid(row=row, column=button_column, sticky="ew", padx=(8, 0), pady=2)
        return button

    def _show_style_popup(self) -> None:
        if self._popup is not None and self._popup_owner == "style":
            self._close_popup()
            return
        frame = self._create_popup(self._button_anchor("style"), "style")
        notebook = ttk.Notebook(frame, style="Inspector.TNotebook", takefocus=False)
        notebook.pack(fill="both", expand=True)

        text_tab = ttk.Frame(notebook, style="Panel.TFrame", padding=(8, 6))
        data_tab = ttk.Frame(notebook, style="Panel.TFrame", padding=(8, 6))
        grid_tab = ttk.Frame(notebook, style="Panel.TFrame", padding=(8, 6))
        legend_tab = ttk.Frame(notebook, style="Panel.TFrame", padding=(8, 6))
        notebook.add(text_tab, text="Text")
        notebook.add(data_tab, text="Data & fits")
        notebook.add(grid_tab, text="Grid & canvas")
        notebook.add(legend_tab, text="Legend & labels")

        fonts = self._font_values()
        text_rows = (
            ("Axis font", "font_family", "font_size", "font_color"),
            ("Tick font", "tick_font_family", "tick_font_size", "tick_font_color"),
            ("Title font", "title_font_family", "title_size", "title_font_color"),
            (
                "Legend font",
                "legend_font_family",
                "legend_font_size",
                "legend_font_color",
            ),
            (
                "Fit-label font",
                "label_font_family",
                "label_font_size",
                "label_font_color",
            ),
        )
        ttk.Label(text_tab, text="Element", style="Quiet.TLabel").grid(
            row=0, column=0, sticky="w"
        )
        ttk.Label(text_tab, text="Typeface", style="Quiet.TLabel").grid(
            row=0, column=1, sticky="w", padx=(7, 0)
        )
        ttk.Label(text_tab, text="Size", style="Quiet.TLabel").grid(
            row=0, column=2, sticky="w", padx=(7, 0)
        )
        ttk.Label(text_tab, text="Colour", style="Quiet.TLabel").grid(
            row=0, column=3, sticky="w", padx=(7, 0)
        )
        for row, (label, family_key, size_key, colour_key) in enumerate(
            text_rows, start=1
        ):
            ttk.Label(text_tab, text=label).grid(row=row, column=0, sticky="w", pady=2)
            family = _configure_full_dropdown(
                ttk.Combobox(
                    text_tab,
                    textvariable=self.graph_options[family_key],
                    values=fonts,
                    state="readonly",
                    width=22,
                )
            )
            family.grid(row=row, column=1, sticky="ew", padx=(7, 0), pady=2)
            family.bind(
                "<<ComboboxSelected>>", lambda _event: self._notify_options_changed()
            )
            size = ttk.Entry(
                text_tab, textvariable=self.graph_options[size_key], width=7
            )
            size.grid(row=row, column=2, sticky="ew", padx=(7, 0), pady=2)
            self._entry_apply(size)
            self._style_colour(
                text_tab,
                row,
                None,
                self.graph_options[colour_key],
                button_column=3,
            ).grid_configure(padx=(7, 0))
        text_tab.grid_columnconfigure(1, weight=1)

        data_left = ttk.Frame(data_tab, style="Panel.TFrame")
        data_right = ttk.Frame(data_tab, style="Panel.TFrame")
        data_left.pack(side="left", fill="both", expand=True, padx=(0, 8))
        data_right.pack(side="left", fill="both", expand=True)

        self._style_combo(
            data_left,
            0,
            "Palette",
            self.graph_options["palette"],
            (
                "Automatic",
                "Tableau",
                "Colorblind",
                "Monochrome",
                "Viridis",
                "Plasma",
                "Cividis",
                "Magma",
                "Inferno",
            ),
        )
        self._style_combo(
            data_left,
            1,
            "Data line style",
            self.graph_options["line_style"],
            LINE_STYLE_MAP,
        )
        self._style_entry(
            data_left, 2, "Data line width", self.graph_options["line_width"]
        )
        self._style_entry(
            data_left, 3, "Data opacity %", self.graph_options["line_alpha"]
        )
        self._style_combo(
            data_left,
            4,
            "Line colour",
            self.graph_options["line_color_mode"],
            ("Series", "Custom"),
        )
        self._style_colour(
            data_left, 5, "Custom line colour", self.graph_options["line_color"]
        )
        self._style_combo(
            data_left,
            6,
            "Marker type",
            self.graph_options["marker_style"],
            MARKER_STYLE_MAP,
        )
        self._style_entry(
            data_left, 7, "Marker size", self.graph_options["marker_size"]
        )
        self._style_combo(
            data_left,
            8,
            "Marker colour",
            self.graph_options["marker_color_mode"],
            ("Series", "Custom"),
        )
        self._style_colour(
            data_left, 9, "Custom marker colour", self.graph_options["marker_color"]
        )
        self._style_colour(
            data_left, 10, "Marker edge colour", self.graph_options["marker_edge_color"]
        )
        self._style_entry(
            data_left, 11, "Marker edge width", self.graph_options["marker_edge_width"]
        )
        data_left.grid_columnconfigure(1, weight=1)

        self._style_entry(
            data_right, 0, "Fit line width", self.graph_options["fit_line_width"]
        )
        self._style_entry(
            data_right, 1, "Fit opacity %", self.graph_options["fit_alpha"]
        )
        self._style_combo(
            data_right,
            2,
            "Fit colour",
            self.graph_options["fit_color_mode"],
            ("Series", "Custom"),
        )
        self._style_colour(
            data_right, 3, "Custom fit colour", self.graph_options["fit_color"]
        )
        self._style_combo(
            data_right,
            4,
            "Guinier style",
            self.graph_options["guinier_style"],
            LINE_STYLE_MAP,
        )
        self._style_combo(
            data_right,
            5,
            "Fractal style",
            self.graph_options["fractal_style"],
            LINE_STYLE_MAP,
        )
        self._style_combo(
            data_right,
            6,
            "Porod style",
            self.graph_options["porod_style"],
            LINE_STYLE_MAP,
        )
        data_right.grid_columnconfigure(1, weight=1)

        BlackCheckbutton(
            grid_tab,
            text="Major grid",
            variable=self.graph_options["grid_major"],
            command=self._notify_options_changed,
        ).grid(row=0, column=0, columnspan=2, sticky="w")
        BlackCheckbutton(
            grid_tab,
            text="Minor grid",
            variable=self.graph_options["grid_minor"],
            command=self._notify_options_changed,
        ).grid(row=1, column=0, columnspan=2, sticky="w")
        self._style_colour(
            grid_tab, 2, "Major grid colour", self.graph_options["major_grid_color"]
        )
        self._style_combo(
            grid_tab,
            3,
            "Major grid style",
            self.graph_options["major_grid_style"],
            LINE_STYLE_MAP,
        )
        self._style_entry(
            grid_tab, 4, "Major grid width", self.graph_options["major_grid_width"]
        )
        self._style_colour(
            grid_tab, 5, "Minor grid colour", self.graph_options["minor_grid_color"]
        )
        self._style_combo(
            grid_tab,
            6,
            "Minor grid style",
            self.graph_options["minor_grid_style"],
            LINE_STYLE_MAP,
        )
        self._style_entry(
            grid_tab, 7, "Minor grid width", self.graph_options["minor_grid_width"]
        )
        self._style_colour(
            grid_tab, 8, "Axis-border colour", self.graph_options["spine_color"]
        )
        self._style_entry(
            grid_tab, 9, "Axis-border width", self.graph_options["spine_width"]
        )
        self._style_colour(
            grid_tab, 10, "Axes background", self.graph_options["axes_background"]
        )
        self._style_colour(
            grid_tab, 11, "Figure background", self.graph_options["figure_background"]
        )
        grid_tab.grid_columnconfigure(1, weight=1)

        BlackCheckbutton(
            legend_tab,
            text="Legend outline",
            variable=self.graph_options["legend_frame"],
            command=self._notify_options_changed,
        ).grid(row=0, column=0, columnspan=2, sticky="w")
        self._style_entry(
            legend_tab,
            1,
            "Legend-area transparency %",
            self.graph_options["legend_transparency"],
        )
        self._style_colour(
            legend_tab, 2, "Legend-face colour", self.graph_options["legend_face_color"]
        )
        self._style_colour(
            legend_tab, 3, "Legend-edge colour", self.graph_options["legend_edge_color"]
        )
        self._style_combo(
            legend_tab,
            4,
            "Legend columns",
            self.graph_options["legend_columns"],
            ("Auto", "1", "2", "3", "4"),
        )
        ttk.Separator(legend_tab, orient="horizontal").grid(
            row=5, column=0, columnspan=2, sticky="ew", pady=5
        )
        self._style_colour(
            legend_tab, 6, "Label-box face", self.graph_options["label_box_face_color"]
        )
        self._style_colour(
            legend_tab, 7, "Label-box edge", self.graph_options["label_box_edge_color"]
        )
        self._style_entry(
            legend_tab,
            8,
            "Label-box edge width",
            self.graph_options["label_box_edge_width"],
        )
        self._style_entry(
            legend_tab,
            9,
            "Range transparency %",
            self.graph_options["range_transparency"],
        )
        legend_tab.grid_columnconfigure(1, weight=1)

        self.after_idle(self._position_popup)

    def set_message(self, message: str) -> None:
        """Reserve the toolbar status area for live plot coordinates only."""
        text = str(message or "")
        if self._coordinate_overlay:
            return
        if text and not ("x=" in text and "y=" in text):
            text = ""
        super().set_message(text)

    def _show_live_coordinates(self, event) -> None:
        if event.inaxes is None or event.xdata is None or event.ydata is None:
            if self._coordinate_overlay:
                self.message.set("")
                self._message_label.place_forget()
            else:
                self.set_message("")
            return
        try:
            x_text = f"{float(event.xdata):.8g}"
            y_text = f"{float(event.ydata):.8g}"
        except (TypeError, ValueError, OverflowError):
            if self._coordinate_overlay:
                self.message.set("")
                self._message_label.place_forget()
            else:
                self.set_message("")
            return
        if self._coordinate_overlay:
            self.message.set(f"x={x_text}\ny={y_text}")
            self._message_label.update_idletasks()
            width = max(54, self._message_label.winfo_reqwidth())
            height = max(24, self._message_label.winfo_reqheight())
            self._message_label.place(
                relx=1.0,
                x=-1,
                y=1,
                anchor="ne",
                width=width,
                height=height,
            )
            self._message_label.lift()
        else:
            self.set_message(f"x={x_text}  y={y_text}")

    def _toggle_hand_pan(self) -> None:
        self.pan()
        self._sync_mode_buttons()

    def _toggle_rectangle_zoom(self) -> None:
        self.zoom()
        self._sync_mode_buttons()

    def _sync_mode_buttons(self) -> None:
        mode = str(getattr(self, "mode", "")).lower()
        pan_active = mode.startswith("pan")
        zoom_active = mode.startswith("zoom")
        for key, active in (("pan", pan_active), ("zoom_rect", zoom_active)):
            button = self._buttons.get(key)
            if button is not None:
                button.configure(
                    relief="sunken" if active else "flat",
                    background=PALETTE["selection"] if active else PALETTE["panel_alt"],
                )
        try:
            cursor = "fleur" if pan_active else "crosshair" if zoom_active else ""
            self.canvas.get_tk_widget().configure(cursor=cursor)
        except tk.TclError:
            pass

    def _scale_view(self, factor: float) -> None:
        self.push_current()
        for axis in self.canvas.figure.axes:
            x0, x1 = axis.get_xlim()
            y0, y1 = axis.get_ylim()
            if axis.get_xscale() == "log" and x0 > 0 and x1 > 0:
                center = math.sqrt(x0 * x1)
                ratio = math.sqrt(x1 / x0) * factor
                axis.set_xlim(center / ratio, center * ratio)
            else:
                center = 0.5 * (x0 + x1)
                half = 0.5 * (x1 - x0) * factor
                axis.set_xlim(center - half, center + half)
            if axis.get_yscale() == "log" and y0 > 0 and y1 > 0:
                center = math.sqrt(y0 * y1)
                ratio = math.sqrt(y1 / y0) * factor
                axis.set_ylim(center / ratio, center * ratio)
            else:
                center = 0.5 * (y0 + y1)
                half = 0.5 * (y1 - y0) * factor
                axis.set_ylim(center - half, center + half)
        self.push_current()
        self.canvas.draw_idle()

    def zoom_in(self) -> None:
        self._scale_view(0.72)

    def zoom_out(self) -> None:
        self._scale_view(1.38)

    def _save_data(self) -> None:
        if self._save_data_callback is not None:
            self._save_data_callback()


class GraphAnnotationRibbon:
    """Reusable Origin-style annotation ribbon for a Matplotlib canvas."""

    def __init__(
        self,
        owner: tk.Misc,
        view_name: str,
        parent: tk.Misc,
        canvas: FigureCanvasTkAgg,
        axes: Iterable[object],
        redraw_callback: Callable[[], None],
    ):
        self.owner = owner
        self.view_name = view_name
        self.parent = parent
        self.canvas = canvas
        self.axes = list(axes)
        self.redraw_callback = redraw_callback
        self.navigation_toolbar: CompactNavigationToolbar | None = None

        self.mode = tk.StringVar(master=owner, value="select")
        self.color = tk.StringVar(master=owner, value="#273746")
        self.fill_color = tk.StringVar(master=owner, value="#DCEAF6")
        self.font_color = tk.StringVar(master=owner, value="#273746")
        self.text_background = tk.StringVar(master=owner, value="none")
        self.line_width = tk.StringVar(master=owner, value="1.2")
        self.line_style = tk.StringVar(master=owner, value="-")
        self.arrow_style = tk.StringVar(master=owner, value="Triangle")
        self.font_size = tk.StringVar(master=owner, value="9")
        self.font_family = tk.StringVar(master=owner, value="Segoe UI")

        self.specs: list[dict[str, object]] = []
        self.artists: list[object] = []
        self.buttons: dict[str, tk.Button] = {}
        self.selected_index: int | None = None
        self.drag_start: tuple[int, tuple[float, float]] | None = None
        self.move_start: tuple[float, float] | None = None
        self.move_snapshot: dict[str, object] | None = None
        self.preview = None
        self.inline_entry: tk.Entry | None = None
        self.inline_point: tuple[int, tuple[float, float]] | None = None
        self.inline_equation = False
        self.pending_template = ""
        self.images: list[tk.PhotoImage] = []
        self.menu_images: dict[str, tk.PhotoImage] = {}
        self.palette: tk.Toplevel | None = None
        self.palette_owner: tk.Widget | None = None
        self.palette_bind_id: str | None = None
        self.entries: list[dict[str, object]] = []
        self.overflow_menu: tk.Menu | None = None
        self.overflow_button: tk.Button | None = None
        self.layout_after_id: str | None = None
        self.connections: list[int] = []
        self._context_axis_index = 0
        self._context_point: tuple[float, float] | None = None

        self._build()
        self._connect_events()
        canvas_widget = self.canvas.get_tk_widget()
        canvas_widget.bind("<Control-c>", lambda _event: self.copy(), add="+")
        canvas_widget.bind("<Control-x>", lambda _event: self.cut_selected(), add="+")
        canvas_widget.bind("<Control-v>", lambda _event: self.paste(), add="+")
        canvas_widget.bind("<Delete>", lambda _event: self.delete_selected(), add="+")

    def set_navigation_toolbar(self, toolbar: CompactNavigationToolbar) -> None:
        self.navigation_toolbar = toolbar

    def _button(
        self, filename: str, command: Callable[[], None], tooltip: str
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self.owner,
                file=str(resource_path(f"assets/{filename}")),
            )
            self.images.append(image)
            button = tk.Button(
                self.parent,
                image=image,
                command=command,
                width=20,
                height=20,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=0,
                pady=0,
            )
        except tk.TclError:
            button = tk.Button(
                self.parent,
                text=tooltip[:1],
                command=command,
                width=2,
                height=1,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                takefocus=False,
                padx=0,
                pady=0,
            )
        ToolTip(button, tooltip)
        return button

    def _menu_image(self, filename: str) -> tk.PhotoImage | None:
        if not filename:
            return None
        if filename in self.menu_images:
            return self.menu_images[filename]
        try:
            image = tk.PhotoImage(
                master=self.owner,
                file=str(resource_path(f"assets/{filename}")),
            )
        except tk.TclError:
            return None
        self.menu_images[filename] = image
        self.images.append(image)
        return image

    def _separator(self) -> None:
        separator = tk.Frame(
            self.parent,
            background=PALETTE["border_soft"],
            height=1,
            borderwidth=0,
        )
        separator.pack(side="top", fill="x", padx=5, pady=2)
        self.entries.append({"kind": "separator", "widget": separator})

    def _register(
        self,
        button: tk.Button,
        filename: str,
        label: str,
        command: Callable[[], None],
        overflow_command: Callable[[], None] | None = None,
    ) -> None:
        self.entries.append(
            {
                "kind": "button",
                "widget": button,
                "filename": filename,
                "label": label,
                "command": overflow_command or command,
            }
        )
        button.pack(side="top", padx=3, pady=1)

    def _add_mode(self, mode: str, filename: str, label: str) -> tk.Button:
        command = lambda selected=mode: self.set_mode(selected)
        button = self._button(filename, command, label)
        self._register(button, filename, label, command)
        self.buttons[mode] = button
        return button

    def _build(self) -> None:
        self.parent.configure(width=32, background=PALETTE["panel_alt"])
        self.parent.pack_propagate(False)
        grip = tk.Frame(self.parent, background=PALETTE["panel_alt"], height=7)
        grip.pack(side="top", fill="x")
        grip.pack_propagate(False)
        tk.Frame(
            grip,
            background="#AEB8C1",
            width=14,
            height=3,
            borderwidth=0,
        ).place(relx=0.5, rely=0.5, anchor="center")
        self.grip = grip

        self._add_mode("select", "origin_select.png", "Select annotation")
        self._add_mode("move", "origin_move.png", "Move selected annotation")
        self._add_mode("text", "origin_text.png", "Insert text directly on graph")

        equation_button = self._button(
            "origin_equation_group.png", lambda: None, "Insert equation"
        )
        equation_command = lambda b=equation_button: self._show_equation_menu(b)
        equation_button.configure(command=equation_command)
        self._register(
            equation_button,
            "origin_equation_group.png",
            "Insert equation",
            equation_command,
            lambda: self._show_equation_menu(self.overflow_button),
        )
        self.buttons["equation"] = equation_button

        self._separator()
        for key, filename, label, items in (
            ("line_group", "origin_line_group.png", "Line tools", RESULT_LINE_TOOLS),
            (
                "arrow_group",
                "origin_arrow_group.png",
                "Arrow tools",
                RESULT_ARROW_TOOLS,
            ),
            (
                "filled_shape_group",
                "origin_filled_shape_group.png",
                "Filled shape tools",
                RESULT_FILLED_SHAPE_TOOLS,
            ),
            (
                "shape_group",
                "origin_shape_group.png",
                "Shape tools",
                RESULT_SHAPE_TOOLS,
            ),
            (
                "reference_group",
                "origin_reference_group.png",
                "Reference lines",
                RESULT_REFERENCE_TOOLS,
            ),
        ):
            button = self._button(filename, lambda: None, label)
            command = lambda b=button, choices=items: self._show_mode_palette(
                b, choices
            )
            button.configure(command=command)
            self._register(
                button,
                filename,
                label,
                command,
                lambda choices=items: self._show_mode_palette(
                    self.overflow_button, choices
                ),
            )
            self.buttons[key] = button

        self._separator()
        controls = (
            ("origin_font_family.png", self._show_font_family_menu, "Font family"),
            ("origin_font_size.png", self._show_font_size_menu, "Font size"),
            ("origin_font_color.png", self._choose_font_color, "Font colour"),
            (
                "origin_text_background.png",
                self._show_text_background_menu,
                "Text shading",
            ),
            ("origin_greek.png", self._show_greek_menu, "Greek alphabet"),
            (
                "origin_superscript.png",
                lambda: self._insert_token("^{}"),
                "Insert superscript",
            ),
            (
                "origin_subscript.png",
                lambda: self._insert_token("_{}"),
                "Insert subscript",
            ),
        )
        for filename, command, label in controls:
            button = self._button(filename, command, label)
            self._register(button, filename, label, command)

        self._separator()
        shape_controls = (
            ("origin_color.png", self._choose_line_color, "Line and outline colour"),
            ("origin_fill_color.png", self._show_fill_menu, "Fill colour or no fill"),
            ("origin_line_style.png", self._show_line_style_menu, "Line style"),
            ("origin_arrow_style.png", self._show_arrow_style_menu, "Arrowhead style"),
            ("origin_width.png", self._show_line_width_menu, "Line width"),
        )
        for filename, command, label in shape_controls:
            button = self._button(filename, command, label)
            self._register(button, filename, label, command)

        self._separator()
        rotation_button = self._button(
            "origin_rotate.png", self._show_rotation_menu, "Rotate selected annotation"
        )
        self._register(
            rotation_button,
            "origin_rotate.png",
            "Rotate selected annotation",
            self._show_rotation_menu,
        )

        self._separator()
        layers = (
            ("origin_send_back.png", self.send_to_back, "Send to back"),
            ("origin_backward.png", self.send_backward, "Send backward"),
            ("origin_forward.png", self.bring_forward, "Bring forward"),
            ("origin_bring_front.png", self.bring_to_front, "Bring to front"),
        )
        for filename, command, label in layers:
            button = self._button(filename, command, label)
            self._register(button, filename, label, command)

        self._separator()
        for filename, command, label in (
            ("origin_delete.png", self.delete_selected, "Delete selected annotation"),
            ("origin_clear.png", self.clear, "Clear all annotations"),
        ):
            button = self._button(filename, command, label)
            self._register(button, filename, label, command)

        self.overflow_menu = tk.Menu(
            self.parent,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        try:
            image = tk.PhotoImage(
                master=self.owner,
                file=str(resource_path("assets/toolbar_overflow_horizontal.png")),
            )
            self.images.append(image)
            self.overflow_button = tk.Button(
                self.parent,
                image=image,
                command=self._show_overflow_menu,
                width=24,
                height=8,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=0,
                pady=0,
            )
        except tk.TclError:
            self.overflow_button = tk.Button(
                self.parent,
                text="▸",
                command=self._show_overflow_menu,
                width=3,
                height=1,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                font=("Segoe UI", 5),
                cursor="hand2",
                takefocus=False,
                padx=0,
                pady=0,
            )
        ToolTip(self.overflow_button, "More annotation tools")
        self.overflow_button.pack_forget()
        self.parent.bind("<Configure>", self._schedule_layout, add="+")
        self.layout_after_id = self.parent.after(_LAYOUT_DEBOUNCE_MS, self._layout)
        self.set_mode("select")

    def _schedule_layout(self, _event=None) -> None:
        if self.layout_after_id is not None:
            try:
                self.parent.after_cancel(self.layout_after_id)
            except tk.TclError:
                pass
        self.layout_after_id = self.parent.after(_LAYOUT_DEBOUNCE_MS, self._layout)

    def _layout(self, available_height: int | None = None) -> None:
        self.layout_after_id = None
        if not self.parent.winfo_exists() or self.overflow_button is None:
            return
        try:
            layout_key = (
                int(available_height or self.parent.winfo_height()),
                len(self.entries),
            )
            if layout_key[0] <= 1:
                # Not sized yet (e.g. on a hidden tab). The parent's <Configure>
                # binding re-runs this layout once it gets a real size.
                return
            if layout_key == getattr(self, "_layout_key", None):
                return
            self.parent.update_idletasks()
            height = int(available_height or self.parent.winfo_height())
            if height <= 1:
                self.layout_after_id = self.parent.after(20, self._layout)
                return
            self._layout_key = (height, layout_key[1])
            for entry in self.entries:
                widget = entry["widget"]
                assert isinstance(widget, tk.Widget)
                widget.pack_forget()
            self.overflow_button.pack_forget()
            available = max(20, height - max(7, self.grip.winfo_reqheight()) - 4)
            required = sum(
                max(
                    3,
                    int(entry["widget"].winfo_reqheight())
                    + (4 if entry["kind"] == "separator" else 2),
                )
                for entry in self.entries
            )
            reserve = (
                max(10, self.overflow_button.winfo_reqheight() + 3)
                if required > available
                else 0
            )
            used = 0
            visible_count = 0
            for index, entry in enumerate(self.entries):
                widget = entry["widget"]
                assert isinstance(widget, tk.Widget)
                cost = max(
                    3,
                    widget.winfo_reqheight()
                    + (4 if entry["kind"] == "separator" else 2),
                )
                if used + cost > available - reserve:
                    break
                widget.pack(
                    side="top",
                    fill="x" if entry["kind"] == "separator" else None,
                    padx=5 if entry["kind"] == "separator" else 3,
                    pady=2 if entry["kind"] == "separator" else 1,
                )
                used += cost
                visible_count = index + 1
            while (
                visible_count and self.entries[visible_count - 1]["kind"] == "separator"
            ):
                widget = self.entries[visible_count - 1]["widget"]
                assert isinstance(widget, tk.Widget)
                widget.pack_forget()
                visible_count -= 1
            hidden = [
                entry
                for entry in self.entries[visible_count:]
                if entry["kind"] == "button"
            ]
            assert self.overflow_menu is not None
            self.overflow_menu.delete(0, "end")
            for entry in hidden:
                image = self._menu_image(str(entry.get("filename", "")))
                self.overflow_menu.add_command(
                    label=str(entry["label"]),
                    image=image,
                    compound="left",
                    command=entry["command"],
                )
            if hidden:
                self.overflow_button.pack(side="bottom", fill="x", padx=2, pady=(1, 2))
        except tk.TclError:
            return

    def _show_overflow_menu(self) -> None:
        if self.overflow_menu is None or self.overflow_button is None:
            return
        if self.overflow_menu.index("end") is None:
            return
        try:
            x = self.overflow_button.winfo_rootx() + self.overflow_button.winfo_width()
            y = self.overflow_button.winfo_rooty()
            self.overflow_menu.tk_popup(x, y)
        finally:
            self.overflow_menu.grab_release()

    @staticmethod
    def _is_descendant(widget: tk.Misc, ancestor: tk.Misc) -> bool:
        current: tk.Misc | None = widget
        while current is not None:
            if current is ancestor:
                return True
            try:
                parent_name = current.winfo_parent()
                current = current._nametowidget(parent_name) if parent_name else None
            except (KeyError, tk.TclError):
                current = None
        return False

    def _close_palette(self) -> None:
        if self.palette is not None:
            try:
                self.palette.destroy()
            except tk.TclError:
                pass
        self.palette = None
        self.palette_owner = None
        if self.palette_bind_id is not None:
            try:
                self.owner.winfo_toplevel().unbind("<Button-1>", self.palette_bind_id)
            except tk.TclError:
                pass
        self.palette_bind_id = None

    def _palette_outside(self, event: tk.Event) -> None:
        if self.palette is None:
            return
        if self.palette_owner is not None and self._is_descendant(
            event.widget, self.palette_owner
        ):
            return
        if self._is_descendant(event.widget, self.palette):
            return
        self._close_palette()

    def _show_mode_palette(
        self,
        owner: tk.Widget | None,
        items: tuple[tuple[str, str, str], ...],
    ) -> None:
        if owner is None:
            return
        if self.palette is not None and self.palette_owner is owner:
            self._close_palette()
            return
        self._close_palette()
        palette = tk.Toplevel(self.owner)
        palette.wm_overrideredirect(True)
        try:
            palette.attributes("-topmost", True)
        except tk.TclError:
            pass
        frame = tk.Frame(
            palette,
            background="#FFFFFF",
            borderwidth=1,
            relief="solid",
        )
        frame.pack()
        for column, (mode, filename, label) in enumerate(items):
            image = self._menu_image(filename)
            button = tk.Button(
                frame,
                image=image,
                text="" if image is not None else label[:1],
                command=lambda selected=mode: self._choose_palette_mode(selected),
                width=22,
                height=22,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background="#FFFFFF",
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
            )
            button.grid(row=0, column=column, padx=1, pady=1)
            ToolTip(button, label)
        palette.update_idletasks()
        palette.geometry(
            f"+{owner.winfo_rootx() + owner.winfo_width() + 2}+{owner.winfo_rooty()}"
        )
        self.palette = palette
        self.palette_owner = owner
        self.palette_bind_id = self.owner.winfo_toplevel().bind(
            "<Button-1>", self._palette_outside, add="+"
        )

    def _choose_palette_mode(self, mode: str) -> None:
        self.set_mode(mode)
        self._close_palette()

    def _new_menu(self) -> tk.Menu:
        return tk.Menu(
            self.owner,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )

    def _popup_menu(self, menu: tk.Menu) -> None:
        try:
            x = self.parent.winfo_rootx() + self.parent.winfo_width()
            y = self.parent.winfo_pointery()
            menu.tk_popup(x, y)
        finally:
            menu.grab_release()

    def _show_equation_menu(self, _owner: tk.Widget | None = None) -> None:
        menu = self._new_menu()
        templates = (
            ("Fraction", r"\frac{a}{b}"),
            ("Square root", r"\sqrt{x}"),
            ("Integral", r"\int_a^b f(x)\,dx"),
            ("Summation", r"\sum_{i=1}^{n} x_i"),
            ("Product", r"\prod_{i=1}^{n} x_i"),
            ("Invariant", r"Q=2\pi^2\phi_1\phi_2(\rho_1-\rho_2)^2"),
        )
        for label, template in templates:
            menu.add_command(
                label=label,
                command=lambda value=template: self.activate_equation(value),
            )
        self._popup_menu(menu)

    def activate_equation(self, template: str) -> None:
        self.pending_template = template
        self.set_mode("equation")

    def _show_font_family_menu(self) -> None:
        menu = self._new_menu()
        for family in COMMON_FONTS[:16]:
            menu.add_radiobutton(
                label=family,
                variable=self.font_family,
                value=family,
                command=lambda value=family: self._set_style("fontfamily", value),
            )
        self._popup_menu(menu)

    def _show_font_size_menu(self) -> None:
        menu = self._new_menu()
        for value in (
            "6",
            "7",
            "8",
            "9",
            "10",
            "12",
            "14",
            "16",
            "18",
            "24",
            "32",
            "36",
        ):
            menu.add_radiobutton(
                label=value,
                variable=self.font_size,
                value=value,
                command=lambda selected=value: self._set_font_size(selected),
            )
        self._popup_menu(menu)

    def _show_text_background_menu(self) -> None:
        menu = self._new_menu()
        for label, value in (
            ("No shading", "none"),
            ("White", "#FFFFFF"),
            ("Light grey", "#F5F7F9"),
            ("Light blue", "#DCEAF6"),
            ("Light yellow", "#FFF4C2"),
        ):
            menu.add_radiobutton(
                label=label,
                variable=self.text_background,
                value=value,
                command=lambda selected=value: self._set_style(
                    "text_background", selected
                ),
            )
        self._popup_menu(menu)

    def _show_greek_menu(self) -> None:
        menu = self._new_menu()
        for label, token in (
            ("alpha  α", r"\alpha"),
            ("beta  β", r"\beta"),
            ("gamma  γ", r"\gamma"),
            ("delta  δ", r"\delta"),
            ("phi  φ", r"\phi"),
            ("rho  ρ", r"\rho"),
            ("sigma  σ", r"\sigma"),
            ("theta  θ", r"\theta"),
            ("pi  π", r"\pi"),
            ("lambda  λ", r"\lambda"),
        ):
            menu.add_command(
                label=label, command=lambda value=token: self._insert_token(value)
            )
        self._popup_menu(menu)

    def _show_fill_menu(self) -> None:
        menu = self._new_menu()
        menu.add_command(label="No fill", command=lambda: self._set_fill("none"))
        for label, value in (
            ("Light blue", "#DCEAF6"),
            ("Light grey", "#E9EDF1"),
            ("Light yellow", "#FFF4C2"),
            ("Light green", "#DDEFE2"),
        ):
            menu.add_command(
                label=label, command=lambda selected=value: self._set_fill(selected)
            )
        menu.add_separator()
        menu.add_command(label="Custom…", command=self._choose_fill_color)
        self._popup_menu(menu)

    def _show_line_style_menu(self) -> None:
        menu = self._new_menu()
        for label, value in (
            ("Solid", "-"),
            ("Dashed", "--"),
            ("Dotted", ":"),
            ("Dash-dot", "-."),
        ):
            menu.add_radiobutton(
                label=label,
                variable=self.line_style,
                value=value,
                command=lambda selected=value: self._set_style("linestyle", selected),
            )
        self._popup_menu(menu)

    def _show_arrow_style_menu(self) -> None:
        menu = self._new_menu()
        for label, _single, _double in ARROW_STYLE_OPTIONS:
            menu.add_radiobutton(
                label=label,
                variable=self.arrow_style,
                value=label,
                command=lambda selected=label: self._set_style("arrow_style", selected),
            )
        self._popup_menu(menu)

    def _show_line_width_menu(self) -> None:
        menu = self._new_menu()
        for value in ("0.5", "0.8", "1.0", "1.2", "1.5", "2.0", "3.0", "4.0", "6.0"):
            menu.add_radiobutton(
                label=value,
                variable=self.line_width,
                value=value,
                command=lambda selected=value: self._set_line_width(selected),
            )
        self._popup_menu(menu)

    def _show_rotation_menu(self) -> None:
        menu = self._new_menu()
        for label, angle in (("90°", 90.0), ("180°", 180.0), ("270°", 270.0)):
            menu.add_command(
                label=label,
                command=lambda value=angle: self._set_selected_rotation(value),
            )
        menu.add_separator()
        menu.add_command(label="Custom…", command=self._set_custom_rotation)
        self._popup_menu(menu)

    def _set_custom_rotation(self) -> None:
        spec = self._selected_spec()
        current = float(spec.get("rotation", 0.0)) if spec is not None else 0.0
        value = simpledialog.askfloat(
            "Rotate annotation",
            "Rotation angle (degrees):",
            initialvalue=current,
            minvalue=-360.0,
            maxvalue=360.0,
            parent=self.owner,
        )
        if value is not None:
            self._set_selected_rotation(float(value))

    def _set_selected_rotation(self, angle: float) -> None:
        spec = self._selected_spec()
        if spec is None:
            return
        kind = str(spec.get("kind", "line"))
        axis_index = int(spec.get("axis_index", 0))
        if kind in {"hline", "vline"} and 0 <= axis_index < len(self.axes):
            axis = self.axes[axis_index]
            if kind == "hline":
                x1, x2 = axis.get_xlim()
                value = float(spec["value"])
                spec.update(kind="line", x1=x1, y1=value, x2=x2, y2=value)
            else:
                y1, y2 = axis.get_ylim()
                value = float(spec["value"])
                spec.update(kind="line", x1=value, y1=y1, x2=value, y2=y2)
            spec.pop("value", None)
        spec["rotation"] = float(angle) % 360.0
        self.redraw_callback()

    def _choose_line_color(self) -> None:
        value = colorchooser.askcolor(
            color=self.color.get(), parent=self.owner, title="Choose annotation colour"
        )[1]
        if value:
            chosen = value.upper()
            self.color.set(chosen)
            self._set_style("color", chosen)

    def _choose_font_color(self) -> None:
        value = colorchooser.askcolor(
            color=self.font_color.get(), parent=self.owner, title="Choose font colour"
        )[1]
        if value:
            chosen = value.upper()
            self.font_color.set(chosen)
            self._set_style("font_color", chosen)

    def _choose_fill_color(self) -> None:
        value = colorchooser.askcolor(
            color=self.fill_color.get(), parent=self.owner, title="Choose fill colour"
        )[1]
        if value:
            self._set_fill(value.upper())

    def _set_fill(self, value: str) -> None:
        self.fill_color.set(value)
        self._set_style("fill_color", value)

    def _set_line_width(self, value: str) -> None:
        self.line_width.set(value)
        self._set_style("linewidth", float(value))

    def _set_font_size(self, value: str) -> None:
        self.font_size.set(value)
        self._set_style("fontsize", float(value))

    def _set_style(self, key: str, value: object) -> None:
        index = self.selected_index
        if index is not None and 0 <= index < len(self.specs):
            self.specs[index][key] = value
            self.redraw_callback()

    def _insert_token(self, token: str) -> None:
        if self.inline_entry is not None:
            self.inline_entry.insert("insert", token)
            self.inline_entry.focus_set()
            return
        self.pending_template += token
        self.set_mode(
            "equation" if token.startswith("\\") or token[:1] in {"^", "_"} else "text"
        )

    def set_mode(self, mode: str) -> None:
        if mode not in RESULT_ANNOTATION_MODES:
            mode = "select"
        self.mode.set(mode)
        selected_group = RESULT_ANNOTATION_MODE_GROUP.get(mode, mode)
        for key, button in self.buttons.items():
            active = key == selected_group or key == mode
            button.configure(
                relief="sunken" if active else "flat",
                background=PALETTE["selection"] if active else PALETTE["panel_alt"],
            )
        cursor = (
            "crosshair"
            if mode not in {"select", "move"}
            else ("fleur" if mode == "move" else "arrow")
        )
        try:
            self.canvas.get_tk_widget().configure(cursor=cursor)
        except tk.TclError:
            pass

    def _line_width_value(self) -> float:
        try:
            return max(0.3, min(8.0, float(self.line_width.get())))
        except (TypeError, ValueError):
            return 1.2

    def _font_size_value(self) -> float:
        try:
            return max(6.0, min(36.0, float(self.font_size.get())))
        except (TypeError, ValueError):
            return 9.0

    def _style_spec(self) -> dict[str, object]:
        return {
            "color": self.color.get() or PALETTE["text"],
            "fill_color": self.fill_color.get() or "none",
            "font_color": self.font_color.get() or PALETTE["text"],
            "text_background": self.text_background.get() or "none",
            "linewidth": self._line_width_value(),
            "linestyle": self.line_style.get() or "-",
            "arrow_style": self.arrow_style.get() or "Triangle",
            "fontsize": self._font_size_value(),
            "fontfamily": self.font_family.get() or "Segoe UI",
            "rotation": 0.0,
            "zorder": 10.0,
        }

    def _connect_events(self) -> None:
        self.connections = [
            self.canvas.mpl_connect("button_press_event", self._press),
            self.canvas.mpl_connect("motion_notify_event", self._motion),
            self.canvas.mpl_connect("button_release_event", self._release),
        ]

    def _axis_index(self, axis: object) -> int | None:
        try:
            return self.axes.index(axis)
        except ValueError:
            return None

    def _press(self, event) -> None:
        axis_index = self._axis_index(event.inaxes)
        if axis_index is None or event.xdata is None or event.ydata is None:
            return
        if getattr(event, "button", None) == 3:
            self._context_axis_index = axis_index
            self._context_point = (float(event.xdata), float(event.ydata))
            self._select(event, redraw=False)
            self.redraw_callback()
            self._show_context_menu(event)
            return
        if self.inline_entry is not None:
            self._commit_inline()
        if self.navigation_toolbar is not None and str(
            getattr(self.navigation_toolbar, "mode", "")
        ):
            return
        mode = self.mode.get()
        point = (float(event.xdata), float(event.ydata))
        if mode == "select":
            self._select(event)
            return
        if mode == "move":
            selected = self._select(event, redraw=False)
            if selected is not None:
                spec = self.specs[selected]
                if int(spec.get("axis_index", 0)) == axis_index:
                    self.move_start = point
                    self.move_snapshot = dict(spec)
                    self.redraw_callback()
            return
        if mode in {"text", "equation"}:
            self._start_inline(event, axis_index, point, equation=(mode == "equation"))
            return
        if mode in {"hline", "vline"}:
            spec = {
                "kind": mode,
                "axis_index": axis_index,
                "value": point[1] if mode == "hline" else point[0],
            }
            spec.update(self._style_spec())
            self.specs.append(spec)
            self.selected_index = len(self.specs) - 1
            self.redraw_callback()
            return
        if mode in RESULT_DRAG_ANNOTATION_MODES:
            self.drag_start = (axis_index, point)
            self._draw_preview(axis_index, point)

    def _start_inline(
        self,
        event,
        axis_index: int,
        point: tuple[float, float],
        *,
        equation: bool,
    ) -> None:
        self._cancel_inline()
        axis = self.axes[axis_index]
        canvas_widget = self.canvas.get_tk_widget()
        try:
            display_x, display_y = axis.transData.transform(point)
            x = int(display_x)
            y = int(canvas_widget.winfo_height() - display_y)
        except Exception:  # noqa: BLE001
            x = int(getattr(getattr(event, "guiEvent", None), "x", 10))
            y = int(getattr(getattr(event, "guiEvent", None), "y", 10))
        entry = tk.Entry(
            canvas_widget,
            relief="solid",
            borderwidth=1,
            highlightthickness=1,
            highlightbackground=PALETTE["primary"],
            highlightcolor=PALETTE["primary"],
            background="#FFFFFF",
            foreground=self.font_color.get(),
            insertbackground=PALETTE["text"],
            font=(
                self.font_family.get() or "Segoe UI",
                max(7, round(self._font_size_value())),
            ),
            width=26,
        )
        entry.place(x=x, y=y, anchor="nw")
        if self.pending_template:
            entry.insert(0, self.pending_template)
            self.pending_template = ""
        self.inline_entry = entry
        self.inline_point = (axis_index, point)
        self.inline_equation = equation
        entry.bind("<Return>", lambda _event: self._commit_inline(), add="+")
        entry.bind("<Escape>", lambda _event: self._cancel_inline(), add="+")
        entry.focus_set()
        entry.icursor("end")

    def _commit_inline(self) -> str:
        if self.inline_entry is None or self.inline_point is None:
            return "break"
        text = self.inline_entry.get().strip()
        axis_index, point = self.inline_point
        equation = self.inline_equation
        self._cancel_inline()
        if not text:
            return "break"
        if equation or any(token in text for token in ("\\", "^", "_")):
            text = text if text.startswith("$") and text.endswith("$") else f"${text}$"
        spec = {
            "kind": "equation" if equation else "text",
            "axis_index": axis_index,
            "x": point[0],
            "y": point[1],
            "text": text,
        }
        spec.update(self._style_spec())
        self.specs.append(spec)
        self.selected_index = len(self.specs) - 1
        self.redraw_callback()
        return "break"

    def _cancel_inline(self) -> str:
        if self.inline_entry is not None:
            try:
                self.inline_entry.destroy()
            except tk.TclError:
                pass
        self.inline_entry = None
        self.inline_point = None
        self.inline_equation = False
        return "break"

    def _motion(self, event) -> None:
        axis_index = self._axis_index(event.inaxes)
        if axis_index is None or event.xdata is None or event.ydata is None:
            return
        point = (float(event.xdata), float(event.ydata))
        if self.move_start is not None and self.move_snapshot is not None:
            if int(self.move_snapshot.get("axis_index", 0)) != axis_index:
                return
            index = self.selected_index
            if index is None or not 0 <= index < len(self.specs):
                return
            dx = point[0] - self.move_start[0]
            dy = point[1] - self.move_start[1]
            self.specs[index] = self._shift_spec(self.move_snapshot, dx, dy)
            self.redraw_callback()
            return
        if self.drag_start is not None and self.drag_start[0] == axis_index:
            self._draw_preview(axis_index, point)

    def _release(self, event) -> None:
        if self.move_start is not None:
            self.move_start = None
            self.move_snapshot = None
            self.redraw_callback()
            return
        if self.drag_start is None:
            return
        axis_index, start = self.drag_start
        self.drag_start = None
        self._remove_preview()
        if (
            self._axis_index(event.inaxes) != axis_index
            or event.xdata is None
            or event.ydata is None
        ):
            self.canvas.draw_idle()
            return
        end = self._constrain_endpoint(
            axis_index,
            self.mode.get(),
            start,
            (float(event.xdata), float(event.ydata)),
        )
        if start == end:
            return
        spec = {
            "kind": self.mode.get(),
            "axis_index": axis_index,
            "x1": start[0],
            "y1": start[1],
            "x2": end[0],
            "y2": end[1],
        }
        spec.update(self._style_spec())
        self.specs.append(spec)
        self.selected_index = len(self.specs) - 1
        self.redraw_callback()

    def _shift_spec(
        self, source: dict[str, object], dx: float, dy: float
    ) -> dict[str, object]:
        spec = dict(source)
        kind = str(spec.get("kind", "line"))
        if kind in {"text", "equation", "clipboard_image"}:
            spec["x"] = float(source["x"]) + dx
            spec["y"] = float(source["y"]) + dy
        elif kind == "hline":
            spec["value"] = float(source["value"]) + dy
        elif kind == "vline":
            spec["value"] = float(source["value"]) + dx
        else:
            for key, delta in (("x1", dx), ("x2", dx), ("y1", dy), ("y2", dy)):
                spec[key] = float(source[key]) + delta
        return spec

    def _constrain_endpoint(
        self,
        axis_index: int,
        kind: str,
        start: tuple[float, float],
        end: tuple[float, float],
    ) -> tuple[float, float]:
        if kind == "horizontal_line":
            return end[0], start[1]
        if kind == "vertical_line":
            return start[0], end[1]
        if kind not in {"square", "circle", "filled_square", "filled_circle"}:
            return end
        axis = self.axes[axis_index]
        start_display = axis.transData.transform(start)
        end_display = axis.transData.transform(end)
        dx = float(end_display[0] - start_display[0])
        dy = float(end_display[1] - start_display[1])
        size = max(abs(dx), abs(dy))
        constrained_display = (
            start_display[0] + (size if dx >= 0 else -size),
            start_display[1] + (size if dy >= 0 else -size),
        )
        constrained = axis.transData.inverted().transform(constrained_display)
        return float(constrained[0]), float(constrained[1])

    def _draw_preview(self, axis_index: int, end: tuple[float, float]) -> None:
        if self.drag_start is None:
            return
        self._remove_preview()
        _, start = self.drag_start
        end = self._constrain_endpoint(axis_index, self.mode.get(), start, end)
        spec = {
            "kind": self.mode.get(),
            "axis_index": axis_index,
            "x1": start[0],
            "y1": start[1],
            "x2": end[0],
            "y2": end[1],
        }
        spec.update(self._style_spec())
        self.preview = self._create_artist(
            self.axes[axis_index], spec, selected=False, preview=True
        )
        self.canvas.draw_idle()

    def _remove_preview(self) -> None:
        if self.preview is None:
            return
        try:
            self.preview.remove()
        except (ValueError, AttributeError):
            pass
        self.preview = None

    def _create_artist(
        self,
        axis,
        spec: dict[str, object],
        *,
        selected: bool,
        preview: bool = False,
    ):
        kind = str(spec.get("kind", "line"))
        if kind == "box":
            kind = "filled_rectangle"
        base_colour = str(spec.get("color", PALETTE["text"]))
        edge_colour = PALETTE["primary"] if selected else base_colour
        font_colour = str(spec.get("font_color", base_colour))
        fill_colour = str(spec.get("fill_color", "none"))
        text_background = str(spec.get("text_background", "none"))
        linewidth = float(spec.get("linewidth", 1.2)) + (0.7 if selected else 0.0)
        linestyle = str(spec.get("linestyle", "-"))
        alpha = 0.62 if preview else 0.96
        picker = 5
        zorder = float(spec.get("zorder", 10.0))
        rotation = float(spec.get("rotation", 0.0)) % 360.0
        annotation_transform = None
        if (
            rotation
            and kind not in {"text", "equation", "hline", "vline"}
            and all(key in spec for key in ("x1", "y1", "x2", "y2"))
        ):
            centre_x = 0.5 * (float(spec["x1"]) + float(spec["x2"]))
            centre_y = 0.5 * (float(spec["y1"]) + float(spec["y2"]))
            annotation_transform = (
                Affine2D().rotate_deg_around(centre_x, centre_y, rotation)
                + axis.transData
            )

        if kind == "clipboard_image":
            artist = _clipboard_image_artist(axis, spec, selected=selected)
        elif kind in {"text", "equation"}:
            artist = axis.text(
                float(spec["x"]),
                float(spec["y"]),
                str(spec.get("text", "Text")),
                color=font_colour,
                fontsize=float(spec.get("fontsize", 9.0)),
                fontfamily=str(spec.get("fontfamily", "Segoe UI")),
                rotation=rotation,
                rotation_mode="anchor",
                alpha=alpha,
                picker=True,
                clip_on=True,
                zorder=zorder,
                bbox={
                    "facecolor": (
                        "none" if text_background == "none" else text_background
                    ),
                    "edgecolor": edge_colour if selected else "none",
                    "linewidth": 0.7 if selected else 0.0,
                    "alpha": 0.86,
                    "pad": 1.4,
                },
            )
        elif kind == "hline":
            artist = axis.axhline(
                float(spec["value"]),
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                zorder=zorder,
            )
        elif kind == "vline":
            artist = axis.axvline(
                float(spec["value"]),
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                zorder=zorder,
            )
        elif kind in {
            "arrow",
            "double_arrow",
            "elbow_arrow",
            "elbow_double_arrow",
            "curved_arrow",
            "curved_double_arrow",
        }:
            double_ended = kind in {
                "double_arrow",
                "elbow_double_arrow",
                "curved_double_arrow",
            }
            style_name = str(spec.get("arrow_style", "Triangle"))
            style_spec = next(
                (item for item in ARROW_STYLE_OPTIONS if item[0] == style_name),
                ARROW_STYLE_OPTIONS[1],
            )
            arrowstyle = style_spec[2] if double_ended else style_spec[1]
            connectionstyle = "arc3"
            if kind in {"elbow_arrow", "elbow_double_arrow"}:
                connectionstyle = "angle,angleA=0,angleB=90,rad=0"
            elif kind in {"curved_arrow", "curved_double_arrow"}:
                connectionstyle = "arc3,rad=0.28"
            artist = FancyArrowPatch(
                (float(spec["x1"]), float(spec["y1"])),
                (float(spec["x2"]), float(spec["y2"])),
                arrowstyle=arrowstyle,
                connectionstyle=connectionstyle,
                mutation_scale=11,
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                clip_on=True,
                zorder=zorder,
                transform=annotation_transform or axis.transData,
            )
            axis.add_patch(artist)
        elif kind in {"curve", "elbow_line"}:
            x1, x2 = float(spec["x1"]), float(spec["x2"])
            y1, y2 = float(spec["y1"]), float(spec["y2"])
            if kind == "curve":
                control = ((x1 + x2) / 2.0, (y1 + y2) / 2.0 + 0.25 * (y2 - y1 or 1.0))
                vertices = [(x1, y1), control, (x2, y2)]
                codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
            else:
                vertices = [(x1, y1), (x2, y1), (x2, y2)]
                codes = [MplPath.MOVETO, MplPath.LINETO, MplPath.LINETO]
            artist = PathPatch(
                MplPath(vertices, codes),
                fill=False,
                edgecolor=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                clip_on=True,
                zorder=zorder,
                transform=annotation_transform or axis.transData,
            )
            axis.add_patch(artist)
        elif kind in {
            "rectangle",
            "square",
            "roundrect",
            "filled_rectangle",
            "filled_square",
            "filled_roundrect",
            "ellipse",
            "circle",
            "filled_ellipse",
            "filled_circle",
            "triangle",
            "diamond",
            "filled_triangle",
            "filled_diamond",
        }:
            x1, x2 = float(spec["x1"]), float(spec["x2"])
            y1, y2 = float(spec["y1"]), float(spec["y2"])
            left, bottom = min(x1, x2), min(y1, y2)
            width, height = abs(x2 - x1), abs(y2 - y1)
            filled = kind.startswith("filled_") and fill_colour != "none"
            face = fill_colour if filled else "none"
            shape_kind = kind.removeprefix("filled_")
            common = dict(  # noqa: C408
                fill=filled,
                facecolor=face,
                edgecolor=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=0.34 if filled and not preview else alpha,
                picker=picker,
                clip_on=True,
                zorder=zorder,
                transform=annotation_transform or axis.transData,
            )
            if shape_kind in {"rectangle", "square"}:
                artist = Rectangle((left, bottom), width, height, **common)
            elif shape_kind == "roundrect":
                artist = FancyBboxPatch(
                    (left, bottom),
                    width,
                    height,
                    boxstyle="round,pad=0.02",
                    **common,
                )
            elif shape_kind in {"ellipse", "circle"}:
                artist = Ellipse(
                    ((x1 + x2) / 2.0, (y1 + y2) / 2.0),
                    width,
                    height,
                    **common,
                )
            elif shape_kind == "triangle":
                artist = Polygon(
                    [
                        ((x1 + x2) / 2.0, max(y1, y2)),
                        (min(x1, x2), min(y1, y2)),
                        (max(x1, x2), min(y1, y2)),
                    ],
                    closed=True,
                    **common,
                )
            else:
                artist = Polygon(
                    [
                        ((x1 + x2) / 2.0, max(y1, y2)),
                        (max(x1, x2), (y1 + y2) / 2.0),
                        ((x1 + x2) / 2.0, min(y1, y2)),
                        (min(x1, x2), (y1 + y2) / 2.0),
                    ],
                    closed=True,
                    **common,
                )
            axis.add_patch(artist)
        else:
            artist = axis.plot(
                [float(spec["x1"]), float(spec["x2"])],
                [float(spec["y1"]), float(spec["y2"])],
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                zorder=zorder,
                transform=annotation_transform or axis.transData,
            )[0]
        return artist

    def draw(self) -> None:
        self.artists = []
        limits = [(axis.get_xlim(), axis.get_ylim()) for axis in self.axes]
        for index, spec in enumerate(self.specs):
            axis_index = int(spec.get("axis_index", 0))
            if not 0 <= axis_index < len(self.axes):
                continue
            artist = self._create_artist(
                self.axes[axis_index], spec, selected=(index == self.selected_index)
            )
            artist._matsas_annotation_index = index
            self.artists.append(artist)
        for axis, (x_limits, y_limits) in zip(self.axes, limits, strict=True):
            axis.set_xlim(x_limits)
            axis.set_ylim(y_limits)

    def _select(self, event, *, redraw: bool = True) -> int | None:
        selected: int | None = None
        for artist in reversed(self.artists):
            try:
                contains, _details = artist.contains(event)
            except Exception:  # noqa: BLE001
                contains = False
            if contains:
                selected = int(artist._matsas_annotation_index)
                break
        self.selected_index = selected
        if redraw:
            self.redraw_callback()
        return selected

    def _selected_spec(self) -> dict[str, object] | None:
        if not self.specs:
            return None
        index = self.selected_index
        if index is None or not 0 <= index < len(self.specs):
            index = len(self.specs) - 1
            self.selected_index = index
        return self.specs[index]

    def send_to_back(self) -> None:
        spec = self._selected_spec()
        if spec is not None:
            spec["zorder"] = 1.5
            self.redraw_callback()

    def send_backward(self) -> None:
        spec = self._selected_spec()
        if spec is not None:
            spec["zorder"] = max(1.1, float(spec.get("zorder", 10.0)) - 1.0)
            self.redraw_callback()

    def bring_forward(self) -> None:
        spec = self._selected_spec()
        if spec is not None:
            spec["zorder"] = float(spec.get("zorder", 10.0)) + 1.0
            self.redraw_callback()

    def bring_to_front(self) -> None:
        spec = self._selected_spec()
        if spec is not None:
            maximum = max(
                (float(item.get("zorder", 10.0)) for item in self.specs), default=10.0
            )
            spec["zorder"] = max(100.0, maximum + 1.0)
            self.redraw_callback()

    def _strict_selected_spec(self) -> dict[str, object] | None:
        index = self.selected_index
        if index is None or not 0 <= index < len(self.specs):
            return None
        return self.specs[index]

    def copy_selected(self) -> str:
        spec = self._strict_selected_spec()
        if spec is not None:
            _store_annotation_clipboard(self.owner, spec)
        return "break"

    def copy(self) -> str:
        if self._strict_selected_spec() is not None:
            return self.copy_selected()
        return self.copy_plot_data()

    def cut_selected(self) -> str:
        if self._strict_selected_spec() is not None:
            self.copy_selected()
            self.delete_selected()
        return "break"

    def paste(self) -> str:
        axis_index = max(0, min(len(self.axes) - 1, self._context_axis_index))
        point = self._context_point
        if point is None:
            axis = self.axes[axis_index]
            x1, x2 = axis.get_xlim()
            y1, y2 = axis.get_ylim()
            point = (0.5 * (x1 + x2), 0.5 * (y1 + y2))
        pasted = _clipboard_spec_at_point(
            self.owner,
            point,
            axis_index=axis_index,
        )
        if pasted is None:
            return "break"
        self.specs.append(pasted)
        self.selected_index = len(self.specs) - 1
        self.redraw_callback()
        return "break"

    def paste_annotation(self) -> str:
        # Backwards-compatible method name used by saved UI automation/tests.
        return self.paste()

    def duplicate_selected(self) -> str:
        spec = self._strict_selected_spec()
        if spec is None:
            return "break"
        axis_index = int(spec.get("axis_index", self._context_axis_index))
        axis_index = max(0, min(len(self.axes) - 1, axis_index))
        axis = self.axes[axis_index]
        x1, x2 = axis.get_xlim()
        y1, y2 = axis.get_ylim()
        kind = str(spec.get("kind", "line"))
        if kind in {"text", "equation", "clipboard_image"}:
            anchor = (float(spec.get("x", 0.0)), float(spec.get("y", 0.0)))
        elif kind == "hline":
            anchor = (0.5 * (x1 + x2), float(spec.get("value", 0.0)))
        elif kind == "vline":
            anchor = (float(spec.get("value", 0.0)), 0.5 * (y1 + y2))
        else:
            anchor = (
                0.5 * (float(spec.get("x1", 0.0)) + float(spec.get("x2", 0.0))),
                0.5 * (float(spec.get("y1", 0.0)) + float(spec.get("y2", 0.0))),
            )
        point = (anchor[0] + 0.02 * (x2 - x1), anchor[1] + 0.02 * (y2 - y1))
        self.specs.append(_annotation_at_point(spec, point, axis_index=axis_index))
        self.selected_index = len(self.specs) - 1
        self.redraw_callback()
        return "break"

    def copy_plot_data(self) -> str:
        axis_index = max(0, min(len(self.axes) - 1, self._context_axis_index))
        axis = self.axes[axis_index]
        annotation_artists = set(self.artists)
        blocks: list[str] = []
        for index, line in enumerate(axis.lines, start=1):
            if line in annotation_artists:
                continue
            x = np.asarray(line.get_xdata(), dtype=object).ravel()
            y = np.asarray(line.get_ydata(), dtype=object).ravel()
            if x.size == 0 or y.size == 0:
                continue
            label = line.get_label()
            blocks.append(f"# line {index}: {label}")
            blocks.append("x\ty")
            blocks.extend(f"{xv}\t{yv}" for xv, yv in zip(x, y, strict=False))
        if blocks:
            try:
                self.owner.clipboard_clear()
                self.owner.clipboard_append("\n".join(blocks))
                self.owner.update_idletasks()
            except tk.TclError:
                pass
        return "break"

    def _show_context_menu(self, event) -> None:
        selected = self._strict_selected_spec() is not None
        menu = tk.Menu(
            self.owner,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        state = "normal" if selected else "disabled"
        menu.add_command(label="Copy", command=self.copy)
        menu.add_command(label="Cut", command=self.cut_selected, state=state)
        menu.add_command(label="Paste", command=self.paste)
        menu.add_command(label="Duplicate", command=self.duplicate_selected, state=state)
        menu.add_command(label="Delete", command=self.delete_selected, state=state)
        menu.add_separator()
        menu.add_command(label="Bring to front", command=self.bring_to_front, state=state)
        menu.add_command(label="Send to back", command=self.send_to_back, state=state)
        menu.add_separator()
        menu.add_command(label="Copy plot data", command=self.copy_plot_data)
        menu.add_command(
            label="Clear all",
            command=self.clear,
            state="normal" if self.specs else "disabled",
        )
        gui_event = getattr(event, "guiEvent", None)
        try:
            x_root = int(gui_event.x_root)
            y_root = int(gui_event.y_root)
        except (AttributeError, TypeError, ValueError):
            widget = self.canvas.get_tk_widget()
            x_root = widget.winfo_pointerx()
            y_root = widget.winfo_pointery()
        try:
            menu.tk_popup(x_root, y_root)
        finally:
            menu.grab_release()

    def delete_selected(self) -> None:
        if not self.specs:
            return
        index = self.selected_index
        if index is None or not 0 <= index < len(self.specs):
            index = len(self.specs) - 1
        del self.specs[index]
        self.selected_index = None
        self.redraw_callback()

    def clear(self) -> None:
        self.specs.clear()
        self.selected_index = None
        self.redraw_callback()

    def get_aggregate_fractal_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused_model, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "aggregate_fractal":
            raise ValueError("The selected model is not an aggregate-fractal model.")
        values = {
            "mass_dimension": _required_float(
                self.mass_dimension.get(), "Mass-fractal dimension"
            ),
            "amplitude_cm1": _required_float(
                self.aggregate_amplitude_cm1.get(), "Amplitude"
            ),
            "background_cm1": _required_float(
                self.aggregate_background_cm1.get(), "Background"
            ),
        }
        if not 1.0 < values["mass_dimension"] < 3.0:
            raise ValueError("Mass-fractal dimension must satisfy 1 < Dm < 3.")
        if values["amplitude_cm1"] < 0:
            raise ValueError("Amplitude cannot be negative.")
        if record.model_id == MASS_FRACTAL_ID:
            values.update(
                primary_unit_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit size"
                ),
                correlation_length_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Correlation length"
                ),
            )
            if not 0 < values["primary_unit_nm"] < values["correlation_length_nm"]:
                raise ValueError("Require 0 < primary-unit size < correlation length.")
        else:
            values.update(
                surface_dimension=_required_float(
                    self.combined_surface_dimension.get(), "Surface-fractal dimension"
                ),
                primary_unit_rg_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit Rg"
                ),
                aggregate_rg_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Aggregate Rg"
                ),
            )
            if (
                not 2.0 <= values["surface_dimension"] < 3.0
                or values["mass_dimension"] + values["surface_dimension"] >= 6.0
            ):
                raise ValueError(
                    "Combined fractal dimensions are outside the qualified domain."
                )
            if not 0 < values["primary_unit_rg_nm"] < values["aggregate_rg_nm"]:
                raise ValueError("Require 0 < primary-unit Rg < aggregate Rg.")
        return preprocessing, record.model_id, values, fit

    def get_hierarchical_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "hierarchical":
            raise ValueError("The selected model is not hierarchical/bicontinuous.")
        if record.model_id == UNIFIED_ID:
            count = int(self.hierarchy_level_count.get())

            def vals(text, label):
                try:
                    return [float(x.strip()) for x in text.split(";") if x.strip()]
                except ValueError as exc:
                    raise ValueError(
                        f"{label} must be semicolon-separated numbers."
                    ) from exc

            r = vals(self.hierarchy_rgs_nm.get(), "Rg values")
            powers = vals(self.hierarchy_powers.get(), "Power exponents")
            g = vals(self.hierarchy_guinier_cm1.get(), "Guinier scales")
            b = vals(self.hierarchy_power_scales.get(), "Power scales")
            if any(len(x) < count for x in (r, powers, g, b)):
                raise ValueError("Provide values for every selected unified level.")
            initial = {
                "level_count": count,
                "background_cm1": _required_float(
                    self.hierarchy_background_cm1.get(), "Background"
                ),
            }
            for i in range(1, count + 1):
                initial.update(
                    {
                        f"rg{i}_nm": r[i - 1],
                        f"power{i}": powers[i - 1],
                        f"guinier{i}_cm1": g[i - 1],
                        f"power_scale{i}": b[i - 1],
                    }
                )
            if any(
                initial[f"rg{i}_nm"] <= initial[f"rg{i+1}_nm"] for i in range(1, count)
            ):
                raise ValueError("Unified Rg values must be strictly descending.")
        elif record.model_id == TEUBNER_STREY_ID:
            initial = {
                "periodicity_nm": _required_float(
                    self.ts_periodicity_nm.get(), "Periodicity"
                ),
                "correlation_length_nm": _required_float(
                    self.ts_correlation_nm.get(), "Correlation length"
                ),
                "amplitude_cm1": _required_float(
                    self.ts_amplitude_cm1.get(), "Amplitude"
                ),
                "background_cm1": _required_float(
                    self.ts_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["periodicity_nm"] <= 0
                or initial["correlation_length_nm"] <= 0
                or 2
                * math.pi
                * initial["correlation_length_nm"]
                / initial["periodicity_nm"]
                <= 1
            ):
                raise ValueError(
                    "Teubner-Strey inputs are outside the qualified peak domain."
                )
        else:
            initial = {
                "peak_q_a_inv": _required_float(self.peak_q_a_inv.get(), "Peak Q"),
                "correlation_length_nm": _required_float(
                    self.peak_correlation_nm.get(), "Correlation length"
                ),
                "peak_scale_cm1": _required_float(
                    self.peak_scale_cm1.get(), "Peak scale"
                ),
                "porod_scale": _required_float(
                    self.peak_porod_scale.get(), "Porod scale"
                ),
                "background_cm1": _required_float(
                    self.peak_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["peak_q_a_inv"] <= 0
                or initial["correlation_length_nm"] <= 0
                or initial["peak_scale_cm1"] < 0
                or initial["porod_scale"] < 0
            ):
                raise ValueError(
                    "Correlation-peak inputs are outside the qualified domain."
                )
        return preprocessing, record.model_id, initial, fit

    def export_state(self) -> dict[str, object]:
        return {
            "annotations": [dict(item) for item in self.specs],
            "style": {
                "color": self.color.get(),
                "fill_color": self.fill_color.get(),
                "font_color": self.font_color.get(),
                "text_background": self.text_background.get(),
                "line_width": self.line_width.get(),
                "line_style": self.line_style.get(),
                "arrow_style": self.arrow_style.get(),
                "font_size": self.font_size.get(),
                "font_family": self.font_family.get(),
            },
            "mode": self.mode.get(),
        }

    def import_state(self, state: dict[str, object]) -> None:
        annotations = state.get("annotations", [])
        if isinstance(annotations, list):
            self.specs = [dict(item) for item in annotations if isinstance(item, dict)]
        style = state.get("style", {})
        if isinstance(style, dict):
            variables = {
                "color": self.color,
                "fill_color": self.fill_color,
                "font_color": self.font_color,
                "text_background": self.text_background,
                "line_width": self.line_width,
                "line_style": self.line_style,
                "arrow_style": self.arrow_style,
                "font_size": self.font_size,
                "font_family": self.font_family,
            }
            for key, variable in variables.items():
                if key in style:
                    variable.set(str(style[key]))
        mode = str(state.get("mode", "select"))
        self.set_mode(mode if mode in RESULT_ANNOTATION_MODES else "select")


class PlotResultsPanel(ttk.Frame):
    """Professional graphics workspace with display controls and full-size views."""

    def __init__(
        self,
        master: tk.Misc,
        default_result_source: str = "Two-phase Invariant",
        analysis_mode: str = "invariant",
    ):
        super().__init__(master, style="Workspace.TFrame", padding=(4, 3, 4, 4))
        self.analysis_mode = str(analysis_mode)
        self._shown_profiles: list[SANSProfile] = []
        self._model_preprocessed: dict[int, PreparedPDSPData] = {}
        self._results_data_provider: Callable[[str], list[SANSProfile]] | None = None
        self._results_graph_rows: list[dict[str, object]] = []
        self.results_annotation_mode = tk.StringVar(master=self, value="select")
        self.results_annotation_color = tk.StringVar(master=self, value="#273746")
        self.results_annotation_fill_color = tk.StringVar(master=self, value="#DCEAF6")
        self.results_annotation_font_color = tk.StringVar(master=self, value="#273746")
        self.results_annotation_text_background = tk.StringVar(
            master=self, value="none"
        )
        self.results_annotation_line_width = tk.StringVar(master=self, value="1.2")
        self.results_annotation_line_style = tk.StringVar(master=self, value="-")
        self.results_annotation_arrow_style = tk.StringVar(
            master=self, value="Triangle"
        )
        self.results_annotation_font_size = tk.StringVar(master=self, value="9")
        self.results_annotation_font_family = tk.StringVar(
            master=self, value="Segoe UI"
        )
        self._results_annotation_specs: list[dict[str, object]] = []
        self._results_annotation_artists: list[object] = []
        self._results_annotation_buttons: dict[str, tk.Button] = {}
        self._selected_annotation_index: int | None = None
        self._annotation_drag_start: tuple[float, float] | None = None
        self._annotation_move_start: tuple[float, float] | None = None
        self._annotation_move_snapshot: dict[str, object] | None = None
        self._annotation_preview = None
        self._annotation_connections: list[int] = []
        self._results_context_point: tuple[float, float] | None = None
        self._inline_text_entry: tk.Entry | None = None
        self._inline_text_point: tuple[float, float] | None = None
        self._inline_text_equation = False
        self._pending_text_template = ""
        self._results_menu_images: dict[str, tk.PhotoImage] = {}
        self._results_tool_palette: tk.Toplevel | None = None
        self._results_tool_palette_owner: tk.Widget | None = None
        self._results_tool_palette_bind_id: str | None = None
        self._ribbon_width_after_id: str | None = None
        self._results_ribbon_layout_after_id: str | None = None
        self._results_ribbon_entries: list[dict[str, object]] = []
        self._results_ribbon_overflow_button: tk.Button | None = None
        self._results_ribbon_overflow_menu: tk.Menu | None = None
        self._matsas_logo_array = None
        if default_result_source not in RESULT_SOURCE_OPTIONS:
            default_result_source = RESULT_SOURCE_OPTIONS[0]

        self.fit_vars = {
            "Guinier": tk.BooleanVar(master=self, value=True),
            "Fractal": tk.BooleanVar(master=self, value=True),
            "Porod": tk.BooleanVar(master=self, value=True),
        }
        self.range_label_vars = {
            "Guinier": tk.BooleanVar(master=self, value=True),
            "Fractal": tk.BooleanVar(master=self, value=True),
            "Porod": tk.BooleanVar(master=self, value=True),
        }
        self.legend_on = tk.BooleanVar(master=self, value=True)
        self.legend_location = tk.StringVar(master=self, value="Auto")
        self.graph_options = _make_graph_options(self)
        if self.analysis_mode == "two_phase_models":
            self.graph_options["title_measured"].set("Measured data")
            self.graph_options["title_analysed"].set("Analysed data and fitted model")
            self.graph_options["title_compare_measured"].set("Measured")
            self.graph_options["title_compare_analysed"].set("Analysed")

        self.result_source_var = tk.StringVar(master=self, value=default_result_source)
        self.result_metric_var = tk.StringVar(
            master=self,
            value=RESULT_DEFAULT_METRIC[default_result_source],
        )
        self.result_property_var = tk.StringVar(master=self, value="Pressure (MPa)")
        self.results_display_vars = {
            "connect_points": tk.BooleanVar(master=self, value=True),
            "uncertainty_bars": tk.BooleanVar(master=self, value=True),
            "linear_trend": tk.BooleanVar(master=self, value=False),
        }
        self.results_label_vars = {
            "sample_names": tk.BooleanVar(master=self, value=True),
            "point_values": tk.BooleanVar(master=self, value=False),
            "selection_summary": tk.BooleanVar(master=self, value=False),
        }
        self.results_legend_on = tk.BooleanVar(master=self, value=True)
        self.results_legend_location = tk.StringVar(master=self, value="Auto")
        self.results_graph_options = _make_graph_options(self)
        self.results_graph_options["x_scale"].set("Linear")
        self.results_graph_options["y_scale"].set("Linear")
        self.results_graph_options["x_label"].set("Pressure (MPa)")
        self.results_graph_options["y_label"].set(
            RESULT_METRIC_SPECS[self.result_metric_var.get()]["axis"]
        )
        self.results_graph_options["title_results"].set("Results")
        self._results_auto_title = "Results"

        self._result_font_scale = 1.0
        self.result_zoom_var = tk.StringVar(master=self, value="100%")
        self._result_images: list[tk.PhotoImage] = []

        self.workspace = ttk.Notebook(
            self, style="Workspace.TNotebook", takefocus=False
        )
        self.workspace.pack(fill="both", expand=True)

        compare_tab = ttk.Frame(self.workspace, style="Plot.TFrame")
        measured_tab = ttk.Frame(self.workspace, style="Plot.TFrame")
        analysed_tab = ttk.Frame(self.workspace, style="Plot.TFrame")
        self.results_graph_tab = ttk.Frame(self.workspace, style="Plot.TFrame")
        report_tab = ttk.Frame(self.workspace, style="Plot.TFrame")
        self.workspace.add(compare_tab, text="Compare")
        self.workspace.add(measured_tab, text="Measured")
        self.workspace.add(analysed_tab, text="Analysed")
        self.workspace.add(self.results_graph_tab, text="Results")
        self.workspace.add(report_tab, text="Report")
        self.workspace.bind(
            "<<NotebookTabChanged>>", self._workspace_tab_changed, add="+"
        )

        toolbar_options = dict(  # noqa: C408
            fit_vars=self.fit_vars,
            range_label_vars=self.range_label_vars,
            legend_on=self.legend_on,
            legend_location=self.legend_location,
            graph_options=self.graph_options,
            options_change_callback=self._redraw_display_options,
            coordinate_overlay=True,
        )

        self.compare_figure = Figure(
            figsize=(11.8, 7.2),
            dpi=100,
            constrained_layout=True,
            facecolor=PALETTE["plot_bg"],
        )
        self.compare_original_axis = self.compare_figure.add_subplot(121)
        self.compare_corrected_axis = self.compare_figure.add_subplot(122)
        self.compare_body = ttk.Frame(compare_tab, style="Plot.TFrame")
        self.compare_canvas = DeferredDrawCanvas(
            self.compare_figure, master=self.compare_body
        )
        self.compare_toolbar = CompactNavigationToolbar(
            self.compare_canvas,
            compare_tab,
            lambda: self.save_visible_data("compare"),
            **toolbar_options,
        )
        self.compare_toolbar.update()
        self.compare_toolbar.pack(fill="x")
        self.compare_body.pack(fill="both", expand=True)
        self.compare_design_ribbon = tk.Frame(
            self.compare_body,
            background=PALETTE["panel_alt"],
            borderwidth=0,
            relief="flat",
        )
        self.compare_design_ribbon.pack(side="left", fill="y", padx=0)
        self.compare_annotations = GraphAnnotationRibbon(
            self,
            "compare",
            self.compare_design_ribbon,
            self.compare_canvas,
            (self.compare_original_axis, self.compare_corrected_axis),
            self._redraw_display_options,
        )
        self.compare_annotations.set_navigation_toolbar(self.compare_toolbar)
        self.compare_canvas.get_tk_widget().pack(side="left", fill="both", expand=True)

        self.original_figure = Figure(
            figsize=(11.4, 7.6),
            dpi=100,
            constrained_layout=True,
            facecolor=PALETTE["plot_bg"],
        )
        self.original_axis = self.original_figure.add_subplot(111)
        self.original_body = ttk.Frame(measured_tab, style="Plot.TFrame")
        self.original_canvas = DeferredDrawCanvas(
            self.original_figure, master=self.original_body
        )
        self.original_toolbar = CompactNavigationToolbar(
            self.original_canvas,
            measured_tab,
            lambda: self.save_visible_data("measured"),
            **toolbar_options,
        )
        self.original_toolbar.update()
        self.original_toolbar.pack(fill="x")
        self.original_body.pack(fill="both", expand=True)
        self.original_design_ribbon = tk.Frame(
            self.original_body,
            background=PALETTE["panel_alt"],
            borderwidth=0,
            relief="flat",
        )
        self.original_design_ribbon.pack(side="left", fill="y", padx=0)
        self.measured_annotations = GraphAnnotationRibbon(
            self,
            "measured",
            self.original_design_ribbon,
            self.original_canvas,
            (self.original_axis,),
            self._redraw_display_options,
        )
        self.measured_annotations.set_navigation_toolbar(self.original_toolbar)
        self.original_canvas.get_tk_widget().pack(side="left", fill="both", expand=True)

        self.corrected_figure = Figure(
            figsize=(11.4, 7.6),
            dpi=100,
            constrained_layout=True,
            facecolor=PALETTE["plot_bg"],
        )
        self.corrected_axis = self.corrected_figure.add_subplot(111)
        self.corrected_body = ttk.Frame(analysed_tab, style="Plot.TFrame")
        self.corrected_canvas = DeferredDrawCanvas(
            self.corrected_figure, master=self.corrected_body
        )
        self.corrected_toolbar = CompactNavigationToolbar(
            self.corrected_canvas,
            analysed_tab,
            lambda: self.save_visible_data("analysed"),
            **toolbar_options,
        )
        self.corrected_toolbar.update()
        self.corrected_toolbar.pack(fill="x")
        self.corrected_body.pack(fill="both", expand=True)
        self.corrected_design_ribbon = tk.Frame(
            self.corrected_body,
            background=PALETTE["panel_alt"],
            borderwidth=0,
            relief="flat",
        )
        self.corrected_design_ribbon.pack(side="left", fill="y", padx=0)
        self.analysed_annotations = GraphAnnotationRibbon(
            self,
            "analysed",
            self.corrected_design_ribbon,
            self.corrected_canvas,
            (self.corrected_axis,),
            self._redraw_display_options,
        )
        self.analysed_annotations.set_navigation_toolbar(self.corrected_toolbar)
        self.corrected_canvas.get_tk_widget().pack(
            side="left", fill="both", expand=True
        )

        self.results_figure = Figure(
            figsize=(11.4, 7.6),
            dpi=100,
            constrained_layout=True,
            facecolor=PALETTE["plot_bg"],
        )
        self.results_axis = self.results_figure.add_subplot(111)
        self.results_body = ttk.Frame(self.results_graph_tab, style="Plot.TFrame")
        self.results_canvas = DeferredDrawCanvas(
            self.results_figure,
            master=self.results_body,
        )
        self.results_toolbar = CompactNavigationToolbar(
            self.results_canvas,
            self.results_graph_tab,
            self.save_results_graph_data,
            fit_vars=self.results_display_vars,
            range_label_vars=self.results_label_vars,
            legend_on=self.results_legend_on,
            legend_location=self.results_legend_location,
            graph_options=self.results_graph_options,
            options_change_callback=self._redraw_results_graph,
            leading_controls_builder=self._build_results_selector_group,
            fit_popup_items=(
                ("connect_points", "Connect points"),
                ("uncertainty_bars", "Uncertainty bars"),
                ("linear_trend", "Linear trend"),
            ),
            range_label_popup_items=(
                ("sample_names", "Sample names"),
                ("point_values", "Point values"),
                ("selection_summary", "Selection summary"),
            ),
            title_rows=(("Results graph", "title_results"),),
            responsive_overflow=True,
            coordinate_overlay=True,
        )
        self.results_toolbar.update()
        self.results_toolbar.pack(fill="x")
        self.results_body.pack(fill="both", expand=True)
        self.results_design_ribbon = tk.Frame(
            self.results_body,
            background=PALETTE["panel_alt"],
            borderwidth=0,
            relief="flat",
        )
        self.results_design_ribbon.pack(side="left", fill="y", padx=0)
        self._build_results_design_ribbon(self.results_design_ribbon)
        self._ribbon_width_after_id = self.after(_LAYOUT_DEBOUNCE_MS, self._match_results_ribbon_width)
        self.results_canvas.get_tk_widget().pack(side="left", fill="both", expand=True)
        self._connect_results_annotation_events()
        results_widget = self.results_canvas.get_tk_widget()
        results_widget.bind(
            "<Control-c>", lambda _event: self._copy_results(), add="+"
        )
        results_widget.bind(
            "<Control-x>", lambda _event: self._cut_selected_results_annotation(), add="+"
        )
        results_widget.bind(
            "<Control-v>", lambda _event: self._paste_results(), add="+"
        )
        results_widget.bind(
            "<Delete>", lambda _event: self._delete_selected_results_annotation(), add="+"
        )

        report_controls = ttk.Frame(
            report_tab, style="CommandBar.TFrame", padding=(4, 2)
        )
        report_controls.pack(fill="x")
        self._result_icon_button(
            report_controls,
            "results_decrease.png",
            lambda: self._change_result_font(-0.1),
            "Reduce report text",
        ).pack(side="left", padx=1)
        self.result_zoom_entry = ttk.Entry(
            report_controls,
            textvariable=self.result_zoom_var,
            width=7,
            justify="center",
        )
        self.result_zoom_entry.pack(side="left", padx=(3, 3))
        self.result_zoom_entry.bind("<Return>", self._apply_result_zoom)
        self._result_icon_button(
            report_controls,
            "results_increase.png",
            lambda: self._change_result_font(0.1),
            "Increase report text",
        ).pack(side="left", padx=1)
        self._result_icon_button(
            report_controls,
            "results_save.png",
            self._save_results_text,
            "Save report as text",
        ).pack(side="left", padx=(5, 1))

        report_body = ttk.Frame(report_tab, style="Plot.TFrame")
        report_body.pack(fill="both", expand=True)
        self.result_text = tk.Text(
            report_body,
            wrap="word",
            state="disabled",
            relief="flat",
            borderwidth=0,
            highlightthickness=0,
            background=PALETTE["panel"],
            foreground=PALETTE["text"],
            selectbackground=PALETTE["selection"],
            font=("Segoe UI", 8),
            padx=12,
            pady=10,
        )
        report_scroll = ttk.Scrollbar(
            report_body,
            orient="vertical",
            command=self.result_text.yview,
        )
        self.result_text.configure(yscrollcommand=report_scroll.set)
        self.result_text.pack(side="left", fill="both", expand=True)
        self.report_text = self.result_text
        report_scroll.pack(side="right", fill="y")

        self._update_results_selector_options()
        self.show_profiles([])
        self._redraw_results_graph()

    def destroy(self) -> None:
        self._close_results_tool_palette()
        self._cancel_inline_text_editor()
        if self._ribbon_width_after_id is not None:
            try:
                self.after_cancel(self._ribbon_width_after_id)
            except tk.TclError:
                pass
            self._ribbon_width_after_id = None
        if self._results_ribbon_layout_after_id is not None:
            try:
                self.after_cancel(self._results_ribbon_layout_after_id)
            except tk.TclError:
                pass
            self._results_ribbon_layout_after_id = None
        for connection in self._annotation_connections:
            try:
                self.results_canvas.mpl_disconnect(connection)
            except Exception:  # noqa: BLE001, S110
                pass
        super().destroy()

    def _match_results_ribbon_width(self) -> None:
        self._ribbon_width_after_id = None
        try:
            self.results_toolbar.update_idletasks()
            toolbar_height = max(
                28,
                self.results_toolbar.winfo_height(),
                self.results_toolbar.winfo_reqheight(),
            )
            self.results_design_ribbon.configure(width=toolbar_height)
            self._schedule_results_ribbon_layout()
        except tk.TclError:
            pass

    def _result_icon_button(
        self, master: tk.Misc, filename: str, command: Callable[[], None], tooltip: str
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self, file=str(resource_path(f"assets/{filename}"))
            )
            self._result_images.append(image)
            button = tk.Button(
                master,
                image=image,
                command=command,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=3,
                pady=2,
            )
        except tk.TclError:
            button = tk.Button(master, text=tooltip, command=command, takefocus=False)
        ToolTip(button, tooltip)
        return button

    def _build_results_selector_group(self, parent: tk.Misc) -> None:
        try:
            image = tk.PhotoImage(
                master=self,
                file=str(resource_path("assets/toolbar_results.png")),
            )
            self._result_images.append(image)
            icon = tk.Label(
                parent,
                image=image,
                background=PALETTE["panel_alt"],
                borderwidth=0,
                padx=1,
                pady=1,
            )
        except tk.TclError:
            icon = tk.Label(
                parent,
                text="R",
                background=PALETTE["panel_alt"],
                foreground=PALETTE["primary"],
                font=("Segoe UI Semibold", 8),
                borderwidth=0,
                padx=2,
            )
        icon.pack(side="left", padx=(1, 3))
        self.results_selector_icon = icon
        ToolTip(icon, "Results graph selections")

        def add_selector(
            label: str | None,
            variable: tk.StringVar,
            values: tuple[str, ...],
            command: Callable[[object], None],
        ) -> CompactSelectionMenu:
            if label:
                tk.Label(
                    parent,
                    text=label,
                    background=PALETTE["panel_alt"],
                    foreground=PALETTE["muted"],
                    font=("Segoe UI Semibold", 7),
                    borderwidth=0,
                    padx=1,
                ).pack(side="left")
            selector = CompactSelectionMenu(
                parent,
                variable=variable,
                values=values,
                command=command,
                width=12,
                visible_characters=12,
            )
            selector.pack(side="left", padx=(1, 3), pady=1)
            return selector

        self.result_source_combo = add_selector(
            None,
            self.result_source_var,
            RESULT_SOURCE_OPTIONS,
            self._result_source_changed,
        )
        self.result_metric_combo = add_selector(
            "Y",
            self.result_metric_var,
            self._available_result_metrics(self.result_source_var.get()),
            self._result_selector_changed,
        )
        self.result_property_combo = add_selector(
            "X",
            self.result_property_var,
            self._available_result_properties(self.result_source_var.get()),
            self._result_selector_changed,
        )

    def _build_results_design_ribbon(self, parent: tk.Misc) -> None:
        parent.configure(width=32, background=PALETTE["panel_alt"])
        parent.pack_propagate(False)
        self._results_ribbon_entries.clear()
        self._results_ribbon_layout_key = None

        grip_host = tk.Frame(parent, background=PALETTE["panel_alt"], height=7)
        grip_host.pack(side="top", fill="x")
        grip_host.pack_propagate(False)
        tk.Frame(
            grip_host,
            background="#AEB8C1",
            width=14,
            height=3,
            borderwidth=0,
        ).place(relx=0.5, rely=0.5, anchor="center")
        self._results_ribbon_grip = grip_host

        def register_button(
            button: tk.Button,
            filename: str,
            tooltip: str,
            command: Callable[[], None],
            overflow_command: Callable[[], None] | None = None,
        ) -> tk.Button:
            self._results_ribbon_entries.append(
                {
                    "kind": "button",
                    "widget": button,
                    "label": tooltip,
                    "filename": filename,
                    "command": overflow_command or command,
                }
            )
            button.pack(side="top", padx=3, pady=1)
            return button

        def add_separator() -> None:
            separator = self._results_ribbon_separator(parent)
            self._results_ribbon_entries.append(
                {"kind": "separator", "widget": separator}
            )

        def add_mode(mode: str, filename: str, tooltip: str) -> tk.Button:
            command = lambda selected=mode: self._set_results_annotation_mode(selected)
            button = self._results_ribbon_button(parent, filename, command, tooltip)
            register_button(button, filename, tooltip, command)
            self._results_annotation_buttons[mode] = button
            return button

        add_mode("select", "origin_select.png", "Select annotation")
        add_mode("move", "origin_move.png", "Move selected annotation")
        add_mode("text", "origin_text.png", "Insert text directly on graph")

        equation_button = self._results_ribbon_button(
            parent, "origin_equation_group.png", lambda: None, "Insert equation"
        )
        equation_command = lambda b=equation_button: self._show_results_equation_menu(b)
        equation_button.configure(command=equation_command)
        register_button(
            equation_button,
            "origin_equation_group.png",
            "Insert equation",
            equation_command,
            lambda: self._show_results_equation_menu(
                self._results_ribbon_overflow_button
            ),
        )
        self._results_annotation_buttons["equation"] = equation_button

        add_separator()
        for key, filename, tooltip, items in (
            ("line_group", "origin_line_group.png", "Line tools", RESULT_LINE_TOOLS),
            (
                "arrow_group",
                "origin_arrow_group.png",
                "Arrow tools",
                RESULT_ARROW_TOOLS,
            ),
            (
                "filled_shape_group",
                "origin_filled_shape_group.png",
                "Filled shape tools",
                RESULT_FILLED_SHAPE_TOOLS,
            ),
            (
                "shape_group",
                "origin_shape_group.png",
                "Shape tools",
                RESULT_SHAPE_TOOLS,
            ),
            (
                "reference_group",
                "origin_reference_group.png",
                "Reference lines",
                RESULT_REFERENCE_TOOLS,
            ),
        ):
            button = self._results_ribbon_button(
                parent, filename, lambda: None, tooltip
            )
            command = lambda b=button, choices=items: self._show_results_mode_menu(
                b, choices
            )
            button.configure(command=command)
            register_button(
                button,
                filename,
                tooltip,
                command,
                lambda choices=items: self._show_results_mode_menu(
                    self._results_ribbon_overflow_button, choices
                ),
            )
            self._results_annotation_buttons[key] = button

        add_separator()
        controls = (
            (
                "origin_font_family.png",
                self._show_results_font_family_menu,
                "Font family",
            ),
            (
                "origin_font_size.png",
                self._show_results_annotation_font_menu,
                "Font size",
            ),
            ("origin_font_color.png", self._choose_results_font_colour, "Font colour"),
            (
                "origin_text_background.png",
                self._show_results_text_background_menu,
                "Text shading",
            ),
            ("origin_greek.png", self._show_results_greek_menu, "Greek alphabet"),
            (
                "origin_superscript.png",
                lambda: self._insert_annotation_token("^{}"),
                "Insert superscript",
            ),
            (
                "origin_subscript.png",
                lambda: self._insert_annotation_token("_{}"),
                "Insert subscript",
            ),
        )
        for filename, command, tooltip in controls:
            button = self._results_ribbon_button(parent, filename, command, tooltip)
            register_button(button, filename, tooltip, command)

        add_separator()
        shape_controls = (
            (
                "origin_color.png",
                self._choose_results_annotation_colour,
                "Line and outline colour",
            ),
            (
                "origin_fill_color.png",
                self._show_results_fill_colour_menu,
                "Fill colour or no fill",
            ),
            ("origin_line_style.png", self._show_results_line_style_menu, "Line style"),
            (
                "origin_arrow_style.png",
                self._show_results_arrow_style_menu,
                "Arrowhead style",
            ),
            (
                "origin_width.png",
                self._show_results_annotation_width_menu,
                "Line width",
            ),
        )
        for filename, command, tooltip in shape_controls:
            button = self._results_ribbon_button(parent, filename, command, tooltip)
            register_button(button, filename, tooltip, command)

        add_separator()
        rotation_button = self._results_ribbon_button(
            parent,
            "origin_rotate.png",
            self._show_results_rotation_menu,
            "Rotate selected annotation",
        )
        register_button(
            rotation_button,
            "origin_rotate.png",
            "Rotate selected annotation",
            self._show_results_rotation_menu,
        )

        add_separator()
        layer_controls = (
            ("origin_send_back.png", self._send_annotation_to_back, "Send to back"),
            ("origin_backward.png", self._send_annotation_backward, "Send backward"),
            ("origin_forward.png", self._bring_annotation_forward, "Bring forward"),
            (
                "origin_bring_front.png",
                self._bring_annotation_to_front,
                "Bring to front",
            ),
        )
        for filename, command, tooltip in layer_controls:
            button = self._results_ribbon_button(parent, filename, command, tooltip)
            register_button(button, filename, tooltip, command)

        add_separator()
        for filename, command, tooltip in (
            (
                "origin_delete.png",
                self._delete_selected_results_annotation,
                "Delete selected annotation",
            ),
            (
                "origin_clear.png",
                self._clear_results_annotations,
                "Clear all annotations",
            ),
        ):
            button = self._results_ribbon_button(parent, filename, command, tooltip)
            register_button(button, filename, tooltip, command)

        self._results_ribbon_overflow_menu = tk.Menu(
            parent,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        self._results_ribbon_overflow_button = self._results_ribbon_overflow_control(
            parent
        )
        self._results_ribbon_overflow_button.pack_forget()
        parent.bind("<Configure>", self._schedule_results_ribbon_layout, add="+")
        self._results_ribbon_layout_after_id = self.after(
            _LAYOUT_DEBOUNCE_MS,
            self._layout_results_ribbon
        )
        self._set_results_annotation_mode("select")

    @staticmethod
    def _results_ribbon_separator(parent: tk.Misc) -> tk.Frame:
        separator = tk.Frame(
            parent,
            background=PALETTE["border_soft"],
            height=1,
            borderwidth=0,
        )
        separator.pack(side="top", fill="x", padx=5, pady=2)
        return separator

    def _results_ribbon_overflow_control(self, parent: tk.Misc) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self,
                file=str(resource_path("assets/toolbar_overflow_horizontal.png")),
            )
            self._result_images.append(image)
            button = tk.Button(
                parent,
                image=image,
                command=self._show_results_ribbon_overflow_menu,
                width=24,
                height=8,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=0,
                pady=0,
            )
        except tk.TclError:
            button = tk.Button(
                parent,
                text="▸",
                command=self._show_results_ribbon_overflow_menu,
                width=3,
                height=1,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                font=("Segoe UI", 5),
                cursor="hand2",
                takefocus=False,
                padx=0,
                pady=0,
            )
        ToolTip(button, "More annotation tools")
        return button

    def _schedule_results_ribbon_layout(self, _event=None) -> None:
        if self._results_ribbon_layout_after_id is not None:
            try:
                self.after_cancel(self._results_ribbon_layout_after_id)
            except tk.TclError:
                pass
        self._results_ribbon_layout_after_id = self.after(
            _LAYOUT_DEBOUNCE_MS,
            self._layout_results_ribbon
        )

    def _layout_results_ribbon(self, available_height: int | None = None) -> None:
        self._results_ribbon_layout_after_id = None
        if not self.results_design_ribbon.winfo_exists():
            return
        try:
            layout_key = (
                int(available_height or self.results_design_ribbon.winfo_height()),
                len(self._results_ribbon_entries),
            )
            if layout_key[0] <= 1:
                # Not sized yet (e.g. on a hidden tab). The ribbon's <Configure>
                # binding re-runs this layout once it gets a real size.
                return
            if layout_key == getattr(self, "_results_ribbon_layout_key", None):
                return
            self.results_design_ribbon.update_idletasks()
            height = int(available_height or self.results_design_ribbon.winfo_height())
            if height <= 1:
                self._results_ribbon_layout_after_id = self.after(
                    20, self._layout_results_ribbon
                )
                return
            self._results_ribbon_layout_key = (height, layout_key[1])
            for entry in self._results_ribbon_entries:
                widget = entry["widget"]
                assert isinstance(widget, tk.Widget)
                widget.pack_forget()
            assert self._results_ribbon_overflow_button is not None
            self._results_ribbon_overflow_button.pack_forget()

            available = max(
                20, height - max(7, self._results_ribbon_grip.winfo_reqheight()) - 4
            )
            required = sum(
                max(
                    3,
                    int(entry["widget"].winfo_reqheight())
                    + (4 if entry["kind"] == "separator" else 2),
                )
                for entry in self._results_ribbon_entries
            )
            reserve = 0
            if required > available:
                reserve = max(
                    10, self._results_ribbon_overflow_button.winfo_reqheight() + 3
                )
            used = 0
            visible_count = 0
            for index, entry in enumerate(self._results_ribbon_entries):
                widget = entry["widget"]
                assert isinstance(widget, tk.Widget)
                cost = max(
                    3,
                    widget.winfo_reqheight()
                    + (4 if entry["kind"] == "separator" else 2),
                )
                if used + cost > available - reserve:
                    break
                widget.pack(
                    side="top",
                    fill="x" if entry["kind"] == "separator" else None,
                    padx=5 if entry["kind"] == "separator" else 3,
                    pady=2 if entry["kind"] == "separator" else 1,
                )
                used += cost
                visible_count = index + 1

            while (
                visible_count
                and self._results_ribbon_entries[visible_count - 1]["kind"]
                == "separator"
            ):
                widget = self._results_ribbon_entries[visible_count - 1]["widget"]
                assert isinstance(widget, tk.Widget)
                widget.pack_forget()
                visible_count -= 1

            hidden = [
                entry
                for entry in self._results_ribbon_entries[visible_count:]
                if entry["kind"] == "button"
            ]
            assert self._results_ribbon_overflow_menu is not None
            self._results_ribbon_overflow_menu.delete(0, "end")
            for entry in hidden:
                image = self._menu_image(str(entry.get("filename", "")))
                self._results_ribbon_overflow_menu.add_command(
                    label=str(entry["label"]),
                    image=image,
                    compound="left",
                    command=entry["command"],
                )
            if hidden:
                self._results_ribbon_overflow_button.pack(
                    side="bottom",
                    fill="x",
                    padx=2,
                    pady=(1, 2),
                )
        except tk.TclError:
            pass

    def _show_results_ribbon_overflow_menu(self) -> None:
        if (
            self._results_ribbon_overflow_menu is None
            or self._results_ribbon_overflow_button is None
        ):
            return
        if self._results_ribbon_overflow_menu.index("end") is None:
            return
        try:
            x = (
                self._results_ribbon_overflow_button.winfo_rootx()
                + self._results_ribbon_overflow_button.winfo_width()
            )
            y = self._results_ribbon_overflow_button.winfo_rooty()
            self._results_ribbon_overflow_menu.tk_popup(x, y)
        finally:
            self._results_ribbon_overflow_menu.grab_release()

    def _results_ribbon_button(
        self,
        master: tk.Misc,
        filename: str,
        command: Callable[[], None],
        tooltip: str,
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self,
                file=str(resource_path(f"assets/{filename}")),
            )
            self._result_images.append(image)
            button = tk.Button(
                master,
                image=image,
                command=command,
                width=20,
                height=20,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=0,
                pady=0,
            )
        except tk.TclError:
            button = tk.Button(
                master,
                text=tooltip[:1],
                command=command,
                width=2,
                height=1,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                takefocus=False,
                padx=0,
                pady=0,
            )
        button.bind(
            "<Enter>",
            lambda _event, widget=button: widget.configure(
                background=(
                    PALETTE["selection"]
                    if widget.cget("relief") == "sunken"
                    else "#E6EBEF"
                )
            ),
            add="+",
        )
        button.bind(
            "<Leave>",
            lambda _event, widget=button: widget.configure(
                background=(
                    PALETTE["selection"]
                    if widget.cget("relief") == "sunken"
                    else PALETTE["panel_alt"]
                )
            ),
            add="+",
        )
        ToolTip(button, tooltip)
        return button

    def _menu_image(self, filename: str) -> tk.PhotoImage | None:
        if filename in self._results_menu_images:
            return self._results_menu_images[filename]
        try:
            image = tk.PhotoImage(
                master=self,
                file=str(resource_path(f"assets/{filename}")),
            )
        except tk.TclError:
            return None
        self._results_menu_images[filename] = image
        self._result_images.append(image)
        return image

    def _new_results_menu(self) -> tk.Menu:
        return tk.Menu(
            self,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )

    @staticmethod
    def _is_widget_descendant(widget: tk.Misc, ancestor: tk.Misc) -> bool:
        current: tk.Misc | None = widget
        while current is not None:
            if current is ancestor:
                return True
            try:
                parent_name = current.winfo_parent()
                current = current._nametowidget(parent_name) if parent_name else None
            except (KeyError, tk.TclError):
                current = None
        return False

    def _close_results_tool_palette(self) -> None:
        if self._results_tool_palette is not None:
            try:
                self._results_tool_palette.destroy()
            except tk.TclError:
                pass
        self._results_tool_palette = None
        self._results_tool_palette_owner = None
        if self._results_tool_palette_bind_id is not None:
            try:
                self.winfo_toplevel().unbind(
                    "<Button-1>", self._results_tool_palette_bind_id
                )
            except tk.TclError:
                pass
        self._results_tool_palette_bind_id = None

    def _results_tool_palette_outside_click(self, event: tk.Event) -> None:
        palette = self._results_tool_palette
        owner = self._results_tool_palette_owner
        if palette is None:
            return
        widget = event.widget
        if owner is not None and self._is_widget_descendant(widget, owner):
            return
        if self._is_widget_descendant(widget, palette):
            return
        self._close_results_tool_palette()

    def _select_results_palette_mode(self, mode: str) -> None:
        self._set_results_annotation_mode(mode)
        self._close_results_tool_palette()

    def _show_results_mode_menu(
        self,
        owner: tk.Widget,
        items: tuple[tuple[str, str, str], ...],
    ) -> None:
        if (
            self._results_tool_palette is not None
            and self._results_tool_palette_owner is owner
        ):
            self._close_results_tool_palette()
            return
        self._close_results_tool_palette()
        palette = tk.Toplevel(self)
        palette.wm_overrideredirect(True)
        try:
            palette.attributes("-topmost", True)
        except tk.TclError:
            pass
        palette.configure(background=PALETTE["border"], padx=1, pady=1)
        frame = tk.Frame(palette, background=PALETTE["panel_alt"], padx=3, pady=3)
        frame.pack(fill="both", expand=True)
        columns = 2 if len(items) > 5 else 1
        for index, (mode, filename, label) in enumerate(items):
            image = self._menu_image(filename)
            button = tk.Button(
                frame,
                image=image or "",
                text="" if image is not None else label[:1],
                command=lambda selected=mode: self._select_results_palette_mode(
                    selected
                ),
                width=22,
                height=22,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=1,
                pady=1,
            )
            button.grid(row=index // columns, column=index % columns, padx=1, pady=1)
            ToolTip(button, label, delay_ms=220)
        palette.bind("<Escape>", lambda _event: self._close_results_tool_palette())
        palette.update_idletasks()
        x = owner.winfo_rootx() + owner.winfo_width() + 2
        y = owner.winfo_rooty()
        screen_w = palette.winfo_screenwidth()
        screen_h = palette.winfo_screenheight()
        x = min(x, max(0, screen_w - palette.winfo_reqwidth() - 4))
        y = min(y, max(0, screen_h - palette.winfo_reqheight() - 4))
        palette.geometry(f"+{x}+{y}")
        self._results_tool_palette = palette
        self._results_tool_palette_owner = owner
        self.after_idle(self._bind_results_tool_palette_outside_click)

    def _bind_results_tool_palette_outside_click(self) -> None:
        if (
            self._results_tool_palette is None
            or self._results_tool_palette_bind_id is not None
        ):
            return
        self._results_tool_palette_bind_id = self.winfo_toplevel().bind(
            "<Button-1>", self._results_tool_palette_outside_click, add="+"
        )

    def _show_results_equation_menu(self, owner: tk.Widget) -> None:
        menu = self._new_results_menu()
        templates = (
            ("Blank equation", ""),
            ("Fraction", r"\frac{}{}"),
            ("Square root", r"\sqrt{}"),
            ("Integral", r"\int_{}^{} \, d"),
            ("Summation", r"\sum_{}^{}"),
            ("Product", r"\prod_{}^{}"),
            ("Subscript and superscript", r"x_{}^{}"),
        )
        image = self._menu_image("origin_equation.png")
        for label, template in templates:
            menu.add_command(
                label=label,
                image=image or "",
                compound="left",
                command=lambda value=template: self._activate_equation_template(value),
            )
        self._post_results_ribbon_menu(menu, owner)

    def _activate_equation_template(self, template: str) -> None:
        self._pending_text_template = template
        self._set_results_annotation_mode("equation")

    def _show_results_font_family_menu(self) -> None:
        menu = self._new_results_menu()
        for family in (
            "Segoe UI",
            "Arial",
            "Calibri",
            "Cambria",
            "Times New Roman",
            "Georgia",
            "Helvetica",
            "Consolas",
        ):
            menu.add_radiobutton(
                label=family,
                variable=self.results_annotation_font_family,
                value=family,
                command=lambda selected=family: self._set_results_font_family(selected),
            )
        self._post_results_ribbon_menu(menu)

    def _set_results_font_family(self, value: str) -> None:
        self.results_annotation_font_family.set(value)
        self._apply_annotation_style_to_selected("fontfamily", value)

    def _show_results_greek_menu(self) -> None:
        menu = self._new_results_menu()
        lowercase = (
            ("α alpha", r"\alpha"),
            ("β beta", r"\beta"),
            ("γ gamma", r"\gamma"),
            ("δ delta", r"\delta"),
            ("ε epsilon", r"\epsilon"),
            ("ζ zeta", r"\zeta"),
            ("η eta", r"\eta"),
            ("θ theta", r"\theta"),
            ("κ kappa", r"\kappa"),
            ("λ lambda", r"\lambda"),
            ("μ mu", r"\mu"),
            ("ν nu", r"\nu"),
            ("ξ xi", r"\xi"),
            ("π pi", r"\pi"),
            ("ρ rho", r"\rho"),
            ("σ sigma", r"\sigma"),
            ("τ tau", r"\tau"),
            ("φ phi", r"\phi"),
            ("χ chi", r"\chi"),
            ("ψ psi", r"\psi"),
            ("ω omega", r"\omega"),
        )
        uppercase = (
            ("Γ Gamma", r"\Gamma"),
            ("Δ Delta", r"\Delta"),
            ("Θ Theta", r"\Theta"),
            ("Λ Lambda", r"\Lambda"),
            ("Ξ Xi", r"\Xi"),
            ("Π Pi", r"\Pi"),
            ("Σ Sigma", r"\Sigma"),
            ("Φ Phi", r"\Phi"),
            ("Ψ Psi", r"\Psi"),
            ("Ω Omega", r"\Omega"),
        )
        lower_menu = self._new_results_menu()
        upper_menu = self._new_results_menu()
        for label, token in lowercase:
            lower_menu.add_command(
                label=label,
                command=lambda value=token: self._insert_annotation_token(value),
            )
        for label, token in uppercase:
            upper_menu.add_command(
                label=label,
                command=lambda value=token: self._insert_annotation_token(value),
            )
        menu.add_cascade(label="Lowercase Greek", menu=lower_menu)
        menu.add_cascade(label="Uppercase Greek", menu=upper_menu)
        self._post_results_ribbon_menu(menu)

    def _show_results_line_style_menu(self) -> None:
        menu = self._new_results_menu()
        for label, value in (
            ("Solid", "-"),
            ("Dashed", "--"),
            ("Dotted", ":"),
            ("Dash-dot", "-."),
        ):
            menu.add_radiobutton(
                label=label,
                variable=self.results_annotation_line_style,
                value=value,
                command=lambda selected=value: self._set_results_line_style(selected),
            )
        self._post_results_ribbon_menu(menu)

    def _set_results_line_style(self, value: str) -> None:
        self.results_annotation_line_style.set(value)
        self._apply_annotation_style_to_selected("linestyle", value)

    def _show_results_arrow_style_menu(self) -> None:
        menu = self._new_results_menu()
        for label, _single, _double in ARROW_STYLE_OPTIONS:
            menu.add_radiobutton(
                label=label,
                variable=self.results_annotation_arrow_style,
                value=label,
                command=lambda selected=label: self._set_results_arrow_style(selected),
            )
        self._popup_results_menu(menu)

    def _set_results_arrow_style(self, value: str) -> None:
        self.results_annotation_arrow_style.set(value)
        self._apply_annotation_style_to_selected("arrow_style", value)

    def _show_results_fill_colour_menu(self) -> None:
        menu = self._new_results_menu()
        menu.add_command(
            label="Choose fill colour…", command=self._choose_results_fill_colour
        )
        menu.add_command(
            label="No fill", command=lambda: self._set_results_fill_colour("none")
        )
        self._post_results_ribbon_menu(menu)

    def _choose_results_fill_colour(self) -> None:
        current = self.results_annotation_fill_color.get()
        if current == "none":
            current = "#DCEAF6"
        colour = colorchooser.askcolor(
            color=current, parent=self, title="Choose fill colour"
        )[1]
        if colour:
            self._set_results_fill_colour(colour.upper())

    def _set_results_fill_colour(self, value: str) -> None:
        self.results_annotation_fill_color.set(value)
        self._apply_annotation_style_to_selected("fill_color", value)

    def _show_results_text_background_menu(self) -> None:
        menu = self._new_results_menu()
        menu.add_command(
            label="Choose text shading…", command=self._choose_results_text_background
        )
        menu.add_command(
            label="No shading",
            command=lambda: self._set_results_text_background("none"),
        )
        self._post_results_ribbon_menu(menu)

    def _choose_results_text_background(self) -> None:
        current = self.results_annotation_text_background.get()
        if current == "none":
            current = "#FFFFFF"
        colour = colorchooser.askcolor(
            color=current, parent=self, title="Choose text shading"
        )[1]
        if colour:
            self._set_results_text_background(colour.upper())

    def _set_results_text_background(self, value: str) -> None:
        self.results_annotation_text_background.set(value)
        self._apply_annotation_style_to_selected("text_background", value)

    def _choose_results_font_colour(self) -> None:
        colour = colorchooser.askcolor(
            color=self.results_annotation_font_color.get(),
            parent=self,
            title="Choose font colour",
        )[1]
        if colour:
            chosen = colour.upper()
            self.results_annotation_font_color.set(chosen)
            self._apply_annotation_style_to_selected("font_color", chosen)

    def _insert_annotation_token(self, token: str) -> None:
        entry = self._inline_text_entry
        if entry is not None and entry.winfo_exists():
            entry.insert(entry.index("insert"), token)
            entry.focus_set()
            return
        self._pending_text_template = token
        self._set_results_annotation_mode(
            "equation" if token.startswith("\\") or token[:1] in {"^", "_"} else "text"
        )

    def _show_results_annotation_width_menu(self) -> None:
        menu = tk.Menu(
            self,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        for value, label in (
            ("0.6", "Hairline"),
            ("1.0", "Thin"),
            ("1.5", "Medium"),
            ("2.5", "Thick"),
            ("4.0", "Very thick"),
        ):
            menu.add_radiobutton(
                label=f"{label}  ({value})",
                variable=self.results_annotation_line_width,
                value=value,
                command=lambda selected=value: self._set_results_annotation_line_width(
                    selected
                ),
            )
        self._post_results_ribbon_menu(menu)

    def _show_results_annotation_font_menu(self) -> None:
        menu = tk.Menu(
            self,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        for value in ("7", "8", "9", "10", "12", "14", "16", "18"):
            menu.add_radiobutton(
                label=f"{value} pt",
                variable=self.results_annotation_font_size,
                value=value,
                command=lambda selected=value: self._set_results_annotation_font_size(
                    selected
                ),
            )
        self._post_results_ribbon_menu(menu)

    def _post_results_ribbon_menu(
        self, menu: tk.Menu, owner: tk.Widget | None = None
    ) -> None:
        try:
            x = (
                self.results_design_ribbon.winfo_rootx()
                + self.results_design_ribbon.winfo_width()
            )
            y = (
                owner.winfo_rooty()
                if owner is not None
                else self.results_design_ribbon.winfo_pointery()
            )
            menu.tk_popup(x, y)
        finally:
            menu.grab_release()

    def _show_results_rotation_menu(self) -> None:
        menu = self._new_results_menu()
        for label, angle in (("90°", 90.0), ("180°", 180.0), ("270°", 270.0)):
            menu.add_command(
                label=label,
                command=lambda value=angle: self._set_results_rotation(value),
            )
        menu.add_separator()
        menu.add_command(label="Custom…", command=self._set_results_custom_rotation)
        self._post_results_ribbon_menu(menu)

    def _set_results_custom_rotation(self) -> None:
        spec = self._selected_annotation_spec()
        current = float(spec.get("rotation", 0.0)) if spec is not None else 0.0
        value = simpledialog.askfloat(
            "Rotate annotation",
            "Rotation angle (degrees):",
            initialvalue=current,
            minvalue=-360.0,
            maxvalue=360.0,
            parent=self,
        )
        if value is not None:
            self._set_results_rotation(float(value))

    def _set_results_rotation(self, angle: float) -> None:
        spec = self._selected_annotation_spec()
        if spec is None:
            return
        kind = str(spec.get("kind", "line"))
        if kind in {"hline", "vline"}:
            if kind == "hline":
                x1, x2 = self.results_axis.get_xlim()
                value = float(spec["value"])
                spec.update(kind="line", x1=x1, y1=value, x2=x2, y2=value)
            else:
                y1, y2 = self.results_axis.get_ylim()
                value = float(spec["value"])
                spec.update(kind="line", x1=value, y1=y1, x2=value, y2=y2)
            spec.pop("value", None)
        spec["rotation"] = float(angle) % 360.0
        self._redraw_results_graph()

    def _set_results_annotation_line_width(self, value: str) -> None:
        self.results_annotation_line_width.set(value)
        self._apply_annotation_style_to_selected("linewidth", float(value))

    def _set_results_annotation_font_size(self, value: str) -> None:
        self.results_annotation_font_size.set(value)
        self._apply_annotation_style_to_selected("fontsize", float(value))

    def _apply_annotation_style_to_selected(self, key: str, value: object) -> None:
        index = self._selected_annotation_index
        if index is None or not 0 <= index < len(self._results_annotation_specs):
            return
        self._results_annotation_specs[index][key] = value
        self._redraw_results_graph()

    def _set_results_annotation_mode(self, mode: str) -> None:
        if mode not in RESULT_ANNOTATION_MODES:
            return
        self.results_annotation_mode.set(mode)
        active_key = RESULT_ANNOTATION_MODE_GROUP.get(mode, mode)
        for key, button in self._results_annotation_buttons.items():
            active = key == active_key
            button.configure(
                relief="sunken" if active else "flat",
                background=PALETTE["selection"] if active else PALETTE["panel_alt"],
            )
        try:
            if mode == "select":
                cursor = "arrow"
            elif mode == "move":
                cursor = "fleur"
            elif mode in {"text", "equation"}:
                cursor = "xterm"
            else:
                cursor = "crosshair"
            self.results_canvas.get_tk_widget().configure(cursor=cursor)
        except tk.TclError:
            pass

    def _show_results_annotation_style_menu(self) -> None:
        menu = tk.Menu(
            self,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        menu.add_command(
            label="Colour…", command=self._choose_results_annotation_colour
        )
        width_menu = tk.Menu(menu, tearoff=False)
        for value in ("0.8", "1.2", "2.0", "3.0"):
            width_menu.add_radiobutton(
                label=value,
                variable=self.results_annotation_line_width,
                value=value,
            )
        menu.add_cascade(label="Line width", menu=width_menu)
        font_menu = tk.Menu(menu, tearoff=False)
        for value in ("8", "9", "10", "12", "14"):
            font_menu.add_radiobutton(
                label=value,
                variable=self.results_annotation_font_size,
                value=value,
            )
        menu.add_cascade(label="Text size", menu=font_menu)
        try:
            x = (
                self.results_design_ribbon.winfo_rootx()
                + self.results_design_ribbon.winfo_width()
            )
            y = self.results_design_ribbon.winfo_pointery()
            menu.tk_popup(x, y)
        finally:
            menu.grab_release()

    def _choose_results_annotation_colour(self) -> None:
        colour = colorchooser.askcolor(
            color=self.results_annotation_color.get(),
            parent=self,
            title="Choose annotation colour",
        )[1]
        if colour:
            chosen = colour.upper()
            self.results_annotation_color.set(chosen)
            self._apply_annotation_style_to_selected("color", chosen)

    def _annotation_line_width(self) -> float:
        try:
            return max(0.3, min(8.0, float(self.results_annotation_line_width.get())))
        except (TypeError, ValueError):
            return 1.2

    def _annotation_font_size(self) -> float:
        try:
            return max(6.0, min(36.0, float(self.results_annotation_font_size.get())))
        except (TypeError, ValueError):
            return 9.0

    def _annotation_style(self) -> dict[str, object]:
        return {
            "color": self.results_annotation_color.get() or PALETTE["text"],
            "fill_color": self.results_annotation_fill_color.get() or "none",
            "font_color": self.results_annotation_font_color.get() or PALETTE["text"],
            "text_background": self.results_annotation_text_background.get() or "none",
            "linewidth": self._annotation_line_width(),
            "linestyle": self.results_annotation_line_style.get() or "-",
            "arrow_style": self.results_annotation_arrow_style.get() or "Triangle",
            "fontsize": self._annotation_font_size(),
            "fontfamily": self.results_annotation_font_family.get() or "Segoe UI",
            "rotation": 0.0,
            "zorder": 10.0,
        }

    def _connect_results_annotation_events(self) -> None:
        self._annotation_connections = [
            self.results_canvas.mpl_connect(
                "button_press_event",
                self._results_annotation_press,
            ),
            self.results_canvas.mpl_connect(
                "motion_notify_event",
                self._results_annotation_motion,
            ),
            self.results_canvas.mpl_connect(
                "button_release_event",
                self._results_annotation_release,
            ),
        ]

    def _results_annotation_press(self, event) -> None:
        if (
            event.inaxes is not self.results_axis
            or event.xdata is None
            or event.ydata is None
        ):
            return
        if getattr(event, "button", None) == 3:
            self._results_context_point = (float(event.xdata), float(event.ydata))
            self._select_results_annotation(event, redraw=False)
            self._redraw_results_graph()
            self._show_results_context_menu(event)
            return
        if self._inline_text_entry is not None:
            self._commit_inline_text_editor()
        if str(getattr(self.results_toolbar, "mode", "")):
            return
        mode = self.results_annotation_mode.get()
        point = (float(event.xdata), float(event.ydata))
        if mode == "select":
            self._select_results_annotation(event)
            return
        if mode == "move":
            selected = self._select_results_annotation(event, redraw=False)
            if selected is not None:
                self._annotation_move_start = point
                self._annotation_move_snapshot = dict(
                    self._results_annotation_specs[selected]
                )
                self._redraw_results_graph()
            return
        if mode in {"text", "equation"}:
            self._start_inline_text_editor(event, point, equation=(mode == "equation"))
            return
        if mode in {"hline", "vline"}:
            spec = {
                "kind": mode,
                "value": point[1] if mode == "hline" else point[0],
            }
            spec.update(self._annotation_style())
            self._results_annotation_specs.append(spec)
            self._selected_annotation_index = len(self._results_annotation_specs) - 1
            self._redraw_results_graph()
            return
        if mode in RESULT_DRAG_ANNOTATION_MODES:
            self._annotation_drag_start = point
            self._draw_results_annotation_preview(point)

    def _start_inline_text_editor(
        self,
        event,
        point: tuple[float, float],
        *,
        equation: bool,
    ) -> None:
        self._cancel_inline_text_editor()
        canvas_widget = self.results_canvas.get_tk_widget()
        try:
            display_x, display_y = self.results_axis.transData.transform(point)
            x = int(display_x)
            y = int(canvas_widget.winfo_height() - display_y)
        except Exception:  # noqa: BLE001
            x = int(getattr(getattr(event, "guiEvent", None), "x", 10))
            y = int(getattr(getattr(event, "guiEvent", None), "y", 10))
        entry = tk.Entry(
            canvas_widget,
            relief="solid",
            borderwidth=1,
            highlightthickness=1,
            highlightbackground=PALETTE["primary"],
            highlightcolor=PALETTE["primary"],
            background="#FFFFFF",
            foreground=self.results_annotation_font_color.get(),
            insertbackground=PALETTE["text"],
            font=(
                self.results_annotation_font_family.get() or "Segoe UI",
                max(7, round(self._annotation_font_size())),
            ),
            width=26,
        )
        entry.place(x=x, y=y, anchor="nw")
        template = self._pending_text_template
        self._pending_text_template = ""
        if template:
            entry.insert(0, template)
        self._inline_text_entry = entry
        self._inline_text_point = point
        self._inline_text_equation = equation
        entry.bind(
            "<Return>", lambda _event: self._commit_inline_text_editor(), add="+"
        )
        entry.bind(
            "<Escape>", lambda _event: self._cancel_inline_text_editor(), add="+"
        )
        entry.focus_set()
        entry.icursor("end")

    def _commit_inline_text_editor(self) -> str:
        entry = self._inline_text_entry
        point = self._inline_text_point
        equation = self._inline_text_equation
        if entry is None or point is None:
            return "break"
        try:
            value = entry.get().strip()
        except tk.TclError:
            value = ""
        self._inline_text_entry = None
        self._inline_text_point = None
        self._inline_text_equation = False
        try:
            entry.destroy()
        except tk.TclError:
            pass
        if not value:
            return "break"
        math_like = equation or "\\" in value or "^{" in value or "_{" in value
        if math_like and not (value.startswith("$") and value.endswith("$")):
            value = f"${value}$"
        spec = {
            "kind": "equation" if equation else "text",
            "x": point[0],
            "y": point[1],
            "text": value,
        }
        spec.update(self._annotation_style())
        self._results_annotation_specs.append(spec)
        self._selected_annotation_index = len(self._results_annotation_specs) - 1
        self._redraw_results_graph()
        return "break"

    def _cancel_inline_text_editor(self) -> str:
        entry = self._inline_text_entry
        self._inline_text_entry = None
        self._inline_text_point = None
        self._inline_text_equation = False
        if entry is not None:
            try:
                entry.destroy()
            except tk.TclError:
                pass
        return "break"

    def _results_annotation_motion(self, event) -> None:
        if (
            event.inaxes is not self.results_axis
            or event.xdata is None
            or event.ydata is None
        ):
            return
        point = (float(event.xdata), float(event.ydata))
        if (
            self._annotation_move_start is not None
            and self._annotation_move_snapshot is not None
        ):
            index = self._selected_annotation_index
            if index is None or not 0 <= index < len(self._results_annotation_specs):
                return
            dx = point[0] - self._annotation_move_start[0]
            dy = point[1] - self._annotation_move_start[1]
            self._results_annotation_specs[index] = self._shift_annotation_spec(
                self._annotation_move_snapshot,
                dx,
                dy,
            )
            self._redraw_results_graph()
            return
        if self._annotation_drag_start is not None:
            self._draw_results_annotation_preview(point)

    def _results_annotation_release(self, event) -> None:
        if self._annotation_move_start is not None:
            self._annotation_move_start = None
            self._annotation_move_snapshot = None
            self._redraw_results_graph()
            return
        if self._annotation_drag_start is None:
            return
        start = self._annotation_drag_start
        self._annotation_drag_start = None
        self._remove_annotation_preview()
        if (
            event.inaxes is not self.results_axis
            or event.xdata is None
            or event.ydata is None
        ):
            self.results_canvas.draw_idle()
            return
        end = self._constrain_annotation_endpoint(
            self.results_annotation_mode.get(),
            start,
            (float(event.xdata), float(event.ydata)),
        )
        if start == end:
            return
        spec = {
            "kind": self.results_annotation_mode.get(),
            "x1": start[0],
            "y1": start[1],
            "x2": end[0],
            "y2": end[1],
        }
        spec.update(self._annotation_style())
        self._results_annotation_specs.append(spec)
        self._selected_annotation_index = len(self._results_annotation_specs) - 1
        self._redraw_results_graph()

    def _shift_annotation_spec(
        self,
        source: dict[str, object],
        dx: float,
        dy: float,
    ) -> dict[str, object]:
        spec = dict(source)
        kind = str(spec.get("kind", "line"))
        if kind in {"text", "equation", "clipboard_image"}:
            spec["x"] = float(source["x"]) + dx
            spec["y"] = float(source["y"]) + dy
        elif kind == "hline":
            spec["value"] = float(source["value"]) + dy
        elif kind == "vline":
            spec["value"] = float(source["value"]) + dx
        else:
            for key, delta in (("x1", dx), ("x2", dx), ("y1", dy), ("y2", dy)):
                spec[key] = float(source[key]) + delta
        return spec

    def _constrain_annotation_endpoint(
        self,
        kind: str,
        start: tuple[float, float],
        end: tuple[float, float],
    ) -> tuple[float, float]:
        if kind in {"horizontal_line"}:
            return end[0], start[1]
        if kind in {"vertical_line"}:
            return start[0], end[1]
        square_like = {"square", "circle", "filled_square", "filled_circle"}
        if kind not in square_like:
            return end
        start_display = self.results_axis.transData.transform(start)
        end_display = self.results_axis.transData.transform(end)
        dx = float(end_display[0] - start_display[0])
        dy = float(end_display[1] - start_display[1])
        size = max(abs(dx), abs(dy))
        constrained_display = (
            start_display[0] + (size if dx >= 0 else -size),
            start_display[1] + (size if dy >= 0 else -size),
        )
        constrained = self.results_axis.transData.inverted().transform(
            constrained_display
        )
        return float(constrained[0]), float(constrained[1])

    def _draw_results_annotation_preview(self, end: tuple[float, float]) -> None:
        if self._annotation_drag_start is None:
            return
        self._remove_annotation_preview()
        start = self._annotation_drag_start
        end = self._constrain_annotation_endpoint(
            self.results_annotation_mode.get(),
            start,
            end,
        )
        spec = {
            "kind": self.results_annotation_mode.get(),
            "x1": start[0],
            "y1": start[1],
            "x2": end[0],
            "y2": end[1],
        }
        spec.update(self._annotation_style())
        self._annotation_preview = self._create_results_annotation_artist(
            spec,
            selected=False,
            preview=True,
        )
        self.results_canvas.draw_idle()

    def _remove_annotation_preview(self) -> None:
        if self._annotation_preview is None:
            return
        try:
            self._annotation_preview.remove()
        except (ValueError, AttributeError):
            pass
        self._annotation_preview = None

    def _create_results_annotation_artist(
        self,
        spec: dict[str, object],
        *,
        selected: bool,
        preview: bool = False,
    ):
        kind = str(spec.get("kind", "line"))
        if kind == "box":
            kind = "filled_rectangle"
        base_colour = str(spec.get("color", PALETTE["text"]))
        edge_colour = PALETTE["primary"] if selected else base_colour
        font_colour = str(spec.get("font_color", base_colour))
        fill_colour = str(spec.get("fill_color", "none"))
        text_background = str(spec.get("text_background", "none"))
        linewidth = float(spec.get("linewidth", 1.2)) + (0.7 if selected else 0.0)
        linestyle = str(spec.get("linestyle", "-"))
        alpha = 0.62 if preview else 0.96
        picker = 5
        zorder = float(spec.get("zorder", 10.0))
        rotation = float(spec.get("rotation", 0.0)) % 360.0
        annotation_transform = None
        if (
            rotation
            and kind not in {"text", "equation", "hline", "vline"}
            and all(key in spec for key in ("x1", "y1", "x2", "y2"))
        ):
            centre_x = 0.5 * (float(spec["x1"]) + float(spec["x2"]))
            centre_y = 0.5 * (float(spec["y1"]) + float(spec["y2"]))
            annotation_transform = (
                Affine2D().rotate_deg_around(centre_x, centre_y, rotation)
                + self.results_axis.transData
            )

        if kind == "clipboard_image":
            artist = _clipboard_image_artist(self.results_axis, spec, selected=selected)
        elif kind in {"text", "equation"}:
            artist = self.results_axis.text(
                float(spec["x"]),
                float(spec["y"]),
                str(spec.get("text", "Text")),
                color=font_colour,
                fontsize=float(spec.get("fontsize", 9.0)),
                fontfamily=str(spec.get("fontfamily", "Segoe UI")),
                rotation=rotation,
                rotation_mode="anchor",
                alpha=alpha,
                picker=True,
                clip_on=True,
                zorder=zorder,
                bbox={
                    "facecolor": (
                        "none" if text_background == "none" else text_background
                    ),
                    "edgecolor": edge_colour if selected else "none",
                    "linewidth": 0.7 if selected else 0.0,
                    "alpha": 0.86,
                    "pad": 1.4,
                },
            )
        elif kind == "hline":
            artist = self.results_axis.axhline(
                float(spec["value"]),
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                zorder=zorder,
            )
        elif kind == "vline":
            artist = self.results_axis.axvline(
                float(spec["value"]),
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                zorder=zorder,
            )
        elif kind in {
            "arrow",
            "double_arrow",
            "elbow_arrow",
            "elbow_double_arrow",
            "curved_arrow",
            "curved_double_arrow",
        }:
            double_ended = kind in {
                "double_arrow",
                "elbow_double_arrow",
                "curved_double_arrow",
            }
            style_name = str(spec.get("arrow_style", "Triangle"))
            style_spec = next(
                (item for item in ARROW_STYLE_OPTIONS if item[0] == style_name),
                ARROW_STYLE_OPTIONS[1],
            )
            arrowstyle = style_spec[2] if double_ended else style_spec[1]
            connectionstyle = "arc3"
            if kind in {"elbow_arrow", "elbow_double_arrow"}:
                connectionstyle = "angle,angleA=0,angleB=90,rad=0"
            elif kind in {"curved_arrow", "curved_double_arrow"}:
                connectionstyle = "arc3,rad=0.28"
            artist = FancyArrowPatch(
                (float(spec["x1"]), float(spec["y1"])),
                (float(spec["x2"]), float(spec["y2"])),
                arrowstyle=arrowstyle,
                connectionstyle=connectionstyle,
                mutation_scale=11,
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                clip_on=True,
                zorder=zorder,
                transform=annotation_transform or self.results_axis.transData,
            )
            self.results_axis.add_patch(artist)
        elif kind in {"curve", "elbow_line"}:
            x1, x2 = float(spec["x1"]), float(spec["x2"])
            y1, y2 = float(spec["y1"]), float(spec["y2"])
            if kind == "curve":
                control = ((x1 + x2) / 2.0, (y1 + y2) / 2.0 + 0.25 * (y2 - y1 or 1.0))
                vertices = [(x1, y1), control, (x2, y2)]
                codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
            else:
                vertices = [(x1, y1), (x2, y1), (x2, y2)]
                codes = [MplPath.MOVETO, MplPath.LINETO, MplPath.LINETO]
            artist = PathPatch(
                MplPath(vertices, codes),
                fill=False,
                edgecolor=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                clip_on=True,
                zorder=zorder,
                transform=annotation_transform or self.results_axis.transData,
            )
            self.results_axis.add_patch(artist)
        elif kind in {
            "rectangle",
            "square",
            "roundrect",
            "filled_rectangle",
            "filled_square",
            "filled_roundrect",
            "ellipse",
            "circle",
            "filled_ellipse",
            "filled_circle",
            "triangle",
            "diamond",
            "filled_triangle",
            "filled_diamond",
        }:
            x1, x2 = float(spec["x1"]), float(spec["x2"])
            y1, y2 = float(spec["y1"]), float(spec["y2"])
            left, bottom = min(x1, x2), min(y1, y2)
            width, height = abs(x2 - x1), abs(y2 - y1)
            filled = kind.startswith("filled_") and fill_colour != "none"
            face = fill_colour if filled else "none"
            shape_kind = kind.removeprefix("filled_")
            common = dict(  # noqa: C408
                fill=filled,
                facecolor=face,
                edgecolor=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=0.34 if filled and not preview else alpha,
                picker=picker,
                clip_on=True,
                zorder=zorder,
                transform=annotation_transform or self.results_axis.transData,
            )
            if shape_kind in {"rectangle", "square"}:
                artist = Rectangle((left, bottom), width, height, **common)
            elif shape_kind == "roundrect":
                artist = FancyBboxPatch(
                    (left, bottom),
                    width,
                    height,
                    boxstyle="round,pad=0.02",
                    **common,
                )
            elif shape_kind in {"ellipse", "circle"}:
                artist = Ellipse(
                    ((x1 + x2) / 2.0, (y1 + y2) / 2.0), width, height, **common
                )
            elif shape_kind == "triangle":
                artist = Polygon(
                    [[(x1 + x2) / 2.0, y2], [x1, y1], [x2, y1]],
                    closed=True,
                    **common,
                )
            else:
                artist = Polygon(
                    [
                        [(x1 + x2) / 2.0, y2],
                        [x2, (y1 + y2) / 2.0],
                        [(x1 + x2) / 2.0, y1],
                        [x1, (y1 + y2) / 2.0],
                    ],
                    closed=True,
                    **common,
                )
            self.results_axis.add_patch(artist)
        else:
            artist = self.results_axis.plot(
                [float(spec["x1"]), float(spec["x2"])],
                [float(spec["y1"]), float(spec["y2"])],
                color=edge_colour,
                linewidth=linewidth,
                linestyle=linestyle,
                alpha=alpha,
                picker=picker,
                zorder=zorder,
                transform=annotation_transform or self.results_axis.transData,
            )[0]
        return artist

    def _draw_results_annotations(self) -> None:
        self._results_annotation_artists = []
        x_limits = self.results_axis.get_xlim()
        y_limits = self.results_axis.get_ylim()
        for index, spec in enumerate(self._results_annotation_specs):
            selected = index == self._selected_annotation_index
            artist = self._create_results_annotation_artist(spec, selected=selected)
            artist._matsas_annotation_index = index
            self._results_annotation_artists.append(artist)
        self.results_axis.set_xlim(x_limits)
        self.results_axis.set_ylim(y_limits)

    def _select_results_annotation(self, event, *, redraw: bool = True) -> int | None:
        selected: int | None = None
        for artist in reversed(self._results_annotation_artists):
            try:
                contains, _details = artist.contains(event)
            except Exception:  # noqa: BLE001
                contains = False
            if contains:
                selected = int(artist._matsas_annotation_index)
                break
        self._selected_annotation_index = selected
        if redraw:
            self._redraw_results_graph()
        return selected

    def _selected_annotation_spec(self) -> dict[str, object] | None:
        if not self._results_annotation_specs:
            return None
        index = self._selected_annotation_index
        if index is None or not 0 <= index < len(self._results_annotation_specs):
            index = len(self._results_annotation_specs) - 1
            self._selected_annotation_index = index
        return self._results_annotation_specs[index]

    def _strict_selected_results_annotation(self) -> dict[str, object] | None:
        index = self._selected_annotation_index
        if index is None or not 0 <= index < len(self._results_annotation_specs):
            return None
        return self._results_annotation_specs[index]

    def _copy_selected_results_annotation(self) -> str:
        spec = self._strict_selected_results_annotation()
        if spec is not None:
            _store_annotation_clipboard(self, spec)
        return "break"

    def _copy_results(self) -> str:
        if self._strict_selected_results_annotation() is not None:
            return self._copy_selected_results_annotation()
        return self._copy_results_plot_data()

    def _cut_selected_results_annotation(self) -> str:
        if self._strict_selected_results_annotation() is not None:
            self._copy_selected_results_annotation()
            self._delete_selected_results_annotation()
        return "break"

    def _paste_results(self) -> str:
        point = self._results_context_point
        if point is None:
            x1, x2 = self.results_axis.get_xlim()
            y1, y2 = self.results_axis.get_ylim()
            point = (0.5 * (x1 + x2), 0.5 * (y1 + y2))
        pasted = _clipboard_spec_at_point(self, point)
        if pasted is None:
            return "break"
        pasted.pop("axis_index", None)
        self._results_annotation_specs.append(pasted)
        self._selected_annotation_index = len(self._results_annotation_specs) - 1
        self._redraw_results_graph()
        return "break"

    def _paste_results_annotation(self) -> str:
        # Backwards-compatible method name used by saved UI automation/tests.
        return self._paste_results()

    def _duplicate_selected_results_annotation(self) -> str:
        spec = self._strict_selected_results_annotation()
        if spec is None:
            return "break"
        x1, x2 = self.results_axis.get_xlim()
        y1, y2 = self.results_axis.get_ylim()
        kind = str(spec.get("kind", "line"))
        if kind in {"text", "equation", "clipboard_image"}:
            anchor = (float(spec.get("x", 0.0)), float(spec.get("y", 0.0)))
        elif kind == "hline":
            anchor = (0.5 * (x1 + x2), float(spec.get("value", 0.0)))
        elif kind == "vline":
            anchor = (float(spec.get("value", 0.0)), 0.5 * (y1 + y2))
        else:
            anchor = (
                0.5 * (float(spec.get("x1", 0.0)) + float(spec.get("x2", 0.0))),
                0.5 * (float(spec.get("y1", 0.0)) + float(spec.get("y2", 0.0))),
            )
        point = (anchor[0] + 0.02 * (x2 - x1), anchor[1] + 0.02 * (y2 - y1))
        duplicated = _annotation_at_point(spec, point)
        duplicated.pop("axis_index", None)
        self._results_annotation_specs.append(duplicated)
        self._selected_annotation_index = len(self._results_annotation_specs) - 1
        self._redraw_results_graph()
        return "break"

    def _copy_results_plot_data(self) -> str:
        annotation_artists = set(self._results_annotation_artists)
        blocks: list[str] = []
        for index, line in enumerate(self.results_axis.lines, start=1):
            if line in annotation_artists:
                continue
            x = np.asarray(line.get_xdata(), dtype=object).ravel()
            y = np.asarray(line.get_ydata(), dtype=object).ravel()
            if x.size == 0 or y.size == 0:
                continue
            blocks.append(f"# line {index}: {line.get_label()}")
            blocks.append("x\ty")
            blocks.extend(f"{xv}\t{yv}" for xv, yv in zip(x, y, strict=False))
        if blocks:
            try:
                self.clipboard_clear()
                self.clipboard_append("\n".join(blocks))
                self.update_idletasks()
            except tk.TclError:
                pass
        return "break"

    def _show_results_context_menu(self, event) -> None:
        selected = self._strict_selected_results_annotation() is not None
        state = "normal" if selected else "disabled"
        menu = tk.Menu(
            self,
            tearoff=False,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            activebackground=PALETTE["selection"],
            activeforeground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        menu.add_command(label="Copy", command=self._copy_results)
        menu.add_command(
            label="Cut",
            command=self._cut_selected_results_annotation,
            state=state,
        )
        menu.add_command(label="Paste", command=self._paste_results)
        menu.add_command(
            label="Duplicate",
            command=self._duplicate_selected_results_annotation,
            state=state,
        )
        menu.add_command(
            label="Delete",
            command=self._delete_selected_results_annotation,
            state=state,
        )
        menu.add_separator()
        menu.add_command(
            label="Bring to front", command=self._bring_annotation_to_front, state=state
        )
        menu.add_command(
            label="Send to back", command=self._send_annotation_to_back, state=state
        )
        menu.add_separator()
        menu.add_command(label="Copy plot data", command=self._copy_results_plot_data)
        menu.add_command(
            label="Clear all",
            command=self._clear_results_annotations,
            state="normal" if self._results_annotation_specs else "disabled",
        )
        gui_event = getattr(event, "guiEvent", None)
        try:
            x_root = int(gui_event.x_root)
            y_root = int(gui_event.y_root)
        except (AttributeError, TypeError, ValueError):
            widget = self.results_canvas.get_tk_widget()
            x_root = widget.winfo_pointerx()
            y_root = widget.winfo_pointery()
        try:
            menu.tk_popup(x_root, y_root)
        finally:
            menu.grab_release()

    def _send_annotation_to_back(self) -> None:
        spec = self._selected_annotation_spec()
        if spec is not None:
            spec["zorder"] = 1.5
            self._redraw_results_graph()

    def _send_annotation_backward(self) -> None:
        spec = self._selected_annotation_spec()
        if spec is not None:
            spec["zorder"] = max(1.1, float(spec.get("zorder", 10.0)) - 1.0)
            self._redraw_results_graph()

    def _bring_annotation_forward(self) -> None:
        spec = self._selected_annotation_spec()
        if spec is not None:
            spec["zorder"] = float(spec.get("zorder", 10.0)) + 1.0
            self._redraw_results_graph()

    def _bring_annotation_to_front(self) -> None:
        spec = self._selected_annotation_spec()
        if spec is not None:
            maximum = max(
                (
                    float(item.get("zorder", 10.0))
                    for item in self._results_annotation_specs
                ),
                default=10.0,
            )
            spec["zorder"] = max(100.0, maximum + 1.0)
            self._redraw_results_graph()

    def _delete_selected_results_annotation(self) -> None:
        if not self._results_annotation_specs:
            return
        index = self._selected_annotation_index
        if index is None or not 0 <= index < len(self._results_annotation_specs):
            index = len(self._results_annotation_specs) - 1
        del self._results_annotation_specs[index]
        self._selected_annotation_index = None
        self._redraw_results_graph()

    def _clear_results_annotations(self) -> None:
        self._results_annotation_specs.clear()
        self._selected_annotation_index = None
        self._redraw_results_graph()

    @staticmethod
    def _available_result_metrics(source: str) -> tuple[str, ...]:
        return tuple(
            label
            for label, specification in RESULT_METRIC_SPECS.items()
            if source in specification["sources"]
        )

    @staticmethod
    def _available_result_properties(source: str) -> tuple[str, ...]:
        return tuple(
            label
            for label, specification in RESULT_PROPERTY_SPECS.items()
            if source in specification["sources"]
        )

    def _model_result_distribution_bases(self) -> set[str]:
        if self._results_data_provider is None:
            return set()
        try:
            profiles = list(self._results_data_provider("Scattering Models"))
        except Exception:  # noqa: BLE001
            return set()
        bases: set[str] = set()
        for profile in profiles:
            analysis = profile.model_analysis
            if analysis is None:
                continue
            model = (
                analysis.settings.get("model", {})
                if isinstance(analysis.settings, dict)
                else {}
            )
            basis = str(model.get("distribution_basis", DISTRIBUTION_BASIS_RADIUS))
            if basis in DISTRIBUTION_BASIS_OPTIONS:
                bases.add(basis)
        return bases

    def _dynamic_model_curve_labels(
        self, specification: dict[str, object]
    ) -> tuple[str, str, str]:
        bases = self._model_result_distribution_bases()
        if bases == {DISTRIBUTION_BASIS_DIAMETER}:
            property_name = "Equivalent-volume diameter (nm)"
            symbol = "D_v"
        elif bases == {DISTRIBUTION_BASIS_RADIUS} or not bases:
            property_name = "Equivalent-volume radius (nm)"
            symbol = "R_v"
        else:
            property_name = "Equivalent-volume radius (nm)"
            symbol = "selected size"
        y_attribute = str(specification.get("y_attribute", ""))
        if y_attribute == "differential_volume_fraction_per_nm":
            y_label = f"dΦ/d{symbol} (nm⁻¹)"
        elif y_attribute == "logarithmic_volume_distribution":
            y_label = f"dΦ/dlog₁₀{symbol}"
        elif y_attribute == "area_density_per_nm":
            y_label = f"Area density per {symbol} (m² cm⁻³ nm⁻¹)"
        elif y_attribute == "logarithmic_area_distribution":
            y_label = f"Area density per log₁₀{symbol}"
        else:
            y_label = str(specification.get("axis", "Result"))
        return property_name, str(RESULT_PROPERTY_SPECS[property_name]["axis"]), y_label

    def _update_results_selector_options(self, update_axis_text: bool = True) -> None:
        source = self.result_source_var.get()
        if source not in RESULT_SOURCE_OPTIONS:
            source = RESULT_SOURCE_OPTIONS[0]
            self.result_source_var.set(source)

        metrics = self._available_result_metrics(source)
        properties = self._available_result_properties(source)
        if hasattr(self, "result_metric_combo"):
            self.result_metric_combo.configure(values=metrics)
        if hasattr(self, "result_property_combo"):
            self.result_property_combo.configure(values=properties)

        if self.result_metric_var.get() not in metrics:
            default_metric = RESULT_DEFAULT_METRIC[source]
            self.result_metric_var.set(
                default_metric if default_metric in metrics else metrics[0]
            )
        metric_specification = RESULT_METRIC_SPECS[self.result_metric_var.get()]
        if str(metric_specification.get("kind")) == "model_curve":
            if bool(metric_specification.get("basis_dynamic")):
                curve_property, _x_axis, _y_axis = self._dynamic_model_curve_labels(
                    metric_specification
                )
            else:
                curve_property = str(
                    metric_specification.get(
                        "x_property", "Equivalent-volume radius (nm)"
                    )
                )
            if curve_property in properties:
                self.result_property_var.set(curve_property)
        elif self.result_property_var.get() not in properties or bool(
            RESULT_PROPERTY_SPECS.get(self.result_property_var.get(), {}).get(
                "curve_axis"
            )
        ):
            default_property = "Pressure (MPa)"
            self.result_property_var.set(
                default_property if default_property in properties else properties[0]
            )

        if update_axis_text:
            metric = self.result_metric_var.get()
            property_name = self.result_property_var.get()
            if str(metric_specification.get("kind")) == "model_curve" and bool(
                metric_specification.get("basis_dynamic")
            ):
                _property_name, x_axis_label, y_axis_label = (
                    self._dynamic_model_curve_labels(metric_specification)
                )
                self.results_graph_options["x_label"].set(x_axis_label)
                self.results_graph_options["y_label"].set(y_axis_label)
            else:
                self.results_graph_options["x_label"].set(
                    str(RESULT_PROPERTY_SPECS[property_name]["axis"])
                )
                self.results_graph_options["y_label"].set(
                    str(RESULT_METRIC_SPECS[metric]["axis"])
                )
            next_auto_title = f"{metric} vs {property_name}"
            current_title = self.results_graph_options["title_results"].get()
            if current_title in {"Results", self._results_auto_title}:
                self.results_graph_options["title_results"].set(next_auto_title)
            self._results_auto_title = next_auto_title

    def _result_source_changed(self, _event=None) -> None:
        self._update_results_selector_options()
        self._redraw_results_graph()

    def _result_selector_changed(self, _event=None) -> None:
        self._update_results_selector_options()
        self._redraw_results_graph()

    def set_results_data_provider(
        self,
        provider: Callable[[str], list[SANSProfile]],
    ) -> None:
        self._results_data_provider = provider
        self._redraw_results_graph()

    def _workspace_tab_changed(self, _event=None) -> None:
        try:
            selected = self.workspace.select()
        except tk.TclError:
            return
        if selected == str(self.results_graph_tab):
            self._redraw_results_graph()

    @staticmethod
    def _finite_float(value: object) -> float | None:
        try:
            number = float(value)
        except (TypeError, ValueError):
            return None
        return number if np.isfinite(number) else None

    def _result_metric_value(
        self,
        profile: SANSProfile,
        specification: dict[str, object],
    ) -> tuple[float | None, float | None]:
        kind = str(specification["kind"])
        key = str(specification["key"])
        value: object = None
        uncertainty: object = None
        uncertainty_key = specification.get("uncertainty")
        if kind == "classic_result":
            classic = _classic_outputs_for(profile)
            if classic is None:
                return None, None
            scalars = classic["scalars"]
            return self._finite_float(scalars.get(key)), self._finite_float(
                scalars.get(str(uncertainty_key)) if uncertainty_key else None
            )
        if kind in {"model_result", "model_statistic"}:
            model_analysis = profile.model_analysis
            if model_analysis is None:
                return None, None
            if kind == "model_result":
                value = model_analysis.results.get(key)
                if uncertainty_key:
                    uncertainty = model_analysis.results.get(str(uncertainty_key))
            else:
                value = model_analysis.statistics.get(key)
        else:
            analysis = profile.analysis
            if analysis is None:
                return None, None
            if kind == "result":
                value = analysis.results.get(key)
            elif kind == "analysis":
                value = getattr(analysis, key, None)
            elif kind == "fit":
                fit = getattr(analysis, str(specification["fit"]), None)
                if fit is not None and fit.success:
                    value = fit.values.get(key)
            if uncertainty_key:
                if kind == "result":
                    uncertainty = analysis.results.get(str(uncertainty_key))
                elif kind == "analysis":
                    uncertainty = getattr(analysis, str(uncertainty_key), None)
        return self._finite_float(value), self._finite_float(uncertainty)

    def _collect_results_graph_rows(self) -> list[dict[str, object]]:
        if self._results_data_provider is None:
            return []
        source = self.result_source_var.get()
        metric_name = self.result_metric_var.get()
        property_name = self.result_property_var.get()
        metric_spec = RESULT_METRIC_SPECS[metric_name]
        property_spec = RESULT_PROPERTY_SPECS[property_name]
        try:
            profiles = list(self._results_data_provider(source))
        except Exception:  # noqa: BLE001
            return []

        rows: list[dict[str, object]] = []
        for index, profile in enumerate(profiles):
            metric_kind = str(metric_spec["kind"])
            if metric_kind.startswith("model_") or metric_kind == "classic_result":
                if profile.model_analysis is None:
                    continue
            elif profile.analysis is None:
                continue
            attribute = property_spec["attribute"]
            if attribute is None:
                x_value = float(index + 1)
            else:
                x_value = self._finite_float(getattr(profile, str(attribute), None))
            y_value, y_uncertainty = self._result_metric_value(profile, metric_spec)
            if x_value is None or y_value is None:
                continue
            if self.results_graph_options["x_scale"].get() == "Log" and x_value <= 0:
                continue
            if self.results_graph_options["y_scale"].get() == "Log" and y_value <= 0:
                continue
            rows.append(
                {
                    "profile": profile,
                    "name": profile.name,
                    "x": float(x_value),
                    "y": float(y_value),
                    "dy": y_uncertainty,
                }
            )
        rows.sort(key=lambda row: (float(row["x"]), str(row["name"])))
        return rows

    def _draw_model_curve_results(self, specification: dict[str, object]) -> None:
        options = self.results_graph_options
        if self._results_data_provider is None:
            profiles: list[SANSProfile] = []
        else:
            try:
                profiles = list(self._results_data_provider("Scattering Models"))
            except Exception:  # noqa: BLE001
                profiles = []
        x_attribute = str(specification["x_attribute"])
        y_attribute = str(specification["y_attribute"])
        plotted = 0
        for index, profile in enumerate(profiles):
            analysis = profile.model_analysis
            if analysis is None:
                continue
            if bool(specification.get("classic")):
                classic = _classic_outputs_for(profile)
                if classic is None:
                    continue
                x_values = np.asarray(classic["arrays"][x_attribute], dtype=float)
                y_values = np.asarray(classic["arrays"][y_attribute], dtype=float)
            elif bool(specification.get("basis_dynamic")) and x_attribute == "radius_nm":
                x_values = distribution_size_centres_nm(analysis)
            else:
                x_values = np.asarray(getattr(analysis, x_attribute), dtype=float)
            if bool(specification.get("classic")):
                pass
            elif (
                bool(specification.get("basis_dynamic"))
                and y_attribute == "differential_volume_fraction_per_nm"
            ):
                y_values = distribution_differential_volume_per_nm(analysis)
            elif (
                bool(specification.get("basis_dynamic"))
                and y_attribute == "area_density_per_nm"
            ):
                y_values = distribution_area_density_per_nm(analysis)
            else:
                y_values = np.asarray(getattr(analysis, y_attribute), dtype=float)
            if x_values.shape != y_values.shape:
                continue
            mask = np.isfinite(x_values) & np.isfinite(y_values)
            if options["x_scale"].get() == "Log":
                mask &= x_values > 0
            if options["y_scale"].get() == "Log":
                mask &= y_values > 0
            if not np.any(mask):
                continue
            colour = self._profile_color(index, max(len(profiles), 1), options)
            line_colour = self._series_colour(
                colour, "line_color_mode", "line_color", options
            )
            marker_colour = self._series_colour(
                colour, "marker_color_mode", "marker_color", options
            )
            marker_style = MARKER_STYLE_MAP.get(options["marker_style"].get(), "")
            self.results_axis.plot(
                x_values[mask],
                y_values[mask],
                linestyle=self._style_value("line_style", "-", options),
                linewidth=self._graph_float("line_width", 0.9, 0.3, 4.0, options),
                alpha=self._graph_alpha("line_alpha", 100.0, options),
                color=line_colour,
                marker=marker_style,
                markersize=self._graph_float("marker_size", 2.4, 0.0, 12.0, options),
                markerfacecolor=marker_colour,
                markeredgecolor=options["marker_edge_color"].get() or marker_colour,
                markeredgewidth=self._graph_float(
                    "marker_edge_width", 0.0, 0.0, 5.0, options
                ),
                label=f"{profile.name} · {analysis.model_name}",
            )
            plotted += 1
        self._results_graph_rows = []
        if plotted == 0:
            if options["x_scale"].get() == "Log":
                self.results_axis.set_xlim(1e-3, 1e0)
            else:
                self.results_axis.set_xlim(0.0, 1.0)
            if options["y_scale"].get() == "Log":
                self.results_axis.set_ylim(1e-3, 1e0)
            else:
                self.results_axis.set_ylim(0.0, 1.0)
            self.results_axis.text(
                0.5,
                0.5,
                "Analyse Scattering Models profiles to display this result",
                transform=self.results_axis.transAxes,
                ha="center",
                va="center",
                fontsize=8,
                color=PALETTE["muted"],
            )
        self._apply_legend(
            self.results_axis,
            options,
            self.results_legend_on,
            self.results_legend_location,
        )
        self._apply_axis_limits(self.results_axis, options)
        self._draw_matsas_logo(self.results_axis, options)
        self._draw_results_annotations()
        self.results_canvas.draw_idle()

    def _redraw_results_graph(self) -> None:
        if not hasattr(self, "results_axis"):
            return
        self._update_results_selector_options(update_axis_text=False)
        options = self.results_graph_options
        self.results_figure.set_facecolor(
            options["figure_background"].get() or PALETTE["plot_bg"]
        )
        self._prepare_axis(
            self.results_axis,
            options["title_results"].get(),
            options,
        )
        metric_specification = RESULT_METRIC_SPECS[self.result_metric_var.get()]
        if str(metric_specification.get("kind")) == "model_curve":
            self._draw_model_curve_results(metric_specification)
            return
        rows = self._collect_results_graph_rows()
        self._results_graph_rows = rows
        if not rows:
            if options["x_scale"].get() == "Log":
                self.results_axis.set_xlim(1e-3, 1e0)
            else:
                self.results_axis.set_xlim(0.0, 1.0)
            if options["y_scale"].get() == "Log":
                self.results_axis.set_ylim(1e-3, 1e0)
            else:
                self.results_axis.set_ylim(0.0, 1.0)
            self.results_axis.text(
                0.5,
                0.5,
                "Analyse profiles with the selected properties to build a results graph",
                transform=self.results_axis.transAxes,
                ha="center",
                va="center",
                fontsize=8,
                color=PALETTE["muted"],
            )
            self._apply_axis_limits(self.results_axis, options)
            self._draw_matsas_logo(self.results_axis, options)
            self._draw_results_annotations()
            self.results_canvas.draw_idle()
            return

        x_values = np.asarray([row["x"] for row in rows], dtype=float)
        y_values = np.asarray([row["y"] for row in rows], dtype=float)
        uncertainties = np.asarray(
            [float(row["dy"]) if row["dy"] is not None else np.nan for row in rows],
            dtype=float,
        )
        colour = self._profile_color(0, 1, options)
        line_colour = self._series_colour(
            colour,
            "line_color_mode",
            "line_color",
            options,
        )
        marker_colour = self._series_colour(
            colour,
            "marker_color_mode",
            "marker_color",
            options,
        )
        marker_edge_colour = options["marker_edge_color"].get() or marker_colour
        line_style = (
            self._style_value("line_style", "-", options)
            if self.results_display_vars["connect_points"].get()
            else "None"
        )
        marker_style = MARKER_STYLE_MAP.get(options["marker_style"].get(), "o")
        if not marker_style:
            marker_style = "o"
        self.results_axis.plot(
            x_values,
            y_values,
            linestyle=line_style,
            linewidth=self._graph_float("line_width", 0.9, 0.3, 4.0, options),
            alpha=self._graph_alpha("line_alpha", 100.0, options),
            color=line_colour,
            marker=marker_style,
            markersize=self._graph_float("marker_size", 4.0, 0.0, 12.0, options),
            markerfacecolor=marker_colour,
            markeredgecolor=marker_edge_colour,
            markeredgewidth=self._graph_float(
                "marker_edge_width", 0.0, 0.0, 5.0, options
            ),
            label=self.result_metric_var.get(),
        )

        valid_uncertainty = np.isfinite(uncertainties) & (uncertainties >= 0)
        if self.results_display_vars["uncertainty_bars"].get() and np.any(
            valid_uncertainty
        ):
            error_values = np.where(valid_uncertainty, uncertainties, 0.0)
            self.results_axis.errorbar(
                x_values,
                y_values,
                yerr=error_values,
                fmt="none",
                ecolor=line_colour,
                elinewidth=max(
                    0.5,
                    self._graph_float("line_width", 0.9, 0.3, 4.0, options) * 0.8,
                ),
                capsize=2.5,
                alpha=0.7,
                label="_nolegend_",
            )

        if (
            self.results_display_vars["linear_trend"].get()
            and x_values.size >= 2
            and np.unique(x_values).size >= 2
        ):
            coefficients = np.polyfit(x_values, y_values, 1)
            trend_x = np.linspace(float(x_values.min()), float(x_values.max()), 120)
            trend_y = np.polyval(coefficients, trend_x)
            fit_colour = self._series_colour(
                colour,
                "fit_color_mode",
                "fit_color",
                options,
            )
            self.results_axis.plot(
                trend_x,
                trend_y,
                linestyle=self._style_value("guinier_style", "--", options),
                linewidth=self._graph_float("fit_line_width", 1.1, 0.3, 6.0, options),
                color=fit_colour,
                alpha=self._graph_alpha("fit_alpha", 95.0, options),
                label="Linear trend",
            )

        show_names = self.results_label_vars["sample_names"].get()
        show_values = self.results_label_vars["point_values"].get()
        if show_names or show_values:
            box_alpha = max(
                0.25,
                1.0 - self._graph_alpha("range_transparency", 97.0, options),
            )
            for row in rows:
                pieces: list[str] = []
                if show_names:
                    pieces.append(str(row["name"]))
                if show_values:
                    pieces.append(f'{float(row["y"]):.5g}')
                self.results_axis.annotate(
                    " · ".join(pieces),
                    (float(row["x"]), float(row["y"])),
                    xytext=(4, 5),
                    textcoords="offset points",
                    fontsize=self._graph_float(
                        "label_font_size", 8.0, 6.0, 24.0, options
                    ),
                    fontfamily=options["label_font_family"].get()
                    or "Segoe UI Semibold",
                    color=options["label_font_color"].get(),
                    clip_on=True,
                    bbox={
                        "facecolor": options["label_box_face_color"].get(),
                        "edgecolor": options["label_box_edge_color"].get(),
                        "linewidth": self._graph_float(
                            "label_box_edge_width", 0.5, 0.0, 5.0, options
                        ),
                        "alpha": box_alpha,
                        "pad": 1.2,
                    },
                )

        if self.results_label_vars["selection_summary"].get():
            self.results_axis.text(
                0.01,
                0.99,
                (
                    f"{self.result_source_var.get()}\n"
                    f"N = {len(rows)}\n"
                    f"Y: {self.result_metric_var.get()}\n"
                    f"X: {self.result_property_var.get()}"
                ),
                transform=self.results_axis.transAxes,
                ha="left",
                va="top",
                fontsize=7,
                color=options["label_font_color"].get(),
                bbox={
                    "facecolor": options["label_box_face_color"].get(),
                    "edgecolor": options["label_box_edge_color"].get(),
                    "linewidth": self._graph_float(
                        "label_box_edge_width", 0.5, 0.0, 5.0, options
                    ),
                    "alpha": 0.92,
                    "pad": 2.5,
                },
            )

        self.results_axis.margins(x=0.08, y=0.12)
        self._apply_legend(
            self.results_axis,
            options,
            self.results_legend_on,
            self.results_legend_location,
        )
        self._apply_axis_limits(self.results_axis, options)
        self._draw_matsas_logo(self.results_axis, options)
        self._draw_results_annotations()
        self.results_canvas.draw_idle()

    def save_results_graph_data(self) -> None:
        self._redraw_results_graph()
        if not self._results_graph_rows:
            messagebox.showinfo(
                "No results graph data",
                "No analysed profiles contain both selected quantities.",
                parent=self,
            )
            return
        path = filedialog.asksaveasfilename(
            parent=self,
            title="Save results graph data",
            defaultextension=".txt",
            filetypes=(("Text data", "*.txt"), ("All files", "*.*")),
            initialfile="MATSAS_results_graph.txt",
        )
        if not path:
            return
        try:
            with Path(path).open("w", encoding="utf-8") as handle:
                handle.write("MATSAS results graph data\n")
                handle.write(f"Source: {self.result_source_var.get()}\n")
                handle.write(f"Y result: {self.result_metric_var.get()}\n")
                handle.write(f"X property: {self.result_property_var.get()}\n\n")
                handle.write("profile, x, y, y_uncertainty\n")
                for row in self._results_graph_rows:
                    uncertainty = (
                        "" if row["dy"] is None else f'{float(row["dy"]):.12g}'
                    )
                    handle.write(
                        f'{row["name"]}, {float(row["x"]):.12g}, '
                        f'{float(row["y"]):.12g}, {uncertainty}\n'
                    )
            messagebox.showinfo(
                "Results graph data saved",
                f"Results graph data were saved to:\n{path}",
                parent=self,
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror(
                "Save results graph data failed", str(exc), parent=self
            )

    def _set_result_zoom(self, percent: float) -> None:
        percent = min(200.0, max(50.0, percent))
        self._result_font_scale = percent / 100.0
        size = max(4, round(8 * self._result_font_scale))
        self.result_text.configure(font=("Segoe UI", size))
        self.result_zoom_var.set(f"{round(percent):d}%")

    def _change_result_font(self, delta: float) -> None:
        self._set_result_zoom(self._result_font_scale * 100.0 + delta * 100.0)

    def _apply_result_zoom(self, _event=None) -> str:
        try:
            value = float(self.result_zoom_var.get().strip().replace("%", ""))
        except ValueError:
            value = self._result_font_scale * 100.0
        self._set_result_zoom(value)
        return "break"

    def _save_results_text(self) -> None:
        text = self.result_text.get("1.0", "end-1c")
        if not text.strip():
            messagebox.showinfo(
                "No results", "There are no displayed results to save.", parent=self
            )
            return
        path = filedialog.asksaveasfilename(
            parent=self,
            title="Save displayed results",
            defaultextension=".txt",
            filetypes=(("Text file", "*.txt"), ("All files", "*.*")),
            initialfile="MATSAS_results.txt",
        )
        if not path:
            return
        try:
            Path(path).write_text(text + "\n", encoding="utf-8")
            messagebox.showinfo(
                "Results saved", f"Results were saved to:\n{path}", parent=self
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Save results failed", str(exc), parent=self)

    @property
    def _all_axes(self) -> tuple:
        return (
            self.compare_original_axis,
            self.compare_corrected_axis,
            self.original_axis,
            self.corrected_axis,
        )

    def _graph_float(
        self,
        key: str,
        default: float,
        minimum: float,
        maximum: float,
        options: dict[str, tk.Variable] | None = None,
    ) -> float:
        graph_options = options or self.graph_options
        try:
            value = float(graph_options[key].get())
        except (ValueError, TypeError):
            value = default
        return min(maximum, max(minimum, value))

    def _graph_alpha(
        self,
        key: str,
        default_percent: float,
        options: dict[str, tk.Variable] | None = None,
    ) -> float:
        return self._graph_float(key, default_percent, 0.0, 100.0, options) / 100.0

    def _style_value(
        self,
        key: str,
        fallback: str = "-",
        options: dict[str, tk.Variable] | None = None,
    ) -> str:
        graph_options = options or self.graph_options
        return LINE_STYLE_MAP.get(str(graph_options[key].get()), fallback)

    def _series_colour(
        self,
        series_colour: str,
        mode_key: str,
        custom_key: str,
        options: dict[str, tk.Variable] | None = None,
    ) -> str:
        graph_options = options or self.graph_options
        return (
            graph_options[custom_key].get()
            if graph_options[mode_key].get() == "Custom"
            else series_colour
        )

    def _axis_precision(self, options: dict[str, tk.Variable], key: str) -> int:
        try:
            return min(12, max(0, int(float(options[key].get()))))
        except (ValueError, TypeError):
            return 6

    def _apply_axis_number_format(
        self, axis, options: dict[str, tk.Variable], prefix: str
    ) -> None:
        mode = str(options[f"{prefix}_number_format"].get() or "General")
        precision = self._axis_precision(options, f"{prefix}_number_precision")
        target = axis.xaxis if prefix == "x" else axis.yaxis
        scale = axis.get_xscale() if prefix == "x" else axis.get_yscale()
        if mode == "Scientific":
            target.set_major_formatter(FormatStrFormatter(f"%.{precision}e"))
        elif mode == "Fixed":
            target.set_major_formatter(FormatStrFormatter(f"%.{precision}f"))
        elif mode == "Engineering":
            target.set_major_formatter(EngFormatter(places=precision))
        elif scale == "log":
            target.set_major_formatter(LogFormatterSciNotation())
        else:
            formatter = ScalarFormatter(useOffset=True, useMathText=False)
            formatter.set_powerlimits((-4, 5))
            target.set_major_formatter(formatter)

    @staticmethod
    def _graph_limit(options: dict[str, tk.Variable], key: str) -> float | None:
        try:
            value = str(options[key].get()).strip()
            return None if not value else float(value)
        except (ValueError, TypeError):
            return None

    def _apply_axis_limits(
        self, axis, options: dict[str, tk.Variable] | None = None
    ) -> None:
        graph_options = options or self.graph_options
        x_min = self._graph_limit(graph_options, "x_min")
        x_max = self._graph_limit(graph_options, "x_max")
        y_min = self._graph_limit(graph_options, "y_min")
        y_max = self._graph_limit(graph_options, "y_max")
        if x_min is not None or x_max is not None:
            current_min, current_max = axis.get_xlim()
            lower = current_min if x_min is None else x_min
            upper = current_max if x_max is None else x_max
            if lower < upper and (axis.get_xscale() != "log" or lower > 0):
                axis.set_xlim(lower, upper)
        if y_min is not None or y_max is not None:
            current_min, current_max = axis.get_ylim()
            lower = current_min if y_min is None else y_min
            upper = current_max if y_max is None else y_max
            if lower < upper and (axis.get_yscale() != "log" or lower > 0):
                axis.set_ylim(lower, upper)

    def _draw_matsas_logo(
        self, axis, options: dict[str, tk.Variable] | None = None
    ) -> None:
        graph_options = options or self.graph_options
        if not bool(graph_options["logo_on"].get()):
            return
        try:
            if self._matsas_logo_array is None:
                self._matsas_logo_array = mpl_image.imread(
                    resource_path("assets/matsas_logo.png")
                )
            transparency = self._graph_float(
                "logo_transparency", 15.0, 0.0, 100.0, graph_options
            )
            size = self._graph_float("logo_size", 100.0, 40.0, 200.0, graph_options)
            alpha = 1.0 - transparency / 100.0
            location = str(graph_options["logo_location"].get() or "Right bottom")
            positions = {
                "Left top": ((0.02, 0.98), (0.0, 1.0)),
                "Right top": ((0.98, 0.98), (1.0, 1.0)),
                "Left bottom": ((0.02, 0.02), (0.0, 0.0)),
                "Right bottom": ((0.98, 0.02), (1.0, 0.0)),
                "Centre": ((0.5, 0.5), (0.5, 0.5)),
                "Auto": ((0.98, 0.02), (1.0, 0.0)),
            }
            xy, alignment = positions.get(location, positions["Right bottom"])
            image_box = OffsetImage(self._matsas_logo_array, zoom=0.075 * size / 100.0)
            image_box.image.set_alpha(alpha)
            artist = AnnotationBbox(
                image_box,
                xy,
                xycoords="axes fraction",
                box_alignment=alignment,
                frameon=False,
                pad=0.0,
                annotation_clip=False,
            )
            artist.set_zorder(2.2)
            axis.add_artist(artist)
        except Exception:  # noqa: BLE001
            return

    def _prepare_axis(
        self,
        axis,
        title: str,
        options: dict[str, tk.Variable] | None = None,
    ) -> None:
        graph_options = options or self.graph_options
        axis.clear()
        axis.set_facecolor(graph_options["axes_background"].get() or PALETTE["plot_bg"])
        axis.set_xscale("log" if graph_options["x_scale"].get() == "Log" else "linear")
        axis.set_yscale("log" if graph_options["y_scale"].get() == "Log" else "linear")
        font_family = graph_options["font_family"].get() or "Segoe UI"
        font_size = self._graph_float("font_size", 11.0, 6.0, 18.0, graph_options)
        tick_family = graph_options["tick_font_family"].get() or font_family
        tick_size = self._graph_float("tick_font_size", 10.0, 5.0, 18.0, graph_options)
        title_family = graph_options["title_font_family"].get() or font_family
        title_size = self._graph_float("title_size", 11.0, 7.0, 22.0, graph_options)
        axis.set_xlabel(
            graph_options["x_label"].get(),
            fontsize=font_size,
            fontfamily=font_family,
            color=graph_options["font_color"].get(),
        )
        axis.set_ylabel(
            graph_options["y_label"].get(),
            fontsize=font_size,
            fontfamily=font_family,
            color=graph_options["font_color"].get(),
        )
        title_text = str(title or "").strip()
        axis.title.set_visible(bool(title_text))
        axis.set_title(
            title_text,
            fontsize=title_size,
            fontweight="normal",
            fontfamily=title_family,
            color=graph_options["title_font_color"].get(),
            pad=7 if title_text else 0,
        )
        axis.tick_params(
            axis="both",
            which="both",
            labelsize=tick_size,
            colors=graph_options["tick_font_color"].get(),
            width=0.6,
        )
        for label in (*axis.get_xticklabels(), *axis.get_yticklabels()):
            label.set_fontfamily(tick_family)
        self._apply_axis_number_format(axis, graph_options, "x")
        self._apply_axis_number_format(axis, graph_options, "y")
        if graph_options["grid_major"].get():
            axis.grid(
                True,
                which="major",
                color=graph_options["major_grid_color"].get(),
                linewidth=self._graph_float(
                    "major_grid_width", 0.55, 0.1, 5.0, graph_options
                ),
                linestyle=self._style_value("major_grid_style", "-", graph_options),
            )
        if graph_options["grid_minor"].get():
            axis.grid(
                True,
                which="minor",
                color=graph_options["minor_grid_color"].get(),
                linewidth=self._graph_float(
                    "minor_grid_width", 0.4, 0.1, 5.0, graph_options
                ),
                linestyle=self._style_value("minor_grid_style", "-", graph_options),
            )
        for spine in axis.spines.values():
            spine.set_color(graph_options["spine_color"].get())
            spine.set_linewidth(
                self._graph_float("spine_width", 0.7, 0.1, 5.0, graph_options)
            )

    def _prepare_axes(self) -> None:
        figure_background = (
            self.graph_options["figure_background"].get() or PALETTE["plot_bg"]
        )
        for figure in (
            self.compare_figure,
            self.original_figure,
            self.corrected_figure,
        ):
            figure.set_facecolor(figure_background)
        self._prepare_axis(
            self.compare_original_axis,
            self.graph_options["title_compare_measured"].get(),
        )
        self._prepare_axis(
            self.compare_corrected_axis,
            self.graph_options["title_compare_analysed"].get(),
        )
        self._prepare_axis(
            self.original_axis, self.graph_options["title_measured"].get()
        )
        self._prepare_axis(
            self.corrected_axis, self.graph_options["title_analysed"].get()
        )

    def _profile_color(
        self,
        index: int,
        count: int,
        options: dict[str, tk.Variable] | None = None,
    ) -> str:
        graph_options = options or self.graph_options
        scheme = graph_options["palette"].get()
        automatic = [
            "#1F77B4",
            "#D95F02",
            "#2CA02C",
            "#9467BD",
            "#8C564B",
            "#E377C2",
            "#17BECF",
            "#BCBD22",
        ]
        tableau = [
            "#4E79A7",
            "#F28E2B",
            "#E15759",
            "#76B7B2",
            "#59A14F",
            "#EDC948",
            "#B07AA1",
            "#FF9DA7",
            "#9C755F",
            "#BAB0AC",
        ]
        colorblind = [
            "#0072B2",
            "#E69F00",
            "#009E73",
            "#D55E00",
            "#CC79A7",
            "#56B4E9",
            "#F0E442",
            "#000000",
        ]
        monochrome = ["#1E2E3A", "#405565", "#647887", "#8797A3", "#A8B4BC"]
        if scheme == "Monochrome":
            colors = monochrome
        elif scheme == "Tableau":
            colors = tableau
        elif scheme == "Colorblind":
            colors = colorblind
        elif scheme in {"Viridis", "Plasma", "Cividis", "Magma", "Inferno"}:
            try:
                from matplotlib import colormaps

                cmap = colormaps[scheme.lower()]
                position = 0.15 if count <= 1 else 0.1 + 0.8 * index / max(count - 1, 1)
                return cmap(position)
            except Exception:  # noqa: BLE001
                colors = automatic
        else:
            colors = automatic
        return colors[index % len(colors)]

    def _redraw_display_options(self) -> None:
        self.show_profiles(self._shown_profiles)

    def _draw_standard_annotations(self) -> None:
        for controller_name in (
            "compare_annotations",
            "measured_annotations",
            "analysed_annotations",
        ):
            controller = getattr(self, controller_name, None)
            if controller is not None:
                controller.draw()

    @staticmethod
    def _report_value(value: object) -> str:
        if isinstance(value, (float, np.floating)):
            number = float(value)
            return f"{number:.8g}" if np.isfinite(number) else "not available"
        if isinstance(value, (int, np.integer, bool)):
            return str(value)
        if value is None:
            return "not available"
        if isinstance(value, (list, tuple, np.ndarray)):
            array = np.asarray(value)
            if array.ndim == 0:
                return str(array.item())
            return f"{array.size} values"
        if isinstance(value, dict):
            return f"{len(value)} recorded fields"
        return str(value)

    def _model_report(self, profile: SANSProfile) -> str:
        analysis = profile.model_analysis
        heading = f"{profile.name}\n{'─' * min(72, max(14, len(profile.name)))}"
        if analysis is None:
            preview = self._model_preprocessed.get(id(profile))
            if preview is None:
                return heading + "\nLoaded but not analysed."
            lines = [
                "Pre-processing applied; model fitting has not been run.",
                f"Retained points: {preview.q.size}",
                f"Background (cm⁻¹): {preview.background:.8g}",
                f"Background uncertainty (cm⁻¹): {preview.background_uncertainty:.8g}",
            ]
            if preview.warnings:
                lines.extend(f"Warning: {warning}" for warning in preview.warnings)
            return heading + "\n" + "\n".join(lines)

        lines = [
            f"Model: {analysis.model_name}",
            f"Fitting algorithm: {analysis.algorithm}",
            "",
            "RESULTS",
        ]
        for key in sorted(analysis.results):
            lines.append(f"{key}: {self._report_value(analysis.results[key])}")
        lines.extend(("", "STATISTICS"))
        for key in sorted(analysis.statistics):
            value = analysis.statistics[key]
            if isinstance(value, dict):
                scalar_items = {
                    subkey: subvalue
                    for subkey, subvalue in value.items()
                    if not isinstance(subvalue, (dict, list, tuple, np.ndarray))
                }
                if scalar_items:
                    lines.append(f"{key}:")
                    lines.extend(
                        f"  {subkey}: {self._report_value(subvalue)}"
                        for subkey, subvalue in sorted(scalar_items.items())
                    )
                else:
                    lines.append(f"{key}: {self._report_value(value)}")
            else:
                lines.append(f"{key}: {self._report_value(value)}")
        lines.extend(("", "WARNINGS"))
        lines.extend(analysis.warnings or ["None"])
        return heading + "\n" + "\n".join(lines)

    def show_model_preprocessed(
        self,
        profiles: Iterable[SANSProfile],
        preprocessing: PDSPPreprocessingSettings,
    ) -> None:
        shown = _unique_profiles(profiles)
        if not shown:
            return
        for profile in shown:
            self._model_preprocessed[id(profile)] = prepare_pdsp_data(
                profile, preprocessing
            )
        self.show_profiles(shown)
        try:
            self.workspace.select(2)
        except tk.TclError:
            pass

    def clear_model_preprocessed(
        self, profiles: Iterable[SANSProfile] | None = None
    ) -> None:
        if profiles is None:
            self._model_preprocessed.clear()
            return
        for profile in profiles:
            self._model_preprocessed.pop(id(profile), None)

    def _show_model_profiles(self, profiles: Iterable[SANSProfile]) -> None:
        shown = _unique_profiles(profiles)
        self._shown_profiles = shown
        self._prepare_axes()
        axes = (
            self.compare_original_axis,
            self.compare_corrected_axis,
            self.original_axis,
            self.corrected_axis,
        )
        if not shown:
            messages = (
                "Tick Plot boxes to display profiles",
                "Analysed profiles appear after Apply or Analyse",
                "Tick Plot boxes to display profiles",
                "Analysed profiles appear after Apply or Analyse",
            )
            for axis, message in zip(axes, messages, strict=True):
                axis.set_xlim(1e-3, 1e0)
                axis.set_ylim(1e0, 1e3)
                self._apply_axis_limits(axis, self.graph_options)
                self._draw_matsas_logo(axis, self.graph_options)
                axis.text(
                    0.5,
                    0.5,
                    message,
                    transform=axis.transAxes,
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=PALETTE["muted"],
                )
            self._set_result_text("No profiles are checked for display.")
            self._draw_standard_annotations()
            self._redraw_results_graph()
            self._draw_all()
            return

        line_width = self._graph_float("line_width", 0.9, 0.3, 4.0)
        marker_size = self._graph_float("marker_size", 2.4, 0.0, 12.0)
        line_style = self._style_value("line_style", "-")
        marker_style = MARKER_STYLE_MAP.get(
            self.graph_options["marker_style"].get(), "."
        )
        line_alpha = self._graph_alpha("line_alpha", 100.0)
        marker_edge_width = self._graph_float("marker_edge_width", 0.0, 0.0, 5.0)
        has_analysed = False
        report_sections: list[str] = []
        for index, profile in enumerate(shown):
            colour = self._profile_color(index, len(shown))
            line_colour = self._series_colour(colour, "line_color_mode", "line_color")
            marker_colour = self._series_colour(
                colour, "marker_color_mode", "marker_color"
            )
            marker_edge_colour = (
                self.graph_options["marker_edge_color"].get() or marker_colour
            )
            raw_mask = (
                np.isfinite(profile.q)
                & np.isfinite(profile.intensity)
                & (profile.q > 0)
                & (profile.intensity > 0)
            )
            for axis in (self.original_axis, self.compare_original_axis):
                axis.plot(
                    profile.q[raw_mask],
                    profile.intensity[raw_mask],
                    marker=marker_style,
                    markersize=marker_size,
                    linewidth=line_width,
                    linestyle=line_style,
                    color=line_colour,
                    markerfacecolor=marker_colour,
                    markeredgecolor=marker_edge_colour,
                    markeredgewidth=marker_edge_width,
                    alpha=line_alpha,
                    label=profile.name,
                )

            analysis = profile.model_analysis
            if analysis is not None:
                q = analysis.q
                processed = analysis.processed_intensity
                uncertainty = analysis.processed_uncertainty
                fitted = analysis.fitted_intensity
                lower = analysis.fitted_intensity_lower
                upper = analysis.fitted_intensity_upper
                processed_mask = (
                    np.isfinite(q) & np.isfinite(processed) & (q > 0) & (processed > 0)
                )
                fitted_mask = (
                    np.isfinite(q) & np.isfinite(fitted) & (q > 0) & (fitted > 0)
                )
                band_mask = (
                    fitted_mask
                    & np.isfinite(lower)
                    & np.isfinite(upper)
                    & (lower > 0)
                    & (upper > 0)
                )
                has_analysed = has_analysed or bool(
                    np.any(processed_mask) or np.any(fitted_mask)
                )
                for axis in (self.corrected_axis, self.compare_corrected_axis):
                    axis.errorbar(
                        q[processed_mask],
                        processed[processed_mask],
                        yerr=uncertainty[processed_mask],
                        marker=marker_style,
                        markersize=marker_size,
                        linewidth=0.0,
                        elinewidth=0.45,
                        capsize=0,
                        color=marker_colour,
                        markeredgewidth=marker_edge_width,
                        alpha=min(line_alpha, 0.85),
                        label=f"{profile.name} · processed",
                    )
                    axis.plot(
                        q[fitted_mask],
                        fitted[fitted_mask],
                        linewidth=max(1.1, line_width),
                        linestyle="-",
                        color=line_colour,
                        alpha=line_alpha,
                        label=f"{profile.name} · fitted",
                    )
                    if np.any(band_mask):
                        axis.fill_between(
                            q[band_mask],
                            lower[band_mask],
                            upper[band_mask],
                            color=line_colour,
                            alpha=0.14,
                            linewidth=0,
                            label="_nolegend_",
                        )
            else:
                preview = self._model_preprocessed.get(id(profile))
                if preview is not None:
                    q = preview.q
                    processed = preview.processed_intensity
                    uncertainty = preview.processed_uncertainty
                    mask = (
                        np.isfinite(q)
                        & np.isfinite(processed)
                        & (q > 0)
                        & (processed > 0)
                    )
                    has_analysed = has_analysed or bool(np.any(mask))
                    for axis in (self.corrected_axis, self.compare_corrected_axis):
                        axis.errorbar(
                            q[mask],
                            processed[mask],
                            yerr=uncertainty[mask],
                            marker=marker_style,
                            markersize=marker_size,
                            linewidth=line_width,
                            linestyle=line_style,
                            color=line_colour,
                            markerfacecolor=marker_colour,
                            markeredgecolor=marker_edge_colour,
                            markeredgewidth=marker_edge_width,
                            alpha=line_alpha,
                            label=f"{profile.name} · processed",
                        )
            report_sections.append(self._model_report(profile))

        if not has_analysed:
            for axis in (self.compare_corrected_axis, self.corrected_axis):
                axis.set_xlim(1e-3, 1e0)
                axis.set_ylim(1e0, 1e3)
                axis.text(
                    0.5,
                    0.5,
                    "Analysed profiles appear after Apply or Analyse",
                    transform=axis.transAxes,
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=PALETTE["muted"],
                )
        for axis in axes:
            self._apply_legend(axis)
            self._apply_axis_limits(axis, self.graph_options)
            self._draw_matsas_logo(axis, self.graph_options)
        self._set_result_text("\n\n".join(report_sections))
        self._draw_standard_annotations()
        self._redraw_results_graph()
        self._draw_all()

    def show_profiles(self, profiles: Iterable[SANSProfile]) -> None:
        if self.analysis_mode == "two_phase_models":
            self._show_model_profiles(profiles)
            return
        shown = _unique_profiles(profiles)
        self._shown_profiles = shown
        self._prepare_axes()
        if not shown:
            for axis, text in (
                (self.compare_original_axis, "Tick Plot boxes to display profiles"),
                (
                    self.compare_corrected_axis,
                    "Analysed profiles appear after processing",
                ),
                (self.original_axis, "Tick Plot boxes to display profiles"),
                (self.corrected_axis, "Analysed profiles appear after processing"),
            ):
                axis.set_xlim(1e-3, 1e0)
                axis.set_ylim(1e0, 1e3)
                self._apply_axis_limits(axis, self.graph_options)
                self._draw_matsas_logo(axis, self.graph_options)
                axis.text(
                    0.5,
                    0.5,
                    text,
                    transform=axis.transAxes,
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=PALETTE["muted"],
                )
            self._set_result_text("No profiles are checked for display.")
            self._draw_standard_annotations()
            self._redraw_results_graph()
            self._draw_all()
            return

        result_sections: list[str] = []
        analysed_profile_colors: list[tuple[SANSProfile, str]] = []
        has_analysed_data = False
        line_width = self._graph_float("line_width", 0.9, 0.3, 4.0)
        marker_size = self._graph_float("marker_size", 2.4, 0.0, 12.0)
        line_style = self._style_value("line_style", "-")
        marker_style = MARKER_STYLE_MAP.get(
            self.graph_options["marker_style"].get(), "."
        )
        line_alpha = self._graph_alpha("line_alpha", 100.0)
        marker_edge_width = self._graph_float("marker_edge_width", 0.0, 0.0, 5.0)
        for profile_index, profile in enumerate(shown):
            color = self._profile_color(profile_index, len(shown))
            line_color = self._series_colour(color, "line_color_mode", "line_color")
            marker_color = self._series_colour(
                color, "marker_color_mode", "marker_color"
            )
            marker_edge_color = (
                self.graph_options["marker_edge_color"].get() or marker_color
            )
            original_mask = (
                np.isfinite(profile.q)
                & np.isfinite(profile.intensity)
                & (profile.q > 0)
                & (profile.intensity > 0)
            )
            self.original_axis.plot(
                profile.q[original_mask],
                profile.intensity[original_mask],
                marker=marker_style,
                markersize=marker_size,
                linewidth=line_width,
                linestyle=line_style,
                color=line_color,
                markerfacecolor=marker_color,
                markeredgecolor=marker_edge_color,
                markeredgewidth=marker_edge_width,
                alpha=line_alpha,
                label=profile.name,
            )
            self.compare_original_axis.plot(
                profile.q[original_mask],
                profile.intensity[original_mask],
                marker=marker_style,
                markersize=marker_size,
                linewidth=line_width,
                linestyle=line_style,
                color=line_color,
                markerfacecolor=marker_color,
                markeredgecolor=marker_edge_color,
                markeredgewidth=marker_edge_width,
                alpha=line_alpha,
                label=profile.name,
            )

            if profile.analysis is not None:
                corrected = profile.analysis.corrected_intensity
                corrected_mask = (
                    np.isfinite(profile.q)
                    & np.isfinite(corrected)
                    & (profile.q > 0)
                    & (corrected > 0)
                )
                if np.any(corrected_mask):
                    has_analysed_data = True
                self.corrected_axis.plot(
                    profile.q[corrected_mask],
                    corrected[corrected_mask],
                    marker=marker_style,
                    markersize=marker_size,
                    linewidth=line_width,
                    linestyle=line_style,
                    color=line_color,
                    markerfacecolor=marker_color,
                    markeredgecolor=marker_edge_color,
                    markeredgewidth=marker_edge_width,
                    alpha=line_alpha,
                    label=profile.name,
                )
                self.compare_corrected_axis.plot(
                    profile.q[corrected_mask],
                    corrected[corrected_mask],
                    marker=marker_style,
                    markersize=marker_size,
                    linewidth=line_width,
                    linestyle=line_style,
                    color=line_color,
                    markerfacecolor=marker_color,
                    markeredgecolor=marker_edge_color,
                    markeredgewidth=marker_edge_width,
                    alpha=line_alpha,
                    label=profile.name,
                )
                analysed_profile_colors.append((profile, color))
                lines = [f"{key}: {value}" for key, value in summary_items(profile)]
                result_sections.append(
                    f"{profile.name}\n{'─' * min(72, max(14, len(profile.name)))}\n"
                    + "\n".join(lines)
                )
            else:
                result_sections.append(
                    f"{profile.name}\n{'─' * min(72, max(14, len(profile.name)))}\nLoaded but not analysed."
                )

        if not has_analysed_data:
            for axis in (self.compare_corrected_axis, self.corrected_axis):
                axis.set_xlim(1e-3, 1e0)
                axis.set_ylim(1e0, 1e3)
                axis.text(
                    0.5,
                    0.5,
                    "Analysed profiles appear after processing",
                    transform=axis.transAxes,
                    ha="center",
                    va="center",
                    fontsize=8,
                    color=PALETTE["muted"],
                )

        corrected_ranges: set[tuple[str, float, float]] = set()
        compare_ranges: set[tuple[str, float, float]] = set()
        corrected_labels: set[str] = set()
        compare_labels: set[str] = set()
        for profile, color in analysed_profile_colors:
            self._draw_fits(
                profile,
                self.corrected_axis,
                color=color,
                range_registry=corrected_ranges,
                label_registry=corrected_labels,
            )
            self._draw_fits(
                profile,
                self.compare_corrected_axis,
                color=color,
                range_registry=compare_ranges,
                label_registry=compare_labels,
            )

        for axis in self._all_axes:
            self._apply_legend(axis)
            self._apply_axis_limits(axis, self.graph_options)
            self._draw_matsas_logo(axis, self.graph_options)
        self._set_result_text("\n\n".join(result_sections))
        self._draw_standard_annotations()
        self._redraw_results_graph()
        self._draw_all()

    def _legend_location_value(self, variable: tk.StringVar | None = None) -> str:
        location = variable or self.legend_location
        return {
            "Auto": "best",
            "Left top": "upper left",
            "Right top": "upper right",
            "Left bottom": "lower left",
            "Right bottom": "lower right",
            "Centre": "center",
        }.get(location.get(), "best")

    def _apply_legend(
        self,
        axis,
        options: dict[str, tk.Variable] | None = None,
        legend_on: tk.BooleanVar | None = None,
        legend_location: tk.StringVar | None = None,
    ) -> None:
        graph_options = options or self.graph_options
        legend_enabled = legend_on or self.legend_on
        location = legend_location or self.legend_location
        handles, _labels = axis.get_legend_handles_labels()
        if not handles or not legend_enabled.get():
            legend = axis.get_legend()
            if legend is not None:
                legend.remove()
            return
        columns_value = graph_options["legend_columns"].get()
        if columns_value == "Auto":
            legend_columns = 1 if len(handles) < 6 else 2
        else:
            try:
                legend_columns = min(4, max(1, int(columns_value)))
            except ValueError:
                legend_columns = 1
        legend_size = self._graph_float(
            "legend_font_size", 9.0, 5.0, 20.0, graph_options
        )
        legend = axis.legend(
            loc=self._legend_location_value(location),
            fontsize=legend_size,
            prop={
                "family": graph_options["legend_font_family"].get() or "Segoe UI",
                "size": legend_size,
            },
            frameon=True,
            facecolor=graph_options["legend_face_color"].get(),
            edgecolor=graph_options["legend_edge_color"].get(),
            ncols=legend_columns,
        )
        frame = legend.get_frame()
        area_alpha = 1.0 - self._graph_alpha("legend_transparency", 6.0, graph_options)
        frame.set_facecolor(
            to_rgba(graph_options["legend_face_color"].get(), area_alpha)
        )
        outline_alpha = 1.0 if bool(graph_options["legend_frame"].get()) else 0.0
        frame.set_edgecolor(
            to_rgba(graph_options["legend_edge_color"].get(), outline_alpha)
        )
        frame.set_linewidth(0.6 if outline_alpha else 0.0)
        for text in legend.get_texts():
            text.set_color(graph_options["legend_font_color"].get())

    def _fit_series(self, profile: SANSProfile, fit_name: str) -> np.ndarray:
        values = np.full_like(profile.q, np.nan, dtype=float)
        analysis = profile.analysis
        if analysis is None:
            return values
        fit = {
            "Guinier": analysis.guinier_fit,
            "Fractal": analysis.fractal_fit,
            "Porod": analysis.porod_fit,
        }[fit_name]
        if not fit.success or fit.qmin is None or fit.qmax is None:
            return values
        mask = (profile.q >= fit.qmin) & (profile.q <= fit.qmax)
        q_fit = profile.q[mask]
        if fit_name == "Guinier":
            values[mask] = fit.values["I0_cm-1"] * np.exp(
                -((q_fit * fit.values["Rg_A"]) ** 2) / 3.0
            )
        else:
            values[mask] = fit.values["amplitude"] * q_fit ** (-fit.values["exponent"])
        return values

    def _save_model_visible_data(self, view_kind: str) -> None:
        if not self._shown_profiles:
            messagebox.showinfo(
                "No displayed profiles",
                "Tick one or more Plot boxes before saving data.",
                parent=self,
            )
            return
        view_label = {
            "compare": "Compare",
            "measured": "Measured",
            "analysed": "Analysed",
        }.get(view_kind, "Displayed")
        path = filedialog.asksaveasfilename(
            parent=self,
            title=f"Save {view_label.lower()} data",
            defaultextension=".csv",
            filetypes=(
                ("CSV data", "*.csv"),
                ("Text data", "*.txt"),
                ("All files", "*.*"),
            ),
            initialfile=f"MATSAS_TwoPhaseModels_{view_kind}.csv",
        )
        if not path:
            return
        columns = (
            "profile",
            "model",
            "dataset_role",
            "Q_A-1",
            "I_measured_cm-1",
            "dI_measured_cm-1",
            "dQ_A-1",
            "I_processed_cm-1",
            "effective_sigma_cm-1",
            "I_fitted_cm-1",
            "I_fitted_lower95_cm-1",
            "I_fitted_upper95_cm-1",
            "weighted_residual",
        )
        try:
            with Path(path).open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=columns)
                writer.writeheader()
                for profile in self._shown_profiles:
                    if view_kind in {"compare", "measured"}:
                        for q, intensity, d_i, d_q in zip(
                            profile.q,
                            profile.intensity,
                            profile.d_intensity,
                            profile.d_q,
                            strict=True,
                        ):
                            writer.writerow(
                                {
                                    "profile": profile.name,
                                    "model": (
                                        profile.model_analysis.model_name
                                        if profile.model_analysis
                                        else ""
                                    ),
                                    "dataset_role": "measured",
                                    "Q_A-1": q,
                                    "I_measured_cm-1": intensity,
                                    "dI_measured_cm-1": d_i,
                                    "dQ_A-1": d_q,
                                }
                            )
                    if view_kind in {"compare", "analysed"}:
                        analysis = profile.model_analysis
                        if analysis is not None:
                            rows = zip(
                                analysis.q,
                                analysis.processed_intensity,
                                analysis.effective_uncertainty,
                                analysis.fitted_intensity,
                                analysis.fitted_intensity_lower,
                                analysis.fitted_intensity_upper,
                                analysis.weighted_residuals,
                                strict=True,
                            )
                            for (
                                q,
                                processed,
                                sigma,
                                fitted,
                                lower,
                                upper,
                                residual,
                            ) in rows:
                                writer.writerow(
                                    {
                                        "profile": profile.name,
                                        "model": analysis.model_name,
                                        "dataset_role": "analysed",
                                        "Q_A-1": q,
                                        "I_processed_cm-1": processed,
                                        "effective_sigma_cm-1": sigma,
                                        "I_fitted_cm-1": fitted,
                                        "I_fitted_lower95_cm-1": lower,
                                        "I_fitted_upper95_cm-1": upper,
                                        "weighted_residual": residual,
                                    }
                                )
                        else:
                            preview = self._model_preprocessed.get(id(profile))
                            if preview is not None:
                                for q, processed, sigma, d_q in zip(
                                    preview.q,
                                    preview.processed_intensity,
                                    preview.processed_uncertainty,
                                    preview.d_q,
                                    strict=True,
                                ):
                                    writer.writerow(
                                        {
                                            "profile": profile.name,
                                            "dataset_role": "preprocessed",
                                            "Q_A-1": q,
                                            "dQ_A-1": d_q,
                                            "I_processed_cm-1": processed,
                                            "effective_sigma_cm-1": sigma,
                                        }
                                    )
            messagebox.showinfo(
                "Data saved",
                f"Data displayed in the {view_label} tab were saved to:\n{path}",
                parent=self,
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Save data failed", str(exc), parent=self)

    def save_visible_data(self, view_kind: str) -> None:
        if self.analysis_mode == "two_phase_models":
            self._save_model_visible_data(view_kind)
            return
        if not self._shown_profiles:
            messagebox.showinfo(
                "No displayed profiles",
                "Tick one or more Plot boxes before saving data.",
                parent=self,
            )
            return
        view_label = {
            "compare": "Compare",
            "measured": "Measured",
            "analysed": "Analysed",
        }.get(view_kind, "Displayed")
        path = filedialog.asksaveasfilename(
            parent=self,
            title=f"Save {view_label.lower()} data",
            defaultextension=".txt",
            filetypes=(("Text data", "*.txt"), ("All files", "*.*")),
            initialfile=f"MATSAS_{view_kind}_data.txt",
        )
        if not path:
            return
        try:
            with Path(path).open("w", encoding="utf-8") as handle:
                handle.write(f"{APP_NAME} · {view_label} tab data\n")
                for profile in self._shown_profiles:
                    intensity_suffix = intensity_csv_suffix(profile)
                    columns: list[tuple[str, np.ndarray]] = [("Q_A-1", profile.q)]
                    if view_kind in {"compare", "measured"}:
                        columns.extend(
                            [
                                (f"I_measured_{intensity_suffix}", profile.intensity),
                                (f"dI_{intensity_suffix}", profile.d_intensity),
                                ("dQ_A-1", profile.d_q),
                            ]
                        )
                    if view_kind in {"compare", "analysed"}:
                        corrected = (
                            profile.analysis.corrected_intensity
                            if profile.analysis is not None
                            else np.full_like(profile.q, np.nan)
                        )
                        if (
                            profile.analysis is not None
                            and profile.analysis.background_corrected_intensity
                            is not None
                        ):
                            columns.append(
                                (
                                    f"I_background_corrected_{intensity_suffix}",
                                    profile.analysis.background_corrected_intensity,
                                )
                            )
                        columns.append((f"I_analysed_{intensity_suffix}", corrected))
                        if (
                            profile.analysis is not None
                            and profile.analysis.analysed_uncertainty is not None
                        ):
                            columns.append(
                                (
                                    "dI_analysed_cm-1",
                                    profile.analysis.analysed_uncertainty,
                                )
                            )
                        for fit_name in ("Guinier", "Fractal", "Porod"):
                            if self.fit_vars[fit_name].get():
                                columns.append(
                                    (
                                        f"I_{fit_name.lower()}_fit_cm-1",
                                        self._fit_series(profile, fit_name),
                                    )
                                )
                    handle.write(f"\n# Profile: {profile.name}\n")
                    handle.write(", ".join(name for name, _data in columns) + "\n")
                    arrays = [data for _name, data in columns]
                    handle.writelines(
                        ", ".join(f"{float(value):.12g}" for value in row) + "\n"
                        for row in zip(*arrays, strict=True)
                    )
            messagebox.showinfo(
                "Data saved",
                f"Data displayed in the {view_label} tab were saved to:\n{path}",
                parent=self,
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Save data failed", str(exc), parent=self)

    def _draw_fits(
        self,
        profile: SANSProfile,
        axis,
        color: str | None = None,
        range_registry: set[tuple[str, float, float]] | None = None,
        label_registry: set[str] | None = None,
    ) -> None:
        analysis = profile.analysis
        if analysis is None:
            return
        fit_specs = (
            (
                "Guinier",
                analysis.guinier_fit,
                self._style_value("guinier_style", "--"),
                0.96,
            ),
            (
                "Fractal",
                analysis.fractal_fit,
                self._style_value("fractal_style", ":"),
                0.90,
            ),
            ("Porod", analysis.porod_fit, self._style_value("porod_style", "-."), 0.84),
        )
        for fit_name, fit, linestyle, label_y in fit_specs:
            if not fit.success or fit.qmin is None or fit.qmax is None:
                continue
            mask = (profile.q >= fit.qmin) & (profile.q <= fit.qmax)
            q_fit = profile.q[mask]
            if q_fit.size == 0:
                continue
            if self.fit_vars[fit_name].get():
                if fit_name == "Guinier":
                    i_fit = fit.values["I0_cm-1"] * np.exp(
                        -((q_fit * fit.values["Rg_A"]) ** 2) / 3.0
                    )
                else:
                    i_fit = fit.values["amplitude"] * q_fit ** (-fit.values["exponent"])
                fit_color = self._series_colour(
                    color or PALETTE["primary"], "fit_color_mode", "fit_color"
                )
                axis.plot(
                    q_fit,
                    i_fit,
                    linestyle=linestyle,
                    linewidth=self._graph_float("fit_line_width", 1.1, 0.3, 6.0),
                    color=fit_color,
                    alpha=self._graph_alpha("fit_alpha", 95.0),
                    label=f"{profile.name} · {fit_name}",
                )
            if self.range_label_vars[fit_name].get():
                registry = range_registry if range_registry is not None else set()
                text_registry = label_registry if label_registry is not None else set()
                key = (fit_name, round(float(fit.qmin), 12), round(float(fit.qmax), 12))
                if key not in registry:
                    registry.add(key)
                    axis.axvspan(
                        fit.qmin,
                        fit.qmax,
                        color=color,
                        alpha=1.0 - self._graph_alpha("range_transparency", 97.0),
                        label="_nolegend_",
                    )
                if fit_name not in text_registry:
                    text_registry.add(fit_name)
                    q_mid = (
                        math.sqrt(fit.qmin * fit.qmax)
                        if fit.qmin > 0 and fit.qmax > 0
                        else 0.5 * (fit.qmin + fit.qmax)
                    )
                    y_position = {
                        "Guinier": 0.975,
                        "Fractal": 0.915,
                        "Porod": 0.855,
                    }.get(fit_name, 0.95)
                    axis.text(
                        q_mid,
                        y_position,
                        fit_name,
                        transform=axis.get_xaxis_transform(),
                        ha="center",
                        va="top",
                        fontsize=self._graph_float("label_font_size", 10.0, 6.0, 24.0),
                        fontfamily=self.graph_options["label_font_family"].get()
                        or "Segoe UI Semibold",
                        color=self.graph_options["label_font_color"].get(),
                        alpha=0.98,
                        clip_on=True,
                        bbox={
                            "facecolor": self.graph_options[
                                "label_box_face_color"
                            ].get(),
                            "edgecolor": self.graph_options[
                                "label_box_edge_color"
                            ].get(),
                            "linewidth": self._graph_float(
                                "label_box_edge_width", 0.5, 0.0, 5.0
                            ),
                            # The label title remains legible; the Label popup controls the
                            # transparency of the shaded fitting range, not this title box.
                            "alpha": 0.92,
                            "pad": 1.4,
                        },
                    )

    def get_aggregate_fractal_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused_model, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "aggregate_fractal":
            raise ValueError("The selected model is not an aggregate-fractal model.")
        values = {
            "mass_dimension": _required_float(
                self.mass_dimension.get(), "Mass-fractal dimension"
            ),
            "amplitude_cm1": _required_float(
                self.aggregate_amplitude_cm1.get(), "Amplitude"
            ),
            "background_cm1": _required_float(
                self.aggregate_background_cm1.get(), "Background"
            ),
        }
        if not 1.0 < values["mass_dimension"] < 3.0:
            raise ValueError("Mass-fractal dimension must satisfy 1 < Dm < 3.")
        if values["amplitude_cm1"] < 0:
            raise ValueError("Amplitude cannot be negative.")
        if record.model_id == MASS_FRACTAL_ID:
            values.update(
                primary_unit_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit size"
                ),
                correlation_length_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Correlation length"
                ),
            )
            if not 0 < values["primary_unit_nm"] < values["correlation_length_nm"]:
                raise ValueError("Require 0 < primary-unit size < correlation length.")
        else:
            values.update(
                surface_dimension=_required_float(
                    self.combined_surface_dimension.get(), "Surface-fractal dimension"
                ),
                primary_unit_rg_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit Rg"
                ),
                aggregate_rg_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Aggregate Rg"
                ),
            )
            if (
                not 2.0 <= values["surface_dimension"] < 3.0
                or values["mass_dimension"] + values["surface_dimension"] >= 6.0
            ):
                raise ValueError(
                    "Combined fractal dimensions are outside the qualified domain."
                )
            if not 0 < values["primary_unit_rg_nm"] < values["aggregate_rg_nm"]:
                raise ValueError("Require 0 < primary-unit Rg < aggregate Rg.")
        return preprocessing, record.model_id, values, fit

    def get_hierarchical_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "hierarchical":
            raise ValueError("The selected model is not hierarchical/bicontinuous.")
        if record.model_id == UNIFIED_ID:
            count = int(self.hierarchy_level_count.get())

            def vals(text, label):
                try:
                    return [float(x.strip()) for x in text.split(";") if x.strip()]
                except ValueError as exc:
                    raise ValueError(
                        f"{label} must be semicolon-separated numbers."
                    ) from exc

            r = vals(self.hierarchy_rgs_nm.get(), "Rg values")
            powers = vals(self.hierarchy_powers.get(), "Power exponents")
            g = vals(self.hierarchy_guinier_cm1.get(), "Guinier scales")
            b = vals(self.hierarchy_power_scales.get(), "Power scales")
            if any(len(x) < count for x in (r, powers, g, b)):
                raise ValueError("Provide values for every selected unified level.")
            initial = {
                "level_count": count,
                "background_cm1": _required_float(
                    self.hierarchy_background_cm1.get(), "Background"
                ),
            }
            for i in range(1, count + 1):
                initial.update(
                    {
                        f"rg{i}_nm": r[i - 1],
                        f"power{i}": powers[i - 1],
                        f"guinier{i}_cm1": g[i - 1],
                        f"power_scale{i}": b[i - 1],
                    }
                )
            if any(
                initial[f"rg{i}_nm"] <= initial[f"rg{i+1}_nm"] for i in range(1, count)
            ):
                raise ValueError("Unified Rg values must be strictly descending.")
        elif record.model_id == TEUBNER_STREY_ID:
            initial = {
                "periodicity_nm": _required_float(
                    self.ts_periodicity_nm.get(), "Periodicity"
                ),
                "correlation_length_nm": _required_float(
                    self.ts_correlation_nm.get(), "Correlation length"
                ),
                "amplitude_cm1": _required_float(
                    self.ts_amplitude_cm1.get(), "Amplitude"
                ),
                "background_cm1": _required_float(
                    self.ts_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["periodicity_nm"] <= 0
                or initial["correlation_length_nm"] <= 0
                or 2
                * math.pi
                * initial["correlation_length_nm"]
                / initial["periodicity_nm"]
                <= 1
            ):
                raise ValueError(
                    "Teubner-Strey inputs are outside the qualified peak domain."
                )
        else:
            initial = {
                "peak_q_a_inv": _required_float(self.peak_q_a_inv.get(), "Peak Q"),
                "correlation_length_nm": _required_float(
                    self.peak_correlation_nm.get(), "Correlation length"
                ),
                "peak_scale_cm1": _required_float(
                    self.peak_scale_cm1.get(), "Peak scale"
                ),
                "porod_scale": _required_float(
                    self.peak_porod_scale.get(), "Porod scale"
                ),
                "background_cm1": _required_float(
                    self.peak_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["peak_q_a_inv"] <= 0
                or initial["correlation_length_nm"] <= 0
                or initial["peak_scale_cm1"] < 0
                or initial["porod_scale"] < 0
            ):
                raise ValueError(
                    "Correlation-peak inputs are outside the qualified domain."
                )
        return preprocessing, record.model_id, initial, fit

    def export_state(self) -> dict[str, object]:
        if self._inline_text_entry is not None:
            self._commit_inline_text_editor()
        return {
            "fits": {
                name: bool(variable.get()) for name, variable in self.fit_vars.items()
            },
            "range_labels": {
                name: bool(variable.get())
                for name, variable in self.range_label_vars.items()
            },
            "legend_on": bool(self.legend_on.get()),
            "legend_location": self.legend_location.get(),
            "graph_options": {
                name: variable.get() for name, variable in self.graph_options.items()
            },
            "results_zoom_percent": round(self._result_font_scale * 100.0),
            "workspace_tab": self.workspace.index(self.workspace.select()),
            "view_annotations": {
                "compare": self.compare_annotations.export_state(),
                "measured": self.measured_annotations.export_state(),
                "analysed": self.analysed_annotations.export_state(),
            },
            "results_graph": {
                "source": self.result_source_var.get(),
                "metric": self.result_metric_var.get(),
                "property": self.result_property_var.get(),
                "display": {
                    name: bool(variable.get())
                    for name, variable in self.results_display_vars.items()
                },
                "labels": {
                    name: bool(variable.get())
                    for name, variable in self.results_label_vars.items()
                },
                "legend_on": bool(self.results_legend_on.get()),
                "legend_location": self.results_legend_location.get(),
                "graph_options": {
                    name: variable.get()
                    for name, variable in self.results_graph_options.items()
                },
                "annotations": list(self._results_annotation_specs),
                "annotation_style": {
                    "color": self.results_annotation_color.get(),
                    "fill_color": self.results_annotation_fill_color.get(),
                    "font_color": self.results_annotation_font_color.get(),
                    "text_background": self.results_annotation_text_background.get(),
                    "line_width": self.results_annotation_line_width.get(),
                    "line_style": self.results_annotation_line_style.get(),
                    "arrow_style": self.results_annotation_arrow_style.get(),
                    "font_size": self.results_annotation_font_size.get(),
                    "font_family": self.results_annotation_font_family.get(),
                },
                "annotation_mode": self.results_annotation_mode.get(),
            },
            "view_limits": {
                "compare_measured": [
                    list(self.compare_original_axis.get_xlim()),
                    list(self.compare_original_axis.get_ylim()),
                ],
                "compare_analysed": [
                    list(self.compare_corrected_axis.get_xlim()),
                    list(self.compare_corrected_axis.get_ylim()),
                ],
                "measured": [
                    list(self.original_axis.get_xlim()),
                    list(self.original_axis.get_ylim()),
                ],
                "analysed": [
                    list(self.corrected_axis.get_xlim()),
                    list(self.corrected_axis.get_ylim()),
                ],
                "results": [
                    list(self.results_axis.get_xlim()),
                    list(self.results_axis.get_ylim()),
                ],
            },
        }

    def import_state(self, state: dict[str, object]) -> None:
        for name, value in dict(state.get("fits", {})).items():
            if name in self.fit_vars:
                self.fit_vars[name].set(bool(value))
        for name, value in dict(state.get("range_labels", {})).items():
            if name in self.range_label_vars:
                self.range_label_vars[name].set(bool(value))
        if "legend_on" in state:
            self.legend_on.set(bool(state["legend_on"]))
        if "legend_location" in state:
            self.legend_location.set(str(state["legend_location"]))
        graph_state = dict(state.get("graph_options", {}))
        # Backward-compatible migration: older projects stored fitting-range opacity
        # as ``range_span_alpha`` or used the popup value ``label_transparency``.
        if (
            "legend_transparency" not in graph_state
            and "legend_frame_alpha" in graph_state
        ):
            try:
                opacity = max(0.0, min(100.0, float(graph_state["legend_frame_alpha"])))
                graph_state["legend_transparency"] = f"{100.0 - opacity:g}"
            except (TypeError, ValueError):
                pass
        if "range_transparency" not in graph_state:
            if "range_span_alpha" in graph_state:
                try:
                    opacity = max(
                        0.0, min(100.0, float(graph_state["range_span_alpha"]))
                    )
                    graph_state["range_transparency"] = f"{100.0 - opacity:g}"
                except (TypeError, ValueError):
                    pass
            elif "label_transparency" in graph_state:
                graph_state["range_transparency"] = graph_state["label_transparency"]
        _upgrade_legacy_graph_fonts(graph_state)
        for name, value in graph_state.items():
            if name in self.graph_options:
                self.graph_options[name].set(value)
        if "results_zoom_percent" in state:
            try:
                self._set_result_zoom(float(state["results_zoom_percent"]))
            except (TypeError, ValueError):
                pass

        view_annotation_state = state.get("view_annotations", {})
        if isinstance(view_annotation_state, dict):
            controllers = {
                "compare": self.compare_annotations,
                "measured": self.measured_annotations,
                "analysed": self.analysed_annotations,
            }
            for name, controller in controllers.items():
                controller_state = view_annotation_state.get(name, {})
                if isinstance(controller_state, dict):
                    controller.import_state(controller_state)

        results_state = state.get("results_graph", {})
        if isinstance(results_state, dict):
            if "source" in results_state:
                self.result_source_var.set(str(results_state["source"]))
            if "metric" in results_state:
                self.result_metric_var.set(str(results_state["metric"]))
            if "property" in results_state:
                self.result_property_var.set(str(results_state["property"]))
            for name, value in dict(results_state.get("display", {})).items():
                if name in self.results_display_vars:
                    self.results_display_vars[name].set(bool(value))
            for name, value in dict(results_state.get("labels", {})).items():
                if name in self.results_label_vars:
                    self.results_label_vars[name].set(bool(value))
            if "legend_on" in results_state:
                self.results_legend_on.set(bool(results_state["legend_on"]))
            if "legend_location" in results_state:
                self.results_legend_location.set(str(results_state["legend_location"]))
            result_graph_state = dict(results_state.get("graph_options", {}))
            if (
                "legend_transparency" not in result_graph_state
                and "legend_frame_alpha" in result_graph_state
            ):
                try:
                    opacity = max(
                        0.0, min(100.0, float(result_graph_state["legend_frame_alpha"]))
                    )
                    result_graph_state["legend_transparency"] = f"{100.0 - opacity:g}"
                except (TypeError, ValueError):
                    pass
            _upgrade_legacy_graph_fonts(result_graph_state)
            for name, value in result_graph_state.items():
                if name in self.results_graph_options:
                    self.results_graph_options[name].set(value)
            annotations = results_state.get("annotations", [])
            if isinstance(annotations, list):
                self._results_annotation_specs = [
                    dict(item) for item in annotations if isinstance(item, dict)
                ]
            annotation_style = results_state.get("annotation_style", {})
            if isinstance(annotation_style, dict):
                style_variables = {
                    "color": self.results_annotation_color,
                    "fill_color": self.results_annotation_fill_color,
                    "font_color": self.results_annotation_font_color,
                    "text_background": self.results_annotation_text_background,
                    "line_width": self.results_annotation_line_width,
                    "line_style": self.results_annotation_line_style,
                    "arrow_style": self.results_annotation_arrow_style,
                    "font_size": self.results_annotation_font_size,
                    "font_family": self.results_annotation_font_family,
                }
                for key, variable in style_variables.items():
                    if key in annotation_style:
                        variable.set(str(annotation_style[key]))
            if "annotation_mode" in results_state:
                mode = str(results_state["annotation_mode"])
                if mode in RESULT_ANNOTATION_MODES:
                    self._set_results_annotation_mode(mode)
        self._update_results_selector_options(update_axis_text=False)
        self._redraw_display_options()
        self._redraw_results_graph()
        view_limits = state.get("view_limits", {})
        if isinstance(view_limits, dict):
            axes = {
                "compare_measured": self.compare_original_axis,
                "compare_analysed": self.compare_corrected_axis,
                "measured": self.original_axis,
                "analysed": self.corrected_axis,
                "results": self.results_axis,
            }
            for name, axis in axes.items():
                values = view_limits.get(name)
                if isinstance(values, list) and len(values) == 2:
                    try:
                        axis.set_xlim(float(values[0][0]), float(values[0][1]))
                        axis.set_ylim(float(values[1][0]), float(values[1][1]))
                    except (TypeError, ValueError, IndexError):
                        pass
            self._draw_all()
        if "workspace_tab" in state:
            try:
                target = min(
                    max(int(state["workspace_tab"]), 0), self.workspace.index("end") - 1
                )
                self.workspace.select(target)
            except (TypeError, ValueError, tk.TclError):
                pass

    def reset_views(self) -> None:
        self.show_profiles(self._shown_profiles)

    def _draw_all(self) -> None:
        self.compare_canvas.draw_idle()
        self.original_canvas.draw_idle()
        self.corrected_canvas.draw_idle()
        self.results_canvas.draw_idle()

    def _set_result_text(self, text: str) -> None:
        self.result_text.configure(state="normal")
        self.result_text.delete("1.0", "end")
        self.result_text.insert("1.0", text)
        self.result_text.configure(state="disabled")


class PDSPAnalysisSettingsFrame(ttk.Frame):
    """Scrollable controls for the unified two-phase form-factor workflow."""

    MODEL_OPTIONS = SHAPE_MODEL_OPTIONS
    ALGORITHM_OPTIONS = (
        "Trust-region least squares",
        "Nelder–Mead",
        "Bayesian MAP",
    )
    FIELD_WIDTH = COMPACT_FIELD_WIDTH

    def __init__(self, master: tk.Misc, apply_callback: Callable[[], None]):
        super().__init__(master, style="Page.TFrame")
        self.apply_callback = apply_callback
        self._sas_context_provider: Callable[[], SASContext] = lambda: SASContext()
        self._help_popups: dict[str, tuple[tk.Toplevel, tk.Label]] = {}

        self.cutoff_enabled = tk.BooleanVar(value=False)
        self.cutoff_qmin = tk.StringVar()
        self.cutoff_qmax = tk.StringVar()
        self.background_enabled = tk.BooleanVar(value=True)
        self.background_method = tk.StringVar(value="porod_plus_constant")
        self.manual_background = tk.StringVar()
        self.background_qmin = tk.StringVar()
        self.background_qmax = tk.StringVar()
        self.smoothing_enabled = tk.BooleanVar(value=False)
        self.smoothing_qmin = tk.StringVar()
        self.smoothing_qmax = tk.StringVar()
        self.smoothing_strength = tk.StringVar(value="35")

        # The model selector itself defines the geometry. RA-PDSP is the default.
        self.family_name = tk.StringVar(value=PORES_AND_PARTICLES)
        self.model_name = tk.StringVar(value=ANALYTICAL_SPHERE)
        self.normalization_mode = tk.StringVar(value=RELATIVE_MODE)
        self.correlation_length_nm = tk.StringVar(value="10.0")
        self.random_amplitude_cm1 = tk.StringVar(value="1.0")
        self.random_background_cm1 = tk.StringVar(value="0.0")
        self.random_volume_fraction = tk.StringVar(value="0.25")
        self.random_volume_fraction_uncertainty = tk.StringVar(value="0.0")
        self.random_contrast_1e6_a2 = tk.StringVar(value="2.0")
        self.random_contrast_uncertainty = tk.StringVar(value="0.0")
        self.surface_dimension = tk.StringVar(value="2.5")
        self.fractal_lower_cutoff_nm = tk.StringVar(value="1.0")
        self.fractal_upper_cutoff_nm = tk.StringVar(value="50.0")
        self.interface_domain_scale_nm = tk.StringVar(value="50.0")
        self.interface_width_nm = tk.StringVar(value="0.5")
        self.interface_amplitude_cm1 = tk.StringVar(value="1.0")
        self.interface_background_cm1 = tk.StringVar(value="0.0")
        self.mass_dimension = tk.StringVar(value="2.2")
        self.aggregate_primary_nm = tk.StringVar(value="1.0")
        self.aggregate_correlation_nm = tk.StringVar(value="50.0")
        self.combined_surface_dimension = tk.StringVar(value="2.5")
        self.aggregate_amplitude_cm1 = tk.StringVar(value="1.0")
        self.aggregate_background_cm1 = tk.StringVar(value="0.0")
        self.hierarchy_level_count = tk.StringVar(value="1")
        self.hierarchy_rgs_nm = tk.StringVar(value="80;15;3")
        self.hierarchy_powers = tk.StringVar(value="2.2;2.2;2.2")
        self.hierarchy_guinier_cm1 = tk.StringVar(value="1.0;0.4;0.15")
        self.hierarchy_power_scales = tk.StringVar(value="0.0001;0.00005;0.00002")
        self.hierarchy_background_cm1 = tk.StringVar(value="0.0")
        self.ts_periodicity_nm = tk.StringVar(value="30.0")
        self.ts_correlation_nm = tk.StringVar(value="8.0")
        self.ts_amplitude_cm1 = tk.StringVar(value="1.0")
        self.ts_background_cm1 = tk.StringVar(value="0.0")
        self.peak_q_a_inv = tk.StringVar(value="0.05")
        self.peak_correlation_nm = tk.StringVar(value="10.0")
        self.peak_scale_cm1 = tk.StringVar(value="1.0")
        self.peak_porod_scale = tk.StringVar(value="1e-6")
        self.peak_background_cm1 = tk.StringVar(value="0.0")
        self.core_shell_distribution_mode = tk.StringVar(value=TOTAL_SIZE_MODE)
        self.core_shell_core_radius_nm = tk.StringVar(value="12.0")
        self.core_shell_thickness_nm = tk.StringVar(value="2.0")
        self.core_shell_core_sld = tk.StringVar(value="4.0")
        self.core_shell_shell_sld = tk.StringVar(value="2.0")
        self.core_shell_matrix_sld = tk.StringVar(value="6.0")
        self.core_shell_width = tk.StringVar(value="0.08")
        self.core_shell_scale = tk.StringVar(value="0.10")
        self.core_shell_background = tk.StringVar(value="0.0")
        self.core_shell_aspect_ratio = tk.StringVar(value="2.0")
        self.core_shell_shell_polar_ratio = tk.StringVar(value="1.0")
        self.core_shell_length_ratio = tk.StringVar(value="5.0")
        self.core_shell_orientation_order = tk.StringVar(value="48")
        self.layered_thickness_nm = tk.StringVar(value="3.0")
        self.layered_gap_nm = tk.StringVar(value="5.0")
        self.layered_count = tk.StringVar(value="10")
        self.layered_disorder = tk.StringVar(value="0.04")
        self.layered_caille = tk.StringVar(value="0.05")
        self.layered_sld = tk.StringVar(value="4.0")
        self.layered_gap_sld = tk.StringVar(value="6.0")
        self.layered_scale = tk.StringVar(value="0.10")
        self.layered_background = tk.StringVar(value="0.0")
        self.layered_thickness_width = tk.StringVar(value="0.05")
        self.layered_global_series = tk.BooleanVar(value=False)
        self.layered_fit_count = tk.BooleanVar(value=True)
        self.interaction_radius_nm = tk.StringVar(value="10.0")
        self.interaction_volume_fraction = tk.StringVar(value="0.10")
        self.interaction_stickiness = tk.StringVar(value="0.20")
        self.interaction_perturbation = tk.StringVar(value="0.05")
        self.interaction_well_depth = tk.StringVar(value="0.50")
        self.interaction_well_width = tk.StringVar(value="1.20")
        self.interaction_charge = tk.StringVar(value="5.0")
        self.interaction_screening_nm = tk.StringVar(value="5.0")
        self.interaction_temperature_k = tk.StringVar(value="298.15")
        self.interaction_dielectric = tk.StringVar(value="78.3")
        self.interaction_scale = tk.StringVar(value="1.0")
        self.interaction_background = tk.StringVar(value="0.0")
        self.interaction_radius_pd = tk.StringVar(value="0.0")
        self.contrast_solid_fraction = tk.StringVar(value="0.70")
        self.contrast_third_fraction = tk.StringVar(value="0.10")
        self.contrast_correlation_nm = tk.StringVar(value="10.0")
        self.contrast_calibration = tk.StringVar(value="1.0")
        self.contrast_background = tk.StringVar(value="0.0")
        self.contrast_sld_uncertainty = tk.StringVar(value="0.0")
        self.contrast_reference_provenance = tk.StringVar(
            value="user supplied reference"
        )
        self.pt_onset_mpa = tk.StringVar(value="2.4")
        self.pt_gas_slope = tk.StringVar(value="0.035")
        self.pt_radius_onset = tk.StringVar(value="8.0")
        self.pt_radius_slope = tk.StringVar(value="4.0")
        self.pt_radius_cv = tk.StringVar(value="0.20")
        self.pt_gas = tk.StringVar(value="CO2")
        self.pt_pore_radius = tk.StringVar(value="10.0")
        self.pt_pore_cv = tk.StringVar(value="0.30")
        self.pt_pore_fraction = tk.StringVar(value="0.05")
        self.pt_layer_capacity = tk.StringVar(value="0.8")
        self.pt_langmuir_pressure = tk.StringVar(value="3.0")
        self.pt_sorbed_density = tk.StringVar(value="")
        self.pt_liquid_sld = tk.StringVar(value="6.0")
        self.pt_matrix_sld = tk.StringVar(value="4.17")
        self.pt_matrix_scale = tk.StringVar(value="0.02")
        self.pt_matrix_corr = tk.StringVar(value="25.0")
        self.pt_background = tk.StringVar(value="0.001")
        self.pt_property_uncertainty = tk.StringVar(value="0.02")
        # Series-wide CO2 density entry of older projects; no longer shown.  Gas
        # densities now come per state from the Properties table.
        self.pt_co2_density = tk.StringVar(value="")
        self.composite_template = tk.StringVar(value=TEMPLATE_MATRIX_FRACTURE)
        self.composite_kinds = tk.StringVar(value="random_dab;lamellar_fracture")
        self.composite_kind_choice = tk.StringVar(value=ALLOWED_KINDS[0])
        self.composite_background = tk.StringVar(value="0.0")
        self.realspace_dmax_nm = tk.StringVar(value="20.0")
        self.realspace_r_bins = tk.StringVar(value="96")
        self.realspace_regularization = tk.StringVar(value="")
        self.realspace_positivity = tk.BooleanVar(value=True)
        self.realspace_scan_dmax = tk.BooleanVar(value=False)
        self.realspace_dmax_min = tk.StringVar(value="15.0")
        self.realspace_dmax_max = tk.StringVar(value="30.0")
        self.realspace_dmax_count = tk.StringVar(value="5")
        self.realspace_rmax_nm = tk.StringVar(value="50.0")
        self.realspace_volume_fraction = tk.StringVar(value="")
        self.radius_min_nm = tk.StringVar()
        self.radius_max_nm = tk.StringVar()
        self.bins = tk.StringVar(value="72")
        self.basis_functions = tk.StringVar(value="12")
        self.smoothness = tk.StringVar(value="0.08")
        self.initial_distribution_mode = tk.StringVar(value="Fractal-based")
        self.initial_fractal_dimension = tk.StringVar(value="2.8")
        self.resolution_iterations = tk.StringVar(value="3")
        self.maximum_porosity_warning = tk.StringVar(value="0.60")
        self.distribution_basis = tk.StringVar(value=DISTRIBUTION_BASIS_RADIUS)
        self.aspect_ratio = tk.StringVar(value="1.0")
        self.secondary_aspect_ratio = tk.StringVar(value="1.0")
        self.aspect_ratio_mode = tk.StringVar(value="Fixed")
        self.orientation_order = tk.StringVar(value="32")
        self.azimuth_order = tk.StringVar(value="48")

        self.algorithm = tk.StringVar(value=self.ALGORITHM_OPTIONS[0])
        self.max_iterations = tk.StringVar(value="2500")
        self.tolerance = tk.StringVar(value="1e-7")
        self.robust_loss = tk.StringVar(value="soft_l1")
        self.posterior_draws = tk.StringVar(value="400")
        self.use_d_intensity = tk.BooleanVar(value=True)
        self.use_d_q = tk.BooleanVar(value=True)

        # The Scattering Models inspector is deliberately fixed-width. Controls
        # are compact and labels wrap, so only vertical scrolling is required.
        canvas_host = ttk.Frame(self, style="Page.TFrame")
        canvas_host.pack(fill="both", expand=True)
        canvas_host.grid_rowconfigure(0, weight=1)
        canvas_host.grid_columnconfigure(0, weight=1)
        self.settings_canvas = tk.Canvas(
            canvas_host,
            background=PALETTE["panel"],
            highlightthickness=0,
            borderwidth=0,
        )
        vertical = ttk.Scrollbar(
            canvas_host, orient="vertical", command=self.settings_canvas.yview
        )
        self.settings_canvas.configure(yscrollcommand=vertical.set)
        self.settings_canvas.grid(row=0, column=0, sticky="nsew")
        vertical.grid(row=0, column=1, sticky="ns")
        self.content = ttk.Frame(self.settings_canvas, style="Page.TFrame", padding=7)
        self.technique_indicator = ttk.Label(
            self.content,
            text="SANS · neutron contrast",
            style="Muted.TLabel",
            font=("Segoe UI Semibold", 8),
        )
        #self.technique_indicator.pack(fill="x", padx=1, pady=(0, 5))
        self._content_window = self.settings_canvas.create_window(
            (0, 0), window=self.content, anchor="nw"
        )
        self.content.bind("<Configure>", self._content_configured, add="+")
        self.settings_canvas.bind("<Configure>", self._canvas_configured, add="+")
        self.settings_canvas.bind(
            "<MouseWheel>",
            lambda event: self.settings_canvas.yview_scroll(
                int(-event.delta / 120), "units"
            ),
            add="+",
        )
        self._build_preprocessing_box()
        self._build_model_box()
        self._build_fitting_box()
        self._rebuild_model_settings()
        self.after_idle(
            lambda: _bind_vertical_mousewheel(
                self.content,
                lambda units: self.settings_canvas.yview_scroll(units, "units"),
            )
        )

    def set_sas_context_provider(self, provider: Callable[[], SASContext]) -> None:
        self._sas_context_provider = provider
        self.refresh_probe_labels()

    def sas_context(self) -> SASContext:
        return self._sas_context_provider()

    def refresh_probe_labels(self) -> None:
        context = self.sas_context()
        if context.technique is ScatteringTechnique.SANS:
            text = "SANS · neutron contrast"
        else:
            text = "SAXS · X-ray contrast"
        self.technique_indicator.configure(text=text)
        for section in ("preprocessing", "model", "algorithm"):
            self._refresh_help_text(section)

    def _content_configured(self, _event: object | None = None) -> None:
        if hasattr(self, "model_settings_body"):
            for child in list(self.model_settings_body.winfo_children()):
                if not isinstance(child, ttk.Label):
                    continue
                try:
                    wraplength = int(float(child.cget("wraplength") or 0))
                except (TypeError, ValueError, tk.TclError):
                    wraplength = 0
                if (
                    child.cget("style") == "Quiet.TLabel"
                    and wraplength == INSPECTOR_TEXT_WRAP
                ):
                    child.destroy()
            self._refresh_help_text("model")
        self.settings_canvas.configure(scrollregion=self.settings_canvas.bbox("all"))
        self.after_idle(
            lambda: _bind_vertical_mousewheel(
                self.content,
                lambda units: self.settings_canvas.yview_scroll(units, "units"),
            )
        )

    def _canvas_configured(self, event: tk.Event) -> None:
        # Never let a long label or selector resize the inspector. The content
        # follows the available canvas width and uses vertical scrolling only.
        self.settings_canvas.itemconfigure(
            self._content_window,
            width=max(1, int(event.width)),
        )

    @staticmethod
    def _configure_full_dropdown(combo: ttk.Combobox) -> ttk.Combobox:
        return _configure_full_dropdown(combo)

    def _field_host(
        self,
        parent: tk.Misc,
        label: str,
        variable: tk.Variable,
        row: int,
        column: int,
        *,
        kind: str = "entry",
        values: tuple[str, ...] = (),
        width: int | None = None,
    ) -> tk.Widget:
        host = ttk.Frame(parent, style="Panel.TFrame")
        host.grid(row=row, column=column, sticky="ew", padx=3, pady=2)
        ttk.Label(
            host,
            text=label,
            wraplength=150,
            justify="left",
        ).pack(anchor="w")
        if width is not None:
            control_width = int(width)
        elif kind == "combo":
            control_width = COMPACT_COMBO_WIDTH
        else:
            control_width = self.FIELD_WIDTH
        if kind == "combo":
            control = self._configure_full_dropdown(
                ttk.Combobox(
                    host,
                    textvariable=variable,
                    values=values,
                    state="readonly",
                    width=control_width,
                )
            )
        elif kind == "spin":
            control = ttk.Spinbox(
                host,
                textvariable=variable,
                from_=0,
                to=100,
                increment=5,
                width=control_width,
            )
        else:
            control = ttk.Entry(host, textvariable=variable, width=control_width)
        control.pack(anchor="w")
        return control

    def _build_preprocessing_box(self) -> None:
        preprocessing = ttk.LabelFrame(
            self.content,
            text="Pre-processing",
            style="ToolGroup.TLabelframe",
            padding=(6, 3),
        )
        preprocessing.pack(fill="x")
        self.preprocessing_frame = preprocessing

        BlackCheckbutton(
            preprocessing,
            text="Cut-off",
            variable=self.cutoff_enabled,
            command=lambda: self._refresh_help_text("preprocessing"),
        ).grid(row=0, column=0, sticky="w", padx=3, pady=2)
        self._field_host(preprocessing, "Q min", self.cutoff_qmin, 0, 1)
        self._field_host(preprocessing, "Q max", self.cutoff_qmax, 0, 2)

        BlackCheckbutton(
            preprocessing,
            text="Background",
            variable=self.background_enabled,
            command=lambda: self._refresh_help_text("preprocessing"),
        ).grid(row=1, column=0, sticky="w", padx=3, pady=2)
        self.background_method_combo = self._field_host(
            preprocessing,
            "Method",
            self.background_method,
            1,
            1,
            kind="combo",
            values=("porod_plus_constant", "high_q_mean", "manual", "none"),
            width=16,
        )
        self.background_method_combo.bind(
            "<<ComboboxSelected>>",
            lambda _event: self._refresh_help_text("preprocessing"),
            add="+",
        )
        self._field_host(preprocessing, "Manual I", self.manual_background, 1, 2)
        self._field_host(preprocessing, "Q min", self.background_qmin, 2, 1)
        self._field_host(preprocessing, "Q max", self.background_qmax, 2, 2)

        BlackCheckbutton(
            preprocessing,
            text="Smoothing",
            variable=self.smoothing_enabled,
            command=lambda: self._refresh_help_text("preprocessing"),
        ).grid(row=3, column=0, sticky="w", padx=3, pady=2)
        self._field_host(preprocessing, "Q min", self.smoothing_qmin, 3, 1)
        self._field_host(preprocessing, "Q max", self.smoothing_qmax, 3, 2)
        self._field_host(
            preprocessing,
            "Strength %",
            self.smoothing_strength,
            4,
            1,
            kind="spin",
            width=9,
        )

        self.preprocessing_help_button = HelpIconButton(
            preprocessing,
            lambda: self._toggle_help("preprocessing"),
            "Show or hide pre-processing guidance",
        )
        self.preprocessing_help_button.place(relx=1.0, x=-4, y=-2, anchor="ne")
        for column in range(3):
            preprocessing.grid_columnconfigure(column, weight=1, uniform="preprocess")

    def _build_model_box(self) -> None:
        self.model_box = ttk.LabelFrame(
            self.content,
            text="Model and settings",
            style="ToolGroup.TLabelframe",
            padding=(7, 5),
        )
        self.model_box.pack(fill="x", pady=(5, 0))
        self.model_help_button = HelpIconButton(
            self.model_box,
            lambda: self._toggle_help("model"),
            "Show or hide guidance for the selected scattering model",
        )
        self.model_help_button.place(relx=1.0, x=-4, y=-2, anchor="ne")
        ttk.Label(self.model_box, text="Model family").pack(anchor="w")
        self.family_combo = self._configure_full_dropdown(
            ttk.Combobox(
                self.model_box,
                textvariable=self.family_name,
                values=all_family_display_names(),
                state="readonly",
                width=MODEL_SELECTOR_WIDTH,
            )
        )
        self.family_combo.pack(anchor="w", pady=(0, 4))
        self.family_combo.bind("<<ComboboxSelected>>", self._family_selected)
        ttk.Label(self.model_box, text="Model").pack(anchor="w")
        self.model_combo = self._configure_full_dropdown(
            ttk.Combobox(
                self.model_box,
                textvariable=self.model_name,
                values=model_display_names(self.family_name.get()),
                state="readonly",
                width=MODEL_SELECTOR_WIDTH,
            )
        )
        self.model_combo.pack(anchor="w", pady=(0, 4))
        self.model_combo.bind("<<ComboboxSelected>>", self._model_selected)
        self.model_settings_body = ttk.Frame(self.model_box, style="Panel.TFrame")
        self.model_settings_body.pack(fill="x")

    def _build_fitting_box(self) -> None:
        fitting = ttk.LabelFrame(
            self.content,
            text="Fitting algorithm",
            style="ToolGroup.TLabelframe",
            padding=(7, 5),
        )
        fitting.pack(fill="x", pady=(5, 0))
        self.fitting_frame = fitting
        self.algorithm_help_button = HelpIconButton(
            fitting,
            lambda: self._toggle_help("algorithm"),
            "Show or hide guidance for the selected fitting algorithm",
        )
        self.algorithm_help_button.place(relx=1.0, x=-4, y=-2, anchor="ne")
        self.algorithm_combo = self._field_host(
            fitting,
            "Algorithm",
            self.algorithm,
            0,
            0,
            kind="combo",
            values=self.ALGORITHM_OPTIONS,
            width=22,
        )
        self.algorithm_combo.bind("<<ComboboxSelected>>", self._algorithm_selected)
        self.fitting_settings_body = ttk.Frame(fitting, style="Panel.TFrame")
        self.fitting_settings_body.grid(row=1, column=0, columnspan=2, sticky="ew")
        fitting.grid_columnconfigure(0, weight=1, uniform="fit")
        fitting.grid_columnconfigure(1, weight=1, uniform="fit")
        self._rebuild_fitting_settings()

    def _algorithm_selected(self, _event: object | None = None) -> None:
        self._rebuild_fitting_settings()
        self._refresh_help_text("algorithm")

    def _help_button(self, section: str) -> HelpIconButton:
        buttons = {
            "preprocessing": self.preprocessing_help_button,
            "model": self.model_help_button,
            "algorithm": self.algorithm_help_button,
        }
        return buttons[section]

    def _help_text(self, section: str) -> str:
        providers = {
            "preprocessing": self._preprocessing_help_text,
            "model": self._model_help_text,
            "algorithm": self._algorithm_help_text,
        }
        return providers[section]()

    def _close_help(self, section: str) -> None:
        popup = self._help_popups.pop(section, None)
        if popup is None:
            return
        try:
            popup[0].destroy()
        except tk.TclError:
            pass

    def _toggle_help(self, section: str) -> None:
        if section in self._help_popups:
            self._close_help(section)
            return
        # Keep a single uncluttered note card open at a time.
        for other in tuple(self._help_popups):
            self._close_help(other)
        button = self._help_button(section)
        window = tk.Toplevel(self)
        window.wm_overrideredirect(True)
        try:
            window.attributes("-topmost", True)
        except tk.TclError:
            pass
        frame = tk.Frame(
            window,
            background="#FFFFFF",
            highlightbackground="#AEB9C3",
            highlightcolor="#AEB9C3",
            highlightthickness=1,
            borderwidth=0,
        )
        frame.pack(fill="both", expand=True)
        label = tk.Label(
            frame,
            text=self._help_text(section),
            background="#FFFFFF",
            foreground="#111111",
            justify="left",
            anchor="nw",
            wraplength=330,
            font=("Segoe UI", 9),
            padx=11,
            pady=9,
        )
        label.pack(fill="both", expand=True)
        window.update_idletasks()
        width = max(270, min(360, int(window.winfo_reqwidth())))
        height = int(window.winfo_reqheight())
        screen_width = int(button.winfo_screenwidth())
        screen_height = int(button.winfo_screenheight())
        x = int(button.winfo_rootx() + button.winfo_width() - width)
        y = int(button.winfo_rooty() + button.winfo_height() + 4)
        x = max(8, min(x, screen_width - width - 8))
        if y + height > screen_height - 8:
            y = max(8, int(button.winfo_rooty() - height - 4))
        window.geometry(f"{width}x{height}+{x}+{y}")
        self._help_popups[section] = (window, label)

    def _refresh_help_text(self, section: str) -> None:
        popup = self._help_popups.get(section)
        if popup is None:
            return
        try:
            popup[1].configure(text=self._help_text(section))
            popup[0].update_idletasks()
        except tk.TclError:
            self._help_popups.pop(section, None)

    def _preprocessing_help_text(self) -> str:
        context = self.sas_context()
        if context.technique is ScatteringTechnique.SANS:
            probe_note = (
                "SANS project — preprocessing acts on reduced 1-D neutron data. "
                "Neutron coherent SLD defines contrast; verified absolute intensity is required for quantitative absolute outputs."
            )
        else:
            probe_note = (
                "SAXS project — preprocessing acts on reduced 1-D X-ray data after upstream detector, transmission, cell/background, and calibration corrections as applicable. "
                "X-ray SLD is derived from electron density; verified absolute intensity is required for quantitative absolute outputs."
            )
        notes: list[str] = [probe_note]
        if self.cutoff_enabled.get():
            notes.append(
                "Cut-off — only data inside the user-defined Q limits are retained for correction and fitting; a blank bound leaves that side unconstrained."
            )
        if self.background_enabled.get():
            method = self.background_method.get()
            methods = {
                "porod_plus_constant": "fits the high-Q Porod-plus-constant tail and subtracts its constant contribution",
                "high_q_mean": "subtracts the mean intensity in the selected high-Q background range",
                "manual": "subtracts the entered Manual I value",
                "none": "leaves the background unchanged even though the background option is enabled",
            }
            notes.append(f"Background — {methods.get(method, method)}.")
        if self.smoothing_enabled.get():
            notes.append(
                "Smoothing — applies the qualified local polynomial smoothing only inside its optional Q range; Strength % controls the smoothing intensity."
            )
        if len(notes) == 1:
            notes.append("No pre-processing operation is enabled; the measured profile is fitted as loaded.")
        notes.append(
            "Enabled operations are applied automatically when Analyse is pressed, in the fixed order: cut-off → background → smoothing. No separate Apply step is required."
        )
        return "\n\n".join(notes)

    def _model_help_text(self) -> str:
        family = self.family_name.get()
        model = self.model_name.get()
        context = self.sas_context()
        if context.technique is ScatteringTechnique.SANS:
            probe_detail = (
                "SANS contrast uses coherent neutron scattering-length density. "
                "The geometry/morphology model is shared with conventional SAXS; only probe-dependent contrast changes."
            )
        else:
            probe_detail = (
                "SAXS contrast uses X-ray scattering-length density derived from electron density or supplied directly. "
                "The geometry/morphology model is shared with SANS; ASAXS near an absorption edge is intentionally outside this workflow."
            )
        try:
            record = resolve_model(family, model)
            details = [
                f"{model} — {family}.",
                probe_detail,
                f"Qualified use: {record.validity_domain}",
                f"Scientific basis: {record.provenance}",
            ]
        except KeyError:
            details = [f"{model} — {family}.", probe_detail]
        if family == PORES_AND_PARTICLES:
            normalized = normalize_model_name(model)
            geometry = {
                ANALYTICAL_SPHERE: "Spherical geometry is fixed; the recovered distribution is expressed on the selected radius or equivalent-volume-diameter basis.",
                CLASSIC_SPHERE: "Classical spherical form-factor geometry is fixed; no additional aspect-ratio parameter is required.",
                SPHEROID: "The axial ratio c/a controls oblate, spherical-limit, or prolate geometry while orientation averaging remains explicit.",
                CYLINDER: "L/(2R) controls disc-like through rod-like cylinders; radius/diameter distribution and aspect ratio remain separate quantities.",
                TRIAXIAL: "Ordered b/a and c/a ratios define the triaxial geometry and must remain physically ordered.",
                SHALE_PORE: "The finite shale-pore geometry uses separate in-plane and aperture ratios so pore size and anisotropic shape are not conflated.",
            }.get(normalized)
            if geometry:
                details.append(geometry)
            details.append(
                "Automatic/Fractal-based initialization seeds the optimizer only; it does not constrain the final recovered size distribution."
            )
        details.append(
            "Intensity scale — relative or unverified profiles may still support compatible shape/relative analyses, but MATSAS suppresses absolute porosity, number-density, surface-area, and invariant-derived absolute quantities until absolute calibration is verified."
        )
        return "\n\n".join(details)

    def _algorithm_help_text(self) -> str:
        algorithm = self.algorithm.get()
        descriptions = {
            "Trust-region least squares": (
                "Trust-region least squares — bounded nonlinear least-squares fitting. Robust loss can reduce the influence of outliers while dI and dQ weighting use available measurement/resolution uncertainties. Uncertainty draws are generated after the optimum is found."
            ),
            "Nelder–Mead": (
                "Nelder–Mead — derivative-free simplex optimization. It is useful when local derivative information is unreliable, but it can require more function evaluations and should be checked for convergence from physically sensible starting values. Uncertainty draws are evaluated around the fitted solution."
            ),
            "Bayesian MAP": (
                "Bayesian MAP — maximizes the posterior objective under the model's bounded parameterization, then uses the requested posterior draws to quantify parameter and derived-result uncertainty."
            ),
        }
        context = self.sas_context()
        probe = (
            "The optimizer is probe-independent; SANS uses neutron contrast and SAXS uses X-ray/electron-density contrast."
            if context.technique is ScatteringTechnique.SANS
            else "The optimizer is probe-independent; SAXS uses X-ray/electron-density contrast and SANS uses neutron contrast."
        )
        weighting = (
            f"Current weighting: dI {'on' if self.use_d_intensity.get() else 'off'}, "
            f"dQ {'on' if self.use_d_q.get() else 'off'}. Maximum iterations and tolerance control the numerical stopping criteria."
        )
        scale = (
            "Absolute/relative scale is a scientific-output policy, not an optimizer setting: relative or unverified data do not yield absolute quantities that require calibrated intensity."
        )
        return descriptions.get(algorithm, algorithm) + "\n\n" + probe + "\n\n" + weighting + "\n\n" + scale

    def _rebuild_fitting_settings(self) -> None:
        for child in self.fitting_settings_body.winfo_children():
            child.destroy()
        body = self.fitting_settings_body
        self._field_host(body, "Maximum iterations", self.max_iterations, 0, 0)
        self._field_host(body, "Tolerance", self.tolerance, 0, 1)
        algorithm = self.algorithm.get()
        row = 1
        if algorithm == "Trust-region least squares":
            self.robust_loss_combo = self._field_host(
                body,
                "Robust loss",
                self.robust_loss,
                row,
                0,
                kind="combo",
                values=("linear", "soft_l1", "huber", "cauchy", "arctan"),
            )
            draws_label = "Uncertainty draws"
        elif algorithm == "Nelder–Mead":
            self.robust_loss_combo = None
            draws_label = "Uncertainty draws"
        else:
            self.robust_loss_combo = None
            draws_label = "Posterior draws"
        self.draws_control = self._field_host(
            body, draws_label, self.posterior_draws, row, 0
        )
        weighting = ttk.Frame(body, style="Panel.TFrame")
        weighting.grid(row=row + 1, column=0, columnspan=2, sticky="ew", padx=3, pady=2)
        BlackCheckbutton(
            weighting, text="Use dI weighting", variable=self.use_d_intensity
        ).pack(side="left")
        BlackCheckbutton(
            weighting, text="Use dQ weighting", variable=self.use_d_q
        ).pack(side="left", padx=(12, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="fit")
        self._content_configured()

    def _family_selected(self, _event: object | None = None) -> None:
        names = model_display_names(self.family_name.get())
        self.model_combo.configure(values=names)
        if self.model_name.get() not in names:
            self.model_name.set(names[0])
        self._model_selected()

    def _model_selected(self, _event: object | None = None) -> None:
        if self.family_name.get() != PORES_AND_PARTICLES:
            self._rebuild_model_settings()
            return
        defaults = {
            ANALYTICAL_SPHERE: ("1.0", "1.0", "Fixed"),
            CLASSIC_SPHERE: ("1.0", "1.0", "Fixed"),
            SPHEROID: ("0.35", "1.0", "Fixed"),
            CYLINDER: ("5.0", "1.0", "Fixed"),
            TRIAXIAL: ("0.65", "0.25", "Fixed"),
            SHALE_PORE: ("0.40", "0.08", "Fixed"),
        }
        primary, secondary, mode = defaults.get(
            normalize_model_name(self.model_name.get()), ("1.0", "1.0", "Fixed")
        )
        self.aspect_ratio.set(primary)
        self.secondary_aspect_ratio.set(secondary)
        self.aspect_ratio_mode.set(mode)
        polar_order, azimuth_order = recommended_orientation_orders(
            self.model_name.get()
        )
        self.orientation_order.set(str(polar_order))
        self.azimuth_order.set(str(azimuth_order))
        self._rebuild_model_settings()

    def _distribution_basis_selected(self, _event: object | None = None) -> None:
        self._rebuild_model_settings()

    def _initialisation_selected(self, _event: object | None = None) -> None:
        self._rebuild_model_settings()

    def _normalization_selected(self, _event: object | None = None) -> None:
        self._rebuild_model_settings()

    def _rebuild_random_settings(self) -> None:
        body = self.model_settings_body
        self.random_normalization_combo = self._field_host(
            body,
            "Normalization",
            self.normalization_mode,
            0,
            0,
            kind="combo",
            values=NORMALIZATION_MODES,
        )
        self.random_normalization_combo.bind(
            "<<ComboboxSelected>>", self._normalization_selected
        )
        self._field_host(
            body, "Correlation length (nm)", self.correlation_length_nm, 0, 1
        )
        if self.normalization_mode.get() == ABSOLUTE_MODE:
            self._field_host(body, "Volume fraction", self.random_volume_fraction, 1, 0)
            self._field_host(
                body,
                "Volume-fraction uncertainty",
                self.random_volume_fraction_uncertainty,
                1,
                1,
            )
            self._field_host(
                body, "SLD contrast (10⁻⁶ Å⁻²)", self.random_contrast_1e6_a2, 2, 0
            )
            self._field_host(
                body, "SLD-contrast uncertainty", self.random_contrast_uncertainty, 2, 1
            )
            row = 3
            note = "Absolute normalization treats volume fraction and SLD contrast as supplied physical inputs; a single one-dimensional curve does not independently identify both. When a dataset has SLD1 and SLD2 on the Properties tab, |SLD1 - SLD2| replaces the contrast entered here."
        else:
            self._field_host(
                body, "Relative amplitude (cm⁻¹)", self.random_amplitude_cm1, 1, 0
            )
            row = 2
            note = "Relative-amplitude mode is used when absolute contrast or composition is insufficiently constrained. Correlation length is a statistical scale, not an equivalent pore radius."
        self._field_host(
            body, "Model background (cm⁻¹)", self.random_background_cm1, row, 0
        )
        ttk.Label(
            body, text=note, style="Quiet.TLabel", wraplength=INSPECTOR_TEXT_WRAP, justify="left"
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_interface_settings(self) -> None:
        body = self.model_settings_body
        try:
            model_id = resolve_model(
                self.family_name.get(), self.model_name.get()
            ).model_id
        except KeyError:
            return
        if model_id == SURFACE_FRACTAL_ID:
            self._field_host(
                body, "Surface-fractal dimension", self.surface_dimension, 0, 0
            )
            self._field_host(
                body, "Lower cutoff (nm)", self.fractal_lower_cutoff_nm, 0, 1
            )
            self._field_host(
                body, "Upper cutoff (nm)", self.fractal_upper_cutoff_nm, 1, 0
            )
            row = 2
            amp = self.interface_amplitude_cm1
            bg = self.interface_background_cm1
            note = "Interpret only within the published finite Q and structural-scale window."
        elif model_id == DIFFUSE_INTERFACE_ID:
            self._field_host(
                body, "Domain scale (nm)", self.interface_domain_scale_nm, 0, 0
            )
            self._field_host(
                body, "Interface width (nm)", self.interface_width_nm, 0, 1
            )
            row = 2
            amp = self.interface_amplitude_cm1
            bg = self.interface_background_cm1
            note = "Diffuse-interface damping is fitted separately from instrumental dQ smearing."
        elif model_id == MASS_FRACTAL_ID:
            self._field_host(body, "Mass-fractal dimension", self.mass_dimension, 0, 0)
            self._field_host(
                body, "Primary-unit size (nm)", self.aggregate_primary_nm, 0, 1
            )
            self._field_host(
                body, "Correlation length (nm)", self.aggregate_correlation_nm, 1, 0
            )
            row = 2
            amp = self.aggregate_amplitude_cm1
            bg = self.aggregate_background_cm1
            note = "Primary-unit size and aggregate correlation length remain distinct finite structural scales."
        else:
            self._field_host(body, "Mass-fractal dimension", self.mass_dimension, 0, 0)
            self._field_host(
                body, "Surface-fractal dimension", self.combined_surface_dimension, 0, 1
            )
            self._field_host(
                body, "Primary-unit Rg (nm)", self.aggregate_primary_nm, 1, 0
            )
            self._field_host(
                body, "Aggregate Rg (nm)", self.aggregate_correlation_nm, 1, 1
            )
            row = 2
            amp = self.aggregate_amplitude_cm1
            bg = self.aggregate_background_cm1
            note = "Two-regime interpretation requires separated scales, Q support and profile-likelihood evidence."
        self._field_host(body, "Amplitude (cm⁻¹)", amp, row, 0)
        self._field_host(body, "Background (cm⁻¹)", bg, row, 1)
        ttk.Label(
            body, text=note, style="Quiet.TLabel", wraplength=INSPECTOR_TEXT_WRAP, justify="left"
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _hierarchy_level_delta(self, delta: int) -> None:
        try:
            value = int(self.hierarchy_level_count.get())
        except ValueError:
            value = 1
        self.hierarchy_level_count.set(str(min(3, max(1, value + delta))))
        self._rebuild_model_settings()

    def _rebuild_hierarchical_settings(self) -> None:
        body = self.model_settings_body
        try:
            model_id = resolve_model(
                self.family_name.get(), self.model_name.get()
            ).model_id
        except KeyError:
            return
        if model_id == UNIFIED_ID:
            row0 = ttk.Frame(body, style="Panel.TFrame")
            row0.grid(row=0, column=0, columnspan=2, sticky="ew", padx=3, pady=2)
            ttk.Label(
                row0,
                text=f"Levels: {self.hierarchy_level_count.get()}",
                style="Quiet.TLabel",
            ).pack(side="left")
            ttk.Button(
                row0,
                text="Add level",
                command=lambda: self._hierarchy_level_delta(1),
                style="Small.TButton",
            ).pack(side="left", padx=(8, 2))
            ttk.Button(
                row0,
                text="Remove level",
                command=lambda: self._hierarchy_level_delta(-1),
                style="Small.TButton",
            ).pack(side="left")
            self._field_host(
                body, "Rg values, largest→smallest (nm)", self.hierarchy_rgs_nm, 1, 0
            )
            self._field_host(body, "Power exponents", self.hierarchy_powers, 1, 1)
            self._field_host(
                body, "Guinier scales (cm⁻¹)", self.hierarchy_guinier_cm1, 2, 0
            )
            self._field_host(body, "Power scales", self.hierarchy_power_scales, 2, 1)
            self._field_host(
                body, "Background (cm⁻¹)", self.hierarchy_background_cm1, 3, 0
            )
            note = "One to three strictly ordered Beaucage levels; level order is deterministic and complexity is tested by component removal."
        elif model_id == TEUBNER_STREY_ID:
            self._field_host(body, "Periodicity (nm)", self.ts_periodicity_nm, 0, 0)
            self._field_host(
                body, "Correlation length (nm)", self.ts_correlation_nm, 0, 1
            )
            self._field_host(body, "Amplitude (cm⁻¹)", self.ts_amplitude_cm1, 1, 0)
            self._field_host(body, "Background (cm⁻¹)", self.ts_background_cm1, 1, 1)
            note = "Teubner-Strey uses the constrained bicontinuous peak coefficient domain; periodicity and correlation length remain distinct."
        else:
            self._field_host(body, "Peak Q (Å⁻¹)", self.peak_q_a_inv, 0, 0)
            self._field_host(
                body, "Correlation length (nm)", self.peak_correlation_nm, 0, 1
            )
            self._field_host(body, "Peak scale (cm⁻¹)", self.peak_scale_cm1, 1, 0)
            self._field_host(body, "Q⁻⁴ tail scale", self.peak_porod_scale, 1, 1)
            self._field_host(body, "Background (cm⁻¹)", self.peak_background_cm1, 2, 0)
            note = "Validity-restricted empirical correlation peak, distinct from the Teubner-Strey coefficient model."
        ttk.Label(
            body, text=note, style="Quiet.TLabel", wraplength=INSPECTOR_TEXT_WRAP, justify="left"
        ).grid(row=5, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_core_shell_settings(self) -> None:
        body = self.model_settings_body
        record = resolve_model(self.family_name.get(), self.model_name.get())
        mode_control = self._field_host(
            body,
            "Distribution mode",
            self.core_shell_distribution_mode,
            0,
            0,
            kind="combo",
            values=DISTRIBUTION_MODES,
        )
        mode_control.bind(
            "<<ComboboxSelected>>", lambda _event: self._rebuild_model_settings()
        )
        self._field_host(body, "Core radius (nm)", self.core_shell_core_radius_nm, 0, 1)
        self._field_host(
            body, "Shell thickness (nm)", self.core_shell_thickness_nm, 1, 0
        )
        self._field_host(body, "Distribution width (CV)", self.core_shell_width, 1, 1)
        self._field_host(body, "Core SLD (10⁻⁶ Å⁻²)", self.core_shell_core_sld, 2, 0)
        self._field_host(body, "Shell SLD (10⁻⁶ Å⁻²)", self.core_shell_shell_sld, 2, 1)
        self._field_host(
            body, "Matrix/medium SLD (10⁻⁶ Å⁻²)", self.core_shell_matrix_sld, 3, 0
        )
        self._field_host(body, "Outer volume fraction", self.core_shell_scale, 3, 1)
        self._field_host(body, "Background (cm⁻¹)", self.core_shell_background, 4, 0)
        row = 5
        if record.model_id == CORE_SHELL_SPHEROID_ID:
            self._field_host(
                body, "Core axial ratio", self.core_shell_aspect_ratio, row, 0
            )
            self._field_host(
                body,
                "Polar/equatorial shell ratio",
                self.core_shell_shell_polar_ratio,
                row,
                1,
            )
            self._field_host(
                body, "Orientation order", self.core_shell_orientation_order, row + 1, 0
            )
            row += 2
        elif record.model_id == CORE_SHELL_CYLINDER_ID:
            self._field_host(body, "Core L/(2R)", self.core_shell_length_ratio, row, 0)
            self._field_host(
                body, "Orientation order", self.core_shell_orientation_order, row, 1
            )
            row += 1
        interpretation = "Use the core/shell geometry for a coated pore or inclusion, mineral alteration rim, or adsorbed fluid film. The same published scattering amplitude is used for every interpretation."
        if self.core_shell_distribution_mode.get() == TOTAL_SIZE_MODE:
            distribution_note = "The outer size is distributed while shell thickness stays fixed; non-positive derived core sizes fail closed."
        else:
            distribution_note = "Shell thickness is distributed while core size stays fixed. Independent unrestricted core-size/thickness distributions are intentionally not enabled."
        ttk.Label(
            body,
            text=distribution_note
            + " "
            + interpretation
            + " When a dataset has SLD1 and SLD2 on the Properties tab, they replace the Matrix SLD (SLD1) and Core SLD (SLD2) entered here.",
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_layered_settings(self) -> None:
        body = self.model_settings_body
        record = resolve_model(self.family_name.get(), self.model_name.get())
        self._field_host(
            body, "Layer/wall thickness (nm)", self.layered_thickness_nm, 0, 0
        )
        self._field_host(body, "Layer SLD (10⁻⁶ Å⁻²)", self.layered_sld, 0, 1)
        self._field_host(body, "Pore-fluid SLD (10⁻⁶ Å⁻²)", self.layered_gap_sld, 1, 0)
        self._field_host(body, "Material volume fraction", self.layered_scale, 1, 1)
        row = 2
        if record.model_id == LAMELLA_ID:
            self._field_host(
                body, "Thickness width (CV)", self.layered_thickness_width, row, 0
            )
            note = "Laterally infinite randomly oriented sheet normalization; thickness polydispersity is deterministic."
        else:
            self._field_host(
                body, "Pore aperture / gap (nm)", self.layered_gap_nm, row, 0
            )
            self._field_host(body, "Layer count", self.layered_count, row, 1)
            row += 1
            if record.model_id == CAILLE_ID:
                self._field_host(body, "Caille parameter", self.layered_caille, row, 0)
                note = "Caille fluctuations are restricted to η ≤ 0.8; insufficient Bragg orders trigger an identifiability warning."
            else:
                self._field_host(
                    body, "Spacing disorder (relative σ)", self.layered_disorder, row, 0
                )
                note = "Finite stack interference keeps wall thickness, aperture, repeat spacing, count, and disorder physically distinct."
            BlackCheckbutton(
                body,
                text="Fit layer count (entered count is a starting value)",
                variable=self.layered_fit_count,
            ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=2)
            row += 1
            BlackCheckbutton(
                body,
                text="Globally link swelling series",
                variable=self.layered_global_series,
            ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=2)
            row += 1
        self._field_host(body, "Background (cm⁻¹)", self.layered_background, row + 1, 0)
        note += " When a dataset has SLD1 and SLD2 on the Properties tab, they replace the Layer SLD (SLD1) and Pore-fluid SLD (SLD2) entered here."
        ttk.Label(
            body, text=note, style="Quiet.TLabel", wraplength=INSPECTOR_TEXT_WRAP, justify="left"
        ).grid(row=row + 2, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_interaction_settings(self) -> None:
        body = self.model_settings_body
        try:
            record = resolve_model(self.family_name.get(), self.model_name.get())
        except KeyError:
            return
        self._field_host(
            body, "Effective interaction radius (nm)", self.interaction_radius_nm, 0, 0
        )
        self._field_host(
            body, "Volume fraction", self.interaction_volume_fraction, 0, 1
        )
        row = 1
        if record.model_id == STICKY_SPHERE_ID:
            self._field_host(body, "Stickiness", self.interaction_stickiness, row, 0)
            self._field_host(
                body, "Perturbation", self.interaction_perturbation, row, 1
            )
            row += 1
            note = "Sticky-hard-sphere interaction uses the qualified physical root and fails closed when that branch is unavailable."
        elif record.model_id == SQUARE_WELL_ID:
            self._field_host(
                body, "Well depth (kBT)", self.interaction_well_depth, row, 0
            )
            self._field_host(
                body, "Well width / diameter", self.interaction_well_width, row, 1
            )
            row += 1
            note = "Square-well interaction is restricted to its documented low-density, shallow-attraction domain."
        elif record.model_id == SCREENED_CHARGE_ID:
            self._field_host(
                body, "Effective charge (e)", self.interaction_charge, row, 0
            )
            self._field_host(
                body, "Screening length (nm)", self.interaction_screening_nm, row, 1
            )
            row += 1
            self._field_host(
                body,
                "Temperature (K), used when Properties T is blank",
                self.interaction_temperature_k,
                row,
                0,
            )
            self._field_host(
                body,
                "Relative dielectric constant",
                self.interaction_dielectric,
                row,
                1,
            )
            row += 1
            note = "Screened-charge reference-RPA combines the sealed hard-sphere reference with an analytical Yukawa correction; it is not Hayter-MSA."
        else:
            note = "Percus-Yevick hard-sphere interaction. The sealed homogeneous-sphere P(q) is multiplied by S(q) without renormalization."
        self._field_host(
            body, "Radius polydispersity (σ/R, 0 = monodisperse)", self.interaction_radius_pd, row, 0
        )
        row += 1
        self._field_host(body, "Model scale (cm⁻¹)", self.interaction_scale, row, 0)
        self._field_host(body, "Background (cm⁻¹)", self.interaction_background, row, 1)
        ttk.Label(
            body, text=note, style="Quiet.TLabel", wraplength=INSPECTOR_TEXT_WRAP, justify="left"
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_contrast_settings(self) -> None:
        body = self.model_settings_body
        self._field_host(body, "Solid fraction", self.contrast_solid_fraction, 0, 0)
        self._field_host(
            body, "Third-component fraction", self.contrast_third_fraction, 0, 1
        )
        self._field_host(
            body, "Shared correlation length (nm)", self.contrast_correlation_nm, 1, 0
        )
        self._field_host(body, "Calibration scale", self.contrast_calibration, 1, 1)
        self._field_host(
            body, "Common starting background (cm⁻¹)", self.contrast_background, 2, 0
        )
        self._field_host(
            body, "SLD uncertainty (10⁻⁶ Å⁻²)", self.contrast_sld_uncertainty, 2, 1
        )
        self._field_host(
            body, "Reference provenance", self.contrast_reference_provenance, 3, 0
        )
        ttk.Label(
            body,
            text="Each contrast dataset uses its own SLD₁, SLD₂ and SLD₃ (solid, pore fluid, third component) from the Properties table; ρ₁–ρ₃ are stored with the result. Shared structure is fitted globally; multiple admissible invariant roots remain explicit and one curve is never reported as a unique morphology.",
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=5, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_pt_settings(self) -> None:
        body = self.model_settings_body
        try:
            record = resolve_model(self.family_name.get(), self.model_name.get())
        except KeyError:
            return
        self._field_host(
            body, "Gas", self.pt_gas, 0, 0, kind="combo", values=GAS_OPTIONS
        )
        self._field_host(
            body,
            "Gas property uncertainty (relative)",
            self.pt_property_uncertainty,
            0,
            1,
        )
        row = 1
        if record.model_id == GAS_LAYER_ID:
            self._field_host(body, "Pore median radius (nm)", self.pt_pore_radius, row, 0)
            self._field_host(body, "Pore radius width (CV)", self.pt_pore_cv, row, 1)
            row += 1
            self._field_host(body, "Pore volume fraction", self.pt_pore_fraction, row, 0)
            self._field_host(
                body, "Sorbed-layer capacity t_max (nm)", self.pt_layer_capacity, row, 1
            )
            row += 1
            self._field_host(
                body, "Langmuir pressure P_L (MPa)", self.pt_langmuir_pressure, row, 0
            )
            self._field_host(
                body,
                "Sorbed-phase density (g cm⁻³; blank = gas default)",
                self.pt_sorbed_density,
                row,
                1,
            )
            row += 1
            note = (
                "Gas-filled pores: free gas in the pore core and an adsorbed layer on the pore wall, "
                "with layer thickness t = t_max·P/(P_L + P), so the gas adsorbs as pressure rises and desorbs as it falls. "
                "There is no liquid phase. Properties table: SLD₁ = matrix, SLD₂/ρ₂ = free gas, SLD₃/ρ₃ = sorbed gas; "
                "blank cells use the panel values and, for the free gas, the Peng-Robinson density of the selected gas. "
                "A custom gas needs SLD₂ and SLD₃ for every state."
            )
        else:
            self._field_host(
                body, "Exsolution/dissolution onset (MPa)", self.pt_onset_mpa, row, 0
            )
            self._field_host(body, "Gas-fraction slope (MPa⁻¹)", self.pt_gas_slope, row, 1)
            row += 1
            self._field_host(
                body, "Bubble median at onset (nm)", self.pt_radius_onset, row, 0
            )
            self._field_host(body, "Bubble growth (nm MPa⁻¹)", self.pt_radius_slope, row, 1)
            row += 1
            self._field_host(body, "Bubble width (CV)", self.pt_radius_cv, row, 0)
            self._field_host(body, "Pore-liquid SLD (10⁻⁶ Å⁻²)", self.pt_liquid_sld, row, 1)
            row += 1
            note = (
                "Liquid-saturated pores: gas exsolves as bubbles when pressure falls below the onset and "
                "dissolves again when pressure rises above it. Properties table: SLD₁ = matrix, SLD₂ = pore liquid, "
                "SLD₃/ρ₃ = free gas; blank cells use the panel values and, for the gas, the Peng-Robinson density of "
                "the selected gas. A custom gas needs SLD₃ for every state."
            )
        self._field_host(body, "Matrix SLD (10⁻⁶ Å⁻²)", self.pt_matrix_sld, row, 0)
        self._field_host(body, "Matrix amplitude (cm⁻¹)", self.pt_matrix_scale, row, 1)
        row += 1
        self._field_host(
            body, "Matrix correlation length (nm)", self.pt_matrix_corr, row, 0
        )
        self._field_host(body, "Background (cm⁻¹)", self.pt_background, row, 1)
        note += (
            " Plain Peng-Robinson can be about 10% off for dense supercritical gases; enter reference "
            "densities (e.g. NIST) in the Properties table for quantitative work."
        )
        ttk.Label(
            body,
            text=note,
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _composite_template_selected(self, _event: object | None = None) -> None:
        graph = template_graph(self.composite_template.get())
        self.composite_kinds.set(";".join(item.kind for item in graph.components))
        self._rebuild_model_settings()

    def _composite_add(self) -> None:
        kinds = [item for item in self.composite_kinds.get().split(";") if item]
        if len(kinds) >= MAX_COMPONENTS:
            return
        kind = self.composite_kind_choice.get()
        if kind in ALLOWED_KINDS:
            kinds.append(kind)
            self.composite_kinds.set(";".join(kinds))
            self._rebuild_model_settings()

    def _composite_remove(self) -> None:
        kinds = [item for item in self.composite_kinds.get().split(";") if item]
        if len(kinds) > 1:
            kinds.pop()
            self.composite_kinds.set(";".join(kinds))
            self._rebuild_model_settings()

    def _rebuild_realspace_settings(self) -> None:
        body = self.model_settings_body
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.model_id == FINITE_IFT_ID:
            self._field_host(body, "Dmax (nm)", self.realspace_dmax_nm, 0, 0)
            self._field_host(body, "Real-space bins", self.realspace_r_bins, 0, 1)
            self._field_host(
                body,
                "Regularization (blank = auto)",
                self.realspace_regularization,
                1,
                0,
            )
            box = ttk.Frame(body, style="Panel.TFrame")
            box.grid(row=1, column=1, sticky="ew", padx=3, pady=2)
            BlackCheckbutton(
                box, text="Positivity", variable=self.realspace_positivity
            ).pack(side="left")
            BlackCheckbutton(
                box, text="Scan Dmax", variable=self.realspace_scan_dmax
            ).pack(side="left", padx=(8, 0))
            self._field_host(body, "Dmax scan min (nm)", self.realspace_dmax_min, 2, 0)
            self._field_host(body, "Dmax scan max (nm)", self.realspace_dmax_max, 2, 1)
            self._field_host(body, "Dmax scan count", self.realspace_dmax_count, 3, 0)
            note = "Use p(r) and Dmax only for finite-object or finite-domain interpretations. Regularization, Dmax sensitivity, effective degrees of freedom and uncertainty are retained with the result."
        else:
            self._field_host(body, "Maximum r (nm)", self.realspace_rmax_nm, 0, 0)
            self._field_host(body, "Real-space bins", self.realspace_r_bins, 0, 1)
            self._field_host(
                body, "Volume fraction (optional)", self.realspace_volume_fraction, 1, 0
            )
            note = "The correlation transform assumes statistical isotropy. Specific surface is reported only when a physical volume fraction is supplied; chord-length outputs are intentionally omitted."
        ttk.Label(
            body, text=note, style="Quiet.TLabel", wraplength=INSPECTOR_TEXT_WRAP, justify="left"
        ).grid(row=5, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_composite_settings(self) -> None:
        body = self.model_settings_body
        combo = self._field_host(
            body,
            "Template",
            self.composite_template,
            0,
            0,
            kind="combo",
            values=TEMPLATE_OPTIONS,
        )
        combo.bind("<<ComboboxSelected>>", self._composite_template_selected)
        self._field_host(
            body,
            "Add component kind",
            self.composite_kind_choice,
            0,
            1,
            kind="combo",
            values=ALLOWED_KINDS,
        )
        controls = ttk.Frame(body, style="Panel.TFrame")
        controls.grid(row=1, column=0, columnspan=2, sticky="ew", padx=3, pady=2)
        ttk.Button(
            controls,
            text="Add component",
            command=self._composite_add,
            style="Small.TButton",
        ).pack(side="left")
        ttk.Button(
            controls,
            text="Remove last",
            command=self._composite_remove,
            style="Small.TButton",
        ).pack(side="left", padx=(6, 0))
        ttk.Label(
            controls,
            text=f"  {self.composite_kinds.get()}",
            style="Quiet.TLabel",
            wraplength=280,
        ).pack(side="left")
        self._field_host(
            body, "Global background (cm⁻¹)", self.composite_background, 2, 0
        )
        ttk.Label(
            body,
            text="The builder is deliberately bounded to typed qualified nodes, at most five components, one global background, and explicit compatibility/link contracts. Component-removal, profile, covariance and information-criterion evidence are retained with the fit.",
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=3, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        for column in range(2):
            body.grid_columnconfigure(column, weight=1, uniform="model")
        self._content_configured()

    def _rebuild_model_settings(self) -> None:
        for child in self.model_settings_body.winfo_children():
            child.destroy()
        if self.family_name.get() == LAYERED_CLAY:
            self._rebuild_layered_settings()
            return
        if self.family_name.get() == INTERACTIONS:
            self._rebuild_interaction_settings()
            return
        if self.family_name.get() == CONTRAST_MEDIA:
            self._rebuild_contrast_settings()
            return
        if self.family_name.get() in PT_FAMILIES:
            self._rebuild_pt_settings()
            return
        if self.family_name.get() == COMPOSITE_MEDIA:
            self._rebuild_composite_settings()
            return
        if self.family_name.get() == REALSPACE_MEDIA:
            self._rebuild_realspace_settings()
            return
        if self.family_name.get() == CORE_SHELL_LAYERS:
            self._rebuild_core_shell_settings()
            return
        if self.family_name.get() == HIERARCHICAL_BICONTINUOUS:
            self._rebuild_hierarchical_settings()
            return
        if self.family_name.get() == FRACTAL_INTERFACES:
            self._rebuild_interface_settings()
            return
        if self.family_name.get() == RANDOM_MEDIA:
            self._rebuild_random_settings()
            return
        model_name = normalize_model_name(self.model_name.get())
        basis = self.distribution_basis.get()
        if basis not in DISTRIBUTION_BASIS_OPTIONS:
            basis = DISTRIBUTION_BASIS_RADIUS
            self.distribution_basis.set(basis)
        if basis == DISTRIBUTION_BASIS_DIAMETER:
            minimum_label = "D_v,min (nm)"
            maximum_label = "D_v,max (nm)"
            coordinate_note = (
                "Blank D_v limits are estimated automatically from the retained Q range. "
                "For spheres D_v is the actual diameter; for other models it is the "
                "equivalent-volume diameter."
            )
        else:
            minimum_label = "R_v,min (nm)"
            maximum_label = "R_v,max (nm)"
            coordinate_note = (
                "Blank R_v limits are estimated automatically from the retained Q range. "
                "For spheres R_v is the actual radius; for other models it is the "
                "equivalent-volume radius."
            )

        common_fields = (
            (minimum_label, self.radius_min_nm),
            (maximum_label, self.radius_max_nm),
            ("Distribution bins", self.bins),
            ("Basis functions", self.basis_functions),
            ("Smoothness", self.smoothness),
            ("Initial distribution exponent (D₀)", self.initial_fractal_dimension),
            ("dQ iterations", self.resolution_iterations),
            ("Porosity warning", self.maximum_porosity_warning),
        )
        row = 0
        for index, (label, variable) in enumerate(common_fields):
            row, column = divmod(index, 2)
            self._field_host(self.model_settings_body, label, variable, row, column)
        row += 1
        self.distribution_basis_combo = self._field_host(
            self.model_settings_body,
            "Distribution basis",
            self.distribution_basis,
            row,
            0,
            kind="combo",
            values=DISTRIBUTION_BASIS_OPTIONS,
        )
        self.distribution_basis_combo.bind(
            "<<ComboboxSelected>>", self._distribution_basis_selected
        )
        self.initialisation_combo = self._field_host(
            self.model_settings_body,
            "Initialisation",
            self.initial_distribution_mode,
            row,
            1,
            kind="combo",
            values=INITIAL_DISTRIBUTION_OPTIONS,
        )
        self.initialisation_combo.bind(
            "<<ComboboxSelected>>", self._initialisation_selected
        )
        row += 1

        geometry_note = "Spherical geometry is fixed by the selected model; no extra geometry parameter is required."
        if model_name == SPHEROID:
            self._field_host(
                self.model_settings_body, "Aspect ratio c/a", self.aspect_ratio, row, 0
            )
            self._field_host(
                self.model_settings_body,
                "Aspect-ratio mode",
                self.aspect_ratio_mode,
                row,
                1,
                kind="combo",
                values=("Fixed", "Globally fitted", "Sample-specific"),
            )
            row += 1
            self._field_host(
                self.model_settings_body,
                "Orientation order",
                self.orientation_order,
                row,
                0,
            )
            geometry_note = "The selected model remains a spheroid; c/a controls oblate, spherical-limit, or prolate shape."
        elif model_name == CYLINDER:
            self._field_host(
                self.model_settings_body,
                "Length/diameter ratio L/(2R)",
                self.aspect_ratio,
                row,
                0,
            )
            self._field_host(
                self.model_settings_body,
                "Aspect-ratio mode",
                self.aspect_ratio_mode,
                row,
                1,
                kind="combo",
                values=("Fixed", "Globally fitted", "Sample-specific"),
            )
            row += 1
            self._field_host(
                self.model_settings_body,
                "Orientation order",
                self.orientation_order,
                row,
                0,
            )
            geometry_note = "The selected model remains a right-circular cylinder; L/(2R) controls disc-like or rod-like dimensions."
        elif model_name in {TRIAXIAL, SHALE_PORE}:
            primary_label = (
                "Intermediate/major ratio b/a"
                if model_name == TRIAXIAL
                else "Width/length ratio b/a"
            )
            secondary_label = (
                "Minor/major ratio c/a"
                if model_name == TRIAXIAL
                else "Aperture/length ratio c/a"
            )
            self._field_host(
                self.model_settings_body, primary_label, self.aspect_ratio, row, 0
            )
            self._field_host(
                self.model_settings_body,
                secondary_label,
                self.secondary_aspect_ratio,
                row,
                1,
            )
            row += 1
            self._field_host(
                self.model_settings_body,
                "Aspect-ratio mode",
                self.aspect_ratio_mode,
                row,
                0,
                kind="combo",
                values=("Fixed", "Globally fitted", "Sample-specific"),
            )
            self._field_host(
                self.model_settings_body,
                "Orientation order",
                self.orientation_order,
                row,
                1,
            )
            row += 1
            self._field_host(
                self.model_settings_body, "Azimuth order", self.azimuth_order, row, 0
            )
            geometry_note = "The selected geometry is fixed; ordered ratios must satisfy 0 < c/a ≤ b/a ≤ 1."

        for column in range(2):
            self.model_settings_body.grid_columnconfigure(
                column, weight=1, uniform="model"
            )
        initialisation_note = (
            "Automatic initialisation tests qualified starting exponents and records the selected D₀. "
            "Fractal-based uses the displayed D₀ only. D₀ initialises the optimiser and does not constrain the final distribution."
        )
        ttk.Label(
            self.model_settings_body,
            text=coordinate_note,
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=row + 1, column=0, columnspan=2, sticky="w", padx=3, pady=(5, 0))
        ttk.Label(
            self.model_settings_body,
            text=initialisation_note,
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=row + 2, column=0, columnspan=2, sticky="w", padx=3, pady=(2, 0))
        ttk.Label(
            self.model_settings_body,
            text=geometry_note,
            style="Quiet.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        ).grid(row=row + 3, column=0, columnspan=2, sticky="w", padx=3, pady=(2, 0))
        self._content_configured()

    @staticmethod
    def _positive_int(text: str, label: str, minimum: int = 1) -> int:
        try:
            value = int(text.strip())
        except ValueError as exc:
            raise ValueError(f"{label} must be an integer.") from exc
        if value < minimum:
            raise ValueError(f"{label} must be at least {minimum}.")
        return value

    def get_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, PDSPModelSettings, PDSPFitSettings]:
        cutoff_qmin = _optional_float(self.cutoff_qmin.get(), "Cut-off Q min")
        cutoff_qmax = _optional_float(self.cutoff_qmax.get(), "Cut-off Q max")
        background_qmin = _optional_float(
            self.background_qmin.get(), "Background Q min"
        )
        background_qmax = _optional_float(
            self.background_qmax.get(), "Background Q max"
        )
        smoothing_qmin = _optional_float(self.smoothing_qmin.get(), "Smoothing Q min")
        smoothing_qmax = _optional_float(self.smoothing_qmax.get(), "Smoothing Q max")
        for qmin, qmax, label in (
            (cutoff_qmin, cutoff_qmax, "Cut-off"),
            (background_qmin, background_qmax, "Background"),
            (smoothing_qmin, smoothing_qmax, "Smoothing"),
        ):
            if qmin is not None and qmax is not None and qmin >= qmax:
                raise ValueError(f"{label} Q min must be smaller than Q max.")
        smoothing_strength = _required_float(
            self.smoothing_strength.get(), "Smoothing strength"
        )
        if not 0 <= smoothing_strength <= 100:
            raise ValueError("Smoothing strength must be between 0 and 100%.")
        manual_background = (
            _optional_float(self.manual_background.get(), "Manual background") or 0.0
        )
        basis_name = self.distribution_basis.get()
        size_noun = (
            "diameter" if basis_name == DISTRIBUTION_BASIS_DIAMETER else "radius"
        )
        radius_min = _optional_float(
            self.radius_min_nm.get(), f"Minimum equivalent-volume {size_noun}"
        )
        radius_max = _optional_float(
            self.radius_max_nm.get(), f"Maximum equivalent-volume {size_noun}"
        )
        if radius_min is not None and radius_min <= 0:
            raise ValueError(f"Minimum equivalent-volume {size_noun} must be positive.")
        if radius_max is not None and radius_max <= 0:
            raise ValueError(f"Maximum equivalent-volume {size_noun} must be positive.")
        if (
            radius_min is not None
            and radius_max is not None
            and radius_min >= radius_max
        ):
            raise ValueError(
                f"Minimum equivalent-volume {size_noun} must be smaller than its maximum."
            )
        smoothness = _required_float(self.smoothness.get(), "Smoothness")
        initial_d = _required_float(
            self.initial_fractal_dimension.get(), "Initial distribution exponent D0"
        )
        initial_mode = self.initial_distribution_mode.get()
        if initial_mode not in INITIAL_DISTRIBUTION_OPTIONS:
            raise ValueError("Initialisation must be Automatic or Fractal-based.")
        if not 0 < initial_d < 6:
            raise ValueError(
                "Initial distribution exponent D0 must lie between 0 and 6."
            )
        warning = _required_float(
            self.maximum_porosity_warning.get(), "Porosity warning"
        )
        model_name = normalize_model_name(self.model_name.get())
        if model_name in {ANALYTICAL_SPHERE, CLASSIC_SPHERE}:
            aspect_ratio = 1.0
            secondary_aspect_ratio = 1.0
            aspect_ratio_mode = "Fixed"
        else:
            aspect_ratio = _required_float(
                self.aspect_ratio.get(), "Primary aspect ratio"
            )
            secondary_aspect_ratio = (
                _required_float(
                    self.secondary_aspect_ratio.get(), "Secondary aspect ratio"
                )
                if model_name in {TRIAXIAL, SHALE_PORE}
                else 1.0
            )
            aspect_ratio_mode = self.aspect_ratio_mode.get()
        if aspect_ratio <= 0 or secondary_aspect_ratio <= 0:
            raise ValueError("Aspect ratios must be positive.")
        if (
            model_name in {TRIAXIAL, SHALE_PORE}
            and not 0 < secondary_aspect_ratio <= aspect_ratio <= 1
        ):
            raise ValueError("Ordered ratios must satisfy 0 < c/a ≤ b/a ≤ 1.")
        if smoothness < 0:
            raise ValueError("Smoothness cannot be negative.")
        if not 0 < warning < 1:
            raise ValueError("Porosity warning must lie between zero and one.")
        tolerance = _required_float(self.tolerance.get(), "Fitting tolerance")
        if tolerance <= 0:
            raise ValueError("Fitting tolerance must be positive.")
        preprocessing = PDSPPreprocessingSettings(
            cutoff_enabled=bool(self.cutoff_enabled.get()),
            cutoff_qmin=cutoff_qmin,
            cutoff_qmax=cutoff_qmax,
            background_enabled=bool(self.background_enabled.get()),
            background_method=self.background_method.get(),
            manual_background=manual_background,
            background_qmin=background_qmin,
            background_qmax=background_qmax,
            smoothing_enabled=bool(self.smoothing_enabled.get()),
            smoothing_qmin=smoothing_qmin,
            smoothing_qmax=smoothing_qmax,
            smoothing_strength=smoothing_strength,
        )
        model = PDSPModelSettings(
            model_name=model_name,
            radius_min_nm=radius_min,
            radius_max_nm=radius_max,
            bins=self._positive_int(self.bins.get(), "Distribution bins", 12),
            basis_functions=self._positive_int(
                self.basis_functions.get(), "Basis functions", 4
            ),
            smoothness=smoothness,
            initial_distribution_mode=initial_mode,
            initial_fractal_dimension=initial_d,
            resolution_iterations=self._positive_int(
                self.resolution_iterations.get(), "dQ iterations", 1
            ),
            maximum_porosity_warning=warning,
            distribution_basis=self.distribution_basis.get(),
            aspect_ratio=aspect_ratio,
            secondary_aspect_ratio=secondary_aspect_ratio,
            aspect_ratio_mode=aspect_ratio_mode,
            orientation_order=self._positive_int(
                self.orientation_order.get(), "Orientation order", 8
            ),
            azimuth_order=self._positive_int(
                self.azimuth_order.get(), "Azimuth order", 12
            ),
        )
        fit = PDSPFitSettings(
            algorithm=self.algorithm.get(),
            max_iterations=self._positive_int(
                self.max_iterations.get(), "Maximum iterations", 10
            ),
            tolerance=tolerance,
            use_d_intensity=bool(self.use_d_intensity.get()),
            use_d_q=bool(self.use_d_q.get()),
            robust_loss=self.robust_loss.get(),
            posterior_draws=self._positive_int(
                self.posterior_draws.get(),
                (
                    "Posterior draws"
                    if self.algorithm.get() == "Bayesian MAP"
                    else "Uncertainty draws"
                ),
                20,
            ),
        )
        return preprocessing, model, fit

    def get_random_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused_model, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "random_correlation":
            raise ValueError("The selected model is not a random-correlation model.")
        correlation_length = _required_float(
            self.correlation_length_nm.get(), "Correlation length"
        )
        if correlation_length <= 0:
            raise ValueError("Correlation length must be positive.")
        values = {
            "correlation_length_nm": correlation_length,
            "background_cm1": _required_float(
                self.random_background_cm1.get(), "Model background"
            ),
            "amplitude_cm1": _required_float(
                self.random_amplitude_cm1.get(), "Relative amplitude"
            ),
            "volume_fraction": _required_float(
                self.random_volume_fraction.get(), "Volume fraction"
            ),
            "volume_fraction_uncertainty": _required_float(
                self.random_volume_fraction_uncertainty.get(),
                "Volume-fraction uncertainty",
            ),
            "contrast_1e6_a2": _required_float(
                self.random_contrast_1e6_a2.get(), "SLD contrast"
            ),
            "contrast_1e6_a2_uncertainty": _required_float(
                self.random_contrast_uncertainty.get(), "SLD-contrast uncertainty"
            ),
        }
        if values["amplitude_cm1"] < 0:
            raise ValueError("Relative amplitude cannot be negative.")
        if not 0.0 <= values["volume_fraction"] <= 1.0:
            raise ValueError("Volume fraction must lie between zero and one.")
        if (
            values["volume_fraction_uncertainty"] < 0
            or values["contrast_1e6_a2_uncertainty"] < 0
        ):
            raise ValueError("Property uncertainties cannot be negative.")
        mode = self.normalization_mode.get()
        if mode not in NORMALIZATION_MODES:
            raise ValueError("Select a qualified normalization mode.")
        return preprocessing, record.model_id, mode, values, fit

    def get_interface_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused_model, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "interface_model":
            raise ValueError("The selected model is not an interface model.")
        values = {
            "amplitude_cm1": _required_float(
                self.interface_amplitude_cm1.get(), "Amplitude"
            ),
            "background_cm1": _required_float(
                self.interface_background_cm1.get(), "Background"
            ),
        }
        if values["amplitude_cm1"] < 0:
            raise ValueError("Amplitude cannot be negative.")
        if record.model_id == SURFACE_FRACTAL_ID:
            values.update(
                surface_dimension=_required_float(
                    self.surface_dimension.get(), "Surface-fractal dimension"
                ),
                lower_cutoff_nm=_required_float(
                    self.fractal_lower_cutoff_nm.get(), "Lower cutoff"
                ),
                upper_cutoff_nm=_required_float(
                    self.fractal_upper_cutoff_nm.get(), "Upper cutoff"
                ),
            )
            if not 2.0 <= values["surface_dimension"] <= 3.0:
                raise ValueError("Surface-fractal dimension must lie between 2 and 3.")
            if not 0 < values["lower_cutoff_nm"] < values["upper_cutoff_nm"]:
                raise ValueError("Cutoffs must satisfy 0 < lower < upper.")
        else:
            values.update(
                domain_scale_nm=_required_float(
                    self.interface_domain_scale_nm.get(), "Domain scale"
                ),
                interface_width_nm=_required_float(
                    self.interface_width_nm.get(), "Interface width"
                ),
            )
            if values["domain_scale_nm"] <= 0 or values["interface_width_nm"] < 0:
                raise ValueError(
                    "Domain scale must be positive and interface width non-negative."
                )
        return preprocessing, record.model_id, values, fit

    def get_aggregate_fractal_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused_model, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "aggregate_fractal":
            raise ValueError("The selected model is not an aggregate-fractal model.")
        values = {
            "mass_dimension": _required_float(
                self.mass_dimension.get(), "Mass-fractal dimension"
            ),
            "amplitude_cm1": _required_float(
                self.aggregate_amplitude_cm1.get(), "Amplitude"
            ),
            "background_cm1": _required_float(
                self.aggregate_background_cm1.get(), "Background"
            ),
        }
        if not 1.0 < values["mass_dimension"] < 3.0:
            raise ValueError("Mass-fractal dimension must satisfy 1 < Dm < 3.")
        if values["amplitude_cm1"] < 0:
            raise ValueError("Amplitude cannot be negative.")
        if record.model_id == MASS_FRACTAL_ID:
            values.update(
                primary_unit_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit size"
                ),
                correlation_length_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Correlation length"
                ),
            )
            if not 0 < values["primary_unit_nm"] < values["correlation_length_nm"]:
                raise ValueError("Require 0 < primary-unit size < correlation length.")
        else:
            values.update(
                surface_dimension=_required_float(
                    self.combined_surface_dimension.get(), "Surface-fractal dimension"
                ),
                primary_unit_rg_nm=_required_float(
                    self.aggregate_primary_nm.get(), "Primary-unit Rg"
                ),
                aggregate_rg_nm=_required_float(
                    self.aggregate_correlation_nm.get(), "Aggregate Rg"
                ),
            )
            if (
                not 2.0 <= values["surface_dimension"] < 3.0
                or values["mass_dimension"] + values["surface_dimension"] >= 6.0
            ):
                raise ValueError(
                    "Combined fractal dimensions are outside the qualified domain."
                )
            if not 0 < values["primary_unit_rg_nm"] < values["aggregate_rg_nm"]:
                raise ValueError("Require 0 < primary-unit Rg < aggregate Rg.")
        return preprocessing, record.model_id, values, fit

    def get_hierarchical_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "hierarchical":
            raise ValueError("The selected model is not hierarchical/bicontinuous.")
        if record.model_id == UNIFIED_ID:
            count = int(self.hierarchy_level_count.get())

            def vals(text, label):
                try:
                    return [float(x.strip()) for x in text.split(";") if x.strip()]
                except ValueError as exc:
                    raise ValueError(
                        f"{label} must be semicolon-separated numbers."
                    ) from exc

            r = vals(self.hierarchy_rgs_nm.get(), "Rg values")
            powers = vals(self.hierarchy_powers.get(), "Power exponents")
            g = vals(self.hierarchy_guinier_cm1.get(), "Guinier scales")
            b = vals(self.hierarchy_power_scales.get(), "Power scales")
            if any(len(x) < count for x in (r, powers, g, b)):
                raise ValueError("Provide values for every selected unified level.")
            initial = {
                "level_count": count,
                "background_cm1": _required_float(
                    self.hierarchy_background_cm1.get(), "Background"
                ),
            }
            for i in range(1, count + 1):
                initial.update(
                    {
                        f"rg{i}_nm": r[i - 1],
                        f"power{i}": powers[i - 1],
                        f"guinier{i}_cm1": g[i - 1],
                        f"power_scale{i}": b[i - 1],
                    }
                )
            if any(
                initial[f"rg{i}_nm"] <= initial[f"rg{i+1}_nm"] for i in range(1, count)
            ):
                raise ValueError("Unified Rg values must be strictly descending.")
        elif record.model_id == TEUBNER_STREY_ID:
            initial = {
                "periodicity_nm": _required_float(
                    self.ts_periodicity_nm.get(), "Periodicity"
                ),
                "correlation_length_nm": _required_float(
                    self.ts_correlation_nm.get(), "Correlation length"
                ),
                "amplitude_cm1": _required_float(
                    self.ts_amplitude_cm1.get(), "Amplitude"
                ),
                "background_cm1": _required_float(
                    self.ts_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["periodicity_nm"] <= 0
                or initial["correlation_length_nm"] <= 0
                or 2
                * math.pi
                * initial["correlation_length_nm"]
                / initial["periodicity_nm"]
                <= 1
            ):
                raise ValueError(
                    "Teubner-Strey inputs are outside the qualified peak domain."
                )
        else:
            initial = {
                "peak_q_a_inv": _required_float(self.peak_q_a_inv.get(), "Peak Q"),
                "correlation_length_nm": _required_float(
                    self.peak_correlation_nm.get(), "Correlation length"
                ),
                "peak_scale_cm1": _required_float(
                    self.peak_scale_cm1.get(), "Peak scale"
                ),
                "porod_scale": _required_float(
                    self.peak_porod_scale.get(), "Porod scale"
                ),
                "background_cm1": _required_float(
                    self.peak_background_cm1.get(), "Background"
                ),
            }
            if (
                initial["peak_q_a_inv"] <= 0
                or initial["correlation_length_nm"] <= 0
                or initial["peak_scale_cm1"] < 0
                or initial["porod_scale"] < 0
            ):
                raise ValueError(
                    "Correlation-peak inputs are outside the qualified domain."
                )
        return preprocessing, record.model_id, initial, fit

    def get_core_shell_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "core_shell":
            raise ValueError("The selected model is not a core-shell/coating model.")
        mode = self.core_shell_distribution_mode.get()
        if mode not in DISTRIBUTION_MODES:
            raise ValueError("Select a qualified core-shell distribution mode.")
        values = {
            "core_radius_nm": _required_float(
                self.core_shell_core_radius_nm.get(), "Core radius"
            ),
            "shell_thickness_nm": _required_float(
                self.core_shell_thickness_nm.get(), "Shell thickness"
            ),
            "core_sld_1e6_a2": _required_float(
                self.core_shell_core_sld.get(), "Core SLD"
            ),
            "shell_sld_1e6_a2": _required_float(
                self.core_shell_shell_sld.get(), "Shell SLD"
            ),
            "matrix_sld_1e6_a2": _required_float(
                self.core_shell_matrix_sld.get(), "Matrix/medium SLD"
            ),
            "distribution_width": _required_float(
                self.core_shell_width.get(), "Distribution width"
            ),
            "scale": _required_float(
                self.core_shell_scale.get(), "Outer volume fraction"
            ),
            "background_cm1": _required_float(
                self.core_shell_background.get(), "Background"
            ),
            "aspect_ratio": _required_float(
                self.core_shell_aspect_ratio.get(), "Core axial ratio"
            ),
            "shell_polar_ratio": _required_float(
                self.core_shell_shell_polar_ratio.get(), "Shell polar ratio"
            ),
            "cylinder_length_ratio": _required_float(
                self.core_shell_length_ratio.get(), "Core length ratio"
            ),
            "orientation_order": float(
                self._positive_int(
                    self.core_shell_orientation_order.get(), "Orientation order", 12
                )
            ),
        }
        if values["core_radius_nm"] <= 0 or values["shell_thickness_nm"] < 0:
            raise ValueError(
                "Core radius must be positive and shell thickness non-negative."
            )
        if not 0 <= values["distribution_width"] <= 0.5:
            raise ValueError("Distribution width must lie between 0 and 0.5.")
        if not 0 <= values["scale"] <= 1:
            raise ValueError("Outer volume fraction must lie between zero and one.")
        if (
            min(
                values["aspect_ratio"],
                values["shell_polar_ratio"],
                values["cylinder_length_ratio"],
            )
            <= 0
        ):
            raise ValueError("Geometry ratios must be positive.")
        return preprocessing, record.model_id, mode, values, fit

    def get_layered_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "layered":
            raise ValueError("The selected model is not a layered/slit-pore model.")
        values = {
            "thickness_nm": _required_float(
                self.layered_thickness_nm.get(), "Layer thickness"
            ),
            "gap_nm": _required_float(self.layered_gap_nm.get(), "Pore aperture"),
            "n_layers": float(
                self._positive_int(self.layered_count.get(), "Layer count", 1)
            ),
            "disorder": _required_float(
                self.layered_disorder.get(), "Spacing disorder"
            ),
            "caille_parameter": _required_float(
                self.layered_caille.get(), "Caille parameter"
            ),
            "layer_sld_1e6_a2": _required_float(self.layered_sld.get(), "Layer SLD"),
            "gap_sld_1e6_a2": _required_float(
                self.layered_gap_sld.get(), "Pore-fluid SLD"
            ),
            "scale": _required_float(
                self.layered_scale.get(), "Material volume fraction"
            ),
            "background_cm1": _required_float(
                self.layered_background.get(), "Background"
            ),
            "thickness_width": _required_float(
                self.layered_thickness_width.get(), "Thickness width"
            ),
            "fit_n_layers": bool(self.layered_fit_count.get()),
        }
        if values["thickness_nm"] <= 0 or values["gap_nm"] < 0:
            raise ValueError(
                "Layer thickness must be positive and pore aperture non-negative."
            )
        if (
            not 0 <= values["disorder"] <= 0.5
            or not 0 <= values["caille_parameter"] <= 0.8
            or not 0 <= values["thickness_width"] <= 0.5
        ):
            raise ValueError(
                "Layer disorder/width parameter is outside its qualified range."
            )
        if not 0 <= values["scale"] <= 1:
            raise ValueError("Material volume fraction must lie between zero and one.")
        return preprocessing, record.model_id, values, fit

    def get_interaction_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "interaction":
            raise ValueError("The selected model is not an interaction model.")
        values = {
            "radius_nm": _required_float(
                self.interaction_radius_nm.get(), "Effective radius"
            ),
            "volume_fraction": _required_float(
                self.interaction_volume_fraction.get(), "Volume fraction"
            ),
            "stickiness": _required_float(
                self.interaction_stickiness.get(), "Stickiness"
            ),
            "perturbation": _required_float(
                self.interaction_perturbation.get(), "Perturbation"
            ),
            "well_depth_kbt": _required_float(
                self.interaction_well_depth.get(), "Well depth"
            ),
            "well_width_ratio": _required_float(
                self.interaction_well_width.get(), "Well width"
            ),
            "charge_e": _required_float(
                self.interaction_charge.get(), "Effective charge"
            ),
            "screening_length_nm": _required_float(
                self.interaction_screening_nm.get(), "Screening length"
            ),
            "temperature_k": _required_float(
                self.interaction_temperature_k.get(), "Temperature"
            ),
            "dielectric_relative": _required_float(
                self.interaction_dielectric.get(), "Relative dielectric constant"
            ),
            "scale_cm1": _required_float(self.interaction_scale.get(), "Model scale"),
            "background_cm1": _required_float(
                self.interaction_background.get(), "Background"
            ),
            "radius_polydispersity": _required_float(
                self.interaction_radius_pd.get(), "Radius polydispersity"
            ),
        }
        if not 0 <= values["radius_polydispersity"] <= 0.5:
            raise ValueError("Radius polydispersity must lie between 0 and 0.5.")
        if (
            values["radius_nm"] <= 0
            or not 0 <= values["volume_fraction"] < 0.60
            or values["scale_cm1"] < 0
        ):
            raise ValueError(
                "Interaction radius, concentration, or scale is outside its qualified range."
            )
        return preprocessing, record.model_id, values, fit

    def get_contrast_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, object], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "multicomponent":
            raise ValueError(
                "The selected model is not a multicomponent contrast model."
            )
        solid = _required_float(self.contrast_solid_fraction.get(), "Solid fraction")
        third = _required_float(
            self.contrast_third_fraction.get(), "Third-component fraction"
        )
        if solid < 0 or third < 0 or solid + third > 1:
            raise ValueError(
                "Component fractions must be non-negative and sum to at most one before closure."
            )
        values = {
            "solid_fraction": solid,
            "third_fraction": third,
            "correlation_length_nm": _required_float(
                self.contrast_correlation_nm.get(), "Correlation length"
            ),
            "calibration_scale": _required_float(
                self.contrast_calibration.get(), "Calibration scale"
            ),
            "background_cm1": _required_float(
                self.contrast_background.get(), "Background"
            ),
            "sld_uncertainty_1e6_a2": _required_float(
                self.contrast_sld_uncertainty.get(), "SLD uncertainty"
            ),
            "sld_triplets": [],
            "reference_provenance": self.contrast_reference_provenance.get().strip()
            or "user supplied",
        }
        if (
            values["correlation_length_nm"] <= 0
            or values["calibration_scale"] < 0
            or values["sld_uncertainty_1e6_a2"] < 0
        ):
            raise ValueError(
                "Correlation length, calibration, and uncertainty are outside their qualified ranges."
            )
        return preprocessing, record.model_id, values, fit

    def get_pt_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, float], PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "pt_system":
            raise ValueError(
                "The selected model is not a pressure-temperature porous-media model."
            )
        names = {
            "matrix_sld_1e6_a2": self.pt_matrix_sld,
            "matrix_scale_cm1": self.pt_matrix_scale,
            "matrix_corr_nm": self.pt_matrix_corr,
            "background_cm1": self.pt_background,
            "density_relative_uncertainty": self.pt_property_uncertainty,
        }
        if record.model_id == GAS_LAYER_ID:
            names.update(
                {
                    "pore_radius_nm": self.pt_pore_radius,
                    "pore_cv": self.pt_pore_cv,
                    "pore_fraction": self.pt_pore_fraction,
                    "layer_capacity_nm": self.pt_layer_capacity,
                    "langmuir_pressure_mpa": self.pt_langmuir_pressure,
                }
            )
        else:
            names.update(
                {
                    "onset_mpa": self.pt_onset_mpa,
                    "gas_fraction_slope": self.pt_gas_slope,
                    "radius_onset_nm": self.pt_radius_onset,
                    "radius_slope_nm_mpa": self.pt_radius_slope,
                    "radius_cv": self.pt_radius_cv,
                    "liquid_sld_1e6_a2": self.pt_liquid_sld,
                }
            )
        values: dict[str, object] = {
            k: _required_float(v.get(), k.replace("_", " ")) for k, v in names.items()
        }
        gas = self.pt_gas.get().strip() or "CO2"
        if gas not in GAS_OPTIONS:
            raise ValueError(f"Choose a gas from: {', '.join(GAS_OPTIONS)}.")
        values["gas"] = gas
        if record.model_id == GAS_LAYER_ID:
            values["sorbed_density_g_cm3"] = (
                _optional_float(self.pt_sorbed_density.get(), "Sorbed-phase density") or 0.0
            )
            invalid = (
                values["pore_radius_nm"] <= 0
                or not 0 <= values["pore_cv"] <= 0.6
                or not 0 <= values["pore_fraction"] <= 0.6
                or values["layer_capacity_nm"] < 0
                or values["langmuir_pressure_mpa"] <= 0
                or values["sorbed_density_g_cm3"] < 0
            )
        else:
            invalid = (
                values["onset_mpa"] <= 0
                or values["gas_fraction_slope"] < 0
                or values["radius_onset_nm"] <= 0
                or not 0 <= values["radius_cv"] <= 0.6
            )
        if (
            invalid
            or values["matrix_corr_nm"] <= 0
            or values["matrix_scale_cm1"] < 0
            or values["density_relative_uncertainty"] < 0
        ):
            raise ValueError(
                "Pressure-temperature model inputs are outside their qualified ranges."
            )
        return preprocessing, record.model_id, values, fit

    def get_pt_co2_density(self) -> dict[float, float] | float | None:
        """Legacy series-wide CO2 density of older projects (used only for CO2)."""

        if (self.pt_gas.get().strip() or "CO2") != "CO2":
            return None
        return parse_co2_density_entry(self.pt_co2_density.get())

    def get_composite_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, tuple[str, ...], str, float, PDSPFitSettings]:
        preprocessing, _unused, fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "composite":
            raise ValueError("The selected model is not a bounded composite model.")
        kinds = tuple(item for item in self.composite_kinds.get().split(";") if item)
        if (
            not kinds
            or len(kinds) > MAX_COMPONENTS
            or any(item not in ALLOWED_KINDS for item in kinds)
        ):
            raise ValueError(
                "Composite component list is outside the qualified bounded schema."
            )
        background = _required_float(
            self.composite_background.get(), "Global background"
        )
        return preprocessing, kinds, self.composite_template.get(), background, fit

    def get_realspace_settings(
        self,
    ) -> tuple[PDSPPreprocessingSettings, str, dict[str, object]]:
        preprocessing, _unused, _fit = self.get_settings()
        record = resolve_model(self.family_name.get(), self.model_name.get())
        if record.engine != "realspace":
            raise ValueError("The selected model is not a real-space analysis model.")
        bins = int(_required_float(self.realspace_r_bins.get(), "Real-space bins"))
        if record.model_id == FINITE_IFT_ID:
            values: dict[str, object] = {
                "dmax_nm": _required_float(self.realspace_dmax_nm.get(), "Dmax"),
                "r_bins": bins,
                "regularization": self.realspace_regularization.get().strip(),
                "positivity": bool(self.realspace_positivity.get()),
                "scan_dmax": bool(self.realspace_scan_dmax.get()),
                "dmax_min_nm": _required_float(
                    self.realspace_dmax_min.get(), "Dmax scan min"
                ),
                "dmax_max_nm": _required_float(
                    self.realspace_dmax_max.get(), "Dmax scan max"
                ),
                "dmax_count": int(
                    _required_float(self.realspace_dmax_count.get(), "Dmax scan count")
                ),
            }
        else:
            fraction = self.realspace_volume_fraction.get().strip()
            values = {
                "r_max_nm": _required_float(self.realspace_rmax_nm.get(), "Maximum r"),
                "r_bins": bins,
                "volume_fraction": (
                    "" if not fraction else _required_float(fraction, "Volume fraction")
                ),
            }
        return preprocessing, record.model_id, values

    def export_state(self) -> dict[str, object]:
        names = (
            "cutoff_enabled",
            "cutoff_qmin",
            "cutoff_qmax",
            "background_enabled",
            "background_method",
            "manual_background",
            "background_qmin",
            "background_qmax",
            "smoothing_enabled",
            "smoothing_qmin",
            "smoothing_qmax",
            "smoothing_strength",
            "family_name",
            "model_name",
            "normalization_mode",
            "correlation_length_nm",
            "random_amplitude_cm1",
            "random_background_cm1",
            "random_volume_fraction",
            "random_volume_fraction_uncertainty",
            "random_contrast_1e6_a2",
            "random_contrast_uncertainty",
            "surface_dimension",
            "fractal_lower_cutoff_nm",
            "fractal_upper_cutoff_nm",
            "interface_domain_scale_nm",
            "interface_width_nm",
            "interface_amplitude_cm1",
            "interface_background_cm1",
            "mass_dimension",
            "aggregate_primary_nm",
            "aggregate_correlation_nm",
            "combined_surface_dimension",
            "aggregate_amplitude_cm1",
            "aggregate_background_cm1",
            "hierarchy_level_count",
            "hierarchy_rgs_nm",
            "hierarchy_powers",
            "hierarchy_guinier_cm1",
            "hierarchy_power_scales",
            "hierarchy_background_cm1",
            "ts_periodicity_nm",
            "ts_correlation_nm",
            "ts_amplitude_cm1",
            "ts_background_cm1",
            "peak_q_a_inv",
            "peak_correlation_nm",
            "peak_scale_cm1",
            "peak_porod_scale",
            "peak_background_cm1",
            "core_shell_distribution_mode",
            "core_shell_core_radius_nm",
            "core_shell_thickness_nm",
            "core_shell_core_sld",
            "core_shell_shell_sld",
            "core_shell_matrix_sld",
            "core_shell_width",
            "core_shell_scale",
            "core_shell_background",
            "core_shell_aspect_ratio",
            "core_shell_shell_polar_ratio",
            "core_shell_length_ratio",
            "core_shell_orientation_order",
            "layered_thickness_nm",
            "layered_gap_nm",
            "layered_count",
            "layered_disorder",
            "layered_caille",
            "layered_sld",
            "layered_gap_sld",
            "layered_scale",
            "layered_background",
            "layered_thickness_width",
            "layered_global_series",
            "layered_fit_count",
            "interaction_radius_nm",
            "interaction_volume_fraction",
            "interaction_stickiness",
            "interaction_perturbation",
            "interaction_well_depth",
            "interaction_well_width",
            "interaction_charge",
            "interaction_screening_nm",
            "interaction_temperature_k",
            "interaction_dielectric",
            "interaction_scale",
            "interaction_background",
            "interaction_radius_pd",
            "contrast_solid_fraction",
            "contrast_third_fraction",
            "contrast_correlation_nm",
            "contrast_calibration",
            "contrast_background",
            "contrast_sld_uncertainty",
            "contrast_reference_provenance",
            "pt_onset_mpa",
            "pt_gas_slope",
            "pt_radius_onset",
            "pt_radius_slope",
            "pt_radius_cv",
            "pt_gas",
            "pt_pore_radius",
            "pt_pore_cv",
            "pt_pore_fraction",
            "pt_layer_capacity",
            "pt_langmuir_pressure",
            "pt_sorbed_density",
            "pt_liquid_sld",
            "pt_matrix_sld",
            "pt_matrix_scale",
            "pt_matrix_corr",
            "pt_background",
            "pt_property_uncertainty",
            "pt_co2_density",
            "composite_template",
            "composite_kinds",
            "composite_kind_choice",
            "composite_background",
            "realspace_dmax_nm",
            "realspace_r_bins",
            "realspace_regularization",
            "realspace_positivity",
            "realspace_scan_dmax",
            "realspace_dmax_min",
            "realspace_dmax_max",
            "realspace_dmax_count",
            "realspace_rmax_nm",
            "realspace_volume_fraction",
            "radius_min_nm",
            "radius_max_nm",
            "bins",
            "basis_functions",
            "smoothness",
            "initial_distribution_mode",
            "initial_fractal_dimension",
            "resolution_iterations",
            "maximum_porosity_warning",
            "distribution_basis",
            "aspect_ratio",
            "secondary_aspect_ratio",
            "aspect_ratio_mode",
            "orientation_order",
            "azimuth_order",
            "algorithm",
            "max_iterations",
            "tolerance",
            "robust_loss",
            "posterior_draws",
            "use_d_intensity",
            "use_d_q",
        )
        return {name: getattr(self, name).get() for name in names}

    def import_state(self, state: dict[str, object]) -> None:
        state = migrate_family_state(state)
        defaults = {
            "cutoff_enabled": False,
            "cutoff_qmin": "",
            "cutoff_qmax": "",
            "background_enabled": True,
            "background_method": "porod_plus_constant",
            "manual_background": "",
            "background_qmin": "",
            "background_qmax": "",
            "smoothing_enabled": False,
            "smoothing_qmin": "",
            "smoothing_qmax": "",
            "smoothing_strength": "35",
            "family_name": PORES_AND_PARTICLES,
            "model_name": ANALYTICAL_SPHERE,
            "normalization_mode": RELATIVE_MODE,
            "correlation_length_nm": "10.0",
            "random_amplitude_cm1": "1.0",
            "random_background_cm1": "0.0",
            "random_volume_fraction": "0.25",
            "random_volume_fraction_uncertainty": "0.0",
            "random_contrast_1e6_a2": "2.0",
            "random_contrast_uncertainty": "0.0",
            "surface_dimension": "2.5",
            "fractal_lower_cutoff_nm": "1.0",
            "fractal_upper_cutoff_nm": "50.0",
            "interface_domain_scale_nm": "50.0",
            "interface_width_nm": "0.5",
            "interface_amplitude_cm1": "1.0",
            "interface_background_cm1": "0.0",
            "mass_dimension": "2.2",
            "aggregate_primary_nm": "1.0",
            "aggregate_correlation_nm": "50.0",
            "combined_surface_dimension": "2.5",
            "aggregate_amplitude_cm1": "1.0",
            "aggregate_background_cm1": "0.0",
            "hierarchy_level_count": "1",
            "hierarchy_rgs_nm": "80;15;3",
            "hierarchy_powers": "2.2;2.2;2.2",
            "hierarchy_guinier_cm1": "1.0;0.4;0.15",
            "hierarchy_power_scales": "0.0001;0.00005;0.00002",
            "hierarchy_background_cm1": "0.0",
            "ts_periodicity_nm": "30.0",
            "ts_correlation_nm": "8.0",
            "ts_amplitude_cm1": "1.0",
            "ts_background_cm1": "0.0",
            "peak_q_a_inv": "0.05",
            "peak_correlation_nm": "10.0",
            "peak_scale_cm1": "1.0",
            "peak_porod_scale": "1e-6",
            "peak_background_cm1": "0.0",
            "core_shell_distribution_mode": TOTAL_SIZE_MODE,
            "core_shell_core_radius_nm": "12.0",
            "core_shell_thickness_nm": "2.0",
            "core_shell_core_sld": "4.0",
            "core_shell_shell_sld": "2.0",
            "core_shell_matrix_sld": "6.0",
            "core_shell_width": "0.08",
            "core_shell_scale": "0.10",
            "core_shell_background": "0.0",
            "core_shell_aspect_ratio": "2.0",
            "core_shell_shell_polar_ratio": "1.0",
            "core_shell_length_ratio": "5.0",
            "core_shell_orientation_order": "48",
            "layered_thickness_nm": "3.0",
            "layered_gap_nm": "5.0",
            "layered_count": "10",
            "layered_disorder": "0.04",
            "layered_caille": "0.05",
            "layered_sld": "4.0",
            "layered_gap_sld": "6.0",
            "layered_scale": "0.10",
            "layered_background": "0.0",
            "layered_thickness_width": "0.05",
            "layered_global_series": False,
            "layered_fit_count": True,
            "interaction_radius_nm": "10.0",
            "interaction_volume_fraction": "0.10",
            "interaction_stickiness": "0.20",
            "interaction_perturbation": "0.05",
            "interaction_well_depth": "0.50",
            "interaction_well_width": "1.20",
            "interaction_charge": "5.0",
            "interaction_screening_nm": "5.0",
            "interaction_temperature_k": "298.15",
            "interaction_dielectric": "78.3",
            "interaction_scale": "1.0",
            "interaction_background": "0.0",
            "interaction_radius_pd": "0.0",
            "contrast_solid_fraction": "0.70",
            "contrast_third_fraction": "0.10",
            "contrast_correlation_nm": "10.0",
            "contrast_calibration": "1.0",
            "contrast_background": "0.0",
            "contrast_sld_uncertainty": "0.0",
            "contrast_reference_provenance": "user supplied reference",
            "pt_onset_mpa": "2.4",
            "pt_gas_slope": "0.035",
            "pt_radius_onset": "8.0",
            "pt_radius_slope": "4.0",
            "pt_radius_cv": "0.20",
            "pt_gas": "CO2",
            "pt_pore_radius": "10.0",
            "pt_pore_cv": "0.30",
            "pt_pore_fraction": "0.05",
            "pt_layer_capacity": "0.8",
            "pt_langmuir_pressure": "3.0",
            "pt_sorbed_density": "",
            "pt_liquid_sld": "6.0",
            "pt_matrix_sld": "4.17",
            "pt_matrix_scale": "0.02",
            "pt_matrix_corr": "25.0",
            "pt_background": "0.001",
            "pt_property_uncertainty": "0.02",
            "pt_co2_density": "",
            "composite_template": TEMPLATE_MATRIX_FRACTURE,
            "composite_kinds": "random_dab;lamellar_fracture",
            "composite_kind_choice": ALLOWED_KINDS[0],
            "composite_background": "0.0",
            "realspace_dmax_nm": "20.0",
            "realspace_r_bins": "96",
            "realspace_regularization": "",
            "realspace_positivity": True,
            "realspace_scan_dmax": False,
            "realspace_dmax_min": "15.0",
            "realspace_dmax_max": "30.0",
            "realspace_dmax_count": "5",
            "realspace_rmax_nm": "50.0",
            "realspace_volume_fraction": "",
            "radius_min_nm": "",
            "radius_max_nm": "",
            "bins": "72",
            "basis_functions": "12",
            "smoothness": "0.08",
            "initial_distribution_mode": "Fractal-based",
            "initial_fractal_dimension": "2.8",
            "resolution_iterations": "3",
            "maximum_porosity_warning": "0.60",
            "distribution_basis": DISTRIBUTION_BASIS_RADIUS,
            "aspect_ratio": "1.0",
            "secondary_aspect_ratio": "1.0",
            "aspect_ratio_mode": "Fixed",
            "orientation_order": "32",
            "azimuth_order": "48",
            "algorithm": self.ALGORITHM_OPTIONS[0],
            "max_iterations": "2500",
            "tolerance": "1e-7",
            "robust_loss": "soft_l1",
            "posterior_draws": "400",
            "use_d_intensity": True,
            "use_d_q": True,
        }
        for name, default in defaults.items():
            value = state.get(name, default)
            if name == "model_name":
                value = normalize_model_name(str(value))
            getattr(self, name).set(value)
        self.model_combo.configure(values=model_display_names(self.family_name.get()))
        self._rebuild_model_settings()
        self._rebuild_fitting_settings()


class ProfileCollectionFrame(ttk.Frame):
    def __init__(
        self,
        master: tk.Misc,
        three_phase: bool,
        on_display_change: Callable[[list[SANSProfile]], None],
        metadata_parent: tk.Misc | None = None,
        *,
        include_densities: bool = False,
        sample_title: str | None = None,
    ):
        self.three_phase = three_phase
        self.include_densities = include_densities
        self.on_display_change = on_display_change
        self.profiles: list[SANSProfile] = []
        self._displayed_ids: set[int] = set()
        self._property_ids: set[int] = set()
        self._metadata_rows: dict[int, dict[str, object]] = {}
        self._drag_row_id: str | None = None
        self._drag_active = False
        self._data_icon_images: list[tk.PhotoImage] = []
        self._sas_context_provider: Callable[[], SASContext] = lambda: SASContext()

        super().__init__(master, style="ToolGroup.TLabelframe", padding=6)
        sample_header = ttk.Frame(self, style="Panel.TFrame")
        sample_header.pack(fill="x", pady=(0, 4))
        self.sample_title = ttk.Label(
            sample_header,
            text=sample_title
            or ("Three-phase samples" if three_phase else "Two-phase samples"),
            font=("Segoe UI Semibold", 8),
        )
        self.sample_title.pack(side="left")
        self.sample_count = ttk.Label(
            sample_header, text="No samples selected", style="Muted.TLabel"
        )
        self.sample_count.pack(side="right")

        button_row = ttk.Frame(self, style="Panel.TFrame")
        button_row.pack(fill="x")
        ttk.Button(
            button_row,
            text="Import files",
            command=self.import_files,
            style="TButton",
            takefocus=False,
        ).pack(side="left")
        ttk.Button(
            button_row,
            text="Insert profile",
            command=self.paste_profile,
            takefocus=False,
        ).pack(side="left", padx=4)
        self.merge_profiles_button = ttk.Button(
            button_row,
            text="Merge profiles",
            command=self.open_merge_profiles,
            takefocus=False,
        )
        self.merge_profiles_button.pack(side="left")
        ttk.Button(
            button_row,
            text="Apply",
            command=self.apply_selection_to_properties,
            style="Accent.TButton",
            takefocus=False,
        ).pack(side="right")

        display_row = ttk.Frame(self, style="Panel.TFrame")
        display_row.pack(fill="x", pady=(6, 1))
        self.remove_button = ttk.Button(
            display_row,
            text="Remove",
            command=self.remove_selected,
            style="SmallDanger.TButton",
            width=7,
            takefocus=False,
        )
        self.remove_button.pack(side="left")
        self.clear_display_button = ttk.Button(
            display_row,
            text="Clear",
            command=self.clear_selected,
            style="Small.TButton",
            width=7,
            takefocus=False,
        )
        self.clear_display_button.pack(side="left", padx=(4, 0))

        columns = ["plot", "name", "points"]
        tree_frame = ttk.Frame(self, style="Panel.TFrame")
        tree_frame.pack(fill="both", expand=True, pady=(4, 6))
        self.tree = ttk.Treeview(
            tree_frame,
            columns=columns,
            show="headings",
            height=11,
            selectmode="extended",
            takefocus=False,
        )
        headings = {
            "plot": UNCHECKED,
            "name": "Sample",
            "points": "Points",
        }
        widths = {"plot": 36, "name": 220, "points": 70}
        for column in columns:
            if column == "plot":
                self.tree.heading(
                    column,
                    text=headings[column],
                    anchor="center",
                    command=self.toggle_select_all,
                )
            else:
                self.tree.heading(column, text=headings[column], anchor="w")
            self.tree.column(
                column,
                width=widths[column],
                minwidth=36 if column == "plot" else 58,
                anchor="center" if column == "plot" else "w",
                stretch=column == "name",
            )
        y_scroll = ttk.Scrollbar(tree_frame, orient="vertical", command=self.tree.yview)
        self.tree.configure(yscrollcommand=y_scroll.set)
        self.tree.grid(row=0, column=0, sticky="nsew")
        y_scroll.grid(row=0, column=1, sticky="ns")
        tree_frame.grid_columnconfigure(0, weight=1)
        tree_frame.grid_rowconfigure(0, weight=1)
        self.tree.bind("<<TreeviewSelect>>", self._selection_changed)
        self.tree.bind("<Button-1>", self._tree_click, add="+")
        self.tree.bind("<ButtonPress-1>", self._tree_press, add="+")
        self.tree.bind("<B1-Motion>", self._tree_drag, add="+")
        self.tree.bind("<ButtonRelease-1>", self._tree_release, add="+")
        self.tree.bind("<Configure>", self._fit_tree_columns, add="+")

        metadata_host = metadata_parent if metadata_parent is not None else self
        self.metadata = ttk.Frame(
            metadata_host,
            style="ToolGroup.TLabelframe",
            padding=7,
        )
        if metadata_parent is None:
            self.metadata.pack(fill="both", expand=True)
        else:
            self.metadata.pack(fill="both", expand=True, padx=6, pady=6)

        self.metadata_header = ttk.Frame(self.metadata, style="Panel.TFrame")
        self.metadata_header.pack(fill="x", pady=(0, 5))
        property_units = "SLD in 10⁻⁶ Å⁻² · ρ in g/cm³"
        self.metadata_units_label = ttk.Label(
            self.metadata_header, text=property_units, font=("Segoe UI Semibold", 8)
        )
        self.metadata_units_label.pack(side="left")
        self.metadata_count = ttk.Label(
            self.metadata_header, text="No samples selected", style="Muted.TLabel"
        )
        self.metadata_count.pack(side="right")
        self.probe_metadata_label = ttk.Label(
            self.metadata,
            text="SANS metadata · neutron wavelength (Å) · coherent neutron SLD",
            style="Muted.TLabel",
            wraplength=INSPECTOR_TEXT_WRAP,
            justify="left",
        )
        #self.probe_metadata_label.pack(fill="x", pady=(0, 5))
        
        self.xray_sld_row = ttk.Frame(self.metadata, style="Panel.TFrame")
        self.xray_sld_note = ttk.Label(
            self.xray_sld_row,
            text="From chemical formula & density",
            font=("Segoe UI Semibold", 8),
        )
        self.xray_sld_note.pack(side="left", anchor="w")
        self.xray_sld_button = ttk.Button(
            self.xray_sld_row,
            text="Calculate X-ray SLD",
            command=self.open_xray_sld_calculator,
            style="Accent.TButton",
            takefocus=False,
        )

        self.neutron_sld_row = ttk.Frame(self.metadata, style="Panel.TFrame")
        self.neutron_sld_note = ttk.Label(
            self.neutron_sld_row,
            text="From chemical formula, H/D, & density",
            font=("Segoe UI Semibold", 8),
        )
        self.neutron_sld_note.pack(side="left", anchor="w")
        self.neutron_sld_button = ttk.Button(
            self.neutron_sld_row,
            text="Calculate Neutron SLD",
            command=self.open_neutron_sld_calculator,
            style="Accent.TButton",
            takefocus=False,
        )

        action_row = ttk.Frame(self.metadata, style="Panel.TFrame")
        action_row.pack(fill="x", pady=(0, 6))
        ttk.Button(
            action_row,
            text="Insert properties",
            command=self.paste_metadata,
            takefocus=False,
        ).pack(side="left")
        ttk.Button(
            action_row,
            text="Clear",
            command=self.clear_properties,
            takefocus=False,
        ).pack(side="left", padx=(4, 0))
        ttk.Button(
            action_row,
            text="Apply",
            command=self.apply_metadata,
            style="Accent.TButton",
            takefocus=False,
        ).pack(side="right")

        data_footer = ttk.Frame(
            self.metadata, style="CommandBar.TFrame", padding=(3, 3)
        )
        data_footer.pack(side="bottom", fill="x", pady=(5, 0))
        self._data_icon_button(
            data_footer,
            "data_copy.png",
            self.copy_metadata_to_clipboard,
            "Copy selected sample data to clipboard",
        ).pack(side="left", padx=1)
        self._data_icon_button(
            data_footer,
            "data_paste.png",
            self.paste_metadata_from_clipboard,
            "Paste sample data from clipboard",
        ).pack(side="left", padx=1)
        self._data_icon_button(
            data_footer,
            "data_save_text.png",
            self.save_metadata_text,
            "Save selected sample data as text",
        ).pack(side="left", padx=1)

        editor_host = ttk.Frame(self.metadata, style="Panel.TFrame")
        editor_host.pack(fill="both", expand=True)
        self.metadata_canvas = tk.Canvas(
            editor_host,
            background=PALETTE["panel"],
            highlightthickness=0,
            borderwidth=0,
        )
        self.metadata_scroll = ttk.Scrollbar(
            editor_host, orient="vertical", command=self.metadata_canvas.yview
        )
        self.metadata_canvas.configure(yscrollcommand=self.metadata_scroll.set)
        self.metadata_canvas.grid(row=0, column=0, sticky="nsew")
        self.metadata_scroll.grid(row=0, column=1, sticky="ns")
        editor_host.grid_rowconfigure(0, weight=1)
        editor_host.grid_columnconfigure(0, weight=1)
        self.metadata_inner = ttk.Frame(self.metadata_canvas, style="Panel.TFrame")
        self._metadata_window = self.metadata_canvas.create_window(
            (0, 0), window=self.metadata_inner, anchor="nw"
        )
        self.metadata_inner.bind("<Configure>", self._metadata_inner_configured)
        self.metadata_canvas.bind("<Configure>", self._metadata_canvas_configured)
        self._rebuild_metadata_editor(applied_only=True)
        self.after_idle(self._bind_collection_mousewheel)

    def _data_icon_button(
        self, master: tk.Misc, filename: str, command: Callable[[], None], tooltip: str
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self, file=str(resource_path(f"assets/{filename}"))
            )
            self._data_icon_images.append(image)
            button = tk.Button(
                master,
                image=image,
                command=command,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel_alt"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=3,
                pady=2,
            )
        except tk.TclError:
            button = tk.Button(master, text=tooltip, command=command, takefocus=False)
        ToolTip(button, tooltip)
        return button

    def _fit_tree_columns(self, event: tk.Event | None = None) -> None:
        available = max(
            190, int(event.width if event is not None else self.tree.winfo_width()) - 4
        )
        plot_width = 36
        points_width = 62
        name_width = max(82, available - plot_width - points_width)
        self.tree.column("plot", width=plot_width, minwidth=plot_width, stretch=False)
        self.tree.column(
            "points", width=points_width, minwidth=points_width, stretch=False
        )
        self.tree.column("name", width=name_width, minwidth=82, stretch=False)

    def _bind_collection_mousewheel(self) -> None:
        _bind_vertical_mousewheel(
            self.tree, lambda units: self.tree.yview_scroll(units, "units")
        )
        _bind_vertical_mousewheel(
            self.metadata,
            lambda units: self.metadata_canvas.yview_scroll(units, "units"),
        )

    def _metadata_inner_configured(self, _event: tk.Event | None = None) -> None:
        self.metadata_canvas.configure(scrollregion=self.metadata_canvas.bbox("all"))
        self.after_idle(self._update_metadata_scrollbar)

    def _metadata_canvas_configured(self, event: tk.Event) -> None:
        self.metadata_canvas.itemconfigure(self._metadata_window, width=event.width)
        self.after_idle(self._update_metadata_scrollbar)

    def _update_metadata_scrollbar(self) -> None:
        bbox = self.metadata_canvas.bbox("all")
        needs_scroll = bool(
            bbox and bbox[3] - bbox[1] > self.metadata_canvas.winfo_height() + 2
        )
        if needs_scroll:
            self.metadata_scroll.grid()
        else:
            self.metadata_scroll.grid_remove()
            self.metadata_canvas.yview_moveto(0)

    def _metadata_mousewheel(self, event: tk.Event) -> str:
        self.metadata_canvas.yview_scroll(int(-event.delta / 120), "units")
        return "break"

    def set_sas_context_provider(self, provider: Callable[[], SASContext]) -> None:
        self._sas_context_provider = provider
        self.refresh_probe_labels()

    def sas_context(self) -> SASContext:
        return self._sas_context_provider()

    def refresh_probe_labels(self) -> None:
        context = self.sas_context()
        label = "Neutron SLD" if context.technique is ScatteringTechnique.SANS else "X-ray SLD"
        units = f"{label} in 10⁻⁶ Å⁻² · ρ in g/cm³"
        self.metadata_units_label.configure(text=units)
        if context.technique is ScatteringTechnique.SAXS:
            self.neutron_sld_button.pack_forget()
            self.neutron_sld_row.pack_forget()
            self.xray_sld_button.pack(side="right")
            self.xray_sld_row.pack(fill="x", pady=(0, 5), after=self.metadata_header)
            energy = "not set" if context.xray_energy_kev is None else f"{context.xray_energy_kev:g} keV"
            wavelength = "not set" if context.wavelength_a is None else f"{context.wavelength_a:g} Å"
            self.probe_metadata_label.configure(
                text=f"SAXS metadata · X-ray energy: {energy} · wavelength: {wavelength} · electron density (e Å⁻³) → X-ray SLD"
            )
        else:
            self.xray_sld_button.pack_forget()
            self.xray_sld_row.pack_forget()
            self.neutron_sld_button.pack(side="right")
            self.neutron_sld_row.pack(fill="x", pady=(0, 5), after=self.metadata_header)
            wavelength = "not set" if context.wavelength_a is None else f"{context.wavelength_a:g} Å"
            self.probe_metadata_label.configure(
                text=f"SANS metadata · neutron wavelength: {wavelength} · coherent neutron SLD"
            )
        self._rebuild_metadata_editor(applied_only=True)

    def open_xray_sld_calculator(self) -> None:
        XRaySLDDialog(self, title="X-ray SLD calculator")

    def open_neutron_sld_calculator(self) -> None:
        NeutronSLDDialog(self, title="Neutron SLD calculator")

    def import_files(self) -> None:
        context = self.sas_context()
        paths = filedialog.askopenfilenames(
            parent=self, title=f"Select {context.technique.value} profiles", filetypes=FILE_TYPES
        )
        last_index: int | None = None
        for path in paths:
            try:
                profile = read_sas_profile_file(
                    path, technique=context.technique, intensity_scale=IntensityScale.UNKNOWN,
                    wavelength_a=context.wavelength_a, xray_energy_kev=context.xray_energy_kev,
                    source_provenance=f"{context.technique.value} reduced 1-D import",
                )
                self.profiles.append(profile)
                last_index = len(self.profiles) - 1
            except Exception as exc:  # noqa: BLE001
                messagebox.showerror("Import failed", f"{path}\n\n{exc}", parent=self)
        self.refresh(select_index=last_index)

    def paste_profile(self) -> None:
        context = self.sas_context()
        dialog = PasteProfileDialog(self, title=f"Insert {context.technique.value} profile")
        if not dialog.result:
            return
        name, text = dialog.result
        try:
            profile = sas_profile_from_pasted_text(
                text, name, technique=context.technique, intensity_scale=IntensityScale.UNKNOWN,
                wavelength_a=context.wavelength_a, xray_energy_kev=context.xray_energy_kev,
            )
            self.profiles.append(profile)
            self.refresh(select_index=len(self.profiles) - 1)
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Pasted data error", str(exc), parent=self)

    def open_merge_profiles(self) -> None:
        context = self.sas_context()
        compatible = [profile for profile in self.profiles if profile.technique is context.technique]
        MergeProfilesDialog(
            self,
            compatible,
            context.technique,
            self.receive_merged_profile,
            wavelength_a=context.wavelength_a,
            xray_energy_kev=context.xray_energy_kev,
        )

    def receive_merged_profile(self, profile: SANSProfile) -> None:
        existing = {item.name for item in self.profiles}
        base = profile.name.strip() or "merged_profile"
        candidate = base
        suffix = 2
        while candidate in existing:
            candidate = f"{base}_{suffix}"
            suffix += 1
        profile.name = candidate
        self.profiles.append(profile)
        self.refresh(select_index=len(self.profiles) - 1)
        self._notify_display()

    def _metadata_table_text(self, profiles: list[SANSProfile]) -> str:
        specs = _property_column_specs(
            self.sas_context().technique,
            self.three_phase,
            self.include_densities,
        )
        header = [spec[3] for spec in specs]
        lines = ["\t".join(header)]
        for profile in profiles:
            values_by_key: dict[str, object] = {
                "name": profile.name,
                "pressure": "" if profile.pressure_mpa is None else profile.pressure_mpa,
                "temperature": "" if profile.temperature_c is None else profile.temperature_c,
                "intensity_scale": IntensityScale.parse(profile.intensity_scale).value,
                "wavelength": "" if profile.wavelength_a is None else profile.wavelength_a,
                "xray_energy": "" if profile.xray_energy_kev is None else profile.xray_energy_kev,
                "electron_density": profile.contrast_metadata.get(
                    "electron_density_e_A-3", ""
                ),
                "sld1": "" if profile.sld1_1e6_a2 is None else profile.sld1_1e6_a2,
                "sld2": "" if profile.sld2_1e6_a2 is None else profile.sld2_1e6_a2,
                "sld3": "" if profile.sld3_1e6_a2 is None else profile.sld3_1e6_a2,
                "density1": "" if profile.density1_g_cm3 is None else profile.density1_g_cm3,
                "density2": "" if profile.density2_g_cm3 is None else profile.density2_g_cm3,
                "density3": "" if profile.density3_g_cm3 is None else profile.density3_g_cm3,
            }
            lines.append(
                "\t".join(str(values_by_key[spec[0]]) for spec in specs)
            )
        return "\n".join(lines) + "\n"

    def copy_metadata_to_clipboard(self) -> None:
        profiles = self.selected_profiles()
        if not profiles:
            messagebox.showinfo(
                "No selection", "Select one or more samples first.", parent=self
            )
            return
        text = self._metadata_table_text(profiles)
        self.clipboard_clear()
        self.clipboard_append(text)
        self.update_idletasks()

    def paste_metadata_from_clipboard(self) -> None:
        try:
            text = self.clipboard_get()
        except tk.TclError:
            messagebox.showinfo(
                "Clipboard empty",
                "The clipboard does not contain text data.",
                parent=self,
            )
            return
        self._apply_metadata_text(text)

    def save_metadata_text(self) -> None:
        profiles = self.selected_profiles()
        if not profiles:
            messagebox.showinfo(
                "No selection", "Select one or more samples first.", parent=self
            )
            return
        path = filedialog.asksaveasfilename(
            parent=self,
            title="Save sample data",
            defaultextension=".txt",
            filetypes=(("Text file", "*.txt"), ("All files", "*.*")),
            initialfile="MATSAS_sample_data.txt",
        )
        if not path:
            return
        try:
            Path(path).write_text(self._metadata_table_text(profiles), encoding="utf-8")
            messagebox.showinfo(
                "Data saved", f"Sample data were saved to:\n{path}", parent=self
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Save data failed", str(exc), parent=self)

    def paste_metadata(self) -> None:
        if not self.profiles:
            messagebox.showinfo(
                "No profiles", "Load profiles before inserting data.", parent=self
            )
            return
        dialog = MetadataPasteDialog(
            self,
            self.three_phase,
            self.include_densities,
            technique=self.sas_context().technique,
        )
        if not dialog.result:
            return
        self._apply_metadata_text(dialog.result)

    def _apply_metadata_text(self, text: str) -> None:
        try:
            from io import StringIO

            frame = pd.read_csv(
                StringIO(text),
                sep=None,
                engine="python",
                header=None,
                comment="#",
                dtype=str,
                keep_default_na=False,
            )
            full_keys = [
                spec[0]
                for spec in _property_column_specs(
                    self.sas_context().technique,
                    self.three_phase,
                    self.include_densities,
                )
            ]
            legacy_keys = ["name", "pressure", "temperature", "sld1", "sld2"]
            if self.three_phase:
                legacy_keys.append("sld3")
            if self.include_densities:
                legacy_keys.extend(("density1", "density2"))

            pre_scale_keys = _pre_scale_property_keys(
                self.sas_context().technique,
                self.three_phase,
                self.include_densities,
            )
            previous_keys = _previous_property_keys(
                self.sas_context().technique,
                self.three_phase,
                self.include_densities,
            )
            if frame.shape[1] >= len(full_keys):
                column_keys = full_keys
            elif frame.shape[1] >= len(pre_scale_keys):
                # Tables written before the intensity-scale column was added.
                column_keys = pre_scale_keys
            elif frame.shape[1] >= len(previous_keys):
                # Tables written before per-phase densities were added.
                column_keys = previous_keys
            elif frame.shape[1] >= len(legacy_keys):
                # Preserve compatibility with property tables created before
                # technique-specific wavelength/energy/electron-density columns
                # were exposed in the Properties table dialog.
                column_keys = legacy_keys
            else:
                raise ValueError(
                    "Expected at least "
                    f"{len(legacy_keys)} legacy columns or {len(full_keys)} "
                    "technique-aware columns."
                )

            rows = []
            for row in frame.itertuples(index=False, name=None):
                name = str(row[0]).strip()
                if name.lower() in {"name", "profile", "profile_name"}:
                    continue
                rows.append(row)
            selected = self.selected_profiles()
            by_name = {profile.name: profile for profile in self.profiles}
            ordered_fallback = len(rows) == len(selected) and bool(selected)
            updated_profiles: list[SANSProfile] = []
            for index, row in enumerate(rows):
                values = {
                    key: row[column]
                    for column, key in enumerate(column_keys)
                }
                name = str(values["name"]).strip()
                profile = by_name.get(name)
                if profile is None and ordered_fallback:
                    profile = selected[index]
                if profile is None:
                    continue
                scale = (
                    _intensity_scale_cell(values.get("intensity_scale"), profile.intensity_scale)
                    if "intensity_scale" in values
                    else profile.intensity_scale
                )
                if name:
                    profile.name = name

                profile.intensity_scale = scale
                profile.pressure_mpa = _clean_numeric(values.get("pressure"))
                profile.temperature_c = _clean_numeric(values.get("temperature"))
                if "wavelength" in values:
                    profile.wavelength_a = _clean_numeric(values.get("wavelength"))
                if "xray_energy" in values:
                    profile.xray_energy_kev = _clean_numeric(values.get("xray_energy"))
                if "electron_density" in values:
                    electron_density = _clean_numeric(values.get("electron_density"))
                    if electron_density is None:
                        profile.contrast_metadata.pop("electron_density_e_A-3", None)
                    else:
                        profile.contrast_metadata["electron_density_e_A-3"] = electron_density
                profile.sld1_1e6_a2 = _clean_numeric(values.get("sld1"))
                profile.sld2_1e6_a2 = _clean_numeric(values.get("sld2"))
                if "sld3" in values:
                    profile.sld3_1e6_a2 = _clean_numeric(values.get("sld3"))
                if "density1" in values:
                    profile.density1_g_cm3 = _clean_numeric(values.get("density1"))
                if "density2" in values:
                    profile.density2_g_cm3 = _clean_numeric(values.get("density2"))
                if "density3" in values:
                    profile.density3_g_cm3 = _clean_numeric(values.get("density3"))
                profile.analysis = None
                profile.model_analysis = None
                updated_profiles.append(profile)
            self.refresh(select_profiles=updated_profiles or selected)
            self._notify_display()
            messagebox.showinfo(
                "Data inserted",
                f"Updated {len(updated_profiles)} sample rows.",
                parent=self,
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Insert properties error", str(exc), parent=self)

    def remove_selected(self) -> None:
        selected_profiles = self.selected_profiles()
        if not selected_profiles:
            messagebox.showinfo(
                "No selection", "Select one or more rows to remove.", parent=self
            )
            return
        selected_ids = {id(profile) for profile in selected_profiles}
        self.profiles = [
            profile for profile in self.profiles if id(profile) not in selected_ids
        ]
        self._displayed_ids.difference_update(selected_ids)
        self._property_ids.difference_update(selected_ids)
        self.refresh()
        self._notify_display()

    def clear_selected(self) -> None:
        selected_profiles = self.selected_profiles()
        if not selected_profiles:
            messagebox.showinfo(
                "No selection", "Select one or more rows to clear.", parent=self
            )
            return
        selected_ids = {id(profile) for profile in selected_profiles}
        self._displayed_ids.difference_update(selected_ids)
        self._property_ids.difference_update(selected_ids)
        self.tree.selection_remove(*self.tree.selection())
        self.refresh()
        self._notify_display()

    def apply_selection_to_properties(self) -> None:
        selected = self.selected_profiles()
        if not selected:
            messagebox.showinfo(
                "No selection",
                "Select one or more imported sample rows before selecting Apply.",
                parent=self,
            )
            return
        self._property_ids = {id(profile) for profile in selected}
        self._rebuild_metadata_editor()
        try:
            notebook = self.metadata.master
            if isinstance(notebook, ttk.Frame):
                notebook = notebook.master
            if isinstance(notebook, ttk.Notebook):
                notebook.select(self.metadata.master)
        except tk.TclError:
            pass

    def apply_metadata(self) -> None:
        if not self._metadata_rows:
            messagebox.showinfo(
                "No selection", "Select one or more sample rows first.", parent=self
            )
            return
        staged: list[tuple[SANSProfile, dict[str, object]]] = []
        failures: list[str] = []
        for row in self._metadata_rows.values():
            profile = row["profile"]
            variables = row["vars"]
            assert isinstance(profile, SANSProfile)
            assert isinstance(variables, dict)
            try:
                values: dict[str, object] = {
                    "name": variables["name"].get().strip() or profile.name,
                    "pressure": _optional_float(
                        variables["pressure"].get(), f"{profile.name} pressure"
                    ),
                    "temperature": _optional_float(
                        variables["temperature"].get(), f"{profile.name} temperature"
                    ),
                    "intensity_scale": _intensity_scale_cell(
                        variables["intensity_scale"].get(), profile.intensity_scale
                    ),
                    "wavelength": _optional_float(
                        variables["wavelength"].get(), f"{profile.name} wavelength"
                    ),
                    "xray_energy": (
                        _optional_float(variables["xray_energy"].get(), f"{profile.name} X-ray energy")
                        if profile.technique is ScatteringTechnique.SAXS
                        else None
                    ),
                    "electron_density": (
                        _optional_float(variables["electron_density"].get(), f"{profile.name} electron density")
                        if profile.technique is ScatteringTechnique.SAXS
                        else None
                    ),
                    # Scattering models fall back to their Analysis-panel SLDs, so blank
                    # Properties SLDs are allowed there; invariants need both values.
                    "sld1": (_optional_float if self.include_densities else _required_float)(
                        variables["sld1"].get(), f"{profile.name} SLD1"
                    ),
                    "sld2": (_optional_float if self.include_densities else _required_float)(
                        variables["sld2"].get(), f"{profile.name} SLD2"
                    ),
                }
                if values["wavelength"] is not None and float(values["wavelength"]) <= 0:
                    raise ValueError(f"{profile.name} wavelength must be positive.")
                if values["xray_energy"] is not None and float(values["xray_energy"]) <= 0:
                    raise ValueError(f"{profile.name} X-ray energy must be positive.")
                if values["electron_density"] is not None and float(values["electron_density"]) < 0:
                    raise ValueError(f"{profile.name} electron density must be nonnegative.")
                if self.three_phase:
                    values["sld3"] = _required_float(
                        variables["sld3"].get(), f"{profile.name} SLD3"
                    )
                elif self.include_densities:
                    values["sld3"] = _optional_float(
                        variables["sld3"].get(), f"{profile.name} SLD3"
                    )
                density_reader = _optional_float
                values["density1"] = density_reader(
                    variables["density1"].get(), f"{profile.name} phase-1 density"
                )
                values["density2"] = density_reader(
                    variables["density2"].get(), f"{profile.name} phase-2 density"
                )
                if self.three_phase or self.include_densities:
                    values["density3"] = _optional_float(
                        variables["density3"].get(), f"{profile.name} phase-3 density"
                    )
                if any(
                    values.get(key) is not None and float(values[key]) <= 0
                    for key in ("density1", "density2", "density3")
                ):
                    raise ValueError(f"{profile.name} phase densities must be positive.")
                staged.append((profile, values))
            except Exception as exc:  # noqa: BLE001
                failures.append(str(exc))
        if failures:
            messagebox.showerror("Metadata error", "\n".join(failures), parent=self)
            return

        selected_profiles = [profile for profile, _values in staged]
        for profile, values in staged:
            profile.name = str(values["name"])
            profile.pressure_mpa = values["pressure"]
            profile.temperature_c = values["temperature"]
            profile.intensity_scale = values["intensity_scale"]
            profile.wavelength_a = values["wavelength"]
            profile.xray_energy_kev = values["xray_energy"]
            if profile.technique is ScatteringTechnique.SAXS:
                if values["electron_density"] is None:
                    profile.contrast_metadata.pop("electron_density_e_A-3", None)
                else:
                    profile.contrast_metadata["electron_density_e_A-3"] = float(values["electron_density"])
            profile.sld1_1e6_a2 = values["sld1"]
            profile.sld2_1e6_a2 = values["sld2"]
            if "sld3" in values:
                profile.sld3_1e6_a2 = values["sld3"]
            profile.density1_g_cm3 = values["density1"]
            profile.density2_g_cm3 = values["density2"]
            if "density3" in values:
                profile.density3_g_cm3 = values["density3"]
            profile.analysis = None
            profile.model_analysis = None
        self.refresh(select_profiles=selected_profiles)
        self._notify_display()

    def selected_profiles(self) -> list[SANSProfile]:
        selected_ids = set(self.tree.selection())
        profiles: list[SANSProfile] = []
        for item in self.tree.get_children():
            if item in selected_ids:
                index = int(item)
                if 0 <= index < len(self.profiles):
                    profiles.append(self.profiles[index])
        return profiles

    def selected_profile(self) -> SANSProfile | None:
        profiles = self.selected_profiles()
        return profiles[0] if profiles else None

    def property_profiles(self) -> list[SANSProfile]:
        return [
            profile for profile in self.profiles if id(profile) in self._property_ids
        ]

    def displayed_profiles(self) -> list[SANSProfile]:
        return [
            profile for profile in self.profiles if id(profile) in self._displayed_ids
        ]

    def display_profiles(self, profiles: Iterable[SANSProfile]) -> None:
        requested = [profile for profile in profiles if profile in self.profiles]
        self._displayed_ids.update(id(profile) for profile in requested)
        # Plot state is independent of the row selection used by Apply/Properties.
        self.refresh()
        self._notify_display()

    def display_all(self) -> None:
        self._displayed_ids = {id(profile) for profile in self.profiles}
        # Preserve the user's current row selection; plotting all profiles must not
        # implicitly apply them to Properties.
        self.refresh()
        self._notify_display()

    def clear_display(self) -> None:
        # Backward-compatible alias used by older callers/projects.
        self.clear_selected()

    def toggle_select_all(self) -> None:
        """Toggle every imported profile as one selection-and-plot operation."""
        children = self.tree.get_children()
        if not children:
            return
        all_selected = len(self.tree.selection()) == len(children)
        all_displayed = len(self._displayed_ids) == len(self.profiles) and bool(
            self.profiles
        )
        clear_all = all_selected and all_displayed
        if clear_all:
            self.tree.selection_remove(*children)
            self._displayed_ids.clear()
            indicator = UNCHECKED
        else:
            self.tree.selection_set(children)
            self._displayed_ids = {id(profile) for profile in self.profiles}
            indicator = CHECKED
        for item in children:
            self.tree.set(item, "plot", indicator)
        self._selection_changed()
        self._notify_display()

    def _sync_select_heading(self) -> None:
        children = self.tree.get_children()
        all_selected = bool(children) and len(self.tree.selection()) == len(children)
        all_displayed = bool(self.profiles) and len(self._displayed_ids) == len(
            self.profiles
        )
        self.tree.heading(
            "plot", text=CHECKED if all_selected and all_displayed else UNCHECKED
        )

    def _tree_click(self, event: tk.Event) -> str | None:
        row_id = self.tree.identify_row(event.y)
        column_id = self.tree.identify_column(event.x)
        if row_id and column_id == "#1":
            index = int(row_id)
            profile = self.profiles[index]
            identity = id(profile)
            if identity in self._displayed_ids:
                self._displayed_ids.remove(identity)
            else:
                self._displayed_ids.add(identity)
            self.tree.set(
                row_id,
                "plot",
                CHECKED if identity in self._displayed_ids else UNCHECKED,
            )
            self._notify_display()
            return "break"
        return None

    def _tree_press(self, event: tk.Event) -> None:
        row_id = self.tree.identify_row(event.y)
        column_id = self.tree.identify_column(event.x)
        self._drag_row_id = row_id if row_id and column_id != "#1" else None
        self._drag_active = False

    def _tree_drag(self, event: tk.Event) -> str | None:
        if self._drag_row_id is None:
            return None
        target = self.tree.identify_row(event.y)
        if not target or target == self._drag_row_id:
            return None
        target_index = self.tree.index(target)
        self.tree.move(self._drag_row_id, "", target_index)
        self._drag_active = True
        return "break"

    def _tree_release(self, _event: tk.Event) -> None:
        if self._drag_row_id is None:
            return
        selected = self.selected_profiles()
        if self._drag_active:
            ordered = [self.profiles[int(item)] for item in self.tree.get_children()]
            self.profiles = ordered
            self.refresh(select_profiles=selected)
            self._notify_display()
        self._drag_row_id = None
        self._drag_active = False

    def _selection_changed(self, _event: object = None) -> None:
        count = len(self.selected_profiles())
        self.sample_count.configure(
            text=f"{count} selected" if count else "No samples selected"
        )
        self._sync_select_heading()

    def _rebuild_metadata_editor(self, *, applied_only: bool = False) -> None:
        for child in self.metadata_inner.winfo_children():
            child.destroy()
        self._metadata_rows.clear()
        selected = self.property_profiles()
        if not selected and not applied_only:
            # Compatibility for callers that explicitly request an editor rebuild.
            # Normal GUI selection changes pass applied_only=True, so Properties are
            # still populated only by the Data-tab Apply action.
            selected = self.selected_profiles()
        count = len(selected)
        count_text = f"{count} applied" if count else "No samples applied"
        self.metadata_count.configure(text=count_text)
        selection_count = len(self.selected_profiles())
        self.sample_count.configure(
            text=(
                f"{selection_count} selected"
                if selection_count
                else "No samples selected"
            )
        )
        property_specs = _property_column_specs(
            self.sas_context().technique,
            self.three_phase,
            self.include_densities,
        )
        labels = [(symbol, key, description) for key, symbol, description, _header in property_specs]
        if not selected:
            ttk.Label(
                self.metadata_inner,
                text="Select one or more rows in the Data tab and select Apply. Every applied sample will appear here for simultaneous editing.",
                style="Muted.TLabel",
                wraplength=INSPECTOR_TEXT_WRAP,
                justify="left",
            ).grid(row=0, column=0, sticky="nw", padx=6, pady=10)
            self.metadata_canvas.yview_moveto(0)
            return

        for column, (label, _key, description) in enumerate(labels):
            header_label = ttk.Label(
                self.metadata_inner,
                text=label,
                style="PropertyHeader.TLabel",
                anchor="center",
            )
            header_label.grid(
                row=0, column=column, sticky="ew", padx=2, pady=(1, 3)
            )
            ToolTip(header_label, description)
            self.metadata_inner.grid_columnconfigure(
                column, weight=2 if column == 0 else 1
            )

        for row_index, profile in enumerate(selected, start=1):
            variables = {
                "name": tk.StringVar(value=profile.name),
                "pressure": tk.StringVar(
                    value=(
                        ""
                        if profile.pressure_mpa is None
                        else str(profile.pressure_mpa)
                    )
                ),
                "temperature": tk.StringVar(
                    value=(
                        ""
                        if profile.temperature_c is None
                        else str(profile.temperature_c)
                    )
                ),
                "intensity_scale": tk.StringVar(
                    value=IntensityScale.parse(profile.intensity_scale).value
                ),
                "wavelength": tk.StringVar(
                    value="" if profile.wavelength_a is None else str(profile.wavelength_a)
                ),
                "xray_energy": tk.StringVar(
                    value="" if profile.xray_energy_kev is None else str(profile.xray_energy_kev)
                ),
                "electron_density": tk.StringVar(
                    value=str(profile.contrast_metadata.get("electron_density_e_A-3", ""))
                ),
                "sld1": tk.StringVar(
                    value=(
                        "" if profile.sld1_1e6_a2 is None else str(profile.sld1_1e6_a2)
                    )
                ),
                "sld2": tk.StringVar(
                    value=(
                        "" if profile.sld2_1e6_a2 is None else str(profile.sld2_1e6_a2)
                    )
                ),
                "sld3": tk.StringVar(
                    value=(
                        "" if profile.sld3_1e6_a2 is None else str(profile.sld3_1e6_a2)
                    )
                ),
                "density1": tk.StringVar(
                    value=(
                        ""
                        if profile.density1_g_cm3 is None
                        else str(profile.density1_g_cm3)
                    )
                ),
                "density2": tk.StringVar(
                    value=(
                        ""
                        if profile.density2_g_cm3 is None
                        else str(profile.density2_g_cm3)
                    )
                ),
                "density3": tk.StringVar(
                    value=(
                        ""
                        if profile.density3_g_cm3 is None
                        else str(profile.density3_g_cm3)
                    )
                ),
            }
            self._metadata_rows[id(profile)] = {"profile": profile, "vars": variables}
            for column, (_label, key, _description) in enumerate(labels):
                width = 15 if key == "name" else 8
                if key == "intensity_scale":
                    cell: ttk.Widget = _configure_full_dropdown(
                        ttk.Combobox(
                            self.metadata_inner,
                            textvariable=variables[key],
                            values=INTENSITY_SCALE_LABELS,
                            width=10,
                        )
                    )
                else:
                    cell = ttk.Entry(
                        self.metadata_inner, textvariable=variables[key], width=width
                    )
                cell.grid(
                    row=row_index,
                    column=column,
                    sticky="ew",
                    padx=2,
                    pady=2,
                )
        self.metadata_canvas.update_idletasks()
        self.metadata_canvas.yview_moveto(0)
        _bind_vertical_mousewheel(
            self.metadata_inner,
            lambda units: self.metadata_canvas.yview_scroll(units, "units"),
        )

    def _notify_display(self) -> None:
        self.on_display_change(self.displayed_profiles())

    def refresh(
        self,
        select_index: int | None = None,
        select_profiles: list[SANSProfile] | None = None,
    ) -> None:
        previous_selection = (
            self.selected_profiles() if self.tree.get_children() else []
        )
        self.tree.delete(*self.tree.get_children())
        for index, profile in enumerate(self.profiles):
            values = [
                CHECKED if id(profile) in self._displayed_ids else UNCHECKED,
                profile.name,
                profile.q.size,
            ]
            self.tree.insert("", "end", iid=str(index), values=values)

        if select_profiles is not None:
            selected_ids = {id(profile) for profile in select_profiles}
            target_iids = [
                str(index)
                for index, profile in enumerate(self.profiles)
                if id(profile) in selected_ids
            ]
        elif select_index is not None and 0 <= select_index < len(self.profiles):
            target_iids = [str(select_index)]
        else:
            previous_ids = {id(profile) for profile in previous_selection}
            target_iids = [
                str(index)
                for index, profile in enumerate(self.profiles)
                if id(profile) in previous_ids
            ]

        if target_iids:
            self.tree.selection_set(target_iids)
            self.tree.focus(target_iids[-1])
            self.tree.see(target_iids[-1])
        self._selection_changed()
        self._rebuild_metadata_editor(applied_only=True)

    def set_profiles(
        self, profiles: list[SANSProfile], displayed_indices: list[int] | None = None
    ) -> None:
        self.profiles = profiles
        self._property_ids.clear()
        displayed_indices = displayed_indices or []
        self._displayed_ids = {
            id(profiles[index])
            for index in displayed_indices
            if 0 <= index < len(profiles)
        }
        self.refresh(select_index=0 if profiles else None)
        self._notify_display()

    def clear_all(self) -> None:
        self.profiles.clear()
        self._displayed_ids.clear()
        self._property_ids.clear()
        self.refresh()
        self._notify_display()

    def displayed_indices(self) -> list[int]:
        return [
            index
            for index, profile in enumerate(self.profiles)
            if id(profile) in self._displayed_ids
        ]

    def property_indices(self) -> list[int]:
        return [
            index
            for index, profile in enumerate(self.profiles)
            if id(profile) in self._property_ids
        ]

    def selected_indices(self) -> list[int]:
        selected = set(self.tree.selection())
        return [index for index in range(len(self.profiles)) if str(index) in selected]

    def restore_selection(self, indices: Iterable[int]) -> None:
        valid = [
            str(index) for index in indices if 0 <= int(index) < len(self.profiles)
        ]
        if valid:
            self.tree.selection_set(valid)
            self.tree.focus(valid[-1])
            self.tree.see(valid[-1])
        else:
            self.tree.selection_remove(*self.tree.selection())
        self._selection_changed()
    
    def clear_properties(self) -> None:
        self._property_ids.clear()
        self._rebuild_metadata_editor(applied_only=True)
    
    def restore_property_indices(self, indices: Iterable[int]) -> None:
        valid = [int(index) for index in indices if 0 <= int(index) < len(self.profiles)]
        self._property_ids = {id(self.profiles[index]) for index in valid}
        self._rebuild_metadata_editor(applied_only=True)


class ReferenceFrame(ttk.LabelFrame):
    def __init__(self, master: tk.Misc, on_display_change: Callable[[], None]):
        super().__init__(
            master, text="Two-phase reference", style="ToolGroup.TLabelframe", padding=7
        )
        self.reference: SANSProfile | None = None
        self.on_display_change = on_display_change
        self.display_var = tk.BooleanVar(value=False)
        self._sas_context_provider: Callable[[], SASContext] = lambda: SASContext()

        row = ttk.Frame(self, style="Panel.TFrame")
        row.pack(fill="x")
        ttk.Button(
            row,
            text="Import reference",
            command=self.import_reference,
            style="TButton",
        ).pack(side="left")
        ttk.Button(row, text="Insert reference", command=self.paste_reference).pack(
            side="left", padx=4
        )
        ttk.Button(
            row, text="Apply", command=self.apply_metadata, style="Accent.TButton"
        ).pack(side="right")
        reference_status_row = ttk.Frame(self, style="Panel.TFrame")
        reference_status_row.pack(fill="x", pady=(6, 5))
        ttk.Button(
            reference_status_row,
            text="Clear",
            command=self.clear_reference,
            style="TButton",
        ).pack(side="left")
        self.status = ttk.Label(
            reference_status_row,
            text="No reference loaded",
            style="Muted.TLabel",
        )
        self.status.pack(side="right")

        meta = ttk.LabelFrame(self, text="", style="ToolGroup.TLabelframe", padding=6)
        meta.pack(fill="x")

        meta_header = ttk.Frame(meta, style="Panel.TFrame")
        meta_header.pack(fill="x", pady=(0, 5))
        self.reference_units_label = ttk.Label(
            meta_header,
            text="Reference properties · Neutron SLD in 10⁻⁶ Å⁻²",
            font=("Segoe UI Semibold", 8),
        )
        self.reference_units_label.pack(side="left")
        BlackCheckbutton(
            meta_header,
            text="Plot reference",
            variable=self.display_var,
            command=self.on_display_change,
        ).pack(side="right")

        meta_fields = ttk.Frame(meta, style="Panel.TFrame")
        meta_fields.pack(fill="x")
        self.vars = {
            "name": tk.StringVar(),
            "pressure": tk.StringVar(),
            "temperature": tk.StringVar(),
            "sld1": tk.StringVar(),
            "sld2": tk.StringVar(),
            "intensity_scale": tk.StringVar(),
        }
        for index, (label, key) in enumerate(
            (
                ("Name", "name"),
                ("P (MPa)", "pressure"),
                ("T (°C)", "temperature"),
                ("SLD₁", "sld1"),
                ("SLD₂", "sld2"),
                ("Scale", "intensity_scale"),
            )
        ):
            header = ttk.Label(meta_fields, text=label, style="PropertyHeader.TLabel")
            header.grid(row=0, column=index, sticky="w", padx=3)
            if key == "intensity_scale":
                ToolTip(header, "Intensity scale (Absolute, Relative or Unknown/unverified)")
                field: ttk.Widget = _configure_full_dropdown(
                    ttk.Combobox(
                        meta_fields,
                        textvariable=self.vars[key],
                        values=INTENSITY_SCALE_LABELS,
                        width=10,
                    )
                )
            else:
                field = ttk.Entry(meta_fields, textvariable=self.vars[key], width=12)
            field.grid(row=1, column=index, sticky="ew", padx=3, pady=(0, 4))
            meta_fields.grid_columnconfigure(index, weight=1)

    def set_sas_context_provider(self, provider: Callable[[], SASContext]) -> None:
        self._sas_context_provider = provider
        context = provider()
        label = "Neutron SLD" if context.technique is ScatteringTechnique.SANS else "X-ray SLD"
        self.reference_units_label.configure(text=f"Reference properties · {label} in 10⁻⁶ Å⁻²")

    def sas_context(self) -> SASContext:
        return self._sas_context_provider()

    def set_reference(
        self,
        profile: SANSProfile | None,
        display: bool = False,
        preserve_analysis: bool = False,
    ) -> None:
        self.reference = profile
        self.display_var.set(display)
        if profile is None:
            for variable in self.vars.values():
                variable.set("")
        else:
            self.vars["name"].set(profile.name)
            self.vars["pressure"].set(
                "" if profile.pressure_mpa is None else str(profile.pressure_mpa)
            )
            self.vars["temperature"].set(
                "" if profile.temperature_c is None else str(profile.temperature_c)
            )
            self.vars["sld1"].set(
                "" if profile.sld1_1e6_a2 is None else str(profile.sld1_1e6_a2)
            )
            self.vars["sld2"].set(
                "" if profile.sld2_1e6_a2 is None else str(profile.sld2_1e6_a2)
            )
            self.vars["intensity_scale"].set(
                IntensityScale.parse(profile.intensity_scale).value
            )
            profile.is_reference = True
            if not preserve_analysis:
                profile.analysis = None
        self._refresh()

    def clear_reference(self) -> None:
        self.set_reference(None, False)

    def displayed_profiles(self) -> list[SANSProfile]:
        return (
            [self.reference]
            if self.reference is not None and self.display_var.get()
            else []
        )

    def import_reference(self) -> None:
        context = self.sas_context()
        path = filedialog.askopenfilename(
            parent=self, title=f"Select {context.technique.value} two-component reference", filetypes=FILE_TYPES
        )
        if not path:
            return
        try:
            self.reference = read_sas_profile_file(
                path, technique=context.technique, intensity_scale=IntensityScale.UNKNOWN,
                wavelength_a=context.wavelength_a, xray_energy_kev=context.xray_energy_kev,
                source_provenance=f"{context.technique.value} reference import",
            )
            self._load_reference_fields()
            self._refresh()
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Reference import failed", str(exc), parent=self)

    def paste_reference(self) -> None:
        context = self.sas_context()
        dialog = PasteProfileDialog(self, title=f"Insert {context.technique.value} two-component reference")
        if not dialog.result:
            return
        name, text = dialog.result
        try:
            self.reference = sas_profile_from_pasted_text(
                text, name, technique=context.technique, intensity_scale=IntensityScale.UNKNOWN,
                wavelength_a=context.wavelength_a, xray_energy_kev=context.xray_energy_kev,
            )
            self._load_reference_fields()
            self._refresh()
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Reference data error", str(exc), parent=self)

    def _load_reference_fields(self) -> None:
        if self.reference is None:
            return
        self.vars["name"].set(self.reference.name)
        self.vars["pressure"].set("")
        self.vars["temperature"].set("")
        self.vars["sld1"].set("")
        self.vars["sld2"].set("")
        self.vars["intensity_scale"].set(
            IntensityScale.parse(self.reference.intensity_scale).value
        )
        self.reference.pressure_mpa = None
        self.reference.temperature_c = None
        self.reference.sld1_1e6_a2 = None
        self.reference.sld2_1e6_a2 = None
        self.reference.is_reference = True
        self.reference.analysis = None

    def apply_metadata(self, show_errors: bool = True) -> None:
        if self.reference is None:
            if show_errors:
                messagebox.showinfo(
                    "No reference", "Load the reference first.", parent=self
                )
            return
        try:
            self.reference.name = self.vars["name"].get().strip() or self.reference.name
            self.reference.pressure_mpa = _optional_float(
                self.vars["pressure"].get(), "Reference pressure"
            )
            self.reference.temperature_c = _optional_float(
                self.vars["temperature"].get(), "Reference temperature"
            )
            self.reference.sld1_1e6_a2 = _required_float(
                self.vars["sld1"].get(), "Reference SLD1"
            )
            self.reference.sld2_1e6_a2 = _required_float(
                self.vars["sld2"].get(), "Reference SLD2"
            )
            self.reference.intensity_scale = _intensity_scale_cell(
                self.vars["intensity_scale"].get(), self.reference.intensity_scale
            )
            self.reference.is_reference = True
            self.reference.analysis = None
            self._refresh()
        except Exception as exc:  # noqa: BLE001
            if show_errors:
                messagebox.showerror("Reference metadata error", str(exc), parent=self)

    def _refresh(self) -> None:
        if self.reference is None:
            self.status.configure(text="No reference loaded")
        else:
            self.status.configure(
                text=f"Loaded: {self.reference.name} · {self.reference.q.size} points"
            )
        self.on_display_change()


class TwoPhaseTab(ttk.Frame):
    def __init__(self, master: tk.Misc):
        super().__init__(master, style="Workbench.TFrame")
        workspace = ttk.Frame(self, style="Workbench.TFrame")
        workspace.pack(fill="both", expand=True, padx=5, pady=5)

        inspector = ttk.Frame(
            workspace, style="Inspector.TFrame", width=INSPECTOR_WIDTH
        )
        inspector.pack(side="left", fill="y", expand=False)
        inspector.pack_propagate(False)
        inspector.grid_propagate(False)
        self.inspector = inspector
        self.inspector_resize_handle = InspectorResizeHandle(workspace, inspector)
        self.inspector_resize_handle.pack(side="left", fill="y", padx=(0, 2))
        right = PlotResultsPanel(
            workspace, default_result_source="Two-phase Invariant"
        )
        right.pack(side="left", fill="both", expand=True)
        self.plot_panel = right

        inspector_tabs = ttk.Notebook(
            inspector, style="Inspector.TNotebook", takefocus=False
        )
        self.inspector_tabs = inspector_tabs
        data_page = ttk.Frame(inspector_tabs, style="Page.TFrame", padding=6)
        metadata_page = ttk.Frame(inspector_tabs, style="Page.TFrame")
        analysis_page = ttk.Frame(inspector_tabs, style="Page.TFrame")
        inspector_tabs.add(data_page, text="Data")
        inspector_tabs.add(metadata_page, text="Properties")
        inspector_tabs.add(analysis_page, text="Analysis")

        self.collection = ProfileCollectionFrame(
            data_page,
            three_phase=False,
            on_display_change=self.plot_panel.show_profiles,
            metadata_parent=metadata_page,
        )
        self.collection.pack(fill="both", expand=True)
        action = ttk.Frame(analysis_page, style="CommandBar.TFrame", padding=(6, 6))
        self.analysis_action_bar = action
        action.pack(side="bottom", fill="x")
        ttk.Button(
            action,
            text="Analyse",
            command=self.analyze_selected,
            style="Primary.TButton",
        ).pack(side="left")
        ttk.Button(action, text="Export results", command=self.export_reports).pack(
            side="right"
        )
        #ttk.Separator(analysis_page, orient="horizontal").pack(side="bottom", fill="x")
        self.settings = AnalysisSettingsFrame(analysis_page)
        self.settings.pack(fill="both", expand=True)
        inspector_tabs.pack(fill="both", expand=True)


    def analyze_selected(self) -> None:
        profiles = self.collection.selected_profiles()
        if not profiles:
            messagebox.showinfo(
                "No profiles", "Select one or more sample rows to analyse.", parent=self
            )
            return
        self._analyze_profiles(profiles)
        # Analysis and visual inspection are one batch operation: every selected
        # sample is checked for display and all successful fits are overlaid.
        self.collection.display_profiles(profiles)

    def analyze_all(self) -> None:
        self._analyze_profiles(self.collection.profiles)
        self.collection.display_all()

    def _analyze_profiles(self, profiles: list[SANSProfile]) -> None:
        if not profiles:
            messagebox.showinfo(
                "No profiles", "Load at least one profile.", parent=self
            )
            return
        try:
            settings = self.settings.get_settings()
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Settings error", str(exc), parent=self)
            return
        failures = []
        for profile in profiles:
            try:
                analyze_two_phase(profile, settings)
            except Exception as exc:  # noqa: BLE001
                profile.analysis = None
                failures.append(f"{profile.name}: {exc}")
        if failures:
            messagebox.showwarning(
                "Some analyses failed", "\n\n".join(failures), parent=self
            )

    def export_reports(self) -> None:
        analyzed = [
            profile
            for profile in self.collection.profiles
            if profile.analysis is not None
        ]
        if not analyzed:
            messagebox.showinfo(
                "Nothing to export", "Analyse profiles first.", parent=self
            )
            return
        initial_dir = next(
            (profile.source_path.parent for profile in analyzed if profile.source_path),
            Path.cwd(),
        )
        destination = filedialog.askdirectory(
            parent=self,
            title="Choose folder for two-phase results",
            initialdir=str(initial_dir),
        )
        if not destination:
            return
        created: list[Path] = []
        try:
            output = Path(destination)
            for profile in analyzed:
                created.extend(write_profile_reports(profile, output))
                created.extend(
                    _write_complete_gui_export(profile, output, model=False)
                )
            created.append(
                write_batch_summary(analyzed, output, "two_phase_batch_summary.csv")
            )
            messagebox.showinfo(
                "Reports exported",
                f"Created {len(created)} files.\nBatch summary: {created[-1]}",
                parent=self,
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Export failed", str(exc), parent=self)


class ThreePhaseTab(ttk.Frame):
    def __init__(self, master: tk.Misc):
        super().__init__(master, style="Workbench.TFrame")
        workspace = ttk.Frame(self, style="Workbench.TFrame")
        workspace.pack(fill="both", expand=True, padx=5, pady=5)

        inspector = ttk.Frame(
            workspace, style="Inspector.TFrame", width=INSPECTOR_WIDTH
        )
        inspector.pack(side="left", fill="y", expand=False)
        inspector.pack_propagate(False)
        inspector.grid_propagate(False)
        self.inspector = inspector
        self.inspector_resize_handle = InspectorResizeHandle(workspace, inspector)
        self.inspector_resize_handle.pack(side="left", fill="y", padx=(0, 2))
        right = PlotResultsPanel(
            workspace, default_result_source="Three-phase Invariant"
        )
        right.pack(side="left", fill="both", expand=True)
        self.plot_panel = right

        inspector_tabs = ttk.Notebook(
            inspector, style="Inspector.TNotebook", takefocus=False
        )
        self.inspector_tabs = inspector_tabs
        reference_page = ttk.Frame(inspector_tabs, style="Page.TFrame", padding=6)
        data_page = ttk.Frame(inspector_tabs, style="Page.TFrame", padding=6)
        metadata_page = ttk.Frame(inspector_tabs, style="Page.TFrame")
        analysis_page = ttk.Frame(inspector_tabs, style="Page.TFrame")
        inspector_tabs.add(reference_page, text="Reference")
        inspector_tabs.add(data_page, text="Data")
        inspector_tabs.add(metadata_page, text="Properties")
        inspector_tabs.add(analysis_page, text="Analysis")

        self.reference_frame = ReferenceFrame(reference_page, self._refresh_display)
        self.reference_frame.pack(fill="x")
        self.collection = ProfileCollectionFrame(
            data_page,
            three_phase=True,
            on_display_change=lambda _profiles: self._refresh_display(),
            metadata_parent=metadata_page,
        )
        self.collection.pack(fill="both", expand=True)
        action = ttk.Frame(analysis_page, style="CommandBar.TFrame", padding=(6, 6))
        self.analysis_action_bar = action
        action.pack(side="bottom", fill="x")
        ttk.Button(
            action,
            text="Analyse",
            command=self.analyze_selected,
            style="Primary.TButton",
        ).pack(side="left")
        ttk.Button(action, text="Export results", command=self.export_reports).pack(
            side="right"
        )
        #ttk.Separator(analysis_page, orient="horizontal").pack(side="bottom", fill="x")
        self.settings = AnalysisSettingsFrame(analysis_page)
        self.settings.pack(fill="both", expand=True)
        inspector_tabs.pack(fill="both", expand=True)


    def _refresh_display(self) -> None:
        profiles = (
            self.reference_frame.displayed_profiles()
            + self.collection.displayed_profiles()
        )
        self.plot_panel.show_profiles(profiles)

    def _analyze_reference(
        self, settings: AnalysisSettings
    ) -> tuple[float, float, float]:
        reference = self.reference_frame.reference
        if reference is None:
            raise ValueError("Load a two-phase reference profile first.")
        analyze_two_phase(reference, settings)
        if reference.analysis is None:
            raise ValueError("Reference analysis did not produce results.")
        phi1 = float(reference.analysis.results["phase1_volume_fraction"])
        phi_pore = float(reference.analysis.results["phase2_volume_fraction"])
        phi_pore_uncertainty = float(
            reference.analysis.results.get(
                "phase2_volume_fraction_uncertainty", float("nan")
            )
        )
        return phi1, phi_pore, phi_pore_uncertainty

    def analyze_selected(self) -> None:
        profiles = self.collection.selected_profiles()
        if not profiles:
            messagebox.showinfo(
                "No profiles",
                "Select one or more three-phase sample rows to analyse.",
                parent=self,
            )
            return
        try:
            settings = self.settings.get_settings()
            phi1, phi_pore, phi_pore_uncertainty = self._analyze_reference(settings)
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Reference analysis failed", str(exc), parent=self)
            return

        failures: list[str] = []
        for profile in profiles:
            try:
                analyze_three_phase_profile(
                    profile, settings, phi1, phi_pore, phi_pore_uncertainty
                )
            except Exception as exc:  # noqa: BLE001
                profile.analysis = None
                failures.append(f"{profile.name}: {exc}")
        # Selected three-phase profiles are automatically checked for display,
        # so the analysed curves and all successful fit regions appear together.
        self.collection.display_profiles(profiles)
        if failures:
            messagebox.showwarning(
                "Some analyses failed", "\n\n".join(failures), parent=self
            )

    def analyze_all(self) -> None:
        if not self.collection.profiles:
            messagebox.showinfo(
                "No profiles", "Load at least one three-phase profile.", parent=self
            )
            return
        try:
            settings = self.settings.get_settings()
            phi1, phi_pore, phi_pore_uncertainty = self._analyze_reference(settings)
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Reference analysis failed", str(exc), parent=self)
            return
        failures = []
        for profile in self.collection.profiles:
            try:
                analyze_three_phase_profile(
                    profile, settings, phi1, phi_pore, phi_pore_uncertainty
                )
            except Exception as exc:  # noqa: BLE001
                profile.analysis = None
                failures.append(f"{profile.name}: {exc}")
        self.collection.display_all()
        if failures:
            messagebox.showwarning(
                "Some analyses failed", "\n\n".join(failures), parent=self
            )

    def export_reports(self) -> None:
        reference = self.reference_frame.reference
        profiles = [
            profile
            for profile in self.collection.profiles
            if profile.analysis is not None
        ]
        if reference is None or reference.analysis is None or not profiles:
            messagebox.showinfo(
                "Nothing to export",
                "Analyse the reference and at least one three-phase profile first.",
                parent=self,
            )
            return
        all_profiles = [reference, *profiles]
        initial_dir = next(
            (
                profile.source_path.parent
                for profile in all_profiles
                if profile.source_path
            ),
            Path.cwd(),
        )
        destination = filedialog.askdirectory(
            parent=self,
            title="Choose folder for three-phase results",
            initialdir=str(initial_dir),
        )
        if not destination:
            return
        created: list[Path] = []
        try:
            output = Path(destination)
            for profile in all_profiles:
                created.extend(write_profile_reports(profile, output))
                created.extend(
                    _write_complete_gui_export(profile, output, model=False)
                )
            created.append(
                write_batch_summary(
                    all_profiles, output, "three_phase_batch_summary.csv"
                )
            )
            messagebox.showinfo(
                "Reports exported",
                f"Created {len(created)} files.\nBatch summary: {created[-1]}",
                parent=self,
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Export failed", str(exc), parent=self)


class TwoPhaseModelsTab(ttk.Frame):
    """Data → Properties → Analysis workflow for quantitative scattering models."""

    def __init__(self, master: tk.Misc):
        super().__init__(master, style="Workbench.TFrame")
        workspace = ttk.Frame(self, style="Workbench.TFrame")
        workspace.pack(fill="both", expand=True, padx=5, pady=5)

        inspector = ttk.Frame(
            workspace, style="Inspector.TFrame", width=INSPECTOR_WIDTH
        )
        inspector.pack(side="left", fill="y", expand=False)
        inspector.pack_propagate(False)
        inspector.grid_propagate(False)
        self.inspector = inspector
        self.inspector_resize_handle = InspectorResizeHandle(workspace, inspector)
        self.inspector_resize_handle.pack(side="left", fill="y", padx=(0, 2))
        right = PlotResultsPanel(
            workspace,
            default_result_source="Scattering Models",
            analysis_mode="two_phase_models",
        )
        right.pack(side="left", fill="both", expand=True)
        self.plot_panel = right

        inspector_tabs = ttk.Notebook(
            inspector, style="Inspector.TNotebook", takefocus=False
        )
        self.inspector_tabs = inspector_tabs
        data_page = ttk.Frame(inspector_tabs, style="Page.TFrame", padding=6)
        metadata_page = ttk.Frame(inspector_tabs, style="Page.TFrame")
        analysis_page = ttk.Frame(inspector_tabs, style="Page.TFrame")
        inspector_tabs.add(data_page, text="Data")
        inspector_tabs.add(metadata_page, text="Properties")
        inspector_tabs.add(analysis_page, text="Analysis")

        self.collection = ProfileCollectionFrame(
            data_page,
            three_phase=False,
            on_display_change=self.plot_panel.show_profiles,
            metadata_parent=metadata_page,
            include_densities=True,
            sample_title="Scattering model samples",
        )
        self.collection.pack(fill="both", expand=True)

        action = ttk.Frame(analysis_page, style="CommandBar.TFrame", padding=(6, 6))
        self.analysis_action_bar = action
        action.pack(side="bottom", fill="x")
        ttk.Button(
            action,
            text="Analyse",
            command=self.analyze_selected,
            style="Primary.TButton",
        ).pack(side="left")
        ttk.Button(action, text="Export results", command=self.export_reports).pack(
            side="right"
        )
        #ttk.Separator(analysis_page, orient="horizontal").pack(side="bottom", fill="x")
        self.settings = PDSPAnalysisSettingsFrame(
            analysis_page, self.apply_preprocessing
        )
        self.settings.pack(fill="both", expand=True)
        inspector_tabs.pack(fill="both", expand=True)

    def apply_preprocessing(self) -> None:
        profiles = self.collection.selected_profiles()
        if not profiles:
            messagebox.showinfo(
                "No profiles",
                "Select one or more model-sample rows before applying pre-processing.",
                parent=self,
            )
            return
        try:
            preprocessing, _model, _fit = self.settings.get_settings()
            for profile in profiles:
                prepare_pdsp_data(profile, preprocessing)
            self.plot_panel.show_model_preprocessed(profiles, preprocessing)
            self.settings.model_combo.focus_set()
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Pre-processing failed", str(exc), parent=self)

    def analyze_selected(self) -> None:
        profiles = self.collection.selected_profiles()
        if not profiles:
            messagebox.showinfo(
                "No profiles",
                "Select one or more scattering models rows to analyse.",
                parent=self,
            )
            return
        self._analyze_profiles(profiles)
        self.collection.display_profiles(profiles)

    def analyze_all(self) -> None:
        if not self.collection.profiles:
            messagebox.showinfo(
                "No profiles", "Load at least one scattering models profile.", parent=self
            )
            return
        self._analyze_profiles(self.collection.profiles)
        self.collection.display_all()

    def _analyze_profiles(self, profiles: list[SANSProfile]) -> None:
        failures: list[str] = []
        try:
            if self.settings.family_name.get() == REALSPACE_MEDIA:
                preprocessing, model_id, real_settings = (
                    self.settings.get_realspace_settings()
                )
                fit_realspace_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    real_settings,
                )
            elif self.settings.family_name.get() == COMPOSITE_MEDIA:
                preprocessing, kinds, template_name, background, fit_settings = (
                    self.settings.get_composite_settings()
                )
                fit_composite_profiles(
                    profiles,
                    preprocessing,
                    self.settings.model_name.get(),
                    kinds,
                    template_name,
                    background,
                    fit_settings,
                )
            elif self.settings.family_name.get() in PT_FAMILIES:
                preprocessing, model_id, initial, fit_settings = (
                    self.settings.get_pt_settings()
                )
                fit_pt_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    initial,
                    fit_settings,
                    co2_density_g_cm3=self.settings.get_pt_co2_density(),
                )
            elif self.settings.family_name.get() == CONTRAST_MEDIA:
                preprocessing, model_id, initial, fit_settings = (
                    self.settings.get_contrast_settings()
                )
                fit_contrast_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    initial,
                    fit_settings,
                )
            elif self.settings.family_name.get() == INTERACTIONS:
                preprocessing, model_id, initial, fit_settings = (
                    self.settings.get_interaction_settings()
                )
                fit_interaction_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    initial,
                    fit_settings,
                )
            elif self.settings.family_name.get() == LAYERED_CLAY:
                preprocessing, model_id, initial, fit_settings = (
                    self.settings.get_layered_settings()
                )
                if self.settings.layered_global_series.get() and model_id != LAMELLA_ID:
                    fit_swelling_series(
                        profiles,
                        preprocessing,
                        self.settings.model_name.get(),
                        initial,
                        fit_settings,
                    )
                else:
                    fit_layered_profiles(
                        profiles,
                        preprocessing,
                        model_id,
                        self.settings.model_name.get(),
                        initial,
                        fit_settings,
                    )
            elif self.settings.family_name.get() == CORE_SHELL_LAYERS:
                preprocessing, model_id, mode, initial, fit_settings = (
                    self.settings.get_core_shell_settings()
                )
                fit_core_shell_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    mode,
                    initial,
                    fit_settings,
                )
            elif self.settings.family_name.get() == HIERARCHICAL_BICONTINUOUS:
                preprocessing, model_id, initial, fit_settings = (
                    self.settings.get_hierarchical_settings()
                )
                fit_hierarchical_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    initial,
                    fit_settings,
                )
            elif self.settings.family_name.get() == FRACTAL_INTERFACES:
                record = resolve_model(
                    self.settings.family_name.get(), self.settings.model_name.get()
                )
                if record.engine == "aggregate_fractal":
                    preprocessing, model_id, initial, fit_settings = (
                        self.settings.get_aggregate_fractal_settings()
                    )
                    fit_aggregate_fractal_profiles(
                        profiles,
                        preprocessing,
                        model_id,
                        self.settings.model_name.get(),
                        initial,
                        fit_settings,
                    )
                else:
                    preprocessing, model_id, initial, fit_settings = (
                        self.settings.get_interface_settings()
                    )
                    fit_interface_profiles(
                        profiles,
                        preprocessing,
                        model_id,
                        self.settings.model_name.get(),
                        initial,
                        fit_settings,
                    )
            elif self.settings.family_name.get() == RANDOM_MEDIA:
                preprocessing, model_id, normalization, initial, fit_settings = (
                    self.settings.get_random_settings()
                )
                fit_random_profiles(
                    profiles,
                    preprocessing,
                    model_id,
                    self.settings.model_name.get(),
                    normalization,
                    initial,
                    fit_settings,
                )
            else:
                preprocessing, model_settings, fit_settings = (
                    self.settings.get_settings()
                )
                fit_pdsp_profiles(profiles, preprocessing, model_settings, fit_settings)
            self.plot_panel.clear_model_preprocessed(profiles)
        except Exception as exc:  # noqa: BLE001
            for profile in profiles:
                profile.model_analysis = None
            failures.append(f"Model fit: {exc}")
        if failures:
            messagebox.showwarning(
                "Some model fits failed", "\n\n".join(failures), parent=self
            )

    def export_reports(self) -> None:
        analysed = [
            profile
            for profile in self.collection.profiles
            if profile.model_analysis is not None
        ]
        if not analysed:
            messagebox.showinfo(
                "Nothing to export", "Fit one or more profiles first.", parent=self
            )
            return
        initial_dir = next(
            (profile.source_path.parent for profile in analysed if profile.source_path),
            Path.cwd(),
        )
        destination = filedialog.askdirectory(
            parent=self,
            title="Choose folder for scattering models results",
            initialdir=str(initial_dir),
        )
        if not destination:
            return
        try:
            output = Path(destination)
            created: list[Path] = []
            finite_profiles: list[SANSProfile] = []
            random_profiles: list[SANSProfile] = []
            for profile in analysed:
                family = str(profile.model_analysis.settings.get("family", ""))
                if family == REALSPACE_MEDIA:
                    created.extend(write_realspace_reports(profile, output))
                elif family == COMPOSITE_MEDIA:
                    created.extend(write_composite_reports(profile, output))
                elif family in PT_FAMILIES:
                    created.extend(write_pt_reports(profile, output))
                elif family == CONTRAST_MEDIA:
                    created.extend(write_contrast_reports(profile, output))
                elif family == INTERACTIONS:
                    created.extend(write_interaction_reports(profile, output))
                elif family == LAYERED_CLAY:
                    created.extend(write_layered_reports(profile, output))
                elif family == CORE_SHELL_LAYERS:
                    created.extend(write_core_shell_reports(profile, output))
                elif family == HIERARCHICAL_BICONTINUOUS:
                    created.extend(write_hierarchical_reports(profile, output))
                elif family == FRACTAL_INTERFACES:
                    if profile.model_analysis.settings.get("model_id") in (
                        MASS_FRACTAL_ID,
                        COMBINED_FRACTAL_ID,
                    ):
                        created.extend(write_aggregate_fractal_reports(profile, output))
                    else:
                        created.extend(write_interface_reports(profile, output))
                elif family == RANDOM_MEDIA:
                    created.extend(write_random_profile_reports(profile, output))
                    random_profiles.append(profile)
                else:
                    created.extend(write_pdsp_profile_reports(profile, output))
                    try:
                        created.extend(write_classic_matsas_report(profile, output))
                    except Exception:  # noqa: BLE001 - classic outputs are supplementary
                        pass
                    finite_profiles.append(profile)
                created.extend(
                    _write_complete_gui_export(profile, output, model=True)
                )
            if finite_profiles:
                created.append(
                    write_pdsp_batch_summary(
                        finite_profiles, output, "finite_geometry_batch_summary.csv"
                    )
                )
            if random_profiles:
                created.append(write_random_batch_summary(random_profiles, output))
            messagebox.showinfo(
                "Model reports exported", f"Created {len(created)} files.", parent=self
            )
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Export failed", str(exc), parent=self)


class FormattedHelpWindow(tk.Toplevel):
    """Office-style documentation viewer with formatting, equations, TOC and search."""

    def __init__(self, master: tk.Misc, title: str, markdown_text: str):
        super().__init__(master)
        self.title(f"{APP_NAME} · {title}")
        self.geometry("1040x760")
        self.minsize(720, 500)
        self.transient(master)
        self.configure(background=PALETTE["workbench"])
        self._images: list[tk.PhotoImage] = []
        self._toolbar_images: list[tk.PhotoImage] = []
        self._table_cells: list[tuple[tk.Label, bool]] = []
        self._tables: list[
            tuple[tk.Frame, list[list[tk.Label]], list[tuple[int, int]]]
        ] = []
        self._link_count = 0
        self._heading_marks: dict[str, str] = {}
        self._toc_parent_for_level: dict[int, str] = {}
        self._font_scale = 1.0
        self.zoom_var = tk.StringVar(master=self, value="100%")
        self._search_index = "1.0"

        ribbon = ttk.Frame(self, style="Page.TFrame", padding=(10, 7))
        ribbon.pack(fill="x")
        ttk.Label(ribbon, text=title, font=("Segoe UI Semibold", 11)).pack(side="left")
        self._help_icon_button(
            ribbon,
            "results_decrease.png",
            lambda: self._change_font(-0.1),
            "Reduce text",
        ).pack(side="left", padx=(14, 1))
        self.zoom_entry = ttk.Entry(
            ribbon, textvariable=self.zoom_var, width=7, justify="center"
        )
        self.zoom_entry.pack(side="left", padx=(3, 3))
        self.zoom_entry.bind("<Return>", self._apply_zoom)
        self._help_icon_button(
            ribbon,
            "results_increase.png",
            lambda: self._change_font(0.1),
            "Increase text",
        ).pack(side="left", padx=(1, 12))
        ttk.Label(ribbon, text="Find", style="Muted.TLabel").pack(side="left")
        self.search_var = tk.StringVar()
        search = ttk.Entry(ribbon, textvariable=self.search_var, width=28)
        search.pack(side="left", padx=(5, 3))
        search.bind("<Return>", lambda _event: self._find_next())
        ttk.Button(
            ribbon, text="Next", command=self._find_next, style="Small.TButton"
        ).pack(side="left")
        ttk.Button(ribbon, text="Close", command=self.destroy).pack(side="right")

        body = ttk.Panedwindow(self, orient="horizontal", style="Studio.TPanedwindow")
        body.pack(fill="both", expand=True, padx=6, pady=(0, 6))
        navigation = ttk.Frame(body, style="Panel.TFrame", padding=6)
        document = tk.Frame(body, background="#DCE1E5", borderwidth=0)
        body.add(navigation, weight=1)
        body.add(document, weight=4)

        ttk.Label(navigation, text="Document map", font=("Segoe UI Semibold", 8)).pack(
            anchor="w", pady=(1, 5)
        )
        self.toc = ttk.Treeview(
            navigation, columns=("heading",), show="tree", selectmode="browse"
        )
        toc_scroll = ttk.Scrollbar(
            navigation, orient="vertical", command=self.toc.yview
        )
        self.toc.configure(yscrollcommand=toc_scroll.set)
        self.toc.pack(side="left", fill="both", expand=True)
        toc_scroll.pack(side="right", fill="y")
        self.toc.bind("<<TreeviewSelect>>", self._toc_selected)

        page_host = tk.Frame(document, background="#DCE1E5", borderwidth=0)
        page_host.pack(fill="both", expand=True)
        self.viewer = tk.Text(
            page_host,
            wrap="word",
            relief="solid",
            borderwidth=1,
            highlightthickness=0,
            background="#FFFFFF",
            foreground=PALETTE["text"],
            selectbackground=PALETTE["selection"],
            padx=56,
            pady=38,
            spacing1=1,
            spacing2=1,
            spacing3=6,
            cursor="arrow",
            width=96,
        )
        y_scroll = ttk.Scrollbar(page_host, orient="vertical", command=self.viewer.yview)
        self.viewer.configure(yscrollcommand=y_scroll.set)
        self.viewer.pack(side="left", fill="both", expand=True, padx=(24, 10), pady=18)
        y_scroll.pack(side="right", fill="y", pady=18, padx=(0, 8))
        self._configure_document_tags()
        self.update_idletasks()
        self._render_markdown(markdown_text)
        self.viewer.configure(state="disabled")
        self.viewer.bind("<Configure>", self._relayout_tables, add="+")

    def _help_icon_button(
        self, master: tk.Misc, filename: str, command: Callable[[], None], tooltip: str
    ) -> tk.Button:
        try:
            image = tk.PhotoImage(
                master=self, file=str(resource_path(f"assets/{filename}"))
            )
            self._toolbar_images.append(image)
            button = tk.Button(
                master,
                image=image,
                command=command,
                relief="flat",
                borderwidth=0,
                highlightthickness=0,
                background=PALETTE["panel"],
                activebackground=PALETTE["selection"],
                cursor="hand2",
                takefocus=False,
                padx=3,
                pady=2,
            )
        except tk.TclError:
            button = tk.Button(master, text=tooltip, command=command, takefocus=False)
        ToolTip(button, tooltip)
        return button

    def _configure_document_tags(self) -> None:
        scale = self._font_scale
        body_size = max(9, round(10 * scale))
        self.viewer.tag_configure(
            "body",
            font=("Segoe UI", body_size),
            lmargin1=8,
            lmargin2=8,
            rmargin=8,
            spacing3=max(4, round(6 * scale)),
        )
        heading_specs = {
            1: (20, "#173A57", 14, 10),
            2: (16, "#234E70", 14, 8),
            3: (13, "#315F89", 11, 6),
            4: (11, "#3E5F77", 9, 5),
            5: (10, "#4C6578", 7, 4),
            6: (9, "#5A6D7C", 6, 3),
        }
        for level, (size, colour, before, after) in heading_specs.items():
            self.viewer.tag_configure(
                f"h{level}",
                font=("Segoe UI Semibold", max(9, round(size * scale))),
                foreground=colour,
                spacing1=max(4, round(before * scale)),
                spacing3=max(3, round(after * scale)),
                lmargin1=4 + (level - 1) * 2,
                lmargin2=4 + (level - 1) * 2,
            )
        self.viewer.tag_configure(
            "bold", font=("Segoe UI Semibold", body_size)
        )
        self.viewer.tag_configure(
            "italic", font=("Segoe UI", body_size, "italic")
        )
        self.viewer.tag_configure(
            "code",
            font=("Consolas", max(8, round(9 * scale))),
            background="#F1F4F6",
            foreground="#30485B",
        )
        self.viewer.tag_configure(
            "codeblock",
            font=("Consolas", max(8, round(9 * scale))),
            background="#F4F6F8",
            foreground="#30485B",
            lmargin1=24,
            lmargin2=24,
            rmargin=24,
            spacing1=7,
            spacing3=9,
        )
        self.viewer.tag_configure(
            "bullet",
            font=("Segoe UI", body_size),
            lmargin1=24,
            lmargin2=42,
            rmargin=8,
            spacing3=2,
        )
        self.viewer.tag_configure(
            "number",
            font=("Segoe UI", body_size),
            lmargin1=24,
            lmargin2=46,
            rmargin=8,
            spacing3=2,
        )
        self.viewer.tag_configure(
            "note",
            font=("Segoe UI", body_size),
            background="#F3F8FC",
            foreground="#2E4B60",
            lmargin1=22,
            lmargin2=22,
            rmargin=22,
            spacing1=5,
            spacing3=5,
        )
        self.viewer.tag_configure(
            "rule", background="#D7DEE4", spacing1=7, spacing3=7
        )
        self.viewer.tag_configure(
            "bullet2",
            font=("Segoe UI", body_size),
            lmargin1=44,
            lmargin2=60,
            rmargin=8,
            spacing3=2,
        )
        self.viewer.tag_configure("table_text", elide=True)
        self.viewer.tag_configure(
            "equation", justify="center", spacing1=6, spacing3=10
        )
        self.viewer.tag_configure("link", foreground="#1F5F9E", underline=True)
        self.viewer.tag_configure("search", background="#FFF0A6")
        for label, header in getattr(self, "_table_cells", []):
            label.configure(
                font=("Segoe UI Semibold" if header else "Segoe UI", max(8, round(9 * scale)))
            )

    def _set_zoom(self, percent: float) -> None:
        percent = min(200.0, max(50.0, percent))
        self._font_scale = percent / 100.0
        self.zoom_var.set(f"{round(percent):d}%")
        self._configure_document_tags()

    def _change_font(self, delta: float) -> None:
        self._set_zoom(self._font_scale * 100.0 + delta * 100.0)

    def _apply_zoom(self, _event=None) -> str:
        try:
            value = float(self.zoom_var.get().strip().replace("%", ""))
        except ValueError:
            value = self._font_scale * 100.0
        self._set_zoom(value)
        return "break"

    def _reset_font(self) -> None:
        self._set_zoom(100.0)

    def _insert_inline(self, text: str, base_tag: str = "body") -> None:
        """Render lightweight Markdown plus inline math without exposing markup."""
        pattern = re.compile(
            r"(\\\(.+?\\\)|(?<!\\)\$(?!\$).+?(?<!\\)\$|\*\*.+?\*\*|`.+?`"
            r"|\[[^\]\n]+\]\([^)\s]+\)|\*[^*\n]+?\*)"
        )
        position = 0
        for match in pattern.finditer(text):
            if match.start() > position:
                self.viewer.insert("end", text[position : match.start()], (base_tag,))
            token = match.group(0)
            if token.startswith("[") and "](" in token:
                label, target = token[1:-1].split("](", 1)
                self._insert_link(label, target, base_tag)
            elif token.startswith("**"):
                self.viewer.insert("end", token[2:-2], (base_tag, "bold"))
            elif token.startswith("`"):
                self.viewer.insert("end", token[1:-1], (base_tag, "code"))
            elif token.startswith(r"\("):
                expression = token[2:-2]
                image = self._equation_image(expression, inline=True)
                if image is not None:
                    position = self.viewer.index("end-1c")
                    self.viewer.image_create("end", image=image, align="center")
                    # Tag the image so it takes the paragraph's margins.
                    self.viewer.tag_add(base_tag, position)
                else:
                    self.viewer.insert("end", expression, (base_tag, "italic"))
            elif token.startswith("$"):
                expression = token[1:-1]
                image = self._equation_image(expression, inline=True)
                if image is not None:
                    position = self.viewer.index("end-1c")
                    self.viewer.image_create("end", image=image, align="center")
                    # Tag the image so it takes the paragraph's margins.
                    self.viewer.tag_add(base_tag, position)
                else:
                    self.viewer.insert("end", expression, (base_tag, "italic"))
            else:
                self.viewer.insert("end", token[1:-1], (base_tag, "italic"))
            position = match.end()
        if position < len(text):
            self.viewer.insert("end", text[position:], (base_tag,))

    def _insert_link(self, label: str, target: str, base_tag: str) -> None:
        self._link_count += 1
        tag = f"link_{self._link_count}"
        self.viewer.insert("end", label, (base_tag, "link", tag))
        if target.startswith(("http://", "https://")):
            self.viewer.tag_bind(tag, "<Button-1>", lambda _e: webbrowser.open(target))
            self.viewer.tag_bind(
                tag, "<Enter>", lambda _e: self.viewer.configure(cursor="hand2")
            )
            self.viewer.tag_bind(
                tag, "<Leave>", lambda _e: self.viewer.configure(cursor="arrow")
            )

    @staticmethod
    def _table_cells_from_row(line: str) -> list[str]:
        row = line.strip().removeprefix("|").removesuffix("|")
        return [cell.strip() for cell in re.split(r"(?<!\\)\|", row)]

    def _insert_table(self, rows: list[list[str]], alignments: list[str]) -> None:
        """Render a Markdown pipe table as a bordered grid embedded in the page.

        The cell text is also inserted as hidden (elided) text so Find still reaches
        table content and scrolls to the table."""

        columns = max(len(row) for row in rows)
        frame = tk.Frame(self.viewer, background="#C9D2DA", borderwidth=0)
        scale = self._font_scale
        # Per column: the widest single word (a hard minimum, so names and formulas
        # are not split mid-word) and the widest body cell (the preferred width).
        def cell(row: list[str], column: int) -> str:
            return re.sub(r"[`*]", "", row[column]) if column < len(row) else ""

        measure = tkfont.Font(
            root=self.viewer, font=("Segoe UI Semibold", max(8, round(9 * scale)))
        ).measure
        weights = []
        for c in range(columns):
            word = max(
                (measure(w) for row in rows for w in cell(row, c).split()), default=20
            )
            body = max((measure(cell(row, c)) for row in rows[1:]), default=20)
            weights.append((word + 4, max(word + 4, min(body + 4, 420))))
        cells: list[list[tk.Label]] = [[] for _ in range(columns)]
        for r, row in enumerate(rows):
            header = r == 0
            for c in range(columns):
                raw = row[c] if c < len(row) else ""
                text = re.sub(r"\*\*(.+?)\*\*|`(.+?)`", lambda m: m.group(1) or m.group(2), raw)
                text = re.sub(r"\[([^\]]+)\]\([^)]+\)", r"\1", text).replace("\\|", "|")
                anchor = {"right": "e", "center": "center"}.get(
                    alignments[c] if c < len(alignments) else "", "w"
                )
                label = tk.Label(
                    frame,
                    text=text,
                    anchor=anchor,
                    justify={"e": "right", "center": "center"}.get(anchor, "left"),
                    background="#E8EEF3" if header else ("#FFFFFF" if r % 2 else "#F7F9FB"),
                    foreground=PALETTE["text"],
                    font=("Segoe UI Semibold" if header else "Segoe UI", max(8, round(9 * scale))),
                    padx=7,
                    pady=3,
                )
                label.grid(row=r, column=c, sticky="nsew", padx=(0 if c else 1, 1), pady=(0 if r else 1, 1))
                self._table_cells.append((label, header))
                cells[c].append(label)
        for c in range(columns):
            frame.grid_columnconfigure(c, weight=1)
        self._tables.append((frame, cells, weights))
        self._layout_table(frame, cells, weights)
        for child in (frame, *frame.winfo_children()):
            for sequence in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                child.bind(sequence, self._forward_table_scroll)
        self.viewer.insert("end", "\n", ("body",))
        self.viewer.window_create("end", window=frame, padx=8, pady=4)
        plain = "\n".join(" | ".join(row) for row in rows)
        self.viewer.insert("end", plain, ("table_text",))
        self.viewer.insert("end", "\n\n", ("body",))

    def _table_width(self) -> int:
        # Usable line width: widget width minus the page padding (2 x 56 px), the
        # border and the embedded window's own padding (2 x 8 px).
        width = self.viewer.winfo_width()
        return max(width - 2 * 56 - 2 - 16 - 4, 360) if width > 1 else 640

    def _layout_table(
        self,
        frame: tk.Frame,
        cells: list[list[tk.Label]],
        weights: list[tuple[int, int]],
    ) -> None:
        # Each cell adds 2 x 7 px label padding and 2 px of grid lines.
        available = self._table_width() - 16 * len(cells)
        # A single very long token (a long formula) may wrap rather than force the
        # table wider than the page.
        # When the words do not all fit, cap only the widest minima (water-filling), so
        # short words stay whole and only the longest tokens wrap.
        minimum = [float(low) for low, _high in weights]
        if sum(minimum) > available:
            cap = max(minimum)
            while cap > 40 and sum(min(value, cap) for value in minimum) > available:
                cap -= 4
            minimum = [min(value, cap) for value in minimum]
        preferred = [max(high, low) for (_l, high), low in zip(weights, minimum, strict=True)]
        if sum(preferred) <= available:
            widths = preferred
        else:
            spare = max(available - sum(minimum), 0)
            extra = [high - low for low, high in zip(minimum, preferred, strict=True)]
            total_extra = max(sum(extra), 1)
            widths = [
                low + spare * more / total_extra
                for low, more in zip(minimum, extra, strict=True)
            ]
        for column, labels in enumerate(cells):
            for label in labels:
                label.configure(wraplength=max(40, int(widths[column])))

    def _relayout_tables(self, _event=None) -> None:
        for frame, cells, weights in self._tables:
            self._layout_table(frame, cells, weights)

    def _forward_table_scroll(self, event) -> str:
        if getattr(event, "num", None) == 4:
            self.viewer.yview_scroll(-3, "units")
        elif getattr(event, "num", None) == 5:
            self.viewer.yview_scroll(3, "units")
        else:
            self.viewer.yview_scroll(int(-event.delta / 120) * 3, "units")
        return "break"

    def _equation_image(
        self, expression: str, *, inline: bool = False
    ) -> tk.PhotoImage | None:
        """Render TeX math with Matplotlib mathtext, cropped tightly to the formula.

        The text is placed on the figure itself (no axes), so the tight bounding box is
        the formula's own extent. Display equations wider than the page are re-rendered
        at a lower resolution so they always fit."""

        try:
            expression = expression.strip()
            if not expression:
                return None
            # Render at the screen's own resolution so inline formulas match the body
            # text size (and follow the zoom level); display formulas are a little larger.
            try:
                screen_dpi = float(self.viewer.winfo_fpixels("1i"))
            except (tk.TclError, ValueError):
                screen_dpi = 96.0
            fontsize = (10.0 if inline else 12.0) * self._font_scale
            pad = 0.015 if inline else 0.06
            dpi = screen_dpi * (1.0 if inline else 1.15)
            available = max(self.viewer.winfo_width() - 2 * 56 - 40, 0) or 600
            encoded = ""
            for _attempt in range(3):
                figure = Figure(figsize=(1.0, 0.4), dpi=dpi, facecolor="#FFFFFF")
                figure.text(
                    0.0,
                    0.0,
                    f"${expression}$",
                    ha="left",
                    va="baseline",
                    fontsize=fontsize,
                    color=PALETTE["text"],
                )
                buffer = BytesIO()
                figure.savefig(
                    buffer,
                    format="png",
                    bbox_inches="tight",
                    pad_inches=pad,
                    facecolor="#FFFFFF",
                )
                data = buffer.getvalue()
                width = int.from_bytes(data[16:20], "big")  # PNG IHDR width
                encoded = base64.b64encode(data).decode("ascii")
                if width <= available:
                    break
                dpi = max(0.6 * screen_dpi, dpi * available / width * 0.98)
            image = tk.PhotoImage(master=self.viewer, data=encoded)
            self._images.append(image)
            return image
        except Exception:  # noqa: BLE001
            return None

    def _insert_toc_heading(self, heading_number: int, level: int, heading: str) -> None:
        iid = str(heading_number)
        parent = ""
        for parent_level in range(level - 1, 0, -1):
            candidate = self._toc_parent_for_level.get(parent_level)
            if candidate:
                parent = candidate
                break
        self.toc.insert(parent, "end", iid=iid, text=heading, open=level <= 2)
        self._toc_parent_for_level[level] = iid
        for deeper in range(level + 1, 7):
            self._toc_parent_for_level.pop(deeper, None)

    def _render_markdown(self, text: str) -> None:
        # Normalize old generated documentation that accidentally stored literal \n.
        text = text.replace(r"\n", "\n")
        lines = text.splitlines()
        index = 0
        heading_number = 0
        in_code = False
        code_lines: list[str] = []
        while index < len(lines):
            line = lines[index]
            stripped = line.strip()
            if stripped.startswith("```"):
                if in_code:
                    self.viewer.insert(
                        "end", "\n".join(code_lines) + "\n", ("codeblock",)
                    )
                    code_lines.clear()
                    in_code = False
                else:
                    in_code = True
                index += 1
                continue
            if in_code:
                code_lines.append(line)
                index += 1
                continue
            if stripped == "$$":
                equation_lines: list[str] = []
                index += 1
                while index < len(lines) and lines[index].strip() != "$$":
                    equation_lines.append(lines[index].strip())
                    index += 1
                expression = " ".join(equation_lines)
                image = self._equation_image(expression)
                if image is not None:
                    start = self.viewer.index("end-1c")
                    self.viewer.image_create("end", image=image, align="center")
                    self.viewer.insert("end", "\n", ("equation",))
                    self.viewer.tag_add("equation", start, "end-1c")
                else:
                    self.viewer.insert("end", expression + "\n", ("codeblock",))
                index += 1
                continue
            heading_match = re.match(r"^(#{1,6})\s+(.+)$", stripped)
            if heading_match:
                level = len(heading_match.group(1))
                heading = heading_match.group(2).strip()
                heading_number += 1
                mark = f"heading_{heading_number}"
                heading_position = self.viewer.index("end-1c")
                self._insert_inline(heading, f"h{level}")
                self.viewer.insert("end", "\n", (f"h{level}",))
                self.viewer.mark_set(mark, heading_position)
                self.viewer.mark_gravity(mark, "left")
                self._heading_marks[str(heading_number)] = mark
                toc_heading = re.sub(r"[*`_]", "", heading)
                self._insert_toc_heading(heading_number, level, toc_heading)
                index += 1
                continue
            if re.fullmatch(r"[-*_]{3,}", stripped):
                self.viewer.insert("end", " " * 80 + "\n", ("rule",))
                index += 1
                continue
            if not stripped:
                self.viewer.insert("end", "\n", ("body",))
                index += 1
                continue
            if (
                stripped.startswith("|")
                and index + 1 < len(lines)
                and re.fullmatch(r"\|?\s*:?-{3,}:?\s*(\|\s*:?-{3,}:?\s*)*\|?", lines[index + 1].strip())
            ):
                header = self._table_cells_from_row(line)
                alignments = []
                for spec in self._table_cells_from_row(lines[index + 1]):
                    if spec.startswith(":") and spec.endswith(":"):
                        alignments.append("center")
                    elif spec.endswith(":"):
                        alignments.append("right")
                    else:
                        alignments.append("left")
                rows = [header]
                index += 2
                while index < len(lines) and lines[index].strip().startswith("|"):
                    rows.append(self._table_cells_from_row(lines[index]))
                    index += 1
                self._insert_table(rows, alignments)
                continue
            bullet_match = re.match(r"^(\s*)[-*]\s+(.+)$", line)
            if bullet_match:
                nested = len(bullet_match.group(1).replace("\t", "    ")) >= 2
                tag = "bullet2" if nested else "bullet"
                self.viewer.insert("end", "◦ " if nested else "• ", (tag, "bold"))
                self._insert_inline(bullet_match.group(2), tag)
                self.viewer.insert("end", "\n", (tag,))
                index += 1
                continue
            number_match = re.match(r"^\s*(\d+)\.\s+(.+)$", line)
            if number_match:
                self.viewer.insert(
                    "end", number_match.group(1) + ". ", ("number", "bold")
                )
                self._insert_inline(number_match.group(2), "number")
                self.viewer.insert("end", "\n", ("number",))
                index += 1
                continue
            if stripped.startswith(">"):
                self._insert_inline(stripped.lstrip("> "), "note")
                self.viewer.insert("end", "\n", ("note",))
                index += 1
                continue
            paragraph = [stripped]
            index += 1
            while index < len(lines):
                candidate = lines[index].strip()
                if (
                    not candidate
                    or candidate.startswith(("#", "- ", "* ", ">", "```", "$$", "|"))
                    or re.fullmatch(r"[-*_]{3,}", candidate)
                    or re.match(r"^\d+\.\s+", candidate)
                ):
                    break
                paragraph.append(candidate)
                index += 1
            self._insert_inline(" ".join(paragraph), "body")
            # The blank line that ends the paragraph in the source supplies the gap.
            self.viewer.insert("end", "\n", ("body",))

    def _toc_selected(self, _event=None) -> None:
        selection = self.toc.selection()
        if not selection:
            return
        mark = self._heading_marks.get(selection[0])
        if mark:
            self.viewer.see(mark)

    def _find_next(self) -> None:
        term = self.search_var.get().strip()
        self.viewer.tag_remove("search", "1.0", "end")
        if not term:
            return
        # elide=True also finds table text, which is stored hidden behind each table.
        start = self.viewer.search(
            term, self._search_index, stopindex="end", nocase=True, elide=True
        )
        if not start:
            start = self.viewer.search(
                term, "1.0", stopindex="end", nocase=True, elide=True
            )
        if not start:
            return
        end = f"{start}+{len(term)}c"
        self.viewer.tag_add("search", start, end)
        self.viewer.see(start)
        self._search_index = end


class SANSApplication(tk.Tk):
    def __init__(self):
        _set_windows_app_user_model_id()
        super().__init__()
        self.project_path: Path | None = None
        self.sas_context = SASContext()
        self._autosave_after_id: str | None = None
        self._project_write_in_progress = False
        self._fullscreen = tk.BooleanVar(value=False)
        self._show_status = tk.BooleanVar(value=True)
        self.configure(background=PALETTE["workbench"])
        self._configure_style()
        self._fit_to_screen()
        self.option_add("*tearOff", False)

        self._logo_image = _load_logo(self, 64)
        if self._logo_image is not None:
            try:
                self.iconphoto(True, self._logo_image)
            except tk.TclError:
                pass
        try:
            if self.tk.call("tk", "windowingsystem") == "win32":
                self.iconbitmap(str(resource_path("assets/matsas_icon.ico")))
        except tk.TclError:
            pass

        shell = ttk.Frame(self, style="Workbench.TFrame")
        shell.pack(fill="both", expand=True)

        self.project_bar = ttk.Frame(shell, style="Workbench.TFrame", padding=(10, 1))
        self.project_bar.pack(fill="x", padx=4, pady=(1, 0))
        ttk.Label(
            self.project_bar,
            text="Scattering technique",
            font=("Segoe UI Semibold", 9),
            style="Workbench.TLabel",
        ).pack(side="left")
        self.technique_var = tk.StringVar(value=self.sas_context.technique.value)
        self.technique_combo = _configure_full_dropdown(
            ttk.Combobox(
                self.project_bar,
                textvariable=self.technique_var,
                values=("SANS", "SAXS"),
                state="readonly",
                width=8,
                takefocus=False,
            )
        )
        self.technique_combo.pack(side="left", padx=(8, 12))
        self.technique_combo.bind("<<ComboboxSelected>>", self._technique_selected)
        self.technique_summary = ttk.Label(
            self.project_bar,
            text="SANS · neutron coherent contrast",
            style="Muted.TLabel",
        )
        #self.technique_summary.pack(side="left")

        self.notebook = ttk.Notebook(shell, style="Studio.TNotebook", takefocus=False)
        self.notebook.pack(fill="both", expand=True, padx=4, pady=(1, 0))
        self.two_phase_tab = TwoPhaseTab(self.notebook)
        self.three_phase_tab = ThreePhaseTab(self.notebook)
        self.two_phase_models_tab = TwoPhaseModelsTab(self.notebook)
        self.notebook.add(self.two_phase_tab, text="Two-phase Invariant")
        self.notebook.add(self.three_phase_tab, text="Three-phase Invariant")
        self.notebook.add(self.two_phase_models_tab, text="Scattering Models")
        self.two_phase_tab.plot_panel.set_results_data_provider(
            self._results_profiles_for_source
        )
        self.three_phase_tab.plot_panel.set_results_data_provider(
            self._results_profiles_for_source
        )
        self.two_phase_models_tab.plot_panel.set_results_data_provider(
            self._results_profiles_for_source
        )
        for collection in (
            self.two_phase_tab.collection,
            self.three_phase_tab.collection,
            self.two_phase_models_tab.collection,
        ):
            collection.set_sas_context_provider(lambda: self.sas_context)
        for settings in (
            self.two_phase_tab.settings,
            self.three_phase_tab.settings,
            self.two_phase_models_tab.settings,
        ):
            settings.set_sas_context_provider(lambda: self.sas_context)
        self.three_phase_tab.reference_frame.set_sas_context_provider(lambda: self.sas_context)

        self.status_frame = ttk.Frame(shell, style="Status.TFrame", padding=(8, 4))
        self.status_frame.pack(fill="x")
        self.status_left = ttk.Label(
            self.status_frame,
            text="SANS · Q: Å⁻¹ · I: cm⁻¹ · Neutron SLD: 10⁻⁶ Å⁻²",
            style="Status.TLabel",
        )
        self.status_left.pack(side="left")
        self.status_project = ttk.Label(
            self.status_frame, text="New project", style="Status.TLabel"
        )
        self.status_project.pack(side="right")

        self._build_menu()
        self.protocol("WM_DELETE_WINDOW", self.exit_application)
        self.bind_all("<Control-n>", lambda _e: self.new_project())
        self.bind_all("<Control-o>", lambda _e: self.open_project())
        self.bind_all("<Control-s>", lambda _e: self.save_project())
        self.bind_all("<Control-Shift-S>", lambda _e: self.save_project_as())
        self.bind_all("<F1>", lambda _e: self._show_manual())
        # Plot canvases on hidden tabs skip rendering until they are shown.
        self.bind_class(
            "TNotebook", "<<NotebookTabChanged>>", flush_deferred_canvas_draws, add="+"
        )
        self.bind(
            "<Map>",
            lambda event: flush_deferred_canvas_draws() if event.widget is self else None,
            add="+",
        )
        self._update_title()

        if self.tk.call("tk", "windowingsystem") == "win32":
            self.after(120, self._maximize)

    def _all_project_profiles(self) -> list[SANSProfile]:
        profiles = [
            *self.two_phase_tab.collection.profiles,
            *self.three_phase_tab.collection.profiles,
            *self.two_phase_models_tab.collection.profiles,
        ]
        if self.three_phase_tab.reference_frame.reference is not None:
            profiles.append(self.three_phase_tab.reference_frame.reference)
        return profiles

    def set_scattering_technique(self, value: ScatteringTechnique | str) -> None:
        technique = ScatteringTechnique.parse(value)
        mismatched = [p.name for p in self._all_project_profiles() if p.technique is not technique]
        if mismatched:
            raise ValueError(
                "Cannot change technique while the project contains profiles from another probe. "
                "Start a new project or remove those profiles first."
            )
        self.sas_context = SASContext(
            technique=technique,
            wavelength_a=self.sas_context.wavelength_a,
            xray_energy_kev=(self.sas_context.xray_energy_kev if technique is ScatteringTechnique.SAXS else None),
            metadata=dict(self.sas_context.metadata),
        )
        self._refresh_technique_ui()

    def _technique_selected(self, _event=None) -> None:
        requested = self.technique_var.get()
        try:
            self.set_scattering_technique(requested)
        except Exception as exc:  # noqa: BLE001
            self.technique_var.set(self.sas_context.technique.value)
            messagebox.showwarning("Technique unchanged", str(exc), parent=self)

    def _refresh_technique_ui(self) -> None:
        probe = self.sas_context.technique
        self.technique_var.set(probe.value)
        label = "Neutron SLD" if probe is ScatteringTechnique.SANS else "X-ray SLD"
        contrast = "neutron coherent contrast" if probe is ScatteringTechnique.SANS else "X-ray / electron-density contrast"
        self.status_left.configure(text=f"{probe.value} · Q: Å⁻¹ · I: cm⁻¹ · {label}: 10⁻⁶ Å⁻²")
        self.technique_summary.configure(text=f"{probe.value} · {contrast}")
        for collection in (self.two_phase_tab.collection, self.three_phase_tab.collection, self.two_phase_models_tab.collection):
            collection.refresh_probe_labels()
        for settings in (self.two_phase_tab.settings, self.three_phase_tab.settings, self.two_phase_models_tab.settings):
            settings.refresh_probe_labels()
        self.three_phase_tab.reference_frame.set_sas_context_provider(lambda: self.sas_context)

    def _results_profiles_for_source(self, source: str) -> list[SANSProfile]:
        if source == "Two-phase Invariant":
            return list(self.two_phase_tab.collection.profiles)
        if source == "Three-phase Invariant":
            return list(self.three_phase_tab.collection.profiles)
        if source == "Scattering Models":
            return list(self.two_phase_models_tab.collection.profiles)
        return []

    def _fit_to_screen(self) -> None:
        self.update_idletasks()
        screen_w = self.winfo_screenwidth()
        screen_h = self.winfo_screenheight()
        usable_width = max(760, screen_w - 16)
        usable_height = max(500, screen_h - 64)
        width = min(usable_width, max(900, int(screen_w * 0.96)))
        height = min(usable_height, max(540, int(screen_h * 0.88)))
        x = max(0, (screen_w - width) // 2)
        y = max(0, (screen_h - height) // 2)
        self.geometry(f"{width}x{height}+{x}+{y}")
        self.minsize(min(820, width), min(520, height))

    def _configure_style(self) -> None:
        style = ttk.Style(self)
        if "clam" in style.theme_names():
            style.theme_use("clam")

        default_font = ("Segoe UI", 8)
        compact_bold = ("Segoe UI Semibold", 8)
        style.configure(
            ".",
            font=default_font,
            background=PALETTE["panel"],
            foreground=PALETTE["text"],
        )
        self.option_add("*Font", default_font)
        style.configure("Workbench.TFrame", background=PALETTE["workbench"])
        style.configure("Page.TFrame", background=PALETTE["panel"])
        style.configure("Panel.TFrame", background=PALETTE["panel"])
        style.configure(
            "Inspector.TFrame",
            background=PALETTE["panel"],
            borderwidth=1,
            relief="solid",
        )
        style.configure("Workspace.TFrame", background=PALETTE["workbench"])
        style.configure("Plot.TFrame", background=PALETTE["plot_bg"])
        style.configure("CommandBar.TFrame", background=PALETTE["panel_alt"])
        style.configure("Status.TFrame", background="#E2E7EB")
        style.configure(
            "TLabel", background=PALETTE["panel"], foreground=PALETTE["text"]
        )
        style.configure(
            "Workbench.TLabel",
            background=PALETTE["workbench"],
            foreground=PALETTE["text"],
        )
        style.configure(
            "Quiet.TLabel",
            background=PALETTE["panel"],
            foreground=PALETTE["muted"],
            font=("Segoe UI", 7),
        )
        style.configure(
            "PropertyHeader.TLabel",
            background=PALETTE["panel"],
            foreground="#111111",
            font=("Segoe UI", 8),
        )        
        style.configure(
            "Muted.TLabel",
            background=PALETTE["panel"],
            foreground=PALETTE["muted"],
            font=("Segoe UI", 8),
        )
        style.configure(
            "Status.TLabel",
            background="#E2E7EB",
            foreground="#52616E",
            font=("Segoe UI", 7),
        )
        style.configure(
            "ToolGroup.TLabelframe",
            background=PALETTE["panel"],
            bordercolor=PALETTE["border_soft"],
            relief="solid",
            borderwidth=1,
        )
        style.configure(
            "ToolGroup.TLabelframe.Label",
            background=PALETTE["panel"],
            foreground=PALETTE["text"],
            font=compact_bold,
        )
        style.configure(
            "TEntry",
            fieldbackground="#FFFFFF",
            bordercolor=PALETTE["border"],
            lightcolor=PALETTE["border"],
            darkcolor=PALETTE["border"],
            padding=(4, 3),
        )
        style.map(
            "TEntry",
            bordercolor=[("focus", PALETTE["primary"])],
            lightcolor=[("focus", PALETTE["primary"])],
        )
        style.configure(
            "TCombobox",
            fieldbackground="#FFFFFF",
            bordercolor=PALETTE["border"],
            padding=(4, 2),
            arrowsize=11,
        )
        style.map("TCombobox", bordercolor=[("focus", PALETTE["primary"])])
        style.configure(
            "CompactSelector.TCombobox",
            fieldbackground="#FFFFFF",
            background="#F6F8FA",
            foreground=PALETTE["text"],
            bordercolor=PALETTE["border"],
            lightcolor=PALETTE["border"],
            darkcolor=PALETTE["border"],
            padding=(3, 1),
            arrowsize=7,
        )
        style.map(
            "CompactSelector.TCombobox",
            fieldbackground=[("readonly", "#FFFFFF")],
            background=[("readonly", "#F6F8FA"), ("active", "#EEF2F5")],
            bordercolor=[("focus", PALETTE["primary"])],
        )
        style.configure(
            "TCheckbutton",
            background=PALETTE["panel"],
            foreground=PALETTE["text"],
            padding=1,
        )
        style.configure(
            "Panel.TCheckbutton",
            background=PALETTE["panel"],
            foreground=PALETTE["text"],
            font=("Segoe UI", 8),
        )
        style.configure(
            "TButton",
            padding=(7, 4),
            background="#F2F4F6",
            foreground=PALETTE["text"],
            bordercolor=PALETTE["border"],
            relief="solid",
            borderwidth=1,
        )
        style.map(
            "TButton",
            background=[("active", "#E8EDF1"), ("pressed", "#DDE5EB")],
            bordercolor=[("focus", PALETTE["primary"])],
        )
        style.configure(
            "Primary.TButton",
            background=PALETTE["primary"],
            foreground="#FFFFFF",
            bordercolor=PALETTE["primary"],
            font=compact_bold,
        )
        style.map(
            "Primary.TButton",
            background=[("active", PALETTE["primary_hover"]), ("pressed", "#294F73")],
        )
        style.configure(
            "Accent.TButton",
            background="#EAF0F5",
            foreground=PALETTE["primary"],
            bordercolor="#B9C8D5",
            font=compact_bold,
        )
        style.map("Accent.TButton", background=[("active", "#DFE9F1")])
        style.configure(
            "Success.TButton",
            background="#EDF3EF",
            foreground=PALETTE["success"],
            bordercolor="#C8D8CE",
        )
        style.configure(
            "Danger.TButton",
            background="#F7EEEE",
            foreground=PALETTE["danger"],
            bordercolor="#E3CBCD",
        )
        style.configure("Small.TButton", padding=(6, 2), font=("Segoe UI", 7))
        style.configure(
            "SmallDanger.TButton",
            padding=(6, 2),
            font=("Segoe UI", 7),
            background="#F7EEEE",
            foreground=PALETTE["danger"],
            bordercolor="#E3CBCD",
        )
        style.map(
            "SmallDanger.TButton",
            background=[("active", "#F3E5E6"), ("pressed", "#EFDCDD")],
        )
        style.configure(
            "Treeview",
            rowheight=22,
            background="#FFFFFF",
            fieldbackground="#FFFFFF",
            foreground=PALETTE["text"],
            bordercolor=PALETTE["border_soft"],
            font=("Segoe UI", 8),
        )
        style.configure(
            "Treeview.Heading",
            background="#E9EDF1",
            foreground="#394A58",
            bordercolor=PALETTE["border"],
            font=compact_bold,
            padding=(5, 3),
            relief="raised",
            borderwidth=1,
        )
        style.map(
            "Treeview",
            background=[("selected", PALETTE["selection"])],
            foreground=[("selected", PALETTE["text"])],
        )
        style.map("Treeview.Heading", background=[("active", "#DFE5EA")])
        style.configure(
            "Studio.TNotebook",
            background=PALETTE["workbench"],
            borderwidth=0,
            tabmargins=(2, 2, 2, 0),
        )
        style.configure(
            "Studio.TNotebook.Tab",
            padding=(12, 5),
            background="#DDE3E8",
            foreground="#465765",
            font=compact_bold,
        )
        style.map(
            "Studio.TNotebook.Tab",
            background=[("selected", PALETTE["workbench"]), ("active", "#E8EDF1")],
            foreground=[("selected", PALETTE["primary"])],
        )
        style.configure(
            "Inspector.TNotebook",
            background=PALETTE["workbench"],
            borderwidth=0,
            tabmargins=(3, 3, 3, 0),
        )
        style.configure(
            "Inspector.TNotebook.Tab",
            padding=(9, 4),
            background="#EDF1F4",
            foreground="#52616E",
            font=compact_bold,
        )
        style.map(
            "Inspector.TNotebook.Tab",
            background=[("selected", PALETTE["panel"]), ("active", "#E4EAEF")],
            foreground=[("selected", PALETTE["primary"])],
        )
        style.configure(
            "Workspace.TNotebook",
            background=PALETTE["workbench"],
            borderwidth=0,
            tabmargins=(2, 2, 2, 0),
        )
        style.configure(
            "Workspace.TNotebook.Tab",
            padding=(10, 4),
            background="#E6EAEE",
            foreground="#52616E",
            font=compact_bold,
        )
        style.map(
            "Workspace.TNotebook.Tab",
            background=[("selected", PALETTE["panel_alt"]), ("active", "#EDF1F4")],
            foreground=[("selected", PALETTE["primary"])],
        )
        style.configure(
            "Studio.TPanedwindow", background=PALETTE["workbench"], sashwidth=5
        )
        style.configure(
            "TScrollbar",
            arrowsize=10,
            troughcolor="#F0F2F4",
            background="#CAD2D9",
            bordercolor="#F0F2F4",
            width=11,
        )

        # Remove the persistent dotted focus rectangle from mouse-clicked buttons
        # and notebook tabs while retaining normal entry/tree focus behaviour.
        def without_focus(layout):
            cleaned = []
            for element, options in layout:
                children = options.get("children", [])
                if element.lower().endswith(".focus"):
                    cleaned.extend(without_focus(children))
                    continue
                revised = dict(options)
                if children:
                    revised["children"] = without_focus(children)
                cleaned.append((element, revised))
            return cleaned

        for style_name in (
            "TButton",
            "Primary.TButton",
            "Accent.TButton",
            "Success.TButton",
            "Danger.TButton",
            "Small.TButton",
            "SmallDanger.TButton",
            "Studio.TNotebook.Tab",
            "Inspector.TNotebook.Tab",
            "Workspace.TNotebook.Tab",
        ):
            try:
                style.layout(style_name, without_focus(style.layout(style_name)))
            except tk.TclError:
                pass

    def _build_menu(self) -> None:
        # Custom MATSAS menu bar.
        #
        # The native Windows menubar ignores Tk background colours, so use
        # Menubutton widgets inside a normal frame.  This guarantees that the
        # File / Edit / View / Help / About strip uses the MATSAS workbench
        # background.

        background = PALETTE["workbench"]
        foreground = PALETTE["text"]
        active_background = PALETTE["selection"]

        # project_bar and the main notebook already exist when _build_menu()
        # is called. Use the same parent as project_bar and insert this menu
        # immediately above it.
        shell = self.project_bar.master

        menu_bar = tk.Frame(
            shell,
            background=background,
            borderwidth=0,
            highlightthickness=0,
        )
        menu_bar.pack(
            fill="x",
            before=self.project_bar,
            padx=0,
            pady=0,
        )
        self.menu_bar = menu_bar

        # Common appearance of the five top-level menu buttons.
        button_kwargs = {
            "background": background,
            "activebackground": active_background,
            "foreground": foreground,
            "activeforeground": foreground,
            "font": ("Segoe UI", 9),
            "relief": "flat",
            "borderwidth": 0,
            "highlightthickness": 0,
            "padx": 7,
            "pady": 3,
            "cursor": "hand2",
            "takefocus": False,
        }

        # Common appearance of the opened dropdown menus.
        def new_popup(master: tk.Misc) -> tk.Menu:
            return tk.Menu(
                master,
                tearoff=False,
                font=("Segoe UI", 8),
                background="#FFFFFF",
                foreground=foreground,
                activebackground=active_background,
                activeforeground=foreground,
                borderwidth=1,
                relief="solid",
            )

        # ------------------------------------------------------------------
        # File
        # ------------------------------------------------------------------
        file_button = tk.Menubutton(
            menu_bar,
            text="File",
            **button_kwargs,
        )
        file_button.pack(side="left")

        file_menu = new_popup(file_button)
        file_menu.add_command(
            label="New",
            accelerator="Ctrl+N",
            command=self.new_project,
        )
        file_menu.add_command(
            label="Open…",
            accelerator="Ctrl+O",
            command=self.open_project,
        )
        file_menu.add_command(
            label="Save",
            accelerator="Ctrl+S",
            command=self.save_project,
        )
        file_menu.add_command(
            label="Save As…",
            accelerator="Ctrl+Shift+S",
            command=self.save_project_as,
        )
        file_menu.add_separator()
        file_menu.add_command(
            label="Exit",
            command=self.exit_application,
        )
        file_button.configure(menu=file_menu)

        # ------------------------------------------------------------------
        # Edit
        # ------------------------------------------------------------------
        edit_button = tk.Menubutton(
            menu_bar,
            text="Edit",
            **button_kwargs,
        )
        edit_button.pack(side="left")

        edit_menu = new_popup(edit_button)
        edit_menu.add_command(
            label="Undo",
            accelerator="Ctrl+Z",
            command=lambda: self._edit_event("<<Undo>>"),
        )
        edit_menu.add_command(
            label="Redo",
            accelerator="Ctrl+Y",
            command=lambda: self._edit_event("<<Redo>>"),
        )
        edit_menu.add_separator()
        edit_menu.add_command(
            label="Cut",
            accelerator="Ctrl+X",
            command=lambda: self._edit_event("<<Cut>>"),
        )
        edit_menu.add_command(
            label="Copy",
            accelerator="Ctrl+C",
            command=lambda: self._edit_event("<<Copy>>"),
        )
        edit_menu.add_command(
            label="Paste",
            accelerator="Ctrl+V",
            command=lambda: self._edit_event("<<Paste>>"),
        )
        edit_menu.add_command(
            label="Select All",
            accelerator="Ctrl+A",
            command=self._select_all,
        )
        edit_button.configure(menu=edit_menu)

        # ------------------------------------------------------------------
        # View
        # ------------------------------------------------------------------
        view_button = tk.Menubutton(
            menu_bar,
            text="View",
            **button_kwargs,
        )
        view_button.pack(side="left")

        view_menu = new_popup(view_button)
        view_menu.add_command(
            label="Two-phase Invariant",
            command=lambda: self.notebook.select(self.two_phase_tab),
        )
        view_menu.add_command(
            label="Three-phase Invariant",
            command=lambda: self.notebook.select(self.three_phase_tab),
        )
        view_menu.add_command(
            label="Scattering Models",
            command=lambda: self.notebook.select(self.two_phase_models_tab),
        )
        view_menu.add_separator()
        view_menu.add_command(
            label="Reset graphics view",
            command=self._reset_graphics,
        )
        view_menu.add_command(
            label="Maximize window",
            command=self._maximize,
        )
        view_menu.add_command(
            label="Restore screen-fit window",
            command=self._restore_screen_fit,
        )
        view_menu.add_checkbutton(
            label="Full screen",
            variable=self._fullscreen,
            command=self._toggle_fullscreen,
        )
        view_menu.add_checkbutton(
            label="Status bar",
            variable=self._show_status,
            command=self._toggle_status,
        )
        view_button.configure(menu=view_menu)

        # ------------------------------------------------------------------
        # Help
        # ------------------------------------------------------------------
        help_button = tk.Menubutton(
            menu_bar,
            text="Help",
            **button_kwargs,
        )
        help_button.pack(side="left")

        help_menu = new_popup(help_button)
        help_menu.add_command(
            label="User manual",
            accelerator="F1",
            command=self._show_manual,
        )
        help_menu.add_command(
            label="Technical details",
            command=self._show_technical_details,
        )
        help_button.configure(menu=help_menu)

        # ------------------------------------------------------------------
        # About
        # ------------------------------------------------------------------
        about_button = tk.Menubutton(
            menu_bar,
            text="About",
            **button_kwargs,
        )
        about_button.pack(side="left")

        about_menu = new_popup(about_button)
        about_menu.add_command(
            label="About MATSAS",
            command=self._show_about,
        )
        about_button.configure(menu=about_menu)

    def _edit_event(self, sequence: str) -> None:
        widget = self.focus_get()
        if widget is None:
            return
        try:
            widget.event_generate(sequence)
        except tk.TclError:
            pass

    def _select_all(self) -> None:
        widget = self.focus_get()
        try:
            if isinstance(widget, (tk.Text,)):
                widget.tag_add("sel", "1.0", "end-1c")
            elif widget is not None and hasattr(widget, "selection_range"):
                widget.selection_range(0, "end")
        except tk.TclError:
            pass

    @staticmethod
    def _json_safe(value: object) -> object:
        if isinstance(value, np.generic):
            return value.item()
        if isinstance(value, np.ndarray):
            return [SANSApplication._json_safe(item) for item in value.tolist()]
        if isinstance(value, dict):
            return {
                str(key): SANSApplication._json_safe(item)
                for key, item in value.items()
            }
        if isinstance(value, (list, tuple)):
            return [SANSApplication._json_safe(item) for item in value]
        if isinstance(value, Path):
            return str(value)
        return value

    @staticmethod
    def _fit_record(fit: FitResult) -> dict[str, object]:
        return {
            "success": bool(fit.success),
            "message": fit.message,
            "values": SANSApplication._json_safe(fit.values),
            "statistics": SANSApplication._json_safe(fit.statistics),
            "covariance": SANSApplication._json_safe(fit.covariance),
            "qmin": fit.qmin,
            "qmax": fit.qmax,
            "n_points": int(fit.n_points),
        }

    @staticmethod
    def _fit_from_record(record: object) -> FitResult:
        data = dict(record) if isinstance(record, dict) else {}
        return FitResult(
            success=bool(data.get("success", False)),
            message=str(data.get("message", "")),
            values={
                str(key): float(value)
                for key, value in dict(data.get("values", {})).items()
            },
            statistics=dict(data.get("statistics", {})),
            covariance=[list(row) for row in data.get("covariance", [])],
            qmin=None if data.get("qmin") is None else float(data["qmin"]),
            qmax=None if data.get("qmax") is None else float(data["qmax"]),
            n_points=int(data.get("n_points", 0)),
        )

    def _analysis_record(
        self,
        analysis: ProfileAnalysis,
        prefix: str,
        arrays: dict[str, np.ndarray],
    ) -> dict[str, object]:
        corrected_key = f"{prefix}_analysis_corrected"
        arrays[corrected_key] = np.asarray(analysis.corrected_intensity, dtype=float)
        background_corrected_key: str | None = None
        if analysis.background_corrected_intensity is not None:
            background_corrected_key = f"{prefix}_analysis_background_corrected"
            arrays[background_corrected_key] = np.asarray(
                analysis.background_corrected_intensity,
                dtype=float,
            )
        uncertainty_key: str | None = None
        if analysis.analysed_uncertainty is not None:
            uncertainty_key = f"{prefix}_analysis_uncertainty"
            arrays[uncertainty_key] = np.asarray(
                analysis.analysed_uncertainty, dtype=float
            )
        return {
            "background": float(analysis.background),
            "corrected_key": corrected_key,
            "background_corrected_key": background_corrected_key,
            "uncertainty_key": uncertainty_key,
            "q_guinier": float(analysis.q_guinier),
            "q_measured": float(analysis.q_measured),
            "q_porod": float(analysis.q_porod),
            "q_total": float(analysis.q_total),
            "background_uncertainty": float(analysis.background_uncertainty),
            "q_guinier_uncertainty": float(analysis.q_guinier_uncertainty),
            "q_measured_uncertainty": float(analysis.q_measured_uncertainty),
            "q_porod_uncertainty": float(analysis.q_porod_uncertainty),
            "q_total_uncertainty": float(analysis.q_total_uncertainty),
            "guinier_fit": self._fit_record(analysis.guinier_fit),
            "fractal_fit": self._fit_record(analysis.fractal_fit),
            "porod_fit": self._fit_record(analysis.porod_fit),
            "results": self._json_safe(analysis.results),
            "warnings": [str(item) for item in analysis.warnings],
        }

    def _analysis_from_record(self, record: object, arrays) -> ProfileAnalysis | None:
        if not isinstance(record, dict):
            return None
        corrected_key = record.get("corrected_key")
        if not corrected_key or str(corrected_key) not in arrays:
            return None

        def array_or_none(key_name: str) -> np.ndarray | None:
            key = record.get(key_name)
            if not key or str(key) not in arrays:
                return None
            return np.asarray(arrays[str(key)], dtype=float).copy()

        return ProfileAnalysis(
            background=float(record.get("background", 0.0)),
            corrected_intensity=np.asarray(
                arrays[str(corrected_key)], dtype=float
            ).copy(),
            q_guinier=float(record.get("q_guinier", 0.0)),
            q_measured=float(record.get("q_measured", 0.0)),
            q_porod=float(record.get("q_porod", 0.0)),
            q_total=float(record.get("q_total", 0.0)),
            guinier_fit=self._fit_from_record(record.get("guinier_fit", {})),
            fractal_fit=self._fit_from_record(record.get("fractal_fit", {})),
            porod_fit=self._fit_from_record(record.get("porod_fit", {})),
            background_uncertainty=float(
                record.get("background_uncertainty", float("nan"))
            ),
            q_guinier_uncertainty=float(
                record.get("q_guinier_uncertainty", float("nan"))
            ),
            q_measured_uncertainty=float(
                record.get("q_measured_uncertainty", float("nan"))
            ),
            q_porod_uncertainty=float(record.get("q_porod_uncertainty", float("nan"))),
            q_total_uncertainty=float(record.get("q_total_uncertainty", float("nan"))),
            background_corrected_intensity=array_or_none("background_corrected_key"),
            analysed_uncertainty=array_or_none("uncertainty_key"),
            results=dict(record.get("results", {})),
            warnings=[str(item) for item in record.get("warnings", [])],
        )

    def _model_analysis_record(
        self,
        analysis: PDSPAnalysis,
        prefix: str,
        arrays: dict[str, np.ndarray],
    ) -> dict[str, object]:
        array_fields = (
            "q",
            "measured_intensity",
            "processed_intensity",
            "processed_uncertainty",
            "effective_uncertainty",
            "fitted_intensity",
            "fitted_intensity_lower",
            "fitted_intensity_upper",
            "weighted_residuals",
            "radius_nm",
            "radius_edges_nm",
            "number_probability",
            "number_density_cm3",
            "volume_fraction_bin",
            "volume_fraction_lower",
            "volume_fraction_upper",
            "differential_volume_fraction_per_nm",
            "logarithmic_volume_distribution",
            "cumulative_volume_fraction",
            "area_density_per_nm",
            "logarithmic_area_distribution",
            "cumulative_area_fraction",
            "iq0_bin_cm1",
        )
        keys: dict[str, str] = {}
        for field_name in array_fields:
            key = f"{prefix}_model_{field_name}"
            arrays[key] = np.asarray(getattr(analysis, field_name), dtype=float)
            keys[field_name] = key
        return {
            "model_name": analysis.model_name,
            "algorithm": analysis.algorithm,
            "array_keys": keys,
            "background_cm1": float(analysis.background_cm1),
            "background_uncertainty_cm1": float(analysis.background_uncertainty_cm1),
            "results": self._json_safe(analysis.results),
            "statistics": self._json_safe(analysis.statistics),
            "settings": self._json_safe(analysis.settings),
            "warnings": [str(item) for item in analysis.warnings],
        }

    def _model_analysis_from_record(
        self, record: object, arrays
    ) -> PDSPAnalysis | None:
        if not isinstance(record, dict):
            return None
        keys = record.get("array_keys", {})
        if not isinstance(keys, dict):
            return None
        required = (
            "q",
            "measured_intensity",
            "processed_intensity",
            "processed_uncertainty",
            "effective_uncertainty",
            "fitted_intensity",
            "fitted_intensity_lower",
            "fitted_intensity_upper",
            "weighted_residuals",
            "radius_nm",
            "radius_edges_nm",
            "number_probability",
            "number_density_cm3",
            "volume_fraction_bin",
            "volume_fraction_lower",
            "volume_fraction_upper",
            "differential_volume_fraction_per_nm",
            "logarithmic_volume_distribution",
            "cumulative_volume_fraction",
            "area_density_per_nm",
            "logarithmic_area_distribution",
            "cumulative_area_fraction",
            "iq0_bin_cm1",
        )
        restored: dict[str, np.ndarray] = {}
        for field_name in required:
            key = keys.get(field_name)
            if not key or str(key) not in arrays:
                return None
            restored[field_name] = np.asarray(arrays[str(key)], dtype=float).copy()
        return PDSPAnalysis(
            model_name=normalize_model_name(
                str(record.get("model_name", CLASSIC_SPHERE))
            ),
            algorithm=str(record.get("algorithm", "Trust-region least squares")),
            background_cm1=float(record.get("background_cm1", 0.0)),
            background_uncertainty_cm1=float(
                record.get("background_uncertainty_cm1", float("nan"))
            ),
            results=dict(record.get("results", {})),
            statistics=dict(record.get("statistics", {})),
            settings=dict(record.get("settings", {})),
            warnings=[str(item) for item in record.get("warnings", [])],
            **restored,
        )

    def _prepared_record(
        self, prepared: PreparedPDSPData, prefix: str, arrays: dict[str, np.ndarray]
    ) -> dict[str, object]:
        keys: dict[str, str] = {}
        for field_name in (
            "q",
            "measured_intensity",
            "processed_intensity",
            "processed_uncertainty",
            "d_q",
        ):
            key = f"{prefix}_{field_name}"
            arrays[key] = np.asarray(getattr(prepared, field_name), dtype=float)
            keys[field_name] = key
        return {
            "arrays": keys,
            "background": float(prepared.background),
            "background_uncertainty": float(prepared.background_uncertainty),
            "details": _json_ready(prepared.details),
            "warnings": [str(item) for item in prepared.warnings],
        }

    def _prepared_from_record(
        self, record: object, arrays
    ) -> PreparedPDSPData | None:
        if not isinstance(record, dict):
            return None
        keys = record.get("arrays", {})
        if not isinstance(keys, dict):
            return None
        restored: dict[str, np.ndarray] = {}
        for field_name in (
            "q",
            "measured_intensity",
            "processed_intensity",
            "processed_uncertainty",
            "d_q",
        ):
            key = keys.get(field_name)
            if not key or str(key) not in arrays:
                return None
            restored[field_name] = np.asarray(arrays[str(key)], dtype=float).copy()
        return PreparedPDSPData(
            background=float(record.get("background", 0.0)),
            background_uncertainty=float(
                record.get("background_uncertainty", float("nan"))
            ),
            details=dict(record.get("details", {})),
            warnings=[str(item) for item in record.get("warnings", [])],
            **restored,
        )

    def _profile_record(
        self, profile: SANSProfile, prefix: str, arrays: dict[str, np.ndarray]
    ) -> dict[str, object]:
        arrays[f"{prefix}_q"] = profile.q
        arrays[f"{prefix}_i"] = profile.intensity
        arrays[f"{prefix}_di"] = profile.d_intensity
        arrays[f"{prefix}_dq"] = profile.d_q
        return {
            "prefix": prefix,
            "name": profile.name,
            "source_path": str(profile.source_path) if profile.source_path else None,
            "pressure_mpa": profile.pressure_mpa,
            "temperature_c": profile.temperature_c,
            "sld1": profile.sld1_1e6_a2,
            "sld2": profile.sld2_1e6_a2,
            "sld3": profile.sld3_1e6_a2,
            "density1_g_cm3": profile.density1_g_cm3,
            "density2_g_cm3": profile.density2_g_cm3,
            "density3_g_cm3": profile.density3_g_cm3,
            "is_reference": profile.is_reference,
            "technique": profile.technique.value,
            "intensity_scale": profile.intensity_scale.value,
            "sample_metadata": _json_ready(profile.sample_metadata),
            "contrast_metadata": _json_ready(profile.contrast_metadata),
            "acquisition_metadata": _json_ready(profile.acquisition_metadata),
            "wavelength_a": profile.wavelength_a,
            "xray_energy_kev": profile.xray_energy_kev,
            "source_provenance": profile.source_provenance,
            "reduction_state": profile.reduction_state,
            "analysis": (
                self._analysis_record(profile.analysis, prefix, arrays)
                if profile.analysis is not None
                else None
            ),
            "model_analysis": (
                self._model_analysis_record(profile.model_analysis, prefix, arrays)
                if profile.model_analysis is not None
                else None
            ),
        }

    def _record_profile(self, record: dict[str, object], arrays) -> SANSProfile:
        prefix = str(record["prefix"])
        source = record.get("source_path")
        profile = SANSProfile(
            name=str(record.get("name", "profile")),
            q=np.asarray(arrays[f"{prefix}_q"], dtype=float).copy(),
            intensity=np.asarray(arrays[f"{prefix}_i"], dtype=float).copy(),
            d_intensity=np.asarray(arrays[f"{prefix}_di"], dtype=float).copy(),
            d_q=np.asarray(arrays[f"{prefix}_dq"], dtype=float).copy(),
            source_path=Path(str(source)) if source else None,
            pressure_mpa=record.get("pressure_mpa"),
            temperature_c=record.get("temperature_c"),
            sld1_1e6_a2=record.get("sld1"),
            sld2_1e6_a2=record.get("sld2"),
            sld3_1e6_a2=record.get("sld3"),
            density1_g_cm3=record.get("density1_g_cm3"),
            density2_g_cm3=record.get("density2_g_cm3"),
            density3_g_cm3=record.get("density3_g_cm3"),
            is_reference=bool(record.get("is_reference", False)),
            technique=ScatteringTechnique.parse(record.get("technique", "SANS")),
            intensity_scale=record.get("intensity_scale", "Absolute"),
            sample_metadata=dict(record.get("sample_metadata", {})) if isinstance(record.get("sample_metadata", {}), dict) else {},
            contrast_metadata=dict(record.get("contrast_metadata", {})) if isinstance(record.get("contrast_metadata", {}), dict) else {},
            acquisition_metadata=dict(record.get("acquisition_metadata", {})) if isinstance(record.get("acquisition_metadata", {}), dict) else {},
            wavelength_a=record.get("wavelength_a"),
            xray_energy_kev=record.get("xray_energy_kev"),
            source_provenance=str(record.get("source_provenance", "legacy/imported")),
            reduction_state=str(record.get("reduction_state", "reduced_1d")),
        )
        profile.analysis = self._analysis_from_record(record.get("analysis"), arrays)
        profile.model_analysis = self._model_analysis_from_record(
            record.get("model_analysis"), arrays
        )
        return profile

    def _has_project_data(self) -> bool:
        return bool(
            self.two_phase_tab.collection.profiles
            or self.three_phase_tab.collection.profiles
            or self.two_phase_models_tab.collection.profiles
            or self.three_phase_tab.reference_frame.reference is not None
        )

    def new_project(self) -> None:
        if self._has_project_data() and not messagebox.askyesno(
            "New project", "Clear the current project and start a new one?", parent=self
        ):
            return
        self.two_phase_tab.collection.clear_all()
        self.three_phase_tab.collection.clear_all()
        self.two_phase_models_tab.collection.clear_all()
        self.two_phase_models_tab.plot_panel.clear_model_preprocessed()
        self.three_phase_tab.reference_frame.clear_reference()
        self.two_phase_tab.settings.import_state({})
        self.three_phase_tab.settings.import_state({})
        self.two_phase_models_tab.settings.import_state({})
        self.sas_context = SASContext()
        self._refresh_technique_ui()
        self._cancel_autosave()
        self.project_path = None
        self._update_title()

    def _cancel_autosave(self) -> None:
        if self._autosave_after_id is not None:
            try:
                self.after_cancel(self._autosave_after_id)
            except tk.TclError:
                pass
            self._autosave_after_id = None

    def _schedule_autosave(self) -> None:
        self._cancel_autosave()
        if self.project_path is not None:
            self._autosave_after_id = self.after(
                AUTOSAVE_INTERVAL_MS, self._autosave_tick
            )

    def _autosave_tick(self) -> None:
        self._autosave_after_id = None
        path = self.project_path
        if path is not None and self.winfo_exists():
            self._write_project(path, autosave=True)
        if self.winfo_exists():
            self._schedule_autosave()

    def save_project(self) -> bool:
        if self.project_path is None:
            return self.save_project_as()
        return self._write_project(self.project_path)

    def save_project_as(self) -> bool:
        path = filedialog.asksaveasfilename(
            parent=self,
            title="Save MATSAS project",
            defaultextension=PROJECT_EXTENSION,
            filetypes=(
                ("MATSAS project", f"*{PROJECT_EXTENSION}"),
                ("All files", "*.*"),
            ),
            initialfile="MATSAS_project.matsas",
        )
        if not path:
            return False
        return self._write_project(Path(path))

    def _write_project(self, path: Path, *, autosave: bool = False) -> bool:
        arrays: dict[str, np.ndarray] = {}
        two_records = [
            self._profile_record(p, f"two_{i}", arrays)
            for i, p in enumerate(self.two_phase_tab.collection.profiles)
        ]
        three_records = [
            self._profile_record(p, f"three_{i}", arrays)
            for i, p in enumerate(self.three_phase_tab.collection.profiles)
        ]
        model_records = [
            self._profile_record(p, f"model_{i}", arrays)
            for i, p in enumerate(self.two_phase_models_tab.collection.profiles)
        ]
        model_preprocessed: dict[str, object] = {}
        for index, profile in enumerate(self.two_phase_models_tab.collection.profiles):
            prepared = self.two_phase_models_tab.plot_panel._model_preprocessed.get(
                id(profile)
            )
            if prepared is not None:
                model_preprocessed[str(index)] = self._prepared_record(
                    prepared, f"model_preprocessed_{index}", arrays
                )
        reference = self.three_phase_tab.reference_frame.reference
        reference_record = (
            self._profile_record(reference, "reference", arrays)
            if reference is not None
            else None
        )
        manifest = {
            "format": "MATSAS project",
            "version": APP_VERSION,
            "sas_context": self.sas_context.as_record(),
            "sas_schema_version": 2,
            "selected_workspace": self.notebook.index(self.notebook.select()),
            "two_phase": {
                "profiles": two_records,
                "displayed": self.two_phase_tab.collection.displayed_indices(),
                "selected": self.two_phase_tab.collection.selected_indices(),
                "properties": self.two_phase_tab.collection.property_indices(),
                "inspector_tab": self.two_phase_tab.inspector_tabs.index(
                    self.two_phase_tab.inspector_tabs.select()
                ),
                "settings": self.two_phase_tab.settings.export_state(),
                "plot": self.two_phase_tab.plot_panel.export_state(),
            },
            "three_phase": {
                "reference": reference_record,
                "reference_displayed": self.three_phase_tab.reference_frame.display_var.get(),
                "profiles": three_records,
                "displayed": self.three_phase_tab.collection.displayed_indices(),
                "selected": self.three_phase_tab.collection.selected_indices(),
                "properties": self.three_phase_tab.collection.property_indices(),
                "inspector_tab": self.three_phase_tab.inspector_tabs.index(
                    self.three_phase_tab.inspector_tabs.select()
                ),
                "settings": self.three_phase_tab.settings.export_state(),
                "plot": self.three_phase_tab.plot_panel.export_state(),
            },
            "two_phase_models": {
                "profiles": model_records,
                "displayed": self.two_phase_models_tab.collection.displayed_indices(),
                "selected": self.two_phase_models_tab.collection.selected_indices(),
                "properties": self.two_phase_models_tab.collection.property_indices(),
                "preprocessed": model_preprocessed,
                "inspector_tab": self.two_phase_models_tab.inspector_tabs.index(
                    self.two_phase_models_tab.inspector_tabs.select()
                ),
                "settings": self.two_phase_models_tab.settings.export_state(),
                "plot": self.two_phase_models_tab.plot_panel.export_state(),
            },
        }
        if self._project_write_in_progress:
            return False
        temp_path = path.with_name(f".{path.name}.tmp")
        self._project_write_in_progress = True
        try:
            buffer = io.BytesIO()
            np.savez_compressed(buffer, **arrays)
            path.parent.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(
                temp_path, "w", compression=zipfile.ZIP_DEFLATED
            ) as archive:
                archive.writestr("manifest.json", json.dumps(manifest, indent=2))
                archive.writestr("profiles.npz", buffer.getvalue())
            temp_path.replace(path)
            self.project_path = path
            self._update_title()
            if not autosave:
                self._schedule_autosave()
            return True
        except Exception as exc:  # noqa: BLE001
            try:
                temp_path.unlink(missing_ok=True)
            except OSError:
                pass
            if not autosave:
                messagebox.showerror("Save failed", str(exc), parent=self)
            return False
        finally:
            self._project_write_in_progress = False

    def open_project(self) -> None:
        path = filedialog.askopenfilename(
            parent=self,
            title="Open MATSAS project",
            filetypes=(
                ("MATSAS project", f"*{PROJECT_EXTENSION}"),
                ("All files", "*.*"),
            ),
        )
        if not path:
            return
        try:
            with zipfile.ZipFile(path, "r") as archive:
                manifest = json.loads(archive.read("manifest.json").decode("utf-8"))
                arrays_bytes = archive.read("profiles.npz")
            if manifest.get("format") != "MATSAS project":
                raise ValueError("The selected file is not a valid MATSAS project.")
            self.sas_context = SASContext.from_record(manifest.get("sas_context", {"technique": "SANS"}))
            with np.load(io.BytesIO(arrays_bytes), allow_pickle=False) as arrays:
                two_state = manifest.get("two_phase", {})
                three_state = manifest.get("three_phase", {})
                model_state = manifest.get("two_phase_models", {})
                two_profiles = [
                    self._record_profile(record, arrays)
                    for record in two_state.get("profiles", [])
                ]
                three_profiles = [
                    self._record_profile(record, arrays)
                    for record in three_state.get("profiles", [])
                ]
                model_profiles = [
                    self._record_profile(record, arrays)
                    for record in model_state.get("profiles", [])
                ]
                ref_record = three_state.get("reference")
                reference = (
                    self._record_profile(ref_record, arrays)
                    if isinstance(ref_record, dict)
                    else None
                )
                restored_preprocessed: dict[int, PreparedPDSPData] = {}
                preprocessed_state = model_state.get("preprocessed", {})
                if isinstance(preprocessed_state, dict):
                    for index_text, prepared_record in preprocessed_state.items():
                        try:
                            index = int(index_text)
                        except (TypeError, ValueError):
                            continue
                        if not 0 <= index < len(model_profiles):
                            continue
                        prepared = self._prepared_from_record(prepared_record, arrays)
                        if prepared is not None:
                            restored_preprocessed[index] = prepared
            self.two_phase_tab.collection.set_profiles(
                two_profiles, list(two_state.get("displayed", []))
            )
            self.two_phase_tab.collection.restore_selection(
                two_state.get("selected", [])
            )
            self.two_phase_tab.collection.restore_property_indices(
                two_state.get("properties", two_state.get("selected", []))
            )
            self.two_phase_tab.settings.import_state(
                dict(two_state.get("settings", {}))
            )
            self.two_phase_tab.plot_panel.import_state(dict(two_state.get("plot", {})))
            try:
                self.two_phase_tab.inspector_tabs.select(
                    int(two_state.get("inspector_tab", 0))
                )
            except (TypeError, ValueError, tk.TclError):
                pass
            self.three_phase_tab.collection.set_profiles(
                three_profiles, list(three_state.get("displayed", []))
            )
            self.three_phase_tab.collection.restore_selection(
                three_state.get("selected", [])
            )
            self.three_phase_tab.collection.restore_property_indices(
                three_state.get("properties", three_state.get("selected", []))
            )
            self.three_phase_tab.settings.import_state(
                dict(three_state.get("settings", {}))
            )
            self.three_phase_tab.plot_panel.import_state(
                dict(three_state.get("plot", {}))
            )
            self.three_phase_tab.reference_frame.set_reference(
                reference,
                bool(three_state.get("reference_displayed", False)),
                preserve_analysis=True,
            )
            try:
                self.three_phase_tab.inspector_tabs.select(
                    int(three_state.get("inspector_tab", 0))
                )
            except (TypeError, ValueError, tk.TclError):
                pass
            self.two_phase_models_tab.collection.set_profiles(
                model_profiles, list(model_state.get("displayed", []))
            )
            self.two_phase_models_tab.collection.restore_selection(
                model_state.get("selected", [])
            )
            self.two_phase_models_tab.collection.restore_property_indices(
                model_state.get("properties", model_state.get("selected", []))
            )
            self.two_phase_models_tab.settings.import_state(
                dict(model_state.get("settings", {}))
            )
            self.two_phase_models_tab.plot_panel.clear_model_preprocessed()
            for index, prepared in restored_preprocessed.items():
                self.two_phase_models_tab.plot_panel._model_preprocessed[
                    id(model_profiles[index])
                ] = prepared
            self.two_phase_models_tab.plot_panel.import_state(
                dict(model_state.get("plot", {}))
            )
            try:
                self.two_phase_models_tab.inspector_tabs.select(
                    int(model_state.get("inspector_tab", 0))
                )
            except (TypeError, ValueError, tk.TclError):
                pass
            selected = int(manifest.get("selected_workspace", 0))
            self.notebook.select(min(max(selected, 0), 2))
            self.two_phase_tab.plot_panel.show_profiles(
                self.two_phase_tab.collection.displayed_profiles()
            )
            self.three_phase_tab._refresh_display()
            self.two_phase_models_tab.plot_panel.show_profiles(
                self.two_phase_models_tab.collection.displayed_profiles()
            )
            # Reapply visual workspace state after profile/reference restoration, because
            # drawing the restored data intentionally recalculates automatic axis limits.
            self.two_phase_tab.plot_panel.import_state(dict(two_state.get("plot", {})))
            self.three_phase_tab.plot_panel.import_state(
                dict(three_state.get("plot", {}))
            )
            self.two_phase_models_tab.plot_panel.import_state(
                dict(model_state.get("plot", {}))
            )
            self.two_phase_tab.plot_panel._redraw_results_graph()
            self.three_phase_tab.plot_panel._redraw_results_graph()
            self.two_phase_models_tab.plot_panel._redraw_results_graph()
            for profile in self._all_project_profiles():
                if profile.technique is not self.sas_context.technique:
                    raise ValueError(
                        f"Project technique {self.sas_context.technique.value} does not match profile {profile.name} ({profile.technique.value})."
                    )
            self._refresh_technique_ui()
            self.project_path = Path(path)
            self._update_title()
            self._schedule_autosave()
        except Exception as exc:  # noqa: BLE001
            messagebox.showerror("Open failed", str(exc), parent=self)

    def exit_application(self) -> None:
        if self._has_project_data():
            answer = messagebox.askyesnocancel(
                "Exit MATSAS", "Save the current project before exiting?", parent=self
            )
            if answer is None:
                return
            if answer and not self.save_project():
                return
        self._cancel_autosave()
        self.destroy()

    def _update_title(self) -> None:
        project_name = self.project_path.name if self.project_path else "New project"
        self.title(f"{APP_NAME} · {project_name}")
        if hasattr(self, "status_project"):
            self.status_project.configure(text=project_name)

    def _reset_graphics(self) -> None:
        current = self.nametowidget(self.notebook.select())
        current.plot_panel.reset_views()

    def _maximize(self) -> None:
        try:
            self.state("zoomed")
        except tk.TclError:
            try:
                self.attributes("-zoomed", True)
            except tk.TclError:
                pass
        self.after(_LAYOUT_DEBOUNCE_MS, flush_deferred_canvas_draws)

    def _restore_screen_fit(self) -> None:
        try:
            self.state("normal")
        except tk.TclError:
            pass
        self._fit_to_screen()

    def _toggle_fullscreen(self) -> None:
        self.attributes("-fullscreen", self._fullscreen.get())

    def _toggle_status(self) -> None:
        if self._show_status.get():
            self.status_frame.pack(fill="x")
        else:
            self.status_frame.pack_forget()

    def _show_text_window(self, title: str, text: str) -> None:
        window = tk.Toplevel(self)
        window.title(f"{APP_NAME} · {title}")
        window.geometry("760x620")
        window.minsize(560, 420)
        window.transient(self)
        header = ttk.Frame(window, style="Page.TFrame", padding=(12, 10))
        header.pack(fill="x")
        ttk.Label(header, text=title, font=("Segoe UI Semibold", 11)).pack(side="left")
        body = ttk.Frame(window, style="Page.TFrame", padding=(10, 0, 10, 10))
        body.pack(fill="both", expand=True)
        viewer = tk.Text(
            body,
            wrap="word",
            relief="flat",
            background=PALETTE["panel"],
            foreground=PALETTE["text"],
            font=("Segoe UI", 9),
            padx=12,
            pady=10,
        )
        scroll = ttk.Scrollbar(body, command=viewer.yview)
        viewer.configure(yscrollcommand=scroll.set)
        viewer.pack(side="left", fill="both", expand=True)
        scroll.pack(side="right", fill="y")
        viewer.insert("1.0", text)
        viewer.configure(state="disabled")

    def _read_help(self, filename: str, fallback: str) -> str:
        path = resource_path(filename)
        try:
            return path.read_text(encoding="utf-8")
        except OSError:
            return fallback

    def _model_manual_supplement(self) -> str:
        lines = [
            "# R2026.1 SANS/SAXS workflow, mixture SLD and batch profile-merge supplement",
            "",
            "## SANS and SAXS project technique",
            "",
            "The project-level **Scattering technique** selector is shown prominently above the three workspaces. SANS uses coherent neutron scattering-length density; conventional SAXS uses X-ray scattering-length density derived from electron density or supplied directly. A project cannot silently mix probe types.",
            "",
            "Properties use a probe-matched SLD calculator: **Calculate Neutron SLD** for SANS and **Calculate X-ray SLD** for SAXS. The calculator opens directly on **Pure material** and **Mixture** tabs. Both share the curated material/mineral/fluid/gas library, accept a library name or chemical formula, and keep reference density editable. Use `D` explicitly for deuterium. In **Mixture**, add two or more homogeneous components and choose Volume fraction, Volume %, Mass fraction, or Mass %. Volume inputs are averaged directly; mass inputs are converted to volume fractions using each component density before SLD averaging. The reported component contributions therefore always show the physical volume weighting. Use mixture SLD only for a homogeneous compositional component—not to collapse spatially separate scattering domains into one contrast. The calculator help icon gives representative examples; the complete library, formula syntax, mixture equations, and interpretation guidance are listed in the User Manual.",
            "",
            "Verified absolute intensity is required for invariant-derived fractions and other absolute quantities. Relative or unverified intensity remains usable only for compatible relative/shape analyses. Conventional SAXS is supported away from absorption edges; ASAXS is intentionally outside the production workflow and is blocked when an absorption-edge risk is detected.",
            "",
            "## Data → Properties → Analysis workflow",
            "",
            "The Two-phase Invariant, Three-phase Invariant, and Scattering Models workspaces use the same explicit selection workflow. In Data, **Merge profiles** sits between **Insert profile** and **Apply**. The merge window is self-contained and batch-capable: use **Add sample** for as many samples as needed, then use the direct Import profile buttons to assign complementary Profile A / Profile B inputs for each row (USANS/VSANS/SANS or USAXS/WSAXS/SAXS). Profile A/B are fixed read-only name rectangles, while the equally sized Sample rectangle is white and editable; all three fields use a slightly longer matching width. Tick the rows to process. The Samples title and help icon sit outside the bordered Samples work area, and the Merge settings title sits above its bordered settings area. The Samples area grows only when rows are actually added and supports scrollbar, mouse-wheel, and touchpad scrolling. The five shared settings are tightly grouped in two rows; Reference scale is labelled Profile A/Profile B, and compact dropdowns expand their opened lists to show every option in full. Shared reference/scaling/overlap settings apply to the selected batch. **Merge** computes every selected pair and updates the log-log Q (Å⁻¹) versus I (cm⁻¹) preview with automatic limits; Insert and Export remain disabled until Merge succeeds. **Insert** adds every selected merged result to Data so it behaves like newly imported data and continues through Data → Properties → Analysis. **Export** opens the standard Save As window for each selected merged result; the original writable source format is offered by default and the file-type choices include TXT, DAT, ASCII, CSV, and XLSX. Source profiles remain unchanged. In Data, select one or more imported rows and select **Apply** to send exactly those rows to Properties. The first table column contains square indicators only. Selecting the bare header square selects every imported row, checks every row square, and displays every imported profile in Measured/Compare/Analysed; selecting it again deselects and hides all profiles. Individual row squares remain direct display toggles. **Remove** deletes selected imported profiles; **Clear** clears the selected rows from the active Plot/Properties selection without deleting the imported profiles.",
            "",
            "## Two-phase Invariant",
            "",
            "Import reduced SAS profiles for the selected project technique, select the required rows, select Apply, enter component SLDs and optional pressure/temperature in Properties, then define cut-off/background/Guinier/fractal/Porod settings in Analysis and select Analyse. Export results writes the standard reports plus complete measured arrays, analysed arrays, fit curves, and machine-readable results.",
            "",
            "## Three-phase Invariant",
            "",
            "Load and apply the two-phase reference, import the three-phase profiles, send the required rows to Properties with Apply, provide the three SLDs, then analyse. The reference supplies the constrained two-phase baseline used by the three-phase inversion. Export results includes the reference and every analysed three-phase profile.",
            "",
            "## Scattering Models",
            "",
            "Import one or more profiles, select the rows, select Apply to populate Properties, provide the required SLD/density/state properties, then choose a Model family and Model in Analysis. Only controls relevant to the selected model are shown. Analyse fits the selected rows; Results and Report expose family-specific scalar, distribution, Q-dependent, state-dependent, uncertainty, and diagnostic outputs where available.",
            "",
            "### Available model families and models",
            "",
        ]
        for family in all_family_display_names():
            lines.extend((f"#### {family}", ""))
            for model_name in model_display_names(family):
                record = resolve_model(family, model_name)
                lines.append(f"- **{record.display_name}** — {record.provenance}")
                lines.append(f"  - Validity: {record.validity_domain}")
            lines.append("")
        lines.extend(
            (
                "## Visualisation and annotation controls",
                "",
                "Compare, Measured, Analysed, and Results show live coordinates in the same compact overlay box (x above y). The vertical annotation ribbon provides straight, elbow, and curved lines/arrows, shapes, text/equations, style controls, rotation (90°, 180°, 270°, or custom), layer ordering, delete, and clear controls. Elbow arrows use a true right-angle connector.",
                "",
                "## Scrolling",
                "",
                "Data lists, Properties editors, and Analysis settings support vertical mouse-wheel/touchpad scrolling while the pointer is over their controls; the visible scrollbar remains available as an alternative.",
            )
        )
        return "\n".join(lines)

    def _model_technical_supplement(self) -> str:
        lines = [
            "# R2026.1 SAS architecture, mixture SLD and batch profile-merge technical supplement",
            "",
            "## Shared SAS architecture and probe-dependent contrast",
            "",
            "MATSAS uses one probe-independent SAS analysis core. Geometry, invariant integration, fitting, structure factors, distributions, and real-space analysis are shared. Probe dependence is isolated in the contrast provider.",
            "",
            "For SANS, contrast uses coherent neutron SLD `rho_n`. For conventional SAXS, `rho_X = r_e n_e`, where `r_e` is the classical electron radius and `n_e` is electron density. Two-component intensity/invariant terms therefore use the appropriate `|Delta rho|^2` for the selected project technique.",
            "",
            "ASAXS is not treated as ordinary SAXS: near an absorption edge the atomic factor becomes energy dependent and complex, `f(E)=f0+f'(E)+i f''(E)`. The current production workflow deliberately blocks scalar-SLD analysis when anomalous-scattering treatment may be required.",
            "",
            "Homogeneous mixture SLD is volume-weighted. Mass composition is converted to volume fractions using the supplied component densities before weighting. Complementary-q profile merging is restricted to same-probe profiles with a real overlap. The numerical kernel remains pairwise, while the merge dialog orchestrates any number of selected sample rows atomically over that kernel. Source assignments are stored as explicit profile objects per row and displayed in fixed read-only Profile A/B name fields; the equal-width Sample field remains a white editable name entry. Direct Import profile buttons replace either assignment, while compatible Data profiles can initialise the first row for iterative merging. Samples and Merge settings headings are outside their bordered work areas. Reference scale displays Profile A/Profile B and maps those labels to the unchanged kernel A/B codes; compact settings dropdowns use full-width opened lists. Ordinary merge scaling is multiplicative, uncertainty-weighted blending is the default overlap policy, cached batch results are invalidated by input/settings changes, and full merge provenance is retained. Insert returns all selected merged profiles to Data. Export has no persistent format selector in Merge settings; instead each selected result opens a standard Save As dialog whose default suffix follows the writable source format and whose file-type list provides TXT/DAT/ASCII/CSV/XLSX. The Samples viewport grows with actual row content up to its compact cap and handles mouse-wheel/touchpad scrolling. The preview follows the Measured log-log Q/I convention with automatic limits.",
            "",
            "## Invariant workflows",
            "",
            "For two phases MATSAS uses `Q = 2*pi^2*phi1*phi2*(rho1-rho2)^2` and solves the complementary physical roots subject to the selected branch. For three phases it uses the pairwise contrast invariant with a qualified two-phase reference and reports physically admissible roots, phase fractions, pore saturations, uncertainty, and diagnostic warnings.",
            "",
            "## Complete export contract",
            "",
            "Export results retains the established family-specific reports and additionally writes complete measured arrays (Q, I, dI, dQ), analysed/fitted arrays, model distributions where applicable, and a JSON representation of the complete fitted analysis including settings, scalar results, statistics, covariance/posterior content when present, warnings, and provenance-bearing model state.",
            "",
            "## Registered Scattering Models",
            "",
        ]
        for family in all_family_display_names():
            lines.extend((f"### {family}", ""))
            for model_name in model_display_names(family):
                record = resolve_model(family, model_name)
                unit_text = ", ".join(
                    f"{key}: {value}" for key, value in record.units.items()
                ) or "model-specific dimensionless/declared units"
                settings = ", ".join(record.settings_schema) or "none"
                results = ", ".join(record.result_schema) or "common result schema"
                compatibility = ", ".join(record.compatibility_flags) or "none"
                lines.extend(
                    (
                        f"#### {record.display_name}",
                        "",
                        f"- Registry ID: `{record.model_id}`",
                        f"- Numerical engine: `{record.engine}`",
                        f"- Scientific basis: {record.provenance}",
                        f"- Validity domain: {record.validity_domain}",
                        f"- Settings schema: {settings}",
                        f"- Result schema: {results}",
                        f"- Units: {unit_text}",
                        f"- Compatibility flags: {compatibility}",
                        "",
                    )
                )
        inventory = self._read_help("MODEL_INVENTORY_R2026_2.md", "").strip()
        if inventory:
            lines.extend(
                (
                    "# Detailed porous-media model inventory",
                    "",
                    inventory,
                )
            )
        return "\n".join(lines)

    def _show_manual(self) -> None:
        manual = self._read_help(
            "MANUAL.md",
            "The MATSAS user manual is unavailable in this installation.",
        )
        manual = manual.rstrip() + "\n\n" + self._model_manual_supplement()
        FormattedHelpWindow(
            self,
            "User manual",
            manual,
        )

    def _show_technical_details(self) -> None:
        technical = self._read_help(
            "TECHNICAL_DETAILS.md",
            "Technical documentation is unavailable in this installation.",
        )
        technical = (
            technical.rstrip()
            + "\n\n"
            + self._model_technical_supplement()
        )
        FormattedHelpWindow(
            self,
            "Technical details",
            technical,
        )

    def _show_about(self) -> None:
        text = (
            f"{APP_NAME}\nRelease {APP_RELEASE}\n{APP_RELEASE_DATE}\n\n"
            f"Developer: {APP_DEVELOPER}\n\n"
            "MATSAS is a desktop environment for reduced one-dimensional small-angle scattering analysis "
            "with qualified conventional SANS and SAXS workflows. It combines probe-aware contrast, two-component "
            "and three-component invariants, scattering models, contrast-series analysis, real-space tools, "
            "background correction, fitting, uncertainty, and report generation.\n\n"
            "SANS uses coherent neutron scattering-length density; conventional SAXS uses X-ray/electron-density "
            "contrast. ASAXS is intentionally outside the current production scope.\n\n"
            "The application, executable, taskbar, and document branding use the official MATSAS logo."
        )
        self._show_text_window("About MATSAS", text)


def run() -> None:
    _set_windows_app_user_model_id()
    app = SANSApplication()
    app.mainloop()
