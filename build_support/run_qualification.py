from __future__ import annotations

import shutil
import subprocess
import sys

SCIENTIFIC_TESTS = [
    "tests/test_analysis.py",
    "tests/test_reports.py",
    "tests/test_pdsp.py",
    "tests/test_shape_models.py",
    "tests/test_joint_aspect_ratio.py",
]
GUI_TESTS = [
    "tests/test_gui_batch.py::test_two_phase_multiselection_metadata_and_analysis",
    "tests/test_gui_batch.py::test_three_phase_multiselection_analysis",
    "tests/test_gui_batch.py::test_toolbar_order",
    "tests/test_gui_batch.py::test_display_all_keeps_plot_and_properties_selection_independent",
    "tests/test_gui_batch.py::test_analysis_actions_are_at_bottom",
    "tests/test_gui_batch.py::test_all_displayed_profiles_show_their_fit_curves",
    "tests/test_gui_batch.py::test_plot_checkboxes_create_additive_batch_selection",
    "tests/test_gui_batch.py::test_three_phase_show_all_populates_every_data_row",
    "tests/test_gui_batch.py::test_analyze_selected_automatically_displays_selected_batch",
    "tests/test_gui_batch.py::test_toolbar_groups_use_visual_separators_and_local_tooltips",
    "tests/test_gui_batch.py::test_formatted_help_viewer_renders_structure_and_equation",
    "tests/test_gui_batch.py::test_application_title_shows_only_matsas_2_brand",
    "tests/test_gui_batch.py::test_samples_tabs_headers_counts_and_drag_sort",
    "tests/test_gui_batch.py::test_data_clipboard_round_trip_and_bottom_actions",
    "tests/test_gui_batch.py::test_plot_display_options_control_fits_labels_and_legend",
    "tests/test_gui_batch.py::test_results_and_help_zoom_percentages_update",
    "tests/test_gui_batch.py::test_focus_elements_removed_from_buttons_and_tabs",
    "tests/test_gui_batch.py::test_save_data_uses_active_view_content",
    "tests/test_gui_batch.py::test_toolbar_status_area_is_coordinate_only",
    "tests/test_gui_batch.py::test_project_round_trip_preserves_sample_order",
    "tests/test_gui_batch.py::test_release_26_labels_controls_and_black_plot_boxes",
    "tests/test_gui_batch.py::test_sample_and_properties_counts_are_opposed_and_columns_fit",
    "tests/test_gui_batch.py::test_black_checkbox_widget_and_popup_toggle",
    "tests/test_gui_batch.py::test_toolbar_tooltips_are_brief_and_icons_are_24px",
    "tests/test_gui_batch.py::test_manual_zoom_entry_and_result_zoom_entry_clamp",
    "tests/test_gui_batch.py::test_export_results_uses_user_chosen_folder_and_data_initialdir",
    "tests/test_gui_batch.py::test_windows_app_identity_helper_is_present",
    "tests/test_gui_batch.py::test_release_27_fit_labels_are_single_per_type_and_larger",
    "tests/test_gui_batch.py::test_release_27_popup_controls_and_graph_editor",
    "tests/test_gui_batch.py::test_release_27_denoising_controls_and_plain_fit_headers",
    "tests/test_gui_batch.py::test_release_2026_2_cutoff_note_and_denoising_entries_are_active",
    "tests/test_gui_batch.py::test_empty_and_unanalysed_axes_use_initial_limits_without_constraining_measured_data",
    "tests/test_gui_batch.py::test_release_2026_2_popup_is_embedded_and_anchored_below_icon",
    "tests/test_gui_batch.py::test_release_2026_3_range_transparency_and_advanced_style_options",
    "tests/test_gui_batch.py::test_release_2026_3_about_and_label_popup_wording",
    "tests/test_gui_batch.py::test_release_2026_2_official_logo_assets_are_embedded",
    "tests/test_gui_batch.py::test_release_2026_2_project_preserves_graph_style",
    "tests/test_gui_batch.py::test_results_graph_tab_and_report_tab_are_professional_workspace_views",
    "tests/test_gui_batch.py::test_results_graph_plots_selected_result_against_selected_property",
    "tests/test_gui_batch.py::test_live_graph_coordinates_are_visible_at_toolbar_right",
    "tests/test_gui_batch.py::test_results_selectors_are_compact_but_keep_full_choice_labels",
    "tests/test_gui_batch.py::test_results_toolbar_uses_responsive_overflow_for_hidden_tools",
    "tests/test_gui_batch.py::test_results_origin_style_annotation_ribbon_and_persistent_annotations",
    "tests/test_gui_batch.py::test_workspace_graph_tabs_restore_original_compact_headers",
    "tests/test_gui_batch.py::test_results_origin_assets_and_vertical_overflow_are_compact",
    "tests/test_gui_batch.py::test_shared_axes_titles_legend_and_logo_controls_are_advanced",
    "tests/test_gui_batch.py::test_results_vertical_ribbon_uses_horizontal_overflow_for_hidden_tools",
    "tests/test_gui_batch.py::test_results_coordinates_overlay_icons_without_reducing_toolbar_capacity",
    "tests/test_gui_batch.py::test_results_text_is_entered_directly_at_graph_click",
    "tests/test_gui_batch.py::test_results_equations_styles_and_annotation_layering",
    "tests/test_gui_batch.py::test_project_round_trip_restores_completed_analysis_and_workspace_state",
    "tests/test_gui_batch.py::test_project_round_trip_preserves_reference_analysis",
    "tests/test_gui_batch.py::test_overflow_menus_show_icons_before_tool_names",
    "tests/test_gui_batch.py::test_arrow_tools_are_complete_functional_and_style_selectable",
    "tests/test_gui_batch.py::test_annotation_ribbons_are_available_on_compare_measured_and_analysed",
    "tests/test_gui_batch.py::test_gui5_results_clipboard_actions_support_native_text_and_images",
    "tests/test_gui_batch.py::test_gui5_compare_measured_analysed_clipboard_actions_support_text_and_images",
    "tests/test_pdsp_gui.py::test_two_phase_models_tab_has_requested_workflow_and_defaults",
    "tests/test_pdsp_gui.py::test_density_properties_are_applied_to_model_profiles",
    "tests/test_pdsp_gui.py::test_application_adds_two_phase_models_after_three_phase",
    "tests/test_pdsp_gui.py::test_model_analysis_project_record_round_trip",
    "tests/test_pdsp_gui.py::test_complete_model_project_round_trip_preserves_fit_and_workspace",
    "tests/test_pdsp_gui.py::test_shape_model_selector_dynamic_settings",
    "tests/test_pdsp_gui.py::test_non_spherical_model_project_round_trip",
    "tests/test_pdsp_gui.py::test_joint_aspect_covariance_project_round_trip",
    "tests/test_pdsp_gui.py::test_unified_analysis_controls_are_scrollable_consistent_and_model_specific",
    "tests/test_pdsp_gui.py::test_two_phase_models_use_mother_views_and_unified_results",
    "tests/test_pdsp_gui.py::test_distribution_basis_controls_dynamic_labels_and_initialisation",
    "tests/test_pdsp_gui.py::test_fitting_algorithm_shows_only_applicable_controls",
    "tests/test_pdsp_gui.py::test_diameter_basis_round_trips_in_settings_and_drives_results_axis",
    "tests/test_pdsp_gui.py::test_gui4_resizable_inspector_is_bounded_and_shared",
    "tests/test_pdsp_gui.py::test_gui4_all_left_panel_comboboxes_keep_full_popdown",
    "tests/test_pdsp_gui.py::test_gui5_full_dropdown_expands_the_real_popdown_window",
    "tests/test_pdsp_gui.py::test_gui4_preprocessing_is_automatic_and_help_is_collapsible",
    "tests/test_pdsp_gui.py::test_gui4_model_and_algorithm_notes_are_icon_toggled",
]


def _run_pytest(test_args: list[str], *, gui: bool) -> int:
    pytest_command = [sys.executable, "-m", "pytest", "-q", *test_args]
    if gui and sys.platform.startswith("linux") and shutil.which("xvfb-run"):
        command = ["xvfb-run", "-a", *pytest_command]
    else:
        command = pytest_command
    return subprocess.run(command, check=False).returncode


def main() -> int:
    print("\n=== Scientific and report qualification ===", flush=True)
    result = _run_pytest(SCIENTIFIC_TESTS, gui=False)
    if result:
        return result

    total = len(GUI_TESTS)
    for index, nodeid in enumerate(GUI_TESTS, start=1):
        print(
            f"\n=== GUI qualification {index}/{total}: {nodeid.split('::')[-1]} ===",
            flush=True,
        )
        result = _run_pytest([nodeid], gui=True)
        if result:
            return result

    print("\nAll qualification tests passed.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
