"""Single run: the picked spectrum annotated with a peptide the user types,
to check a sequence the search did not report or compare two candidates."""
import hashlib

import streamlit as st
from openms_insight import LinePlot, SequenceView, StateManager

from src.common.plot_style import spectrum_styling
from src.common.results_helpers import get_run_params, search_tolerances
from src.viewer import annotate, run_files
from src.viewer.scope import heading, scoped
from src.viz.identification import annotated_spectrum, peptide_sequence_view


def render(ctx) -> None:
    run = run_files.shown(ctx)
    if run is None:
        return
    head = heading()
    title = head.get("title", "Annotate a spectrum")
    scan = run_files.state(ctx).get_selection("scan")
    if scan is None:
        st.markdown(f"**{title}**", help=head.get("help"))
        st.info("Pick an MS2 spectrum in the scan table, the chromatogram or the peak map.")
        return
    tables = run.tables()
    row = tables["scans"].filter(tables["scans"]["index"] == int(scan))
    if not row.height or row["MSLevel"][0] < 2:
        st.markdown(f"**{title}**", help=head.get("help"))
        st.info("The picked spectrum is an MS1 spectrum. Pick an MS2 spectrum to annotate it with a peptide.")
        return

    left, right = st.columns([4, 1])
    text = left.text_input(
        "Peptide", key=scoped(f"file_annotate_peptide_{run.stem}"),
        placeholder="e.g. PEPTM(Oxidation)IDEK", help=(
            "The peptide to match against the spectrum, in OpenMS notation: modifications in brackets after "
            "their residue, by name or mass, such as M(Oxidation), C(Carbamidomethyl), S(Phospho) or K(+42.011)."
        ),
    )
    start, highest, charge_note = annotate.default_charge(tables["scans"], scan)
    charge = right.number_input(
        "Charge", min_value=1, max_value=highest, step=1, key=scoped(f"file_annotate_charge_{run.stem}_{scan}"),
        value=start,
        help="The precursor charge; fragments up to this charge minus one are matched.",
    )
    if charge_note:
        st.caption(charge_note)
    if not text.strip():
        st.caption(f"Scan {row['Scan'][0]} at {row['RT'][0] / 60:.2f} min: type a peptide to annotate it.")
        return
    try:
        sequence, mass = annotate.parse_peptide(text)
    except ValueError as error:
        st.warning(str(error))
        return

    precursor_mz = row["PrecursorMZ"][0] if "PrecursorMZ" in row.columns else None
    error = annotate.precursor_error(mass, precursor_mz, int(charge))
    note = f"Scan {row['Scan'][0]} at {row['RT'][0] / 60:.2f} min. Peptide mass {mass:.4f} Da"
    if error is not None:
        note += f", {error:+.1f} ppm from the recorded precursor m/z at charge {int(charge)}+"
        if abs(error) > 50:
            note += " (another isotope or charge, or a different peptide)"
    st.caption(note + ".")

    tolerances = search_tolerances(get_run_params(ctx.workspace, ctx.run_id))
    tolerance, ppm = tolerances["fragment"], tolerances["fragment_ppm"]
    digest = hashlib.md5(f"{sequence}|{charge}|{scan}|{tolerance}|{ppm}".encode()).hexdigest()[:12]
    state = StateManager(scoped(f"file_annotate_{run.stem}"))
    state.set_selection("identification", 0)
    state.set_selection("file", 0)
    state.set_selection("spectrum", int(scan))
    view = SequenceView(
        cache_id=run.cache_id(f"annotate_{digest}"), cache_path=str(run.cache_dir),
        sequence_data=annotate.sequence_frame(sequence, int(charge), int(scan)),
        peaks_data=annotate.peak_frame(tables["peaks"], int(scan)),
        **peptide_sequence_view.settings(tolerance, ppm),
    )
    seq_key = scoped(f"file_annotate_seq_{run.stem}")
    view(key=seq_key, state_manager=state, height=300)
    plot = LinePlot.from_sequence_view(
        view, cache_id=run.cache_id(f"annotate_plot_{digest}"), cache_path=str(run.cache_dir),
        **annotated_spectrum.settings(styling=spectrum_styling(), title=title),
    )
    plot(key=scoped(f"file_annotate_plot_{run.stem}"), state_manager=state, height=380,
         sequence_view_key=seq_key, help=head.get("help"))
