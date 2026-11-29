"""
Page 2: Results - Sortable Table with All Models

Displays full analysis results with sorting, filtering, and export capabilities.
"""

import streamlit as st
import os
import sys
from pathlib import Path
from typing import Optional

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from core.scanner import AF3Scanner
from core.utils import TABLE_H, format_score, calculate_confidence_tier, tier_color, split_prediction_name, normalize_cache_records
from core.alphajudge_scores import has_alphajudge

# The three roles a scored chain pair can have
PAIR_ROLES = ['bait-prey', 'bait-bait', 'prey-prey']

# Results column for AlphaJudge's interface_meta_score; clicking one of its
# cells opens all AlphaJudge metrics of that model
AJ_COL = 'AJ Interface Score'
# Definitions of every AlphaJudge metric
AJ_SCORES_URL = "https://github.com/KosinskiLab/AlphaJudge/blob/main/SCORES.md"
AJ_HELP = ("AJ Interface Score = AlphaJudge interface_meta_score: mean of 11 interface metrics (LIS, ipSAE, pDockQ2, "
           "iptm, ranking score, interface PAE, pDockQ, shape complementarity, H-bonds, "
           "solvation energy, contact probability), each as a percentile against real "
           "interfaces. Includes iptm and the AF ranking score, so it is not independent of "
           "them. '-' = not run, AF2 model without PAE, or no interface within 8 Å. "
           "Click a cell for all AlphaJudge metrics.")


def _aj_rows_ordered(record: dict, chains: str = None) -> list:
    """AlphaJudge rows of a record; the interface of `chains` (e.g. 'A:B') first."""
    rows = list(record.get('alphajudge') or [])
    if chains:
        want = frozenset(chains.split(':'))
        rows.sort(key=lambda r: frozenset(str(r.get('interface', '')).split('_')) != want)
    return rows


# st.dialog needs Streamlit >= 1.37; on older versions the metrics are shown
# below the table instead
_aj_dialog = (st.dialog("AlphaJudge metrics", width="large") if hasattr(st, "dialog")
              else (lambda f: f))


@_aj_dialog
def _show_alphajudge_dialog(record: dict, chains: str, title: str):
    """All AlphaJudge metrics of one model (Results dialog)."""
    st.markdown(f"**{title}**")
    render_alphajudge_metrics(record, chains, pair_note="the pair of the clicked row")


def render_alphajudge_metrics(record: dict, chains: str = None, pair_note: str = "the selected pair",
                              key: str = None):
    """All AlphaJudge metrics of one model: one column per interface (the
    interface of `chains` first), CSV download. Used by the Results dialog and
    the AlphaJudge tab of Detailed Analysis."""
    import pandas as pd
    if not has_alphajudge(record):
        st.info("AlphaJudge was not run for this model. Tick 'Run AlphaJudge' on the Analyze "
                "step.")
        return
    rows = _aj_rows_ordered(record, chains)
    if not rows:
        st.info(record.get('alphajudge_error')
                or "AlphaJudge found no interface in this model (no inter-chain contact within 8 Å).")
        return
    df = pd.DataFrame(rows)
    in_rows = chains and frozenset(chains.split(':')) == frozenset(
        str(rows[0].get('interface', '')).split('_'))
    st.markdown(f"📖 [What each metric means (AlphaJudge SCORES.md)]({AJ_SCORES_URL})")
    st.caption("One column per interface"
               + (f"; {chains.replace(':', '_')} is {pair_note}." if in_rows else "."))
    shown = df.drop(columns=[c for c in ('jobs', 'model_used') if c in df.columns])
    shown = shown.set_index('interface').T if 'interface' in shown.columns else shown.T
    shown.index.name = 'metric'
    # Mixed text/number columns: show as text (4 significant digits) so Arrow
    # accepts them; the CSV keeps full precision
    def _cell(v):
        if v is None or (isinstance(v, float) and v != v):
            return '-'
        return f"{v:.4g}" if isinstance(v, float) else str(v)
    st.dataframe(shown.map(_cell), width='stretch', height=600)
    model = rows[0].get('model_used') or 'model'
    st.download_button("Download CSV", df.to_csv(index=False),
                       file_name=f"{rows[0].get('jobs') or 'prediction'}_{model}_alphajudge.csv",
                       mime="text/csv", key=key)


def show_results(project_path: str, af3_folder: str):
    """Display the Results page."""

    st.header("📊 Analysis Results")

    if st.button("← Back: Load Data"):
        st.session_state['_navigate_to'] = "1. Load Data"
        st.rerun()

    if not os.path.isdir(af3_folder):
        st.error(f"AF3 folder not found: {af3_folder}")
        return

    # Load cached analysis or scan
    cache_file = Path(af3_folder) / "af3_app_all_models_analysis.json"

    if cache_file.exists():
        st.success(f"✓ Found cached analysis: {cache_file}")
        import json
        with open(cache_file, 'r') as f:
            analysis_results = json.load(f)
        # Backfill iptm/ptm/ranking_score on legacy caches that stored
        # only the combined iptm_ptm score
        normalize_cache_records(analysis_results)
    else:
        st.warning("⚠️ No cached analysis found. Run full analysis on the Analyze step for per-model metrics including ipSAE.")

        # Quick scan with summary data for a basic overview
        try:
            from core.scanner import load_prediction_data
            scanner = AF3Scanner(Path(af3_folder))
            predictions = scanner.scan()
            scanner.load_all()  # reads summary_confidences.json + ranking_scores.csv

            # Build results from summary data (one row per prediction, top-ranked only)
            analysis_results = []
            for pred in scanner.predictions:
                if 'iptm' not in pred:
                    continue
                analysis_results.append({
                    'prediction_name': pred['name'],
                    'bait': pred['bait'],
                    'prey': pred['prey'],
                    'seed': 0,
                    'sample': 0,
                    'is_top_ranked': True,
                    'iptm': pred.get('iptm', 0),
                    'ptm': pred.get('ptm', 0),
                    'ranking_score': pred.get('ranking_score', 0),
                    'ipsae': None,  # Not calculated yet
                    'interface_plddt': None,
                    'contacts_pae3': None,
                    'contacts_pae5': None,
                    'contacts_pae8': None,
                    'fraction_disordered': pred.get('fraction_disordered', 0),
                    'has_full_analysis': False
                })
        except Exception as e:
            st.error(f"Error loading results: {e}")
            return

    # Filters
    st.subheader("🔍 Filters")
    col1, col2, col3, col4 = st.columns(4)

    with col1:
        confidence_filter = st.selectbox(
            "Confidence:",
            ["All", "High", "Medium", "Low", "Very Low"]
        )

    with col2:
        iptm_range = st.slider(
            "iPTM Range:",
            min_value=0.0, max_value=1.0,
            value=(0.0, 1.0)
        )

    with col3:
        model_filter = st.radio("Models:", ["All models", "Top-ranked only"],
                                horizontal=True, label_visibility="collapsed")

    # AlphaJudge column only when it was run for at least one model
    has_aj = any(has_alphajudge(r) for r in analysis_results)

    with col4:
        sort_by = st.selectbox(
            "Sort by:",
            ["ipSAE", "iPTM", "ranking_score", "interface_plddt", "contacts_pae5"]
            + ([AJ_COL] if has_aj else [])
        )

    # Apply filters
    filtered_results = analysis_results

    if confidence_filter != "All":
        def get_tier(r):
            if r.get('ipsae') is not None:
                return calculate_confidence_tier(r['iptm'], r['ipsae'])
            return calculate_confidence_tier(r['iptm'])

        filtered_results = [r for r in filtered_results if get_tier(r) == confidence_filter]

    if iptm_range != (0.0, 1.0):
        filtered_results = [
            r for r in filtered_results
            if iptm_range[0] <= (r.get('iptm') or 0) <= iptm_range[1]
        ]

    if model_filter == "Top-ranked only":
        filtered_results = [r for r in filtered_results if r.get('is_top_ranked', False)]

    # Resolve gene names FIRST so we can use them everywhere
    import pandas as pd
    if 'gene_name_cache' not in st.session_state:
        st.session_state['gene_name_cache'] = {}
    gene_cache = st.session_state['gene_name_cache']

    unique_accs = set()
    for r in filtered_results:
        bait_acc, prey_acc = split_prediction_name(r['prediction_name'])
        if bait_acc:
            unique_accs.add(bait_acc)
        if prey_acc:
            unique_accs.add(prey_acc)

    missing_accs = [acc for acc in unique_accs if acc not in gene_cache]
    if missing_accs:
        from core.utils import fetch_gene_names_batch
        try:
            with st.spinner(f"Fetching gene names for {len(missing_accs)} proteins from UniProt..."):
                new_genes = fetch_gene_names_batch(missing_accs)
            gene_cache.update(new_genes)
        except Exception:
            st.warning("Could not fetch gene names from UniProt.")

    def _pred_label(pred_name):
        """Turn 'q9bw83_and_q9ujt0' into 'IFT27 × TUBE1 (Q9BW83 × Q9UJT0)'."""
        bait_acc, prey_acc = split_prediction_name(pred_name)
        if prey_acc:
            bait_gene = gene_cache.get(bait_acc, '')
            prey_gene = gene_cache.get(prey_acc, '')
            if bait_gene and prey_gene:
                return f"{bait_gene} × {prey_gene}"
            elif bait_gene:
                return f"{bait_gene} × {prey_acc}"
            else:
                return f"{bait_acc} × {prey_acc}"
        return pred_name

    # Display results count
    st.caption(f"Showing {len(filtered_results)} models from {len(set(r['prediction_name'] for r in filtered_results))} predictions")

    # Implement actual sorting
    sort_column_map = {
        "ipSAE": "ipsae",
        "iPTM": "iptm",
        "ranking_score": "ranking_score",
        "interface_plddt": "interface_plddt",
        "contacts_pae5": "contacts_pae5",
        AJ_COL: "interface_meta_score",
    }
    sort_key = sort_column_map.get(sort_by, "iptm")
    filtered_results = sorted(filtered_results, key=lambda r: r.get(sort_key) or 0, reverse=True)

    # AlphaPulldown (AF2-multimer) rows have no PAE-filtered contacts but do carry
    # a spatial Cβ–Cβ count. Surface it as an extra column so AP-only datasets
    # aren't left with empty contact columns. AF3-only datasets keep the old layout.
    has_spatial = any(r.get('contacts_spatial') is not None for r in filtered_results)

    # Complexes with more than two chains: interface metrics cover only the
    # scored pair, so show which pair and that pair's own iPTM.
    multi_chain = [r for r in filtered_results if (r.get('n_chains') or 0) > 2]

    # Records with several scored chain pairs enable the per-pair view and
    # the 'Chain pairs' Excel sheet.
    multi_pair = any(len(r.get('pairs') or []) > 1 for r in filtered_results)

    # Optional one-row-per-chain-pair view (only when pairs were scored per pair)
    pair_view = st.toggle("One row per chain pair") if multi_pair else False
    selected_roles = []
    if pair_view:
        selected_roles = st.multiselect("Roles:", PAIR_ROLES, default=['bait-prey'])

    def _row_labels(r):
        """Bait/prey/model labels shared by the per-model and per-pair tables."""
        model_label = "Top" if r.get('is_top_ranked') else f"s{r['seed']}-m{r['sample']}"
        bait_acc, prey_acc = split_prediction_name(r['prediction_name'])
        bait_gene = gene_cache.get(bait_acc, '')
        prey_gene = gene_cache.get(prey_acc, '')
        bait_label = f"{bait_gene} ({bait_acc})" if bait_gene else bait_acc
        prey_label = f"{prey_gene} ({prey_acc})" if prey_gene else prey_acc
        return bait_label, prey_label, model_label

    def _fmt_contact(value):
        return int(value) if value is not None else "-"

    def _fmt_score(value):
        return format_score(value) if value is not None else "-"

    # Default view: one row per model showing the summary pair. Always built;
    # also used for the Excel 'Models' sheet when the per-pair view is active.
    display_data = []
    # Keep mapping from display row index to prediction name, and to the
    # record and chain pair (for the AlphaJudge dialog)
    row_to_pred = []
    row_to_rec = []
    for r in filtered_results:
        bait_label, prey_label, model_label = _row_labels(r)

        row_to_pred.append(r['prediction_name'])
        row_to_rec.append((r, r.get('chain_pair')))
        row = {
            'Bait': bait_label,
            'Prey': prey_label,
            'Model': model_label,
        }
        if multi_chain:
            n = r.get('n_chains') or 0
            row['Chains'] = f"{r['chain_pair']} of {n}" if r.get('chain_pair') and n > 2 else (r.get('chain_pair') or "-")
            row['Role'] = r.get('pair_role') or "-"
        row['iPTM'] = format_score(r['iptm'])
        if multi_chain:
            row['Pair iPTM'] = format_score(r['pair_iptm']) if r.get('pair_iptm') is not None else "-"
        row.update({
            'ipSAE': format_score(r.get('ipsae')) if r.get('ipsae') is not None else "-",
        })
        if has_aj:
            row[AJ_COL] = _fmt_score(r.get('interface_meta_score'))
        row.update({
            'Ranking Score': format_score(r['ranking_score']),
            'iPLDDT': format_score(r.get('interface_plddt')) if r.get('interface_plddt') is not None else "-",
            'PAE≤3': _fmt_contact(r.get('contacts_pae3')),
            'PAE≤5': _fmt_contact(r.get('contacts_pae5')),
            'PAE≤8': _fmt_contact(r.get('contacts_pae8')),
        })
        if has_spatial:
            row['Cβ≤8'] = _fmt_contact(r.get('contacts_spatial'))
        display_data.append(row)

    models_df = pd.DataFrame(display_data)

    df = models_df
    if pair_view:
        # One row per scored chain pair: metrics from the pair entry, iPTM,
        # Ranking Score, Model, Bait and Prey from the record.
        pair_entries = []
        for r in filtered_results:
            bait_label, prey_label, model_label = _row_labels(r)
            for p in (r.get('pairs') or []):
                if selected_roles and p.get('role') not in selected_roles:
                    continue
                pair_entries.append((r, p, bait_label, prey_label, model_label))

        # Same sort choice as the model table, applied to the pair values
        # (ipSAE, iPLDDT and contacts are pair-level; iPTM and Ranking Score
        # are whole-complex record values)
        def _pair_sort_value(entry):
            rec, pair = entry[0], entry[1]
            if sort_key in ('ipsae', 'interface_plddt', 'contacts_pae5', 'interface_meta_score'):
                return pair.get(sort_key) or 0
            return rec.get(sort_key) or 0

        pair_entries.sort(key=_pair_sort_value, reverse=True)

        pair_rows = []
        pair_row_to_pred = []
        pair_row_to_rec = []
        for rec, p, bait_label, prey_label, model_label in pair_entries:
            pair_row_to_pred.append(rec['prediction_name'])
            pair_row_to_rec.append((rec, p.get('chains')))
            row = {
                'Bait': bait_label,
                'Prey': prey_label,
                'Model': model_label,
                'Chains': p.get('chains') or "-",
                'Role': p.get('role') or "-",
                'iPTM': format_score(rec['iptm']),
                'Pair iPTM': _fmt_score(p.get('pair_iptm')),
                'ipSAE': _fmt_score(p.get('ipsae')),
                'ipSAE A>B': _fmt_score(p.get('ipsae_ab')),
                'ipSAE B>A': _fmt_score(p.get('ipsae_ba')),
            }
            if has_aj:
                row[AJ_COL] = _fmt_score(p.get('interface_meta_score'))
            row.update({
                'Ranking Score': format_score(rec['ranking_score']),
                'iPLDDT': _fmt_score(p.get('interface_plddt')),
                'PAE≤3': _fmt_contact(p.get('contacts_pae3')),
                'PAE≤5': _fmt_contact(p.get('contacts_pae5')),
                'PAE≤8': _fmt_contact(p.get('contacts_pae8')),
            })
            if has_spatial:
                row['Cβ≤8'] = _fmt_contact(p.get('contacts_spatial'))
            pair_rows.append(row)

        df = pd.DataFrame(pair_rows)
        row_to_pred = pair_row_to_pred
        row_to_rec = pair_row_to_rec

    # All scored pairs of all filtered models (no role filter), for the
    # Excel 'Chain pairs' sheet
    chain_pairs_df = None
    if multi_pair:
        has_pair_spatial = has_spatial or any(
            p.get('contacts_spatial') is not None
            for r in filtered_results
            for p in (r.get('pairs') or [])
        )
        pair_export_rows = []
        for r in filtered_results:
            bait_label, prey_label, model_label = _row_labels(r)
            for p in (r.get('pairs') or []):
                export_row = {
                    'Bait': bait_label,
                    'Prey': prey_label,
                    'Model': model_label,
                    'Chains': p.get('chains') or "-",
                    'Role': p.get('role') or "-",
                    'Entities': p.get('entities') or "-",
                    'Bait chains': ', '.join(r.get('bait_chains') or []),
                    'ipSAE': _fmt_score(p.get('ipsae')),
                    'ipSAE A>B': _fmt_score(p.get('ipsae_ab')),
                    'ipSAE B>A': _fmt_score(p.get('ipsae_ba')),
                }
                if has_aj:
                    export_row[AJ_COL] = _fmt_score(p.get('interface_meta_score'))
                export_row.update({
                    'Pair iPTM': _fmt_score(p.get('pair_iptm')),
                    'iPLDDT': _fmt_score(p.get('interface_plddt')),
                    'PAE≤3': _fmt_contact(p.get('contacts_pae3')),
                    'PAE≤5': _fmt_contact(p.get('contacts_pae5')),
                    'PAE≤8': _fmt_contact(p.get('contacts_pae8')),
                })
                if has_pair_spatial:
                    export_row['Cβ≤8'] = _fmt_contact(p.get('contacts_spatial'))
                pair_export_rows.append(export_row)
        chain_pairs_df = pd.DataFrame(pair_export_rows)

    # Every AlphaJudge row (one per model and interface) for the 'AlphaJudge' sheet
    alphajudge_df = None
    if has_aj:
        aj_rows = []
        for r in filtered_results:
            bait_label, prey_label, model_label = _row_labels(r)
            for aj in (r.get('alphajudge') or []):
                aj_rows.append({'Bait': bait_label, 'Prey': prey_label, 'Model': model_label, **aj})
        if aj_rows:
            alphajudge_df = pd.DataFrame(aj_rows)

    # Models whose PAE file existed but could not be used (AF2 input)
    warned = [r for r in filtered_results if r.get('warning')]
    if warned:
        st.warning(f"{len(warned)} model(s) were analysed without PAE because their PAE "
                   f"file could not be used. First: {warned[0].get('prediction_name', '')}: "
                   f"{warned[0]['warning']}")
    if has_spatial:
        st.caption("Cβ≤8 = spatial Cβ–Cβ contacts < 8 Å (AlphaPulldown / AF2-multimer; no PAE filter).")
    if multi_chain:
        n_preds = len({r['prediction_name'] for r in multi_chain})
        info_text = (
            f"{n_preds} prediction(s) have more than two protein chains. Every chain pair is scored. "
            "In the one-row-per-model view, ipSAE, iPLDDT, contacts and Pair iPTM are for the summary "
            "pair: the bait-prey pair with the highest ipSAE (bait chains: chain A and its copies; "
            "with _with_ in the folder name all chains except the last protein; or as set on the "
            "Analyze page). iPTM is for the whole complex."
        )
        bait_override = next((r.get('bait_override') for r in filtered_results if r.get('bait_override')), None)
        if bait_override:
            info_text += f" Bait chains overridden: {bait_override}"
        st.info(info_text)

    # Display with row selection — click a row to go to Detailed Analysis
    st.caption("Click a row to select it for detailed analysis"
               + (f"; click an {AJ_COL} cell for all AlphaJudge metrics of that model" if has_aj else ""))
    table_key = "results_pairs_table" if pair_view else "results_table"
    table_args = dict(
        width='stretch',
        hide_index=True,
        height=TABLE_H,
        on_select="rerun",
        column_config={
            "Model": st.column_config.TextColumn(width="small"),
            "Chains": st.column_config.TextColumn(width="small"),
            "Role": st.column_config.TextColumn(width="small"),
            "PAE≤3": st.column_config.NumberColumn(width="small"),
            "PAE≤5": st.column_config.NumberColumn(width="small"),
            "PAE≤8": st.column_config.NumberColumn(width="small"),
            "Cβ≤8": st.column_config.NumberColumn(width="small"),
            AJ_COL: st.column_config.TextColumn(help=AJ_HELP),
        },
        key=table_key
    )
    event = None
    if has_aj:
        # Cell selection (newer Streamlit) lets a click on an AJ cell open the
        # dialog; older versions keep row selection and the button below
        try:
            event = st.dataframe(df, selection_mode=["single-row", "single-cell"], **table_args)
        except Exception:
            event = None
    if event is None:
        event = st.dataframe(df, selection_mode="single-row", **table_args)

    def _open_aj_dialog(row_idx):
        rec, chains = row_to_rec[row_idx]
        _, _, model_label = _row_labels(rec)
        title = f"{_pred_label(rec['prediction_name'])}, model {model_label}"
        if chains:
            title += f", chains {chains}"
        _show_alphajudge_dialog(rec, chains, title)

    # Handle row selection; a clicked cell selects its row too
    selection = event.selection if event and event.selection else None
    selected_rows = list(selection.rows) if selection else []
    selected_cells = list(getattr(selection, 'cells', None) or []) if selection else []
    if selected_cells and not selected_rows:
        selected_rows = [selected_cells[0][0]]

    # AlphaJudge dialog: open once per clicked cell, not again on later reruns
    clicked = selected_cells[0] if selected_cells else None
    if clicked and clicked[1] == AJ_COL and clicked[0] < len(row_to_rec):
        dialog_for = (table_key, clicked[0])
        if st.session_state.get('_detail_aj_dialog_for') != dialog_for:
            st.session_state['_detail_aj_dialog_for'] = dialog_for
            _open_aj_dialog(clicked[0])
    else:
        st.session_state.pop('_detail_aj_dialog_for', None)

    if selected_rows:
        row_idx = selected_rows[0]
        if row_idx < len(row_to_pred):
            selected_pred_name = row_to_pred[row_idx]
            st.session_state['selected_prediction'] = selected_pred_name
            pred_label = _pred_label(selected_pred_name)
            if has_aj:
                col1, col_aj, col2 = st.columns([3, 1, 1])
            else:
                col1, col2 = st.columns([3, 1])
            with col1:
                st.info(f"Selected: **{pred_label}**")
            if has_aj:
                with col_aj:
                    if st.button("AlphaJudge metrics", disabled=not has_alphajudge(row_to_rec[row_idx][0])):
                        _open_aj_dialog(row_idx)
            with col2:
                if st.button("Go to Detailed Analysis", type="primary"):
                    st.session_state['_navigate_to'] = "4. Detailed Analysis"
                    st.rerun()

    # Export options
    st.divider()
    col1, col2 = st.columns(2)

    with col1:
        csv = df.to_csv(index=False)
        st.download_button(
            label="Download CSV",
            data=csv,
            file_name="af3_analysis_results.csv",
            mime="text/csv"
        )

    with col2:
        try:
            import io
            buffer = io.BytesIO()
            # 'Models' always holds the per-model table; datasets with
            # multi-pair models additionally get every scored chain pair.
            with pd.ExcelWriter(buffer, engine='openpyxl') as writer:
                models_df.to_excel(writer, sheet_name='Models', index=False)
                if chain_pairs_df is not None:
                    chain_pairs_df.to_excel(writer, sheet_name='Chain pairs', index=False)
                if alphajudge_df is not None:
                    alphajudge_df.to_excel(writer, sheet_name='AlphaJudge', index=False)
            buffer.seek(0)
            st.download_button(
                label="Download XLSX",
                data=buffer,
                file_name="af3_analysis_results.xlsx",
                mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
            )
        except Exception as e:
            st.error(f"XLSX export failed: {e}")
