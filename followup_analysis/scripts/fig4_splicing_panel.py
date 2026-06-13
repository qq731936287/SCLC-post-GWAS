from __future__ import annotations

import argparse
import json
import os
import sys
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import gridspec, ticker

from alphagenome.data import gene_annotation, genome, junction_data, transcript
from alphagenome.models import dna_client
from alphagenome.visualization import plot_components, plot_transcripts


BASE_DIR = Path(__file__).resolve().parent.parent
NPZ_DIR = BASE_DIR / "results/alphagenome_official/tracks_npz_splice"
REF_DIR = Path("/Volumes/Lenovo K122/GWAS/AlphaGenome/reference")
FASTA_PATH = REF_DIR / "hg38.fa"
GTF_FEATHER = REF_DIR / "gencode.v46.annotation.gtf.gz.feather"
FIG_DIR = BASE_DIR / "figures_final/splice_panels"
FIG_DIR.mkdir(parents=True, exist_ok=True)

REF_COLOR = "#262626"
ALT_COLOR = "#C46E2F"
DONOR_COLOR = "#4A4A4A"
ACCEPTOR_COLOR = "#767676"
USAGE_COLOR = "#333333"
JUNCTION_COLOR = "#6B6B6B"
AXIS_COLOR = "#4E4E4E"
SPINE_COLOR = "#8C8C8C"
GROUP_LABEL_X = -0.275
SUB_LABEL_X = -0.090
GROUP_LABEL_SIZE = 5.2
SUB_LABEL_SIZE = 4.9
SINGLE_LABEL_SIZE = 5.35
TRANSCRIPT_LABEL_X = -0.132
TRANSCRIPT_LABEL_SIZE = 5.35
JUNCTION_LABEL_SIZE = 5.35
JUNCTION_TARGET_COUNT = 18
JUNCTION_LINE_WIDTH = 0.48
JUNCTION_PATCH_WIDTH = 0.40
JUNCTION_APEX_SCALE = 0.76
JUNCTION_YMAX = 0.118
JUNCTION_LABEL_COLOR = "#727272"
JUNCTION_COUNT_LABELS = 5
JUNCTION_LABEL_FONT_SIZE = 3.75
JUNCTION_LABEL_Y_RATIO = 0.82


@dataclass(frozen=True)
class TrackChoice:
    index: int
    name: str
    strand: str | None
    biosample_name: str | None
    assay_title: str | None


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render a dedicated Fig. 2b-style AlphaGenome splicing panel.")
    parser.add_argument("--variant", required=True, help="RSID to render, for example rs1133400.")
    parser.add_argument("--biosample", default="HepG2", help="Preferred biosample name.")
    parser.add_argument("--assay-title", default="polyA plus RNA-seq", help="Preferred assay title.")
    parser.add_argument("--strand", default="+", choices=["+", "-"], help="Target strand to visualize.")
    parser.add_argument("--window", type=int, default=50_000, help="Display window width in bp.")
    parser.add_argument("--highlight-variant", action="store_true", help="Draw a thin vertical line at the variant.")
    parser.add_argument("--fetch-junctions-if-missing", action="store_true", help="Fetch splice junction coordinates from AlphaGenome if cache is missing.")
    parser.add_argument("--api-key-env", default="GOOGLE_API_KEY", help="Environment variable used for AlphaGenome API access.")
    parser.add_argument("--api-timeout", type=float, default=300.0, help="AlphaGenome API timeout in seconds for junction fetch.")
    return parser.parse_args()


def find_variant_files(rsid: str) -> tuple[Path, Path]:
    prediction_matches = sorted(p for p in NPZ_DIR.glob(f"*{rsid}*_predictions.npz") if not p.name.startswith("._"))
    splice_matches     = sorted(p for p in NPZ_DIR.glob(f"*{rsid}*_splice.npz")      if not p.name.startswith("._"))
    if not prediction_matches:
        raise FileNotFoundError(f"Could not find *_predictions.npz for {rsid}.")
    if not splice_matches:
        raise FileNotFoundError(f"Could not find *_splice.npz for {rsid}.")
    return prediction_matches[0], splice_matches[0]


def load_metadata_frame(blob: np.ndarray) -> pd.DataFrame:
    frame = pd.DataFrame(json.loads(str(blob)))
    return frame.reset_index(drop=True)


def choose_track(
    metadata: pd.DataFrame,
    *,
    biosample: str,
    assay_title: str,
    strand: str | None = None,
) -> TrackChoice:
    if metadata.empty:
        raise ValueError("Metadata table is empty.")

    score = np.zeros(len(metadata), dtype=np.int32)
    if "biosample_name" in metadata.columns:
        biosample_match = metadata["biosample_name"].fillna("").str.lower().eq(biosample.lower())
        score += biosample_match.astype(np.int32) * 100
        score += metadata["biosample_name"].fillna("").str.contains(biosample, case=False, regex=False).astype(np.int32) * 40
    if "Assay title" in metadata.columns:
        assay_match = metadata["Assay title"].fillna("").str.lower().eq(assay_title.lower())
        score += assay_match.astype(np.int32) * 30
        score += metadata["Assay title"].fillna("").str.contains(assay_title, case=False, regex=False).astype(np.int32) * 10
    if strand is not None and "strand" in metadata.columns:
        score += metadata["strand"].fillna("").eq(strand).astype(np.int32) * 20
    if "data_source" in metadata.columns:
        score += metadata["data_source"].fillna("").str.lower().eq("encode").astype(np.int32) * 3
    if "nonzero_mean" in metadata.columns:
        nonzero = pd.to_numeric(metadata["nonzero_mean"], errors="coerce").fillna(0)
        score += np.clip(np.round(nonzero * 10).astype(np.int32), 0, 9)

    best_index = int(np.argmax(score))
    row = metadata.iloc[best_index]
    return TrackChoice(
        index=best_index,
        name=str(row["name"]),
        strand=str(row["strand"]) if "strand" in row and pd.notna(row["strand"]) else None,
        biosample_name=str(row["biosample_name"]) if "biosample_name" in row and pd.notna(row["biosample_name"]) else None,
        assay_title=str(row["Assay title"]) if "Assay title" in row and pd.notna(row["Assay title"]) else None,
    )


def choose_splice_site_index(metadata: pd.DataFrame, site_name: str, strand: str) -> int:
    mask = metadata["name"].eq(site_name) & metadata["strand"].eq(strand)
    if mask.any():
        return int(metadata.index[mask][0])
    raise ValueError(f"Could not find splice site '{site_name}' on strand '{strand}'.")


def load_variant_payload(prediction_npz: Path, splice_npz: Path) -> dict[str, object]:
    prediction = np.load(prediction_npz, allow_pickle=True)
    splice = np.load(splice_npz, allow_pickle=True)
    payload = {
        "prediction_npz": prediction_npz,
        "splice_npz": splice_npz,
        "prediction": prediction,
        "splice": splice,
        "chromosome": str(prediction["chrom"]),
        "variant_position": int(prediction["variant_pos"]),
        "gene_name": str(prediction["gene"]),
        "reference_base": str(prediction["nea"]),
        "alternate_base": str(prediction["ea"]),
        "interval_start": int(prediction["interval_start"]),
        "interval_end": int(prediction["interval_end"]),
    }
    return payload


def extract_gene_span(gtf_frame: pd.DataFrame, gene_name: str, chromosome: str, interval_start: int, interval_end: int) -> tuple[int, int] | None:
    if "gene_name" not in gtf_frame.columns or "Chromosome" not in gtf_frame.columns:
        return None
    mask = (
        gtf_frame["gene_name"].astype(str).eq(gene_name)
        & gtf_frame["Chromosome"].astype(str).eq(chromosome)
    )
    subset = gtf_frame.loc[mask]
    if subset.empty:
        return None
    start_column = "Start" if "Start" in subset.columns else "start"
    end_column = "End" if "End" in subset.columns else "end"
    gene_start = int(subset[start_column].min())
    gene_end = int(subset[end_column].max())
    if gene_end < interval_start or gene_start > interval_end:
        return None
    return max(gene_start, interval_start), min(gene_end, interval_end)


def choose_panel_interval(payload: dict[str, object], gtf_frame: pd.DataFrame, window: int) -> genome.Interval:
    interval_start = int(payload["interval_start"])
    interval_end = int(payload["interval_end"])
    gene_span = extract_gene_span(
        gtf_frame=gtf_frame,
        gene_name=str(payload["gene_name"]),
        chromosome=str(payload["chromosome"]),
        interval_start=interval_start,
        interval_end=interval_end,
    )
    if gene_span is not None:
        center = int(round((gene_span[0] + gene_span[1]) / 2))
    else:
        center = int(payload["variant_position"])
    half_window = window // 2
    start = max(interval_start, center - half_window)
    end = min(interval_end, start + window)
    start = max(interval_start, end - window)
    return genome.Interval(chromosome=str(payload["chromosome"]), start=int(start), end=int(end))


def slice_1bp_track(matrix: np.ndarray, track_index: int, interval_start: int, panel_start: int, panel_end: int) -> np.ndarray:
    start_index = panel_start - interval_start
    end_index = panel_end - interval_start
    return np.asarray(matrix[start_index:end_index, track_index], dtype=np.float32)


def smooth_signal(values: np.ndarray, kernel_size: int) -> np.ndarray:
    if kernel_size <= 1 or len(values) < kernel_size:
        return values
    kernel = np.ones(kernel_size, dtype=np.float32) / kernel_size
    return np.convolve(values, kernel, mode="same").astype(np.float32)


def style_axis(ax: plt.Axes, *, show_bottom: bool = False) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color(SPINE_COLOR)
    ax.spines["bottom"].set_visible(show_bottom)
    if show_bottom:
        ax.spines["bottom"].set_color(SPINE_COLOR)
    ax.tick_params(axis="y", labelsize=5.0, length=2.2, width=0.4, colors=AXIS_COLOR, pad=1.0)
    ax.tick_params(axis="x", labelsize=5.2, length=2.3, width=0.4, colors=AXIS_COLOR, pad=1.2)
    if not show_bottom:
        ax.tick_params(axis="x", bottom=False, labelbottom=False)


def add_pair_labels(ax_top: plt.Axes, ax_bottom: plt.Axes, group_label: str, top_label: str, bottom_label: str) -> None:
    ax_top.text(GROUP_LABEL_X, 0.50, group_label, transform=ax_top.transAxes, ha="right", va="center", fontsize=GROUP_LABEL_SIZE, color="#2F2F2F")
    ax_top.text(SUB_LABEL_X, 0.50, top_label, transform=ax_top.transAxes, ha="right", va="center", fontsize=SUB_LABEL_SIZE, color="#6A6A6A")
    ax_bottom.text(SUB_LABEL_X, 0.50, bottom_label, transform=ax_bottom.transAxes, ha="right", va="center", fontsize=SUB_LABEL_SIZE, color="#6A6A6A")


def add_single_label(ax: plt.Axes, label: str) -> None:
    ax.text(SUB_LABEL_X, 0.50, label, transform=ax.transAxes, ha="right", va="center", fontsize=SINGLE_LABEL_SIZE, color="#202020")


def maybe_highlight_variant(ax: plt.Axes, variant_position: int, enabled: bool) -> None:
    if enabled:
        ax.axvline(variant_position, color="#B8B8B8", lw=0.55, ls="--", alpha=0.9)


def set_xaxis_as_genomic(ax: plt.Axes, panel_interval: genome.Interval) -> None:
    max_position = max(abs(panel_interval.start), abs(panel_interval.end))
    exponent = max(6, int(np.floor(np.log10(max_position))))
    scale = 10 ** exponent
    formatter = ticker.FuncFormatter(lambda value, _pos: f"{value / scale:.3f}")
    ax.xaxis.set_major_formatter(formatter)
    ax.xaxis.set_major_locator(ticker.MaxNLocator(5))
    ax.text(-0.065, -0.55, rf"$\times 10^{exponent}$", transform=ax.transAxes, ha="left", va="top", fontsize=5.0, color=AXIS_COLOR)
    ax.set_xlabel(f"Position on {panel_interval.chromosome}", fontsize=5.8, labelpad=2.5, color="#303030")


def junction_cache_path(splice_npz: Path, allele_label: str) -> Path:
    return splice_npz.with_name(f"{splice_npz.stem}_{allele_label.lower()}_junctions.json")


def save_junction_cache(cache_path: Path, junctions: list[genome.Interval]) -> None:
    payload = [
        {
            "chromosome": junction.chromosome,
            "start": int(junction.start),
            "end": int(junction.end),
            "strand": str(junction.strand),
        }
        for junction in junctions
    ]
    cache_path.write_text(json.dumps(payload), encoding="utf-8")


def load_junction_cache(cache_path: Path) -> list[genome.Interval] | None:
    if not cache_path.exists():
        return None
    raw = json.loads(cache_path.read_text(encoding="utf-8"))
    return [
        genome.Interval(
            chromosome=str(item["chromosome"]),
            start=int(item["start"]),
            end=int(item["end"]),
            strand=str(item["strand"]),
        )
        for item in raw
    ]


def create_variant(chromosome: str, position: int, reference_base: str, alternate_base: str) -> genome.Variant:
    try:
        return genome.Variant(
            chromosome=chromosome,
            position=position,
            reference_bases=reference_base,
            alternate_bases=alternate_base,
        )
    except Exception:
        return genome.Variant(
            chromosome=chromosome,
            position=position,
            reference_bases=alternate_base,
            alternate_bases=reference_base,
        )


def discover_api_key(api_key_env: str) -> str | None:
    env_value = os.environ.get(api_key_env)
    if env_value:
        return env_value
    candidate_files = [
        BASE_DIR / "01f_predict_new_assays.py",
        BASE_DIR / "01_predict_signals.py",
        BASE_DIR / "01b_predict_remaining.py",
    ]
    for candidate_file in candidate_files:
        if not candidate_file.exists():
            continue
        for line in candidate_file.read_text(encoding="utf-8", errors="ignore").splitlines():
            if "GOOGLE_API_KEY" not in line or "=" not in line:
                continue
            value = line.split("=", 1)[1].strip().strip('"').strip("'")
            if value and "AIza" in value:
                os.environ[api_key_env] = value
                return value
    return None


def _parse_windows_proxy_server(raw_proxy: str) -> str | None:
    raw_proxy = raw_proxy.strip()
    if not raw_proxy:
        return None
    if "=" in raw_proxy:
        parts = [part.strip() for part in raw_proxy.split(";") if part.strip()]
        preferred = {}
        for part in parts:
            if "=" not in part:
                continue
            scheme, value = part.split("=", 1)
            preferred[scheme.lower().strip()] = value.strip()
        candidate = preferred.get("https") or preferred.get("http")
        if not candidate:
            return None
        raw_proxy = candidate
    if "://" not in raw_proxy:
        raw_proxy = f"http://{raw_proxy}"
    return raw_proxy


def maybe_enable_system_proxy_for_grpc() -> None:
    proxy_keys = ["https_proxy", "HTTPS_PROXY", "grpc_proxy", "GRPC_PROXY"]
    if any(os.environ.get(key) for key in proxy_keys):
        return
    if not sys.platform.startswith("win"):
        return
    try:
        import winreg

        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Software\Microsoft\Windows\CurrentVersion\Internet Settings") as key:
            proxy_enable, _ = winreg.QueryValueEx(key, "ProxyEnable")
            proxy_server, _ = winreg.QueryValueEx(key, "ProxyServer")
        if not proxy_enable:
            return
        proxy_url = _parse_windows_proxy_server(str(proxy_server))
        if not proxy_url:
            return
        os.environ["https_proxy"] = proxy_url
        os.environ["HTTPS_PROXY"] = proxy_url
        os.environ["grpc_proxy"] = proxy_url
        os.environ["GRPC_PROXY"] = proxy_url
    except Exception:
        return


def fetch_junctions_from_api(
    *,
    chromosome: str,
    position: int,
    reference_base: str,
    alternate_base: str,
    api_key_env: str,
    api_timeout: float,
) -> tuple[list[genome.Interval], list[genome.Interval]]:
    api_key = discover_api_key(api_key_env)
    if not api_key:
        raise RuntimeError(f"Environment variable '{api_key_env}' is not set.")
    maybe_enable_system_proxy_for_grpc()
    variant = create_variant(chromosome, position, reference_base, alternate_base)
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    model = dna_client.create(api_key=api_key, timeout=api_timeout)
    prediction = model.predict_variant(
        interval=interval,
        variant=variant,
        requested_outputs=[dna_client.OutputType.SPLICE_JUNCTIONS],
        ontology_terms=[],
    )
    reference_junctions = list(prediction.reference.splice_junctions.junctions)
    alternate_junctions = list(prediction.alternate.splice_junctions.junctions)
    return reference_junctions, alternate_junctions


def get_or_fetch_junctions(
    splice_npz: Path,
    *,
    chromosome: str,
    position: int,
    reference_base: str,
    alternate_base: str,
    fetch_if_missing: bool,
    api_key_env: str,
    api_timeout: float,
) -> tuple[list[genome.Interval] | None, list[genome.Interval] | None]:
    ref_cache = junction_cache_path(splice_npz, "ref")
    alt_cache = junction_cache_path(splice_npz, "alt")
    reference_junctions = load_junction_cache(ref_cache)
    alternate_junctions = load_junction_cache(alt_cache)
    if reference_junctions is not None and alternate_junctions is not None:
        print(f"[junction] using cache: {ref_cache.name}, {alt_cache.name}", flush=True)
        return reference_junctions, alternate_junctions
    if not fetch_if_missing:
        return None, None
    try:
        print("[junction] cache missing, fetching splice junction coordinates from AlphaGenome API...", flush=True)
        reference_junctions, alternate_junctions = fetch_junctions_from_api(
            chromosome=chromosome,
            position=position,
            reference_base=reference_base,
            alternate_base=alternate_base,
            api_key_env=api_key_env,
            api_timeout=api_timeout,
        )
    except Exception:
        print("[junction] fetch failed; continuing without junction arcs.", flush=True)
        return None, None
    save_junction_cache(ref_cache, reference_junctions)
    save_junction_cache(alt_cache, alternate_junctions)
    print(f"[junction] cached: {ref_cache.name}, {alt_cache.name}", flush=True)
    return reference_junctions, alternate_junctions


def build_junction_data(
    *,
    junctions: list[genome.Interval],
    values: np.ndarray,
    metadata: pd.DataFrame,
    whole_interval: genome.Interval,
) -> junction_data.JunctionData:
    return junction_data.JunctionData(
        junctions=np.asarray(junctions, dtype=object),
        values=np.asarray(values, dtype=np.float32),
        metadata=metadata,
        interval=whole_interval,
    )


def subset_junction_track(
    junction_track: junction_data.JunctionData,
    track_index: int,
    strand: str,
) -> junction_data.JunctionData:
    metadata = junction_track.metadata.iloc[[track_index]].reset_index(drop=True)
    values = junction_track.values[:, [track_index]]
    subset = junction_data.JunctionData(
        junctions=junction_track.junctions,
        values=values,
        metadata=metadata,
        interval=junction_track.interval,
        uns=junction_track.uns,
    )
    return subset.filter_to_strand(strand)

def choose_junction_threshold(
    junction_track: junction_data.JunctionData,
    panel_interval: genome.Interval,
    target_count: int = JUNCTION_TARGET_COUNT,
) -> float | None:
    panel_values: list[float] = []
    for junction, value in zip(junction_track.junctions, junction_track.values[:, 0], strict=True):
        if junction.start < panel_interval.start or junction.end > panel_interval.end:
            continue
        panel_values.append(float(value))
    positive = np.array([value for value in panel_values if value > 0], dtype=np.float32)
    if positive.size == 0:
        return None
    if positive.size <= target_count:
        return float(max(np.min(positive), 0.0))
    threshold = float(np.sort(positive)[-target_count])
    return threshold



def nice_tick_ceiling(value: float) -> float:
    if value <= 0:
        return 0.02
    exponent = float(np.floor(np.log10(value)))
    scale = 10 ** exponent
    fraction = value / scale
    for candidate in (1.0, 1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
        if fraction <= candidate:
            return float(candidate * scale)
    return float(10.0 * scale)


def format_track_tick(value: float, _pos: float | None = None) -> str:
    if np.isclose(value, 0):
        return "0"
    if abs(value) >= 1:
        return f"{value:.1f}".rstrip("0").rstrip(".")
    if abs(value) >= 0.1:
        return f"{value:.2f}".rstrip("0").rstrip(".")
    return f"{value:.3g}"


def compress_sashimi_arcs(ax: plt.Axes, apex_scale: float = JUNCTION_APEX_SCALE, ymax: float = JUNCTION_YMAX) -> None:
    for patch in ax.patches:
        vertices = patch.get_path().vertices
        if vertices.shape[1] >= 2:
            vertices[:, 1] = vertices[:, 1] * apex_scale
    ax.set_ylim(0, ymax)
    ax.margins(x=0)


def format_junction_count(value: float) -> str:
    if value >= 0.1:
        return f"{value:.2f}".rstrip("0").rstrip(".")
    if value >= 0.01:
        return f"{value:.3f}".rstrip("0").rstrip(".")
    return f"{value:.4f}".rstrip("0").rstrip(".")


def annotate_junction_counts(
    ax: plt.Axes,
    selected_junction_track: junction_data.JunctionData,
    panel_interval: genome.Interval,
    threshold: float | None,
    max_labels: int = JUNCTION_COUNT_LABELS,
) -> None:
    if not ax.patches:
        return
    filtered_values: list[float] = []
    for junction, value in zip(selected_junction_track.junctions, selected_junction_track.values[:, 0], strict=True):
        numeric = float(value)
        if threshold is not None and numeric < threshold:
            continue
        if junction.start < panel_interval.start or junction.end > panel_interval.end:
            continue
        filtered_values.append(numeric)
    if not filtered_values:
        return
    top_indices = np.argsort(np.asarray(filtered_values, dtype=np.float32))[-max_labels:]
    top_index_set = set(int(index) for index in top_indices)
    for patch_index, (patch, value) in enumerate(zip(ax.patches, filtered_values, strict=False)):
        if patch_index not in top_index_set:
            continue
        vertices = patch.get_path().vertices
        x_pos = float((vertices[0, 0] + vertices[-1, 0]) / 2)
        y_pos = float(np.max(vertices[:, 1]) * JUNCTION_LABEL_Y_RATIO)
        ax.text(
            x_pos,
            y_pos,
            format_junction_count(value),
            ha="center",
            va="bottom",
            fontsize=JUNCTION_LABEL_FONT_SIZE,
            color=JUNCTION_LABEL_COLOR,
        )


def plot_track(ax: plt.Axes, x_values: np.ndarray, y_values: np.ndarray, color: str, linewidth: float, *, show_bottom: bool = False) -> float:
    y_max = float(np.percentile(y_values, 99.5))
    y_max = max(y_max, float(np.max(y_values)), 0.02)
    y_tick_max = nice_tick_ceiling(y_max)
    ax.plot(x_values, y_values, color=color, lw=linewidth)
    ax.set_ylim(0, y_tick_max * 1.02)
    ax.set_yticks([0, y_tick_max])
    ax.yaxis.set_major_formatter(ticker.FuncFormatter(format_track_tick))
    style_axis(ax, show_bottom=show_bottom)
    ax.tick_params(axis="y", labelsize=4.7, length=1.7, width=0.34, pad=0.9, colors="#636363")
    return y_tick_max


def render_figure2b_panel(
    *,
    payload: dict[str, object],
    gtf_frame: pd.DataFrame,
    transcript_extractor: transcript.TranscriptExtractor,
    args: argparse.Namespace,
) -> Path:
    prediction = payload["prediction"]
    splice = payload["splice"]
    panel_interval = choose_panel_interval(payload, gtf_frame, args.window)
    interval_start = int(payload["interval_start"])
    chromosome = str(payload["chromosome"])
    variant_position = int(payload["variant_position"])
    whole_interval = genome.Interval(chromosome=chromosome, start=int(payload["interval_start"]), end=int(payload["interval_end"]))

    rna_metadata = load_metadata_frame(prediction["metadata_rna_seq"])
    usage_metadata = load_metadata_frame(splice["metadata_splice_site_usage"])
    site_metadata = load_metadata_frame(splice["metadata_splice_sites"])
    junction_metadata = load_metadata_frame(splice["metadata_splice_junctions"])

    rna_choice = choose_track(rna_metadata, biosample=args.biosample, assay_title=args.assay_title, strand=args.strand)
    usage_choice = choose_track(usage_metadata, biosample=args.biosample, assay_title=args.assay_title, strand=args.strand)
    junction_choice = choose_track(junction_metadata, biosample=args.biosample, assay_title=args.assay_title, strand=None)
    donor_index = choose_splice_site_index(site_metadata, "donor", args.strand)
    acceptor_index = choose_splice_site_index(site_metadata, "acceptor", args.strand)

    x_values = np.arange(panel_interval.start, panel_interval.end, dtype=np.int64)
    ref_rna = smooth_signal(slice_1bp_track(prediction["REF_RNA_SEQ"], rna_choice.index, interval_start, panel_interval.start, panel_interval.end), 7)
    alt_rna = smooth_signal(slice_1bp_track(prediction["ALT_RNA_SEQ"], rna_choice.index, interval_start, panel_interval.start, panel_interval.end), 7)
    ref_usage = smooth_signal(slice_1bp_track(splice["REF_SPLICE_SITE_USAGE"], usage_choice.index, interval_start, panel_interval.start, panel_interval.end), 13)
    alt_usage = smooth_signal(slice_1bp_track(splice["ALT_SPLICE_SITE_USAGE"], usage_choice.index, interval_start, panel_interval.start, panel_interval.end), 13)
    donor_signal = smooth_signal(slice_1bp_track(splice["REF_SPLICE_SITES"], donor_index, interval_start, panel_interval.start, panel_interval.end), 3)
    acceptor_signal = smooth_signal(slice_1bp_track(splice["REF_SPLICE_SITES"], acceptor_index, interval_start, panel_interval.start, panel_interval.end), 3)

    reference_junctions, _alternate_junctions = get_or_fetch_junctions(
        payload["splice_npz"],
        chromosome=chromosome,
        position=variant_position,
        reference_base=str(payload["reference_base"]),
        alternate_base=str(payload["alternate_base"]),
        fetch_if_missing=args.fetch_junctions_if_missing,
        api_key_env=args.api_key_env,
        api_timeout=args.api_timeout,
    )

    transcripts = transcript_extractor.extract(panel_interval)
    fig = plt.figure(figsize=(4.55, 3.50), constrained_layout=False)
    grid = gridspec.GridSpec(
        nrows=8,
        ncols=1,
        height_ratios=[0.44, 0.46, 0.46, 0.76, 0.76, 0.86, 0.76, 0.76],
        hspace=0.080,
        figure=fig,
    )

    fig.patch.set_facecolor("white")
    fig.text(0.12, 0.989, str(payload["gene_name"]), ha="left", va="top", fontsize=6.4, color="#1E1E1E")
    fig.text(0.47, 0.989, f"Cell line: {rna_choice.biosample_name or args.biosample}", ha="left", va="top", fontsize=5.2, color="#4B4B4B")
    fig.text(0.73, 0.989, f"{chromosome}: {panel_interval.start:,}-{panel_interval.end:,} ({(panel_interval.end - panel_interval.start) / 1000:.0f} kb)", ha="left", va="top", fontsize=5.0, color="#4B4B4B")

    axes = [fig.add_subplot(grid[row_index, 0]) for row_index in range(8)]
    transcript_ax, donor_ax, acceptor_ax, usage_ref_ax, usage_alt_ax, junction_ax, rna_ref_ax, rna_alt_ax = axes

    plot_track(donor_ax, x_values, donor_signal, DONOR_COLOR, 0.55)
    plot_track(acceptor_ax, x_values, acceptor_signal, ACCEPTOR_COLOR, 0.55)
    plot_track(usage_ref_ax, x_values, ref_usage, USAGE_COLOR, 0.57)
    plot_track(usage_alt_ax, x_values, alt_usage, ALT_COLOR, 0.66)
    plot_track(rna_ref_ax, x_values, ref_rna, REF_COLOR, 0.60)
    plot_track(rna_alt_ax, x_values, alt_rna, ALT_COLOR, 0.69)

    add_single_label(donor_ax, f"Pred. splice donor ({args.strand})")
    add_single_label(acceptor_ax, f"Pred. splice acceptor ({args.strand})")
    add_pair_labels(usage_ref_ax, usage_alt_ax, f"Splice site\nusage ({args.strand})", "REF", "ALT")
    add_pair_labels(rna_ref_ax, rna_alt_ax, f"RNA-seq ({args.strand})", "REF", "ALT")

    for axis in [donor_ax, acceptor_ax, usage_ref_ax, usage_alt_ax, rna_ref_ax, rna_alt_ax]:
        axis.set_xlim(panel_interval.start, panel_interval.end)
        maybe_highlight_variant(axis, variant_position, args.highlight_variant)

    transcript_component = plot_components.TranscriptAnnotation(
        transcripts,
        transcript_style=plot_transcripts.TranscriptStylePreset.MINIMAL.value,
        adaptive_fig_height=False,
        fig_height=0.72,
        plot_labels_once=True,
        label_name="gene_name",
    )
    transcript_component.plot_ax(transcript_ax, axis_index=0, interval=panel_interval)
    for text in list(transcript_ax.texts):
        if text.get_text() == str(payload["gene_name"]):
            text.remove()
    transcript_ax.set_xlim(panel_interval.start, panel_interval.end)
    transcript_ax.tick_params(axis="x", bottom=False, labelbottom=False, length=0)
    transcript_ax.tick_params(axis="y", left=False, labelleft=False)
    transcript_ax.set_facecolor("white")
    transcript_ax.spines["top"].set_visible(False)
    transcript_ax.spines["right"].set_visible(False)
    transcript_ax.spines["left"].set_visible(False)
    transcript_ax.spines["bottom"].set_visible(False)
    maybe_highlight_variant(transcript_ax, variant_position, args.highlight_variant)
    transcript_ax.text(
        0.070,
        0.67,
        str(payload["gene_name"]),
        transform=transcript_ax.transAxes,
        ha="left",
        va="center",
        fontsize=4.95,
        fontstyle="italic",
        color="#707070",
        alpha=0.92,
    )
    for text in transcript_ax.texts:
        if text.get_text() in {"Transcript", str(payload["gene_name"])}:
            continue
        text.set_fontsize(4.95)
        text.set_fontstyle("italic")
        text.set_fontweight("normal")
        text.set_color("#727272")
        text.set_alpha(0.90)
        x_pos, y_pos = text.get_position()
        panel_span = panel_interval.end - panel_interval.start
        if x_pos < panel_interval.start + panel_span * 0.11:
            text.set_position((panel_interval.start + panel_span * 0.118, y_pos + 0.004))
            text.set_ha("left")
        elif x_pos > panel_interval.end - panel_span * 0.09:
            text.set_position((panel_interval.end - panel_span * 0.088, y_pos + 0.004))
            text.set_ha("right")
        else:
            text.set_position((x_pos, y_pos + 0.004))
    transcript_ax.text(TRANSCRIPT_LABEL_X, 0.50, "Transcript", transform=transcript_ax.transAxes, ha="right", va="center", fontsize=TRANSCRIPT_LABEL_SIZE, color="#202020")

    junction_ax.set_xlim(panel_interval.start, panel_interval.end)
    junction_ax.set_facecolor("white")
    junction_ax.spines["top"].set_visible(False)
    junction_ax.spines["right"].set_visible(False)
    junction_ax.spines["left"].set_visible(False)
    junction_ax.text(SUB_LABEL_X, 0.50, "Pred. splice\njunctions", transform=junction_ax.transAxes, ha="right", va="center", fontsize=JUNCTION_LABEL_SIZE, color="#202020")
    maybe_highlight_variant(junction_ax, variant_position, args.highlight_variant)
    sashimi_drawn = False
    if reference_junctions is not None:
        try:
            reference_junction_data = build_junction_data(
                junctions=reference_junctions,
                values=splice["REF_SPLICE_JUNCTIONS"],
                metadata=junction_metadata,
                whole_interval=whole_interval,
            )
            selected_junction_track = subset_junction_track(reference_junction_data, junction_choice.index, args.strand)
            junction_threshold = choose_junction_threshold(selected_junction_track, panel_interval, target_count=JUNCTION_TARGET_COUNT)
            sashimi_component = plot_components.Sashimi(
                selected_junction_track,
                fig_height=0.9,
                filter_threshold=junction_threshold,
                ylabel_template="",
                ylabel_horizontal=True,
                annotate_counts=False,
                normalize_values=False,
                interval_contained=True,
            )
            sashimi_component.plot_ax(junction_ax, axis_index=0, interval=panel_interval)
            sashimi_drawn = True
        except Exception as exc:
            print(f"[WARN] junction arc failed ({type(exc).__name__}: {exc}); panel omitted")
    if sashimi_drawn:
        for line in junction_ax.lines:
            line.set_color(JUNCTION_COLOR)
            line.set_linewidth(JUNCTION_LINE_WIDTH)
            line.set_alpha(0.88)
        for patch in junction_ax.patches:
            patch.set_edgecolor(JUNCTION_COLOR)
            patch.set_facecolor("none")
            patch.set_linewidth(JUNCTION_PATCH_WIDTH)
            patch.set_alpha(0.86)
        compress_sashimi_arcs(junction_ax)
        annotate_junction_counts(junction_ax, selected_junction_track, panel_interval, junction_threshold)
    else:
        junction_ax.axis("off")
        junction_ax.set_yticks([])

    style_axis(junction_ax, show_bottom=False)
    junction_ax.tick_params(axis="y", left=False, labelleft=False)
    junction_ax.tick_params(axis="x", bottom=False, labelbottom=False)
    style_axis(rna_alt_ax, show_bottom=True)
    set_xaxis_as_genomic(rna_alt_ax, panel_interval)

    output_stem = FIG_DIR / f"{args.variant}_figure_2b_splicing_panel"
    for suffix in ("png", "pdf"):
        fig.savefig(output_stem.with_suffix(f".{suffix}"), dpi=500, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return output_stem.with_suffix(".png")


def main() -> None:
    args = parse_args()
    prediction_npz, splice_npz = find_variant_files(args.variant)
    payload = load_variant_payload(prediction_npz, splice_npz)
    gtf_frame = pd.read_feather(GTF_FEATHER)
    longest = gene_annotation.filter_to_longest_transcript(gtf_frame)
    transcript_extractor = transcript.TranscriptExtractor(longest)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.linewidth": 0.42,
            "xtick.major.width": 0.42,
            "ytick.major.width": 0.42,
        }
    )

    output_path = render_figure2b_panel(
        payload=payload,
        gtf_frame=gtf_frame,
        transcript_extractor=transcript_extractor,
        args=args,
    )
    print(f"Saved: {output_path}", flush=True)


if __name__ == "__main__":
    main()
