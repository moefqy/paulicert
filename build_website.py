# ruff: noqa: E501
"""Build website/ — clean, scannable documentation with math isolated to Foundations."""

from __future__ import annotations

from pathlib import Path

HERE = Path(__file__).resolve().parent
WEB = HERE if (HERE / "assets").is_dir() else HERE.parent / "website"
MAIN_JS = WEB / "assets/js/main.js"

js_text = MAIN_JS.read_text()
engine_start = js_text.index("/* ---------- Python syntax highlighting (lightweight) ---------- */")

SEARCH_INDEX_JS = r"""/* ==========================================================================
   paulicert Documentation — table of contents, search, listings, KaTeX
   ========================================================================== */

const PAULICERT_SEARCH_INDEX = [
  // Overview
  { name: "Overview & 3-step workflow", module: "Overview", url: "index.html#how-it-works", desc: "Check whether Pauli simulation is exact, measure the exact gap, and twirl the fewest qubits to fix it." },
  { name: "The problem in one table (Steane break-even shift)", module: "Overview", url: "index.html#the-problem", desc: "At p = 2%, bare qubit = 2.00%, untwirled Steane = 2.19%, Steane + 3 twirled qubits = 0.76%." },
  { name: "Why: amplitudes add, probabilities don't", module: "Overview", url: "index.html#why-amplitudes", desc: "Plain-English Steane syndrome 000110 coherent amplitude interference (3p^2 vs 9p^2) and why [[5, 1, 3]] is immune." },
  { name: "Installation", module: "Overview", url: "index.html#installation", desc: "Python 3.10+, Qiskit 2.x, Qiskit Aer, NumPy, Matplotlib." },
  { name: "Quick Start", module: "Overview", url: "index.html#quickstart", desc: "Certify Steane, measure gap and choi_distance, find minimal twirl set, check full_channel=True." },
  { name: "Scope and limitations", module: "Overview", url: "index.html#scope", desc: "Code-capacity model, small-code limits vs. large-qLDPC certification, relation to Stim." },
  { name: "Citation & License", module: "Overview", url: "index.html#citation", desc: "BibTeX citation, CITATION.cff metadata, author, and Apache-2.0 license." },

  // Foundations
  { name: "Notation & Python API quick reference", module: "Foundations", url: "foundations.html#notation", desc: "Compact table mapping symbols (S, N(S), A_q, W_S, W_N, T, pi_T, Lambda, F_e, gap, D_Choi) to Python API fields." },
  { name: "Coherent interference in Steane", module: "Foundations", url: "foundations.html#interference", desc: "Why weight-2 X errors add as amplitudes (9p^2) instead of probabilities (3p^2)." },
  { name: "Two-tier exactness theorem (S ∩ L and N(S) ∩ L)", module: "Foundations", url: "foundations.html#certificate", desc: "Diagonal fidelity exactness (full_channel=False) vs. full superoperator identity (full_channel=True)." },
  { name: "Minimal selective twirling & 8-run Steane sign table", module: "Foundations", url: "foundations.html#selective-twirl", desc: "Single-RREF pivot extraction, exact minimum hitting-set solver (dim W <= 20), and explicit 8-run (b0, b1, b2) sign cancellation (9p^2 -> 3p^2)." },
  { name: "Stabilizer algebra, qLDPC, channels & decoders", module: "Foundations", url: "foundations.html#formalism", desc: "Symplectic map, Clifford deformations, HGP & bivariate bicycle codes, Pauli twirl table, LUT decoding, Householder infidelity, SamplerV2 Pauli-frame memory." },
  { name: "References [1]-[17]", module: "Foundations", url: "foundations.html#references", desc: "Numbered IEEE bibliography with arXiv PDF and abstract links." },

  // Benchmarks
  { name: "980-point exact sweep (4 distance-3 codes)", module: "Benchmarks", url: "benchmarks.html#gap-sweep", desc: "Exact gap, full_channel_exact, and choi_distance across 5-qubit, Steane, [[8, 3, 3]], and Shor." },
  { name: "10-paper machine-precision validation", module: "Benchmarks", url: "benchmarks.html#literature-validation", desc: "Cross-validation to 1e-15 against 10 published QEC papers, brute-force simulator, and 40 randomized CPTP fuzz trials (160 certificate checks)." },
  { name: "Large qLDPC scaling ([[72]] to [[756]])", module: "Benchmarks", url: "benchmarks.html#qldpc-scaling", desc: "Bit-packed GF(2) runtimes across all 7 Bravyi et al. bivariate bicycle codes and XZZX deformation savings." },

  // Examples
  { name: "Notebook 01: Check, measure, fix (5-min quickstart)", module: "Examples", url: "examples.html#nb-quickstart", desc: "pauli_exact, logical_channel, minimal_twirl_set on Steane and [[5, 1, 3]], and PauliTwirlApproximationWarning." },
  { name: "Notebook 02: Custom codes & hardware noise", module: "Examples", url: "examples.html#nb-custom", desc: "Bring your own [[9, 1, 3]] rotated surface / XZZX code, per-qubit T1/T2 thermal noise, composite Kraus, decoders, and circuits." },
  { name: "Notebook 03: Large qLDPC & Clifford deformation", module: "Examples", url: "examples.html#nb-qldpc", desc: "Certify HGP and BB codes ([[37]] to [[360]]), slash twirling with XZZX (174/360 -> 4/360), and 3/144 inhomogeneous twirling." },
  { name: "Notebook 04: Under the hood (Steane syndrome collisions & 8-run sign table)", module: "Examples", url: "examples.html#nb-under-hood", desc: "Prints all 7 Steane syndromes, colliding X errors, live 8-run sign cancellation, and why [[5, 1, 3]] has 0 collisions." },
  { name: "Benchmark sweep script", module: "Examples", url: "examples.html#sweep", desc: "Reproducible 980-point dataset generator in benchmarks/gap_sweep.py." },

  // API — Certification
  { name: "pauli_exact", module: "paulicert.certify", url: "api-certify.html#pauli_exact", desc: "Check whether the Pauli twirl approximation is certified exact (diagonal or full channel)." },
  { name: "PauliExactness", module: "paulicert.certify", url: "api-certify.html#PauliExactness", desc: "Result object returned by pauli_exact." },
  { name: "minimal_twirl_set", module: "paulicert.certify", url: "api-certify.html#minimal_twirl_set", desc: "Find the fewest qubits to Pauli-twirl so the remaining noise is certified exact." },
  { name: "TwirlSet", module: "paulicert.certify", url: "api-certify.html#TwirlSet", desc: "Result object returned by minimal_twirl_set." },

  // API — Analysis & Plotting
  { name: "logical_channel", module: "paulicert.analysis", url: "api-analysis.html#logical_channel", desc: "Compute exact decoded logical channel under true vs. Pauli-twirled noise (n <= 10)." },
  { name: "LogicalChannel", module: "paulicert.analysis", url: "api-analysis.html#LogicalChannel", desc: "Result object with superop, twirled_superop, infidelity, gap, and choi_distance." },
  { name: "block_logical_error_rate", module: "paulicert.analysis", url: "api-analysis.html#block_logical_error_rate", desc: "Sweep block logical error rates via enumeration, sampling, exact_channel, or Qiskit SamplerV2 Pauli-frame circuits." },
  { name: "logical_error_rate_per_qubit", module: "paulicert.analysis", url: "api-analysis.html#logical_error_rate_per_qubit", desc: "Sweep average per-logical-qubit error rates." },
  { name: "PauliTwirlApproximationWarning", module: "paulicert.analysis", url: "api-analysis.html#PauliTwirlApproximationWarning", desc: "Warning emitted when running a Pauli engine on an uncertified channel." },
  { name: "bounded_distance_estimate", module: "paulicert.analysis", url: "api-analysis.html#bounded_distance_estimate", desc: "Reference upper-bound error curve for weight <= t decoders." },
  { name: "pseudo_threshold", module: "paulicert.analysis", url: "api-analysis.html#pseudo_threshold", desc: "Find break-even error rate where logical error equals physical error." },
  { name: "plot_logical_error_rates / plot_pauli_twirl / plot_stabilizer_tableau", module: "paulicert.plotting", url: "api-analysis.html#plotting", desc: "Matplotlib helpers for error curves, twirl probabilities, and stabilizer tableaux." },

  // API — Codes & Circuits
  { name: "StabilizerCode", module: "paulicert.codes", url: "api-codes.html#StabilizerCode", desc: "Stabilizer code container with check matrices, logicals, distance, and Qiskit interop." },
  { name: "PRESETS / get_preset_code", module: "paulicert.codes", url: "api-codes.html#get_preset_code", desc: "Nine built-in stabilizer and qLDPC codes from [[3, 1, 1]] to [[144, 12, 12]]." },
  { name: "build_stabilizer_code / from_pauli_list", module: "paulicert.codes", url: "api-codes.html#build_stabilizer_code", desc: "Construct custom stabilizer codes from binary matrices, GF(4), or Pauli strings." },
  { name: "deform_stabilizer_code", module: "paulicert.codes", url: "api-codes.html#deform_stabilizer_code", desc: "Apply single-qubit Clifford deformations such as XZZX." },
  { name: "build_hypergraph_product_code / build_bivariate_bicycle_code", module: "paulicert.codes", url: "api-codes.html#qldpc", desc: "Construct custom HGP and bivariate bicycle qLDPC codes." },
  { name: "encoding_circuit / syndrome_circuit", module: "paulicert.circuits", url: "api-codes.html#circuits", desc: "Build physical-order Qiskit encoding and syndrome-extraction circuits." },

  // API — Noise & Decoding
  { name: "pauli_channel / depolarizing / amplitude_damping / phase_damping", module: "paulicert.noise", url: "api-noise-decode.html#channels", desc: "Single-qubit Qiskit Kraus noise channels." },
  { name: "thermal_relaxation / coherent_rotation", module: "paulicert.noise", url: "api-noise-decode.html#coherent", desc: "T1/T2 thermal relaxation and unitary over-rotation channels." },
  { name: "pauli_twirl / CHANNEL_FAMILIES / ChannelFamily", module: "paulicert.noise", url: "api-noise-decode.html#pauli_twirl", desc: "Extract Pauli twirl probabilities and access 9 built-in channel families." },
  { name: "StabilizerLUTDecoder", module: "paulicert.decode", url: "api-noise-decode.html#StabilizerLUTDecoder", desc: "Syndrome lookup-table decoder supporting min-weight, MPE, and coset ML rules." },
  { name: "build_mpe_lut / build_ml_decoder / compute_syndrome / pauli_string_to_symplectic", module: "paulicert.decode", url: "api-noise-decode.html#decoders", desc: "MPE decoder, coset ML decoder, binary syndrome computation, and Pauli string conversion." }
];

"""

MAIN_JS.write_text(SEARCH_INDEX_JS + js_text[engine_start:])

NAV_DOC = [
    ("index.html", "Overview"),
    ("foundations.html", "Foundations"),
    ("benchmarks.html", "Benchmarks"),
    ("examples.html", "Examples"),
]
NAV_API = [
    ("api-certify.html", "Certification"),
    ("api-analysis.html", "Analysis & Plotting"),
    ("api-codes.html", "Codes & Circuits"),
    ("api-noise-decode.html", "Noise & Decoding"),
]


# Format clickable arXiv PDF and abstract links for a bibliography entry.
def _ref_links(arxiv_id: str) -> str:
    pdf_icon = '<i class="fa-regular fa-file-pdf ref-icon" aria-hidden="true"></i>'
    ext_icon = '<i class="fa-solid fa-arrow-up-right-from-square ref-icon" aria-hidden="true"></i>'
    return (
        f'<span class="ref-links">'
        f'[<a href="https://arxiv.org/pdf/{arxiv_id}.pdf" target="_blank" rel="noopener">{pdf_icon}PDF</a>] '
        f'[<a href="https://arxiv.org/abs/{arxiv_id}" target="_blank" rel="noopener">{ext_icon}arXiv:{arxiv_id}</a>]'
        f"</span>"
    )


# Render the numbered IEEE bibliography HTML block for Foundations.
def build_references_section() -> str:
    return rf"""
      <h2 id="references">References</h2>
      <ol class="references">
        <li id="ref-1"><span class="ref-num">[1]</span><span class="ref-body">D. Gottesman, &ldquo;Stabilizer codes and quantum error correction,&rdquo; Ph.D. dissertation, California Inst. Technol., 1997. {_ref_links("quant-ph/9705052")}</span></li>
        <li id="ref-2"><span class="ref-num">[2]</span><span class="ref-body">A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, &ldquo;Quantum error correction via codes over GF(4),&rdquo; <em>IEEE Trans. Inf. Theory</em>, vol. 44, no. 4, pp. 1369&ndash;1387, 1998. {_ref_links("quant-ph/9608006")}</span></li>
        <li id="ref-3"><span class="ref-num">[3]</span><span class="ref-body">J.-P. Tillich and G. Z&eacute;mor, &ldquo;Quantum LDPC codes with positive rate and minimum distance proportional to the square root of the blocklength,&rdquo; <em>IEEE Trans. Inf. Theory</em>, vol. 60, no. 2, pp. 1193&ndash;1202, 2014. {_ref_links("0903.0566")}</span></li>
        <li id="ref-4"><span class="ref-num">[4]</span><span class="ref-body">S. Bravyi, A. W. Cross, J. M. Gambetta, D. Maslov, P. Rall, and T. J. Yoder, &ldquo;High-threshold and low-overhead fault-tolerant quantum memory,&rdquo; <em>Nature</em>, vol. 627, pp. 778&ndash;782, 2024. {_ref_links("2308.07915")}</span></li>
        <li id="ref-5"><span class="ref-num">[5]</span><span class="ref-body">J. P. Bonilla Ataides, D. K. Tuckett, S. D. Bartlett, S. T. Flammia, and B. J. Brown, &ldquo;The XZZX surface code,&rdquo; <em>Nat. Commun.</em>, vol. 12, Art. no. 2172, 2021. {_ref_links("2009.07851")}</span></li>
        <li id="ref-6"><span class="ref-num">[6]</span><span class="ref-body">M. R. Geller and Z. Zhou, &ldquo;Efficient error models for fault-tolerant architectures and the Pauli twirling approximation,&rdquo; <em>Phys. Rev. A</em>, vol. 88, no. 1, Art. no. 012314, 2013. {_ref_links("1305.2021")}</span></li>
        <li id="ref-7"><span class="ref-num">[7]</span><span class="ref-body">J. J. Wallman and J. Emerson, &ldquo;Noise tailoring for scalable quantum computation via randomized compiling,&rdquo; <em>Phys. Rev. A</em>, vol. 94, no. 5, Art. no. 052325, 2016. {_ref_links("1512.01098")}</span></li>
        <li id="ref-8"><span class="ref-num">[8]</span><span class="ref-body">M. Guti&eacute;rrez, C. Smith, L. Lulushi, S. Janardan, and K. R. Brown, &ldquo;Errors and pseudothresholds for incoherent and coherent noise,&rdquo; <em>Phys. Rev. A</em>, vol. 94, no. 4, Art. no. 042338, 2016. {_ref_links("1605.03604")}</span></li>
        <li id="ref-9"><span class="ref-num">[9]</span><span class="ref-body">D. Greenbaum and Z. Dutton, &ldquo;Modeling coherent errors in quantum error correction,&rdquo; <em>Quantum Sci. Technol.</em>, vol. 3, no. 1, Art. no. 015007, 2017. {_ref_links("1612.03908")}</span></li>
        <li id="ref-10"><span class="ref-num">[10]</span><span class="ref-body">S. J. Beale, J. J. Wallman, M. Guti&eacute;rrez, K. R. Brown, and R. Laflamme, &ldquo;Quantum error correction decoheres noise,&rdquo; <em>Phys. Rev. Lett.</em>, vol. 121, no. 19, Art. no. 190501, 2018. {_ref_links("1805.08802")}</span></li>
        <li id="ref-11"><span class="ref-num">[11]</span><span class="ref-body">D. M. Debroy, M. Li, M. Newman, and K. R. Brown, &ldquo;Stabilizer slicing: Coherent error cancellations in low-density parity-check codes,&rdquo; <em>Phys. Rev. Lett.</em>, vol. 121, no. 25, Art. no. 250502, 2018. {_ref_links("1810.01040")}</span></li>
        <li id="ref-12"><span class="ref-num">[12]</span><span class="ref-body">J. K. Iverson and J. Preskill, &ldquo;Coherence in logical quantum channels,&rdquo; <em>New J. Phys.</em>, vol. 22, no. 7, Art. no. 073066, 2020. {_ref_links("1912.04319")}</span></li>
        <li id="ref-13"><span class="ref-num">[13]</span><span class="ref-body">Y. Ouyang, &ldquo;Avoiding coherent errors with rotated concatenated stabilizer codes,&rdquo; <em>npj Quantum Inf.</em>, vol. 7, Art. no. 87, 2021. {_ref_links("2010.00538")}</span></li>
        <li id="ref-14"><span class="ref-num">[14]</span><span class="ref-body">P. Iyer and D. Poulin, &ldquo;Hardness of decoding quantum stabilizer codes,&rdquo; <em>IEEE Trans. Inf. Theory</em>, vol. 61, no. 9, pp. 5209&ndash;5223, 2015. {_ref_links("1310.3235")}</span></li>
        <li id="ref-15"><span class="ref-num">[15]</span><span class="ref-body">D. K. Tuckett, S. D. Bartlett, and S. T. Flammia, &ldquo;Ultrahigh error threshold for surface codes with biased noise,&rdquo; <em>Phys. Rev. Lett.</em>, vol. 120, no. 5, Art. no. 050505, 2018. {_ref_links("1708.08474")}</span></li>
        <li id="ref-16"><span class="ref-num">[16]</span><span class="ref-body">A. Hashim <em>et al.</em>, &ldquo;Randomized compiling for scalable quantum computing on a noisy superconducting quantum processor,&rdquo; <em>Phys. Rev. X</em>, vol. 11, no. 4, Art. no. 041039, 2021. {_ref_links("2010.00215")}</span></li>
        <li id="ref-17"><span class="ref-num">[17]</span><span class="ref-body">A. Dua, A. Kubica, L. Jiang, S. T. Flammia, and M. J. Gullans, &ldquo;Clifford-deformed surface codes,&rdquo; <em>Nat. Commun.</em>, vol. 15, Art. no. 982, 2024. {_ref_links("2201.07802")}</span></li>
      </ol>"""


SITE_URL = "https://paulicert.moefqy.com"
FIG_DIR = "assets/img/figures"
FAVICON_DIR = "assets/img/favicon"
OG_IMAGE = f"{SITE_URL}/{FIG_DIR}/steane_break_even.png"

PAGE_DESCRIPTIONS = {
    "index.html": (
        "Qiskit-native certification of the Pauli Twirl Approximation, minimal selective "
        "twirling, and exact logical channels for stabilizer and qLDPC codes."
    ),
    "foundations.html": (
        "Mathematical foundations of paulicert: coherent syndrome interference, two-tier "
        "witness exactness theorems, bit-packed GF(2) subspace solvers, and minimal selective twirling."
    ),
    "benchmarks.html": (
        "Empirical validation of paulicert across a 980-point exact superoperator sweep, "
        "10 published QEC papers to machine precision, and bivariate bicycle qLDPC codes up to 756 qubits."
    ),
    "examples.html": (
        "Executable Qiskit 2.x workflows for paulicert: Steane quickstart, custom surface/XZZX "
        "codes with T1/T2 hardware noise, large qLDPC scaling, and live syndrome interference."
    ),
    "api-certify.html": (
        "API reference for paulicert.certify: pauli_exact, PauliExactness, minimal_twirl_set, and TwirlSet."
    ),
    "api-analysis.html": (
        "API reference for paulicert.analysis and paulicert.plotting: logical_channel, "
        "block_logical_error_rate, SamplerV2 Pauli-frame simulation, and plotting helpers."
    ),
    "api-codes.html": (
        "API reference for paulicert.codes and paulicert.circuits: StabilizerCode, qLDPC "
        "constructors, Clifford deformations, encoding_circuit, and syndrome_circuit."
    ),
    "api-noise-decode.html": (
        "API reference for paulicert.noise and paulicert.decode: single-qubit Kraus noise "
        "channels, pauli_twirl, and min-weight, MPE, and coset ML lookup-table decoders."
    ),
}


# Wrap body content in the shared site layout, sidebar navigation, and optional KaTeX assets.
def render_page(
    filename: str,
    title: str,
    breadcrumb: str,
    body: str,
    prev_link: tuple[str, str] | None,
    next_link: tuple[str, str] | None,
    *,
    use_math: bool = False,
) -> None:
    # Build sidebar <li> links highlighting the active page.
    def nav_items(items: list[tuple[str, str]]) -> str:
        out = []
        for href, label in items:
            cls = ' class="active"' if href == filename else ""
            out.append(f'        <li><a href="{href}"{cls}>{label}</a></li>')
        return "\n".join(out)

    nav_parts = []
    if prev_link:
        nav_parts.append(
            f'        <a class="prev" href="{prev_link[0]}"><span class="nav-dir"><i class="fa-solid fa-arrow-left" aria-hidden="true"></i> Previous</span>{prev_link[1]}</a>'
        )
    if next_link:
        nav_parts.append(
            f'        <a class="next" href="{next_link[0]}"><span class="nav-dir">Next <i class="fa-solid fa-arrow-right" aria-hidden="true"></i></span>{next_link[1]}</a>'
        )
    page_nav = (
        '      <nav class="page-nav">\n' + "\n".join(nav_parts) + "\n      </nav>"
        if nav_parts
        else ""
    )

    katex_css = (
        '  <link rel="stylesheet" href="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.css">\n'
        if use_math
        else ""
    )
    katex_js = (
        '  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/katex.min.js"></script>\n'
        '  <script defer src="https://cdn.jsdelivr.net/npm/katex@0.16.11/dist/contrib/auto-render.min.js"></script>\n'
        if use_math
        else ""
    )
    meta_desc = PAGE_DESCRIPTIONS[filename]
    canonical = f"{SITE_URL}/" if filename == "index.html" else f"{SITE_URL}/{filename}"
    full_title = "paulicert — Documentation" if filename == "index.html" else f"{title} — paulicert"

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8">
  <meta name="viewport" content="width=device-width, initial-scale=1.0">
  <title>{title} &mdash; paulicert</title>
  <meta name="description" content="{meta_desc}">
  <link rel="canonical" href="{canonical}">
  <meta property="og:type" content="website">
  <meta property="og:site_name" content="paulicert">
  <meta property="og:title" content="{full_title}">
  <meta property="og:description" content="{meta_desc}">
  <meta property="og:url" content="{canonical}">
  <meta property="og:image" content="{OG_IMAGE}">
  <meta name="twitter:card" content="summary_large_image">
  <meta name="twitter:title" content="{full_title}">
  <meta name="twitter:description" content="{meta_desc}">
  <meta name="twitter:image" content="{OG_IMAGE}">
  <link rel="icon" href="{FAVICON_DIR}/favicon.ico" sizes="any">
  <link rel="icon" type="image/png" href="{FAVICON_DIR}/apple-touch-icon.png">
  <link rel="apple-touch-icon" href="{FAVICON_DIR}/apple-touch-icon.png">
{katex_css}  <link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/font-awesome/6.5.2/css/all.min.css">
  <link rel="stylesheet" href="assets/css/style.css">
</head>
<body>

  <header class="site-header">
    <div class="header-inner">
      <button id="mobileMenuBtn" class="mobile-menu-btn" aria-label="Toggle navigation"><i class="fa-solid fa-bars" aria-hidden="true"></i></button>
      <a href="index.html" class="brand-link">
        <img src="{FAVICON_DIR}/apple-touch-icon.png" alt="" class="brand-icon">
        <span class="brand-title">paulicert</span>
        <span class="brand-version">v0.1.0</span>
      </a>
      <div class="header-spacer"></div>
      <div class="search-wrapper">
        <i class="fa-solid fa-magnifying-glass search-icon" aria-hidden="true"></i>
        <input type="text" id="globalSearchInput" class="search-input" placeholder="Search..." autocomplete="off">
        <span class="search-kbd">/</span>
        <div id="globalSearchDropdown" class="search-dropdown"></div>
      </div>
      <a class="header-link" href="https://github.com/moefqy/paulicert" target="_blank" rel="noopener" aria-label="GitHub repository"><i class="fa-brands fa-github" aria-hidden="true"></i><span class="header-link-text">GitHub</span></a>
    </div>
  </header>

  <div class="doc-layout">
    <aside id="docSidebar" class="doc-sidebar">
      <p class="toc-label">Documentation</p>
      <ul class="toc-pages">
{nav_items(NAV_DOC)}
      </ul>
      <p class="toc-label">API Reference</p>
      <ul class="toc-pages">
{nav_items(NAV_API)}
      </ul>
    </aside>
    <div id="sidebarBackdrop" class="sidebar-backdrop" aria-hidden="true"></div>

    <main class="doc-main">
      <div class="breadcrumb">{breadcrumb}</div>
{body}
{page_nav}
    </main>
  </div>

  <footer class="site-footer">
    <div class="footer-inner">
      &copy; 2026 paulicert by <a href="https://moefqy.com" target="_blank" rel="noopener">moefqy.com</a>. All rights reserved.
    </div>
  </footer>

{katex_js}  <script defer src="assets/js/main.js"></script>
</body>
</html>
"""
    (WEB / filename).write_text(html)


# ==============================================================================
# 1. index.html — Overview
# ==============================================================================
render_page(
    "index.html",
    "Documentation",
    "Documentation",
    r"""
      <h1 class="page-title">paulicert</h1>
      <p class="page-lead">
        <strong>Can you trust a Pauli-noise simulation of your quantum error-correcting code?</strong>
        Large-scale QEC simulations model noise as random Pauli errors (<code>X</code>, <code>Y</code>, <code>Z</code> flips) so stabilizer tableaux run in polynomial time. Physical qubits, however, also suffer <strong>coherent</strong> and non-unital processes &mdash; such as gate over-rotations <code>R_X(&theta;) = exp(&minus;i&theta;X/2)</code> and <code>T1</code> relaxation &mdash; which stabilizer simulators approximate via the <strong>Pauli Twirl Approximation (PTA)</strong>, replacing <code>R_X(&theta;)</code> with a stochastic <code>X</code> flip of probability <code>p = sin&sup2;(&theta;/2)</code>. <code>paulicert</code> is a Qiskit-native library that certifies when that Pauli replacement is exact, quantifies the exact logical-channel discrepancy when it fails, and finds the minimum subset of qubits to Pauli-twirl &mdash; alongside local Clifford deformations that rotate stabilizer checks away from coherent noise.
      </p>

      <h2 id="how-it-works">How It Works</h2>
      <div class="card-grid">
        <div class="card">
          <p class="card-title"><span class="step-num">1</span>Check</p>
          <p><a href="api-certify.html#pauli_exact"><code>pauli_exact</code></a> checks in milliseconds whether coherent errors can interfere inside your code (scales up to <code>[[756, 16, &le;34]]</code> qLDPC codes).</p>
        </div>
        <div class="card">
          <p class="card-title"><span class="step-num">2</span>Measure</p>
          <p><a href="api-analysis.html#logical_channel"><code>logical_channel</code></a> computes the exact decoded logical channel under true vs. Pauli-twirled noise (<code>gap</code> and <code>choi_distance</code>).</p>
        </div>
        <div class="card">
          <p class="card-title"><span class="step-num">3</span>Fix</p>
          <p><a href="api-certify.html#minimal_twirl_set"><code>minimal_twirl_set</code></a> finds the smallest subset of qubits to physically twirl, and <a href="api-codes.html#deform_stabilizer_code"><code>deform_stabilizer_code</code></a> rotates stabilizers away from the noise.</p>
        </div>
      </div>

      <h2 id="the-problem">The Problem in One Table</h2>
      <p>
        Take the <code>[[7, 1, 3]]</code> Steane code under a small coherent X over-rotation on every qubit (parameterized by single-qubit flip probability <code>p = sin&sup2;(&theta;/2)</code>):
      </p>
      <div class="table-wrap">
        <table class="booktabs">
          <thead>
            <tr><th>Physical error <code>p</code></th><th>Pauli model</th><th>True coherent channel</th><th>Steane + twirl 3 qubits</th><th>Better than bare qubit? (Pauli / True / Twirl 3)</th></tr>
          </thead>
          <tbody>
            <tr><td>1.0%</td><td>0.20%</td><td>0.59%</td><td>0.20%</td><td>yes / yes / yes</td></tr>
            <tr><td>1.5%</td><td>0.44%</td><td>1.28%</td><td>0.44%</td><td>yes / yes / yes</td></tr>
            <tr><td><strong>2.0%</strong></td><td>0.76%</td><td><strong>2.19%</strong></td><td><strong>0.76%</strong></td><td>yes / <strong>no</strong> / <strong>yes (2.6&times;)</strong></td></tr>
            <tr><td>3.0%</td><td>1.64%</td><td>4.60%</td><td>1.64%</td><td>yes / <strong>no</strong> / <strong>yes</strong></td></tr>
            <tr><td>5.0%</td><td>4.15%</td><td>11.06%</td><td>4.15%</td><td>yes / <strong>no</strong> / <strong>yes</strong></td></tr>
          </tbody>
        </table>
      </div>
      <p>
        The Pauli simulation puts the break-even point at <strong>6.5%</strong>, while the true coherent break-even is <strong>1.8%</strong>. At <code>p = 2.0%</code>, untwirled Steane (<code>2.19%</code>) is worse than sending a bare qubit (<code>2.00%</code>) — yet physically twirling just <strong>3 of the 7 qubits</strong> <code>(0, 1, 2)</code> breaks the interference and drops the real error down to <strong>0.76%</strong>. See <a href="foundations.html#selective-twirl">Foundations</a> for the exact step-by-step math.
      </p>

      <figure class="fig">
        <img src="assets/img/figures/steane_break_even.png" alt="Steane break-even shift under coherent X noise">
        <figcaption><span class="cap-label">Fig. 1.</span>Block logical error rate of the Steane code under coherent X over-rotation. Between 1.8% and 6.5%, the Pauli model predicts error suppression while the true coherent channel makes the qubit worse; physically twirling just 3 qubits <code>{0, 1, 2}</code> collapses the true curve right back onto the Pauli baseline.</figcaption>
      </figure>

      <h2 id="installation">Installation</h2>
      <p>Requires Python 3.10+ with Qiskit 2.x, Qiskit Aer, NumPy, and Matplotlib (no extra dependencies).</p>
      <figure class="listing">
        <pre><code class="lang-sh">pip install paulicert</code></pre>
      </figure>
      <p class="cont">Or install from source:</p>
      <figure class="listing">
        <pre><code class="lang-sh">git clone https://github.com/moefqy/paulicert.git
cd paulicert
pip install -e .</code></pre>
      </figure>

      <h2 id="quickstart">Quick Start</h2>
      <p>
        A <strong>witness</strong> is a non-identity stabilizer (or normalizer element when <code>full_channel=True</code>) whose Paulis all lie inside the channel&rsquo;s active coherent error axes, allowing distinct error paths to interfere. Zero witnesses means the Pauli Twirl Approximation is guaranteed exact.
      </p>
      <figure class="listing">
        <figcaption>Certify Steane, compute the exact logical-channel gap, twirl only 3 qubits, and check full-channel exactness on <code>[[5, 1, 3]]</code>.</figcaption>
        <pre><code>import paulicert as pc

steane = pc.get_preset_code("7-1-3-steane")
noise = pc.CHANNEL_FAMILIES["coherent_x"](0.01)  # p = sin^2(theta/2) = 0.01

# 1. Is Pauli simulation guaranteed exact for logical fidelity?
cert = pc.pauli_exact(steane, noise)
print(f"exact={cert.exact} | witnesses={cert.num_witnesses} | min_weight={cert.min_witness_weight}")
# exact=False | witnesses=7 | min_weight=4

# 2. Measure the exact true vs. Pauli logical channel
lc = pc.logical_channel(steane, noise)
print(f"true={lc.infidelity:.4e} | PTA={lc.twirled_infidelity:.4e} | gap={lc.gap:.4f} | D_Choi={lc.choi_distance:.2e}")
# true=5.8784e-03 | PTA=2.0041e-03 | gap=2.9332 | D_Choi=1.28e-02

# 3. Twirl only the minimum 3 qubits to restore exactness (gap = 1.0)
ts = pc.minimal_twirl_set(steane, noise)
pauli_ch = pc.pauli_channel(*pc.pauli_twirl(noise)[1:])
twirled = [pauli_ch if q in ts.qubits else noise for q in range(steane.n)]
print(f"Qubits to twirl: {ts.qubits} ({len(ts.qubits)}/{steane.n} qubits, provably_minimal={ts.provably_minimal})")
print(f"After twirling : exact={pc.pauli_exact(steane, twirled).exact} | gap={pc.logical_channel(steane, twirled).gap:.6f}")
# Qubits to twirl: (0, 1, 2) (3/7 qubits, provably_minimal=True)
# After twirling : exact=True | gap=1.000000

# 4. Fidelity exactness vs. full superoperator identity on [[5, 1, 3]]
five = pc.get_preset_code("5-1-3-perfect")
print("[[5, 1, 3]] exact       :", pc.pauli_exact(five, noise, full_channel=False).exact)  # True  (gap = 1.0)
print("[[5, 1, 3]] full_channel:", pc.pauli_exact(five, noise, full_channel=True).exact)   # False (logical XXXXX, D_Choi = 3.90e-05)</code></pre>
      </figure>

      <h2 id="why-amplitudes">Why: Amplitudes Add, Probabilities Don&rsquo;t</h2>
      <p>
        Write the Steane stabilizers in textbook order (qubit 0 on the left):
      </p>
      <figure class="listing">
        <pre><code class="lang-plain">g1 = XIIXIXX   g4 = ZIIZIZZ
g2 = IXIXXIX   g5 = IZIZZIZ
g3 = IIXIXXX   g6 = IIZIZZZ        logical X_L = IIIXXXI</code></pre>
      </figure>
      <p class="cont">
        <em>Qubit ordering:</em> Prose tables place qubit <code>0</code> on the left (<code>XIIXIXX</code>). <a href="api-codes.html#from_pauli_list"><code>from_pauli_list</code></a> defaults to Qiskit&rsquo;s right-to-left label order; pass <code>qiskit_order=False</code> when supplying left-to-right textbook strings.
      </p>
      <p>
        Take one syndrome, <code>000110</code>. The decoder reads it as &ldquo;X on qubit 3&rdquo; and applies <code>IIIXIII</code>. Three different two-qubit errors also produce this exact syndrome:
      </p>
      <div class="table-wrap">
        <table class="booktabs">
          <thead>
            <tr><th>Actual error</th><th>After correction</th><th>Effect on the encoded qubit</th></tr>
          </thead>
          <tbody>
            <tr><td><code>IIIXIII</code></td><td><code>IIIIIII</code></td><td>Corrected (no error)</td></tr>
            <tr><td><code>XXIIIII</code></td><td><code>XXIXIII</code> = <span class="overbar">X</span> &middot; g<sub>1</sub>g<sub>2</sub></td><td>Logical <span class="overbar">X</span> error</td></tr>
            <tr><td><code>IIXIIIX</code></td><td><code>IIXXIIX</code> = <span class="overbar">X</span> &middot; g<sub>3</sub></td><td>Logical <span class="overbar">X</span> error</td></tr>
            <tr><td><code>IIIIXXI</code></td><td><code>IIIXXXI</code> = <span class="overbar">X</span></td><td>Logical <span class="overbar">X</span> error</td></tr>
          </tbody>
        </table>
      </div>
      <p>
        The three failures differ only by stabilizers, so they act identically on the code: they all apply logical <span class="overbar">X</span>.
      </p>
      <ul class="plain">
        <li><strong>Pauli model:</strong> Three separate random events of probability <code>p&sup2;</code> each, so the probabilities add: <code>3p&sup2;</code>. Summed over the 7 syndromes this gives <strong><code>21p&sup2;</code></strong>.</li>
        <li><strong>Coherent noise:</strong> Three branches of one superposition, each with amplitude <code>&minus;p</code>, ending in the same state. The amplitudes add <em>before</em> squaring: <code>|3p|&sup2; = 9p&sup2;</code>. Summed over the 7 syndromes this gives <strong><code>63p&sup2;</code></strong>.</li>
      </ul>
      <p>
        At leading order in <code>p</code>, constructive interference across stabilizer-equivalent failure paths triples the logical infidelity (<code>63p&sup2;</code> vs. <code>21p&sup2;</code>).
      </p>
      <p>
        <strong>Why <code>[[5, 1, 3]]</code> is immune to this fidelity bias:</strong> coherent X noise only produces X-type errors. For two error branches to merge inside a stabilizer coset, they must differ by a stabilizer made only of X&rsquo;s. Steane has 7 such stabilizers; the 5-qubit code (<code>XZZXI</code>, &hellip;) has none, so its Pauli model matches exact logical fidelity (<code>gap = 1.0</code>). Passing <code>full_channel=True</code> also checks logical operators &mdash; essential across <code>M</code> repeated QEC cycles, where a residual logical rotation would otherwise accumulate coherently as <code>M&sup2;</code> instead of <code>M</code> &mdash; flagging the weight-5 logical <span class="overbar">X</span> (<code>XXXXX</code>) on <code>[[5, 1, 3]]</code>. For the full formal proof and the 8-run selective-twirling sign table, see <a href="foundations.html">Foundations</a>.
      </p>

      <h2 id="scope">Scope and Limitations</h2>
      <ul class="plain">
        <li><strong>Complementary to Stim:</strong> Stim simulates Pauli noise at millions of shots per second; <code>paulicert</code> checks beforehand whether Pauli simulation is actually faithful for your code and physical noise model, and tells you the fewest qubits to twirl if it isn&rsquo;t.</li>
        <li><strong>Distance suppresses logical rotations, not low-weight check interference:</strong> Off-diagonal logical coherence scales as <code>O(&theta;^d)</code> and decays exponentially with code distance <code>d</code> (Beale et al., PRL 2018; Iverson &amp; Preskill, NJP 2020), whereas diagonal infidelity bias (<code>gap != 1</code>) is governed by minimum witness weight &mdash; sharpest in small near-term codes and persistent in large CSS/qLDPC families whenever constant-weight checks align with a coherent error axis.</li>
        <li><strong>Independent single-qubit code-capacity model only:</strong> Single-qubit noise acts independently once on each data qubit with ideal syndrome extraction and one round of lookup-table recovery. Correlated two-qubit coherent noise (e.g. ZZ crosstalk), circuit-level noise, and measurement errors are outside v0.1.</li>
        <li><strong>Scaling &amp; four simulation engines:</strong> Exact superoperators (<code>logical_channel</code>, <code>method="exact_channel"</code>) and coset ML decoding support <code>n &le; 10</code>; lookup-table error-rate sweeps support <code>r &le; 16</code>; Qiskit V2 <code>SamplerV2</code> Pauli-frame circuit simulation (<code>method="aer_circuit"</code>) supports <code>n + k &le; 24</code>. Certification (<code>pauli_exact</code>, <code>minimal_twirl_set</code>) scales in milliseconds&ndash;seconds to large qLDPC codes up to <code>[[756, 16, &le;34]]</code>.</li>
        <li><strong>Sufficient, not necessary &amp; calibrated-channel threshold (<code>tol=1e-10</code>):</strong> <code>exact=True</code> is a proof of equality; <code>exact=False</code> warns that interference is possible, not guaranteed. On tomographically calibrated hardware gates with small off-axis tilt, raise <code>tol</code> to match your physical floor or inspect quantitative <code>gap</code> and <code>choi_distance</code> via <code>logical_channel</code> (<code>n &le; 10</code>).</li>
        <li><strong>Validated:</strong> Cross-checked to machine precision against 10 published papers and 980 exact sweep points (see <a href="benchmarks.html">Benchmarks</a>).</li>
      </ul>

      <h2 id="where-to-go">Where to Go Next</h2>
      <div class="table-wrap">
        <table class="booktabs">
          <thead>
            <tr><th>Page</th><th>Best for</th></tr>
          </thead>
          <tbody>
            <tr><td><a href="foundations.html">Foundations</a></td><td>Understanding the math: coherent interference, the 8-run Steane sign table, Theorem 1a/1b, minimal twirling, and references.</td></tr>
            <tr><td><a href="benchmarks.html">Benchmarks</a></td><td>Viewing the 980-row exact sweep, 10-paper machine-precision validation, and scaling across all 7 Bravyi et al. BB codes.</td></tr>
            <tr><td><a href="examples.html">Examples</a></td><td>Task-driven copy-and-run workflows from the four executed Jupyter notebooks (<code>01</code>&ndash;<code>04</code>).</td></tr>
            <tr><td><a href="api-certify.html">API Reference</a></td><td>Fast lookup of every public function, class, parameter, and return value (no math walls).</td></tr>
          </tbody>
        </table>
      </div>

      <h2 id="citation">Citation &amp; License</h2>
      <p>
        Created by <strong>A Muh Mufqi Zuhudi</strong> and released under the <a href="https://github.com/moefqy/paulicert/blob/main/LICENSE" target="_blank" rel="noopener">Apache-2.0 License</a>. Machine-readable citation metadata is available in <a href="https://github.com/moefqy/paulicert/blob/main/CITATION.cff" target="_blank" rel="noopener"><code>CITATION.cff</code></a>:
      </p>
      <figure class="listing">
        <pre><code class="lang-plain">@software{zuhudi2026paulicert,
  author  = {Zuhudi, A Muh Mufqi},
  title   = {paulicert: Exactness Certificates for Pauli-Channel Simulation of Stabilizer Codes},
  version = {0.1.0},
  year    = {2026},
  license = {Apache-2.0},
  url     = {https://paulicert.moefqy.com}
}</code></pre>
      </figure>
""",
    None,
    ("foundations.html", "Foundations"),
    use_math=False,
)

# ==============================================================================
# 2. foundations.html — Mathematical Foundations
# ==============================================================================
render_page(
    "foundations.html",
    "Foundations",
    '<a href="index.html">Documentation</a> / Foundations',
    r"""
      <h1 class="page-title">Foundations</h1>
      <p class="page-lead">
        This page gives the mathematical definitions, theorems, and derivations implemented in <code>paulicert</code>. For empirical sweeps, literature validation tables, and large-qLDPC timings, see <a href="benchmarks.html">Benchmarks</a>.
      </p>

      <details id="notation" class="notation-ref">
        <summary>Notation &amp; Python API quick reference</summary>
        <div class="notation-body">
          <div class="table-wrap">
            <table class="booktabs">
              <thead>
                <tr><th>Symbol</th><th>Meaning</th><th>Python API</th></tr>
              </thead>
              <tbody>
                <tr><td>$[[n, k, d]],\; r = n - k$</td><td>Physical qubits, encoded logical qubits, code distance, and independent checks</td><td><a href="api-codes.html#StabilizerCode"><code>code.n, code.k, code.d, code.r</code></a></td></tr>
                <tr><td>$\mathcal{S},\; \mathcal{N}(\mathcal{S})$</td><td>Abelian $+1$ stabilizer group and its Pauli normalizer (all $n$-qubit Paulis commuting with $\mathcal{S}$)</td><td><a href="api-codes.html#StabilizerCode"><code>code.to_pauli_list()</code></a>, <code>code.x_bar</code>, <code>code.z_bar</code></td></tr>
                <tr><td>$\boldsymbol{\chi}^{(q)},\; \mathbf{p}^{(q)}$</td><td>Single-qubit Pauli process matrix ($\operatorname{Tr}\boldsymbol{\chi}^{(q)} = 1$) and diagonal Pauli twirl $(p_I, p_X, p_Y, p_Z)$</td><td><code>Chi(ch)</code> ($\operatorname{Tr}=2$), <a href="api-noise-decode.html#pauli_twirl"><code>pauli_twirl(ch)</code></a></td></tr>
                <tr><td>$A_q,\; L = \prod_q \langle A_q \rangle$</td><td>Active off-diagonal Pauli products on qubit $q$, and their subgroup closure in $\mathbb{F}_2^{2n}$</td><td><a href="api-certify.html#PauliExactness"><code>cert.coherent_sets</code></a></td></tr>
                <tr><td>$\mathcal{W}_{\mathcal{S}},\; \mathcal{W}_{\mathcal{N}}$</td><td>Stabilizer witnesses ($\mathcal{S} \cap \prod_q A_q \setminus \{\mathbf{I}\}$) and normalizer witnesses ($\mathcal{N}(\mathcal{S}) \cap \prod_q A_q \setminus \{\mathbf{I}\}$)</td><td><a href="api-certify.html#pauli_exact"><code>pauli_exact(..., full_channel=...)</code></a></td></tr>
                <tr><td>$T,\; \pi_T$</td><td>Subset of data qubits physically Pauli-twirled, and coordinate projection onto $T$</td><td><a href="api-certify.html#minimal_twirl_set"><code>minimal_twirl_set(code, ch).qubits</code></a></td></tr>
                <tr><td>$\mathbf{s} \in \mathbb{F}_2^r,\; \mathbf{R}_{\mathbf{s}}$</td><td>Binary syndrome bitstring and deterministic lookup-table Pauli recovery operator</td><td><a href="api-noise-decode.html#compute_syndrome"><code>compute_syndrome</code></a>, <a href="api-noise-decode.html#StabilizerLUTDecoder"><code>StabilizerLUTDecoder</code></a></td></tr>
                <tr><td>$\Lambda,\; \Lambda_{\mathrm{PTA}}$</td><td>Decoded $k$-qubit logical channel under true physical noise vs. Pauli-twirled noise</td><td><a href="api-analysis.html#LogicalChannel"><code>lc.superop, lc.twirled_superop</code></a></td></tr>
                <tr><td>$1 - F_e(\Lambda),\; \operatorname{gap}$</td><td>Block logical entanglement infidelity and ratio $(1 - F_e(\Lambda)) / (1 - F_e(\Lambda_{\mathrm{PTA}}))$</td><td><a href="api-analysis.html#LogicalChannel"><code>lc.infidelity, lc.gap</code></a></td></tr>
                <tr><td>$D_{\mathrm{Choi}},\; \|\cdot\|_\diamond$</td><td>Normalized Choi trace distance in $[0, 1]$ and diamond norm ($\Lambda = \Lambda_{\mathrm{PTA}} \Leftrightarrow D_{\mathrm{Choi}} = 0$)</td><td><a href="api-analysis.html#LogicalChannel"><code>lc.choi_distance</code></a></td></tr>
              </tbody>
            </table>
          </div>
        </div>
      </details>

      <h2 id="interference">Coherent Interference Inside a Syndrome Coset</h2>
      <p>
        Every single-qubit CPTP noise channel $\mathcal{E}$ has a unique $4 \times 4$ process matrix $\boldsymbol{\chi}$ in the Pauli basis $\{\boldsymbol{\sigma}_0, \boldsymbol{\sigma}_1, \boldsymbol{\sigma}_2, \boldsymbol{\sigma}_3\} = \{\mathbf{I}, \mathbf{X}, \mathbf{Y}, \mathbf{Z}\}$ [<a href="#ref-6">6</a>], [<a href="#ref-10">10</a>]:
      </p>
      <div class="equation">$$\mathcal{E}(\boldsymbol{\rho}) = \sum_{m} \mathbf{K}_m \boldsymbol{\rho} \mathbf{K}_m^{\dagger} = \sum_{a,b=0}^{3} \chi_{ab}\, \boldsymbol{\sigma}_a \boldsymbol{\rho} \boldsymbol{\sigma}_b^{\dagger}, \qquad \operatorname{Tr}(\boldsymbol{\chi}) = 1 \tag{1}$$</div>
      <p class="cont">
        where $\boldsymbol{\rho}$ is a single-qubit density operator and $\{\mathbf{K}_m\}$ are Kraus operators ($\sum_m \mathbf{K}_m^{\dagger}\mathbf{K}_m = \mathbf{I}$). <em>Convention note:</em> Here $\boldsymbol{\chi}$ uses unnormalized Paulis ($\operatorname{Tr}(\boldsymbol{\chi}) = 1$), whereas Qiskit&rsquo;s <code>Chi</code> scales basis elements by $2^{-n/2}$ so <code>np.trace(Chi(op).data) == 2**n</code>. The <strong>Pauli twirl approximation (PTA)</strong> averages $\mathcal{E}$ over random Pauli conjugations, keeping only the diagonal entries $p_a = \chi_{aa}$ and discarding all off-diagonal terms $\chi_{ab}$ ($a \ne b$) [<a href="#ref-6">6</a>], [<a href="#ref-7">7</a>], [<a href="#ref-16">16</a>]:
      </p>
      <div class="equation">$$\mathcal{E}_{\mathrm{PTA}}(\boldsymbol{\rho}) = \frac{1}{4}\sum_{c=0}^{3}\boldsymbol{\sigma}_c\,\mathcal{E}(\boldsymbol{\sigma}_c \boldsymbol{\rho}\boldsymbol{\sigma}_c)\,\boldsymbol{\sigma}_c = \sum_{a=0}^{3} p_a\, \boldsymbol{\sigma}_a \boldsymbol{\rho} \boldsymbol{\sigma}_a, \qquad p_a = \chi_{aa} \tag{2}$$</div>

      <h3 id="steane-example">Worked Example: Why Steane Fails 3&times; Faster Under Coherent X Noise</h3>
      <p>
        Consider the $[[7, 1, 3]]$ Steane code ($n = 7$ physical qubits, $k = 1$ logical qubit, distance $d = 3$) with pure-$\mathbf{X}$ stabilizer generators $\mathbf{g}_1 = \mathtt{XIIXIXX}$, $\mathbf{g}_2 = \mathtt{IXIXXIX}$, $\mathbf{g}_3 = \mathtt{IIXIXXX}$ and logical operator $\bar{\mathbf{X}} = \mathtt{IIIXXXI}$ (qubit 0 on the left). Under a coherent over-rotation $\mathbf{U}(\theta) = \cos(\theta/2)\mathbf{I} - i\sin(\theta/2)\mathbf{X}$ ($p = \sin^2(\theta/2)$) on every qubit [<a href="#ref-8">8</a>], look at syndrome bitstring $\mathbf{s} = \mathtt{000110}$ (lookup-table recovery $\mathbf{R}_{\mathbf{s}} = \mathbf{X}_3$) acting on an encoded logical state $|\overline{\psi}\rangle$:
      </p>
      <div class="table-wrap">
        <div class="table-caption"><span class="table-label">Table 1.</span>Weight &le; 2 pure-X errors with Steane syndrome <code>000110</code>.</div>
        <table class="booktabs">
          <thead>
            <tr><th>Physical error $\mathbf{E}$</th><th>Pauli string</th><th>Residual $\mathbf{X}_3 \mathbf{E}$</th><th>Action on $|\overline{\psi}\rangle$</th></tr>
          </thead>
          <tbody>
            <tr><td>$\mathbf{X}_3$ (weight 1)</td><td><code>IIIXIII</code></td><td>$\mathbf{I}^{\otimes 7}$</td><td>Corrected ($|\overline{\psi}\rangle$)</td></tr>
            <tr><td>$\mathbf{X}_0\mathbf{X}_1$ (weight 2)</td><td><code>XXIIIII</code></td><td>$\bar{\mathbf{X}}\mathbf{g}_1\mathbf{g}_2$</td><td>Logical error ($\bar{\mathbf{X}}|\overline{\psi}\rangle$)</td></tr>
            <tr><td>$\mathbf{X}_2\mathbf{X}_6$ (weight 2)</td><td><code>IIXIIIX</code></td><td>$\bar{\mathbf{X}}\mathbf{g}_3$</td><td>Logical error ($\bar{\mathbf{X}}|\overline{\psi}\rangle$)</td></tr>
            <tr><td>$\mathbf{X}_4\mathbf{X}_5$ (weight 2)</td><td><code>IIIIXXI</code></td><td>$\bar{\mathbf{X}}$</td><td>Logical error ($\bar{\mathbf{X}}|\overline{\psi}\rangle$)</td></tr>
          </tbody>
        </table>
      </div>
      <p>
        Because stabilizers act trivially on the code space ($\mathbf{g}|\overline{\psi}\rangle = |\overline{\psi}\rangle$), all three weight-2 errors share the identical code-space action $\mathbf{X}_3\mathbf{E}|\overline{\psi}\rangle = \bar{\mathbf{X}}|\overline{\psi}\rangle$. For the logical $\bar{\mathbf{X}}$ process weight in syndrome $\mathbf{s}$ (for example flipping $|\overline{0}\rangle \mapsto |\overline{1}\rangle$, or mapping Bell reference $|\overline{\Phi}\rangle \mapsto (\bar{\mathbf{X}} \otimes \mathbf{I})|\overline{\Phi}\rangle \perp |\overline{\Phi}\rangle$ in $1 - F_e$), an incoherent Pauli mixture sums probabilities ($3p^2$), whereas coherent noise sums amplitudes <em>before</em> squaring [<a href="#ref-10">10</a>], [<a href="#ref-12">12</a>]:
      </p>
      <div class="equation">$$P_{\mathrm{Pauli}}(\mathbf{s}) = 3p^2 + O(p^3), \qquad P_{\mathrm{coherent}}(\mathbf{s}) = |-p - p - p|^2 + O(p^3) = 9p^2 + O(p^3) \tag{3}$$</div>
      <p class="cont">
        Summing over all 7 nonzero $\mathbf{Z}$-syndromes gives logical entanglement infidelity $1 - F_e(\Lambda) = 21p^2 + O(p^3)$ (Pauli) versus $63p^2 + O(p^3)$ (coherent) &mdash; a $3\times$ gap at small $p$.
      </p>

      <h2 id="certificate">Two-Tier Witness Certificate</h2>
      <p>
        For independent single-qubit channels $\mathcal{E}_0, \dots, \mathcal{E}_{n-1}$, define each qubit&rsquo;s coherent Pauli-product set (products taken modulo phase $\{\pm 1, \pm i\}$):
      </p>
      <div class="equation">$$A_q = \{\mathbf{I}\} \cup \bigl\{\boldsymbol{\sigma}_a \boldsymbol{\sigma}_b \;:\; \chi^{(q)}_{ab} \ne 0,\; a \ne b\bigr\} \subseteq \{\mathbf{I}, \mathbf{X}, \mathbf{Y}, \mathbf{Z}\} \tag{4}$$</div>
      <p class="cont">
        Let $\mathcal{S}$ be the code&rsquo;s $+1$ stabilizer group and $\mathcal{N}(\mathcal{S})$ its Pauli normalizer (all $n$-qubit Paulis commuting with $\mathcal{S}$, spanning both stabilizers and nontrivial logical operators). Define the <strong>stabilizer witness set</strong> $\mathcal{W}_{\mathcal{S}}$ and <strong>normalizer witness set</strong> $\mathcal{W}_{\mathcal{N}}$:
      </p>
      <div class="equation">$$\begin{aligned}
      \mathcal{W}_{\mathcal{S}} &= \bigl\{ \mathbf{g} \in \mathcal{S} \setminus \{\mathbf{I}^{\otimes n}\} \;:\; \mathbf{g}_q \in A_q \ \forall q \bigr\}, \\
      \mathcal{W}_{\mathcal{N}} &= \bigl\{ \mathbf{g} \in \mathcal{N}(\mathcal{S}) \setminus \{\mathbf{I}^{\otimes n}\} \;:\; \mathbf{g}_q \in A_q \ \forall q \bigr\}
      \end{aligned} \tag{5}$$</div>

      <div class="callout">
        <p><strong>Theorem 1 (Sufficient Conditions for PTA Exactness)</strong> [<a href="#ref-10">10</a>], [<a href="#ref-12">12</a>]: Let $\Lambda$ and $\Lambda_{\mathrm{PTA}}$ denote the decoded $k$-qubit logical channels under $\{\mathcal{E}_q\}$ and $\{\mathcal{E}^{\mathrm{PTA}}_q\}$ for any Pauli recovery table $\{\mathbf{R}_{\mathbf{s}}\}$ (defined explicitly in Eq. 9):</p>
        <p><strong>1a. Diagonal / Fidelity Exactness (<code>full_channel=False</code>):</strong> If $\mathcal{W}_{\mathcal{S}} = \emptyset$, then every diagonal entry of the decoded logical process matrix matches the PTA ($\tilde{\chi}_{a,a} = \tilde{\chi}^{\mathrm{PTA}}_{a,a}$), so entanglement fidelity satisfies $F_e(\Lambda) = F_e(\Lambda_{\mathrm{PTA}})$ and $\operatorname{gap} = (1 - F_e(\Lambda))/(1 - F_e(\Lambda_{\mathrm{PTA}})) = 1$.</p>
        <p><strong>1b. Full Superoperator Exactness (<code>full_channel=True</code>):</strong> If $\mathcal{W}_{\mathcal{N}} = \emptyset$, then every entry (diagonal and off-diagonal) matches, so $\Lambda = \Lambda_{\mathrm{PTA}}$ identically (zero Choi distance $D_{\mathrm{Choi}} = 0$ and diamond distance $\|\Lambda - \Lambda_{\mathrm{PTA}}\|_\diamond = 0$; Eq. 10).</p>
      </div>

      <p>
        <em>Proof idea:</em> A pair $(\mathbf{P}, \mathbf{P}')$ in the Pauli expansion of $\Lambda$ survives syndrome projection only if $\mathbf{s}(\mathbf{P}) = \mathbf{s}(\mathbf{P}')$ ($\mathbf{P}\mathbf{P}' \in \mathcal{N}(\mathcal{S})$). It contributes to a diagonal logical entry $\tilde{\chi}_{a,a}$ only when $\mathbf{R}_{\mathbf{s}}\mathbf{P}$ and $\mathbf{R}_{\mathbf{s}}\mathbf{P}'$ share the same logical coset ($\mathbf{P}\mathbf{P}' \in \mathcal{S}$), while off-diagonal logical coherences $\tilde{\chi}_{a,a'}$ ($a \ne a'$) require $\mathbf{P}\mathbf{P}' \in \mathcal{N}(\mathcal{S}) \setminus \mathcal{S}$. For $\mathbf{P} \ne \mathbf{P}'$, $\prod_q \chi^{(q)}_{P_q P'_q} \ne 0$ requires $(\mathbf{P}\mathbf{P}')_q \in A_q$ on every qubit. On $[[5, 1, 3]]$ under coherent $\mathbf{X}$ noise, $\mathcal{W}_{\mathcal{S}} = \emptyset$ ($\operatorname{gap} \equiv 1$), while $\bar{\mathbf{X}} = \mathbf{X}^{\otimes 5} \in \mathcal{W}_{\mathcal{N}}$ yields an $O(\theta^5)$ logical rotation that accumulates coherently across $M$ QEC cycles as $\Theta(M^2\theta^{10})$ unless <code>full_channel=True</code> holds.
      </p>

      <h3 id="subspace-solver">Polynomial-Time Bit-Packed $\mathbb{F}_2$ Solver</h3>
      <p>
        Over the binary field $\mathbb{F}_2 = \{0, 1\}$ (addition modulo $2$), mapping each $n$-qubit Pauli to its symplectic vector $(\mathbf{x} \mid \mathbf{z}) \in \mathbb{F}_2^{2n}$ turns the subgroup closure $L = \prod_{q=0}^{n-1} \langle A_q \rangle$ into an $\mathbb{F}_2$-linear subspace cut out by per-qubit parity checks $\mathbf{g}\mathbf{C}^T = \mathbf{0} \pmod 2$. With generator matrix $\mathbf{G} = \mathbf{H}$ (or $\mathbf{G} = [\mathbf{H}; \bar{\mathbf{X}}; \bar{\mathbf{Z}}]$ when <code>full_channel=True</code>), the witness subspace
      </p>
      <div class="equation">$$W = \operatorname{rowspace}(\mathbf{G}) \cap L = \bigl\{ \mathbf{c}\mathbf{G} \bmod 2 \;:\; \mathbf{c}(\mathbf{G}\mathbf{C}^{T}) \equiv \mathbf{0} \pmod 2 \bigr\} \tag{6}$$</div>
      <p class="cont">
        is computed via 64-bit word-packed $\mathbb{F}_2$ Gauss&ndash;Jordan elimination. When every $A_q = \langle A_q \rangle$ is a subgroup, $\mathcal{W} = W \setminus \{\mathbf{0}\}$ and $|\mathcal{W}| = 2^{\dim W} - 1$ without enumeration; for non-group channels (such as $A_q = \{\mathbf{I}, \mathbf{X}, \mathbf{Z}\}$), $W$ is filtered directly against $\prod_q A_q$.
      </p>

      <h2 id="selective-twirl">Minimal Selective Pauli Twirling</h2>
      <p>
        Physically Pauli-twirling a subset of qubits $T \subseteq \{0, \dots, n-1\}$ [<a href="#ref-7">7</a>], [<a href="#ref-16">16</a>] sets $A_q \leftarrow \{\mathbf{I}\}$ for all $q \in T$, eliminating every witness $\mathbf{w} \in \mathcal{W}$ whose qubit support $\operatorname{supp}(\mathbf{w})$ intersects $T$. Letting $\pi_T : \mathbb{F}_2^{2n} \to \mathbb{F}_2^{2|T|}$ project onto the $(x_q, z_q)$ coordinates of qubits $q \in T$ and $\mathbf{B}_W \in \mathbb{F}_2^{\dim W \times 2n}$ be a basis for $W$, no nonzero vector in $W$ survives if and only if the column submatrix $\mathbf{B}_W[:, T]$ has full rank:
      </p>
      <div class="equation">$$W \cap \ker(\pi_T) = \{\mathbf{0}\} \quad\Longleftrightarrow\quad \operatorname{rank}_{\mathbb{F}_2}\!\bigl(\mathbf{B}_W[:, T]\bigr) = \dim W \tag{7}$$</div>
      <p class="cont">
        Interleaving the columns of $\mathbf{B}_W$ by qubit $(0, n, 1, n+1, \dots)$ and computing a single bit-packed $\mathbb{F}_2$ RREF extracts pivot qubits $T$ in one pass. Whenever $\dim_{\mathbb{F}_2}\langle A_q \rangle \le 1$ on every qubit, each qubit adds at most $1$ to the rank, so $|T| = \dim W$ is <strong>provably minimal</strong>. For multi-axis or non-group channels with $\dim W \le 20$ (where a single qubit can kill two symplectic columns at once, e.g. $[[5, 1, 3]]$ under tilted $X+Z$ rotation needing only $2$ qubits instead of $4$), <code>minimal_twirl_set</code> filters $W$ to $\mathcal{W}$ and solves the exact minimum hitting-set problem $\min\{|T| : T \cap \operatorname{supp}(\mathbf{w}) \ne \emptyset\ \forall \mathbf{w}\in\mathcal{W}\}$ via inclusion-minimal support pruning and branch-and-bound (<code>provably_minimal=True</code>; accidental coset cancellations [<a href="#ref-11">11</a>] such as $[[4, 2, 2]]$ can still yield $\operatorname{gap} = 1$ with fewer twirled qubits).
      </p>

      <figure class="fig">
        <img src="assets/img/figures/selective_twirl_circuit.svg" alt="Selective Pauli twirling circuit on the [[7, 1, 3]] Steane QEC cycle">
        <figcaption><span class="cap-label">Fig. 1.</span>Code-capacity QEC cycle with minimal selective Pauli twirling on $[[7, 1, 3]]$ Steane. Only the 3 certified qubits $T = \{0, 1, 2\}$ are sandwiched by random single-qubit Pauli gates $\mathbf{P}_q \in \{\mathbf{I}, \mathbf{X}, \mathbf{Y}, \mathbf{Z}\}$ before and after the physical noise $\mathcal{E}$; qubits $\{3, 4, 5, 6\}$ pass through $\mathcal{E}$ with zero twirling gates.</figcaption>
      </figure>

      <h3 id="sign-table">Why Twirling Only 3 of Steane&rsquo;s 7 Qubits Cuts the Real Error 3&times;</h3>
      <p>
        Twirling qubit $q \in T$ applies a random Pauli $\mathbf{P}_q \in \{\mathbf{I}, \mathbf{X}, \mathbf{Y}, \mathbf{Z}\}$ before and after $\mathbf{U}_q = c\,\mathbf{I} - i s\,\mathbf{X}_q$, producing $\mathbf{P}_q\mathbf{U}_q\mathbf{P}_q = c\,\mathbf{I} - i(b_q s)\,\mathbf{X}_q$ with random sign $b_q = +1$ ($\mathbf{I}, \mathbf{X}$) or $b_q = -1$ ($\mathbf{Y}, \mathbf{Z}$). Single-qubit error probability $p = s^2$ is unchanged, but in Steane syndrome <code>000110</code> the failure probability for $T = \{0, 1, 2\}$ (leaving qubits $3, 4, 5, 6$ untwirled) becomes $(b_0 b_1 + b_2 + 1)^2 p^2$ across the $2^3 = 8$ equally likely runs:
      </p>
      <div class="table-wrap">
        <div class="table-caption"><span class="table-label">Table 2.</span>Explicit 8-run sign cancellation in Steane syndrome <code>000110</code> when twirling only qubits <code>{0, 1, 2}</code>.</div>
        <table class="booktabs">
          <thead>
            <tr><th>Run</th><th>$(b_0, b_1, b_2)$</th><th>$\mathbf{X}_0\mathbf{X}_1$ ($b_0 b_1$)</th><th>$\mathbf{X}_2\mathbf{X}_6$ ($b_2$)</th><th>$\mathbf{X}_4\mathbf{X}_5$ ($+1$)</th><th>Amplitude sum</th><th>Failure prob.</th></tr>
          </thead>
          <tbody>
            <tr><td>1</td><td>$(+1, +1, +1)$</td><td>$+1$</td><td>$+1$</td><td>$+1$</td><td>$+3$</td><td>$9p^2$</td></tr>
            <tr><td>2</td><td>$(+1, +1, -1)$</td><td>$+1$</td><td>$-1$</td><td>$+1$</td><td>$+1$</td><td>$1p^2$</td></tr>
            <tr><td>3</td><td>$(+1, -1, +1)$</td><td>$-1$</td><td>$+1$</td><td>$+1$</td><td>$+1$</td><td>$1p^2$</td></tr>
            <tr><td>4</td><td>$(+1, -1, -1)$</td><td>$-1$</td><td>$-1$</td><td>$+1$</td><td>$-1$</td><td>$1p^2$</td></tr>
            <tr><td>5</td><td>$(-1, +1, +1)$</td><td>$-1$</td><td>$+1$</td><td>$+1$</td><td>$+1$</td><td>$1p^2$</td></tr>
            <tr><td>6</td><td>$(-1, +1, -1)$</td><td>$-1$</td><td>$-1$</td><td>$+1$</td><td>$-1$</td><td>$1p^2$</td></tr>
            <tr><td>7</td><td>$(-1, -1, +1)$</td><td>$+1$</td><td>$+1$</td><td>$+1$</td><td>$+3$</td><td>$9p^2$</td></tr>
            <tr><td>8</td><td>$(-1, -1, -1)$</td><td>$+1$</td><td>$-1$</td><td>$+1$</td><td>$+1$</td><td>$1p^2$</td></tr>
            <tr><td colspan="6"><strong>Average over 8 runs (vs. $9p^2$ untwirled)</strong></td><td><strong>$3p^2$</strong></td></tr>
          </tbody>
        </table>
      </div>
      <p>
        Every one of the 7 nonzero $\mathbf{Z}$-syndromes drops from $9p^2$ to $3p^2$ ($21p^2$ total instead of $63p^2$). By contrast, the rank-deficient 3-set $\{0, 1, 3\}$ misses $\mathbf{g}_3 = \mathtt{IIXIXXX}$ (support $\{2, 4, 5, 6\}$), leaving $\mathbf{X}_2\mathbf{X}_6$ and $\mathbf{X}_4\mathbf{X}_5$ phase-locked at $27p^2$ total (Fig. 2). Reproduce both Table 1 and Table 2 live in Python in <a href="examples.html#nb-under-hood">Notebook 04</a>.
      </p>

      <figure class="fig">
        <img src="assets/img/figures/selective_twirl_steane.png" alt="Selective twirling on Steane coherent X">
        <figcaption><span class="cap-label">Fig. 2.</span>Selective Pauli twirling [<a href="#ref-7">7</a>] on Steane under coherent X noise ($p = 0.01$). Twirling the minimal 3-set $\{0, 1, 2\}$ restores $\operatorname{gap} = 1.000000$; the rank-deficient set $\{0, 1, 3\}$ leaves $\operatorname{gap} = 1.276$.</figcaption>
      </figure>

      <h2 id="formalism">Stabilizer Formalism, Channels, and Decoded Superoperators</h2>

      <h3 id="codes-math">Stabilizer Codes, Clifford Deformations, and qLDPC Constructions</h3>
      <p>
        An $[[n, k, d]]$ stabilizer code is represented by $\mathbf{H} = [\mathbf{H}_X \mid \mathbf{H}_Z] \in \mathbb{F}_2^{m \times 2n}$ with symplectic commutativity $(\mathbf{H}_X \mathbf{H}_Z^T + \mathbf{H}_Z \mathbf{H}_X^T) \bmod 2 = \mathbf{0}$ [<a href="#ref-1">1</a>], [<a href="#ref-2">2</a>]. Two-phase Gaussian elimination with Pauli phase tracking gives Gottesman standard form, canonical logical operators $\bar{\mathbf{X}}, \bar{\mathbf{Z}}$, and physical-order encoding circuits [<a href="#ref-1">1</a>]. Local single-qubit Clifford deformations in $\mathrm{Sp}(2, \mathbb{F}_2) \cong S_3$ (such as XZZX [<a href="#ref-5">5</a>], [<a href="#ref-15">15</a>], [<a href="#ref-17">17</a>]; complementary to concatenated constant-excitation codes that avoid coherent phase errors [<a href="#ref-13">13</a>]) rotate stabilizer axes away from biased or coherent noise while preserving $[[n, k, d]]$ (canonicalizing redundant generators via RREF if local Clifford phases frustrate a dependent check). Two sparse CSS qLDPC families are built in &mdash; Tillich&ndash;Z&eacute;mor hypergraph products [<a href="#ref-3">3</a>] and Bravyi et al. bivariate bicycle codes [<a href="#ref-4">4</a>]:
      </p>
      <div class="equation">$$\begin{aligned}
      \mathbf{H}_X^{\mathrm{HGP}} &= [\mathbf{H}_1 \otimes \mathbf{I}_{n_2} \mid \mathbf{I}_{m_1} \otimes \mathbf{H}_2^{T}], &
      \mathbf{H}_Z^{\mathrm{HGP}} &= [\mathbf{I}_{n_1} \otimes \mathbf{H}_2 \mid \mathbf{H}_1^{T} \otimes \mathbf{I}_{m_2}], \\
      \mathbf{H}_X^{\mathrm{BB}} &= [\mathbf{A}(\mathbf{x},\mathbf{y}) \mid \mathbf{B}(\mathbf{x},\mathbf{y})], &
      \mathbf{H}_Z^{\mathrm{BB}} &= [\mathbf{B}(\mathbf{x},\mathbf{y})^{T} \mid \mathbf{A}(\mathbf{x},\mathbf{y})^{T}]
      \end{aligned} \tag{8}$$</div>
      <p class="cont">
        where $\mathbf{H}_i \in \mathbb{F}_2^{m_i \times n_i}$ ($i = 1, 2$) are classical parity-check matrices, and $\mathbf{A}(\mathbf{x},\mathbf{y}), \mathbf{B}(\mathbf{x},\mathbf{y})$ are sums of commuting cyclic shift matrices $\mathbf{x} = \mathbf{S}_\ell \otimes \mathbf{I}_m$ and $\mathbf{y} = \mathbf{I}_\ell \otimes \mathbf{S}_m$ on $n = 2\ell m$ physical qubits.
      </p>

      <h3 id="channel-table">Built-In Single-Qubit Channels and Coherent Sets</h3>
      <div class="table-wrap">
        <div class="table-caption"><span class="table-label">Table 3.</span>Pauli twirl $\mathbf{p} = (p_I, p_X, p_Y, p_Z)$ [<a href="#ref-6">6</a>] and coherent set $A_q$ of built-in single-qubit channels.</div>
        <table class="booktabs">
          <thead>
            <tr><th>Channel</th><th>Pauli twirl $(p_I, p_X, p_Y, p_Z)$</th><th>Coherent set $A_q$</th></tr>
          </thead>
          <tbody>
            <tr><td><code>pauli_channel(px, py, pz)</code></td><td>$(1 - p_x - p_y - p_z,\; p_x,\; p_y,\; p_z)$</td><td>$\{\mathbf{I}\}$</td></tr>
            <tr><td><code>depolarizing(p)</code></td><td>$(1 - p,\; p/3,\; p/3,\; p/3)$</td><td>$\{\mathbf{I}\}$</td></tr>
            <tr><td><code>phase_damping(lam)</code></td><td>$\bigl(\tfrac{1+\sqrt{1-\lambda}}{2},\; 0,\; 0,\; \tfrac{1-\sqrt{1-\lambda}}{2}\bigr)$</td><td>$\{\mathbf{I}\}$</td></tr>
            <tr><td><code>amplitude_damping(gamma)</code></td><td>$\bigl(\tfrac{(1+\sqrt{1-\gamma})^2}{4},\; \tfrac{\gamma}{4},\; \tfrac{\gamma}{4},\; \tfrac{(1-\sqrt{1-\gamma})^2}{4}\bigr)$</td><td>$\{\mathbf{I}, \mathbf{Z}\}$</td></tr>
            <tr><td><code>thermal_relaxation(t1, t2, t)</code></td><td>$\bigl(p_I,\; \tfrac{1-e^{-t/T_1}}{4},\; \tfrac{1-e^{-t/T_1}}{4},\; \tfrac{1}{2}-p_X-\tfrac{e^{-t/T_2}}{2}\bigr)$</td><td>$\{\mathbf{I}, \mathbf{Z}\}$</td></tr>
            <tr><td><code>coherent_rotation(axis, theta)</code></td><td>$p_I = \cos^2(\theta/2),\; p_\alpha = \sin^2(\theta/2)$</td><td>$\{\mathbf{I}, \boldsymbol{\sigma}_\alpha\}$</td></tr>
          </tbody>
        </table>
      </div>

      <h3 id="superop-math">Decoding Rules, Exact Logical Channel, and Choi Distance</h3>
      <p>
        For syndrome $\mathbf{s} = (\mathbf{H}_X \mathbf{e}_z^T + \mathbf{H}_Z \mathbf{e}_x^T) \bmod 2$ of a symplectic error $(\mathbf{e}_x \mid \mathbf{e}_z)$, lookup-table decoding supports minimum-weight, most-probable-error (MPE), and exact coset maximum-likelihood (ML) recovery [<a href="#ref-14">14</a>]. With encoding isometry $\mathbf{V} : (\mathbb{C}^2)^{\otimes k} \to (\mathbb{C}^2)^{\otimes n}$ onto the $+1$ code space, $k$-qubit logical state $\boldsymbol{\rho}_L$, and recovery $\mathbf{R}_{\mathbf{s}}$, the exact decoded logical superoperator [<a href="#ref-9">9</a>], [<a href="#ref-12">12</a>] is
      </p>
      <div class="equation">$$\Lambda(\boldsymbol{\rho}_L) = \sum_{\mathbf{s} \in \mathbb{F}_2^r} \mathbf{D}_{\mathbf{s}}\,\Bigl(\bigotimes_{q=0}^{n-1}\mathcal{E}_q\Bigr)\!\bigl(\mathbf{V}\boldsymbol{\rho}_L\mathbf{V}^\dagger\bigr)\,\mathbf{D}_{\mathbf{s}}^\dagger, \qquad \mathbf{D}_{\mathbf{s}} = \mathbf{V}^\dagger \mathbf{R}_{\mathbf{s}} \tag{9}$$</div>
      <p class="cont">
        With maximally entangled state $|\Phi\rangle = 2^{-k/2}\sum_{z=0}^{2^k-1}|z\rangle\otimes|z\rangle$ and Choi matrix $\mathbf{J}(\Lambda) = (\Lambda \otimes \operatorname{id}_k)(2^k|\Phi\rangle\langle\Phi|)$, entanglement infidelity $1 - F_e(\Lambda) = \operatorname{Tr}\bigl[(\mathbf{I} - |\Phi\rangle\langle\Phi|)\mathbf{J}(\Lambda)/2^k\bigr]$ is computed via a Householder reflection of $\mathbf{J}(\Lambda)/2^k$ (avoiding catastrophic cancellation at small error rates). Full-channel discrepancy is measured by the normalized Choi trace distance (with Schatten-$1$ trace norm $\|\cdot\|_1$ and diamond norm $\|\cdot\|_\diamond$):
      </p>
      <div class="equation">$$D_{\mathrm{Choi}}(\Lambda, \Lambda_{\mathrm{PTA}}) = \frac{1}{2}\left\|\frac{\mathbf{J}(\Lambda)}{2^k} - \frac{\mathbf{J}(\Lambda_{\mathrm{PTA}})}{2^k}\right\|_1 \in [0, 1], \qquad D_{\mathrm{Choi}} \le \frac{1}{2}\|\Lambda - \Lambda_{\mathrm{PTA}}\|_\diamond \le 2^k D_{\mathrm{Choi}} \tag{10}$$</div>
      <p class="cont">
        For $n > 10$ (up to $n + k \le 24$), <code>method="aer_circuit"</code> estimates $1 - F_e(\Lambda)$ directly via a zero-ancilla $(n + k)$-qubit Bell-reference circuit executed on Qiskit V2 <code>SamplerV2</code>: after encoding, physical noise (emitted as native <code>UnitaryGate</code> instructions for unitary channels or <code>Kraus</code> instructions for mixed channels), and inverse encoding $\mathbf{U}_{\mathrm{enc}}^\dagger$, terminal computational-basis readout of the $n - k$ non-input wires projectively measures a $+1$ stabilizer basis while destabilizer dual-basis evolution propagates the LUT recovery $\mathbf{R}_{\mathbf{s}}$ into classical bit-flip post-processing with zero mid-circuit branching.
      </p>
"""
    + build_references_section(),
    ("index.html", "Overview"),
    ("benchmarks.html", "Benchmarks"),
    use_math=True,
)

# ==============================================================================
# 3. benchmarks.html — Benchmarks and Validation
# ==============================================================================
render_page(
    "benchmarks.html",
    "Benchmarks and Validation",
    '<a href="index.html">Documentation</a> / Benchmarks',
    r"""
      <h1 class="page-title">Benchmarks and Validation</h1>
      <p class="page-lead">
        Empirical verification of <code>paulicert</code> across a 980-point exact superoperator sweep, 10 published QEC papers checked to machine precision, and all seven Bravyi et al. bivariate bicycle qLDPC codes up to 756 qubits.
      </p>

      <h2 id="gap-sweep">Exact 980-Point Sweep Across Four Distance-3 Codes</h2>
      <p>
        Table 1 summarizes both certificate tiers (<code>exact</code> for $\mathcal{W}_{\mathcal{S}}$ and <code>full</code> for $\mathcal{W}_{\mathcal{N}}$), the exact infidelity ratio $\operatorname{gap}$, and the normalized Choi distance $D_{\mathrm{Choi}}$ from <code>benchmarks/data/gap_sweep.csv</code> (4 codes &times; 5 channels &times; 49 error rates $p \in [10^{-4}, 10^{-1}]$). Across all 980 rows there are <strong>zero certificate violations</strong>: 343/343 diagonal-exact rows satisfy $|\operatorname{gap} - 1| \le 3.98 \times 10^{-8}$, and 196/196 full-exact rows satisfy $D_{\mathrm{Choi}} \le 1.01 \times 10^{-14}$.
      </p>
      <div class="table-wrap">
        <div class="table-caption"><span class="table-label">Table 1.</span>Two-tier certificate, exact infidelity ratio, and Choi distance across four distance-3 codes.</div>
        <table class="booktabs compact">
          <thead>
            <tr><th>Code</th><th>Channel</th><th><code>exact</code></th><th><code>full</code></th><th>$|\mathcal{W}_{\mathcal{S}}|$</th><th>$\min\operatorname{wt}$</th><th>$\operatorname{gap}(10^{-4})$</th><th>$\operatorname{gap}(10^{-2})$</th><th>$D_{\mathrm{Choi}}(10^{-2})$</th></tr>
          </thead>
          <tbody>
            <tr><td><code>5-1-3-perfect</code></td><td><code>coherent_x</code> / <code>coherent_z</code></td><td><code>True</code></td><td><code>False</code></td><td>0</td><td>&mdash;</td><td>1.00000</td><td>1.00000</td><td>$3.90\times 10^{-5}$</td></tr>
            <tr><td><code>5-1-3-perfect</code></td><td><code>coherent_xz</code></td><td><code>False</code></td><td><code>False</code></td><td>15</td><td>4</td><td>1.74989</td><td>1.73935</td><td>$5.02\times 10^{-3}$</td></tr>
            <tr><td><code>5-1-3-perfect</code></td><td><code>amplitude_damping</code></td><td><code>True</code></td><td><code>False</code></td><td>0</td><td>&mdash;</td><td>1.00000</td><td>1.00000</td><td>$1.25\times 10^{-11}$</td></tr>
            <tr><td><code>5-1-3-perfect</code></td><td><code>phase_damping</code></td><td><code>True</code></td><td><code>True</code></td><td>0</td><td>&mdash;</td><td>1.00000</td><td>1.00000</td><td>$0$</td></tr>
            <tr><td><code>7-1-3-steane</code></td><td><code>coherent_x</code> / <code>coherent_z</code></td><td><code>False</code></td><td><code>False</code></td><td>7</td><td>4</td><td>2.99933</td><td>2.93323</td><td>$1.28\times 10^{-2}$</td></tr>
            <tr><td><code>7-1-3-steane</code></td><td><code>coherent_xz</code></td><td><code>False</code></td><td><code>False</code></td><td>63</td><td>4</td><td>2.19966</td><td>2.16570</td><td>$6.96\times 10^{-3}$</td></tr>
            <tr><td><code>7-1-3-steane</code></td><td><code>amplitude_damping</code></td><td><code>False</code></td><td><code>False</code></td><td>7</td><td>4</td><td>1.00000</td><td>1.00002</td><td>$8.23\times 10^{-7}$</td></tr>
            <tr><td><code>7-1-3-steane</code></td><td><code>phase_damping</code></td><td><code>True</code></td><td><code>True</code></td><td>0</td><td>&mdash;</td><td>1.00000</td><td>1.00000</td><td>$0$</td></tr>
            <tr><td><code>8-3-3-gottesman</code></td><td><code>coherent_x</code></td><td><code>False</code></td><td><code>False</code></td><td>1</td><td>8</td><td>1.00000</td><td>1.00003</td><td>$2.57\times 10^{-3}$</td></tr>
            <tr><td><code>8-3-3-gottesman</code></td><td><code>coherent_z</code></td><td><code>False</code></td><td><code>False</code></td><td>1</td><td>8</td><td>1.00000</td><td>1.00004</td><td>$3.13\times 10^{-3}$</td></tr>
            <tr><td><code>8-3-3-gottesman</code></td><td><code>coherent_xz</code></td><td><code>False</code></td><td><code>False</code></td><td>31</td><td>6</td><td>1.00000</td><td>1.00000</td><td>$2.36\times 10^{-3}$</td></tr>
            <tr><td><code>8-3-3-gottesman</code></td><td><code>amplitude_damping</code></td><td><code>False</code></td><td><code>False</code></td><td>1</td><td>8</td><td>1.00000</td><td>1.00000</td><td>$8.03\times 10^{-9}$</td></tr>
            <tr><td><code>8-3-3-gottesman</code></td><td><code>phase_damping</code></td><td><code>True</code></td><td><code>True</code></td><td>0</td><td>&mdash;</td><td>1.00000</td><td>1.00000</td><td>$0$</td></tr>
            <tr><td><code>9-1-3-shor</code></td><td><code>coherent_x</code></td><td><code>False</code></td><td><code>False</code></td><td>3</td><td>6</td><td>1.00027</td><td>1.02605</td><td>$5.90\times 10^{-3}$</td></tr>
            <tr><td><code>9-1-3-shor</code></td><td><code>coherent_z</code></td><td><code>False</code></td><td><code>False</code></td><td>63</td><td>2</td><td>8.99520</td><td>8.52734</td><td>$4.91\times 10^{-2}$</td></tr>
            <tr><td><code>9-1-3-shor</code></td><td><code>coherent_xz</code></td><td><code>False</code></td><td><code>False</code></td><td>255</td><td>2</td><td>5.28394</td><td>5.11071</td><td>$1.81\times 10^{-2}$</td></tr>
            <tr><td><code>9-1-3-shor</code></td><td><code>amplitude_damping</code></td><td><code>False</code></td><td><code>False</code></td><td>63</td><td>2</td><td>1.99990</td><td>1.98924</td><td>$2.24\times 10^{-4}$</td></tr>
            <tr><td><code>9-1-3-shor</code></td><td><code>phase_damping</code></td><td><code>True</code></td><td><code>True</code></td><td>0</td><td>&mdash;</td><td>1.00000</td><td>1.00000</td><td>$0$</td></tr>
          </tbody>
        </table>
      </div>

      <figure class="fig">
        <img src="assets/img/figures/gap_scaling_4codes.png" alt="Gap scaling across four distance-3 codes">
        <figcaption><span class="cap-label">Fig. 1.</span>Ratio $\operatorname{gap}(p) = (1 - F_e(\Lambda)) / (1 - F_e(\Lambda_{\mathrm{PTA}}))$ across $p \in [10^{-4}, 10^{-1}]$ for four distance-3 codes and five noise channels.</figcaption>
      </figure>

      <h2 id="literature-validation">Machine-Precision Literature Cross-Validation</h2>
      <p>
        All closed-form checks below are permanently verified in <code>tests/test_literature_benchmarks.py</code> on every test run.
      </p>
      <div class="table-wrap">
        <div class="table-caption"><span class="table-label">Table 2.</span>Cross-validation against published QEC results and independent simulation.</div>
        <table class="booktabs">
          <thead>
            <tr><th>Published Benchmark / Test</th><th>Quantity Verified</th><th>Max Error</th></tr>
          </thead>
          <tbody>
            <tr><td>Geller &amp; Zhou (PRA 2013, Eqs. 20&ndash;22)</td><td>$T_1/T_2$ thermal PTA across 30 random $(T_1, T_2, t)$ points + isotropic locus $T_2 = T_1$</td><td>$3.33 \times 10^{-16}$</td></tr>
            <tr><td>Iverson &amp; Preskill (NJP 2020, Eqs. 74&ndash;87) &amp; Guti&eacute;rrez et al. (PRA 2016)</td><td>Exact logical $\boldsymbol{\chi}$ and PTM for odd-$N$ ($N = 3, 5, 7$) repetition codes under $\mathbf{R}_X(\theta)$ ($\chi_{IX} = +4i[p(1-p)]^{3/2}$)</td><td>$1.89 \times 10^{-15}$</td></tr>
            <tr><td>Greenbaum &amp; Dutton (QST 2017, Eqs. 9&ndash;10, A.15&ndash;A.34)</td><td>Combined coherent $\mathbf{R}_X(\epsilon)$ + stochastic bit-flip $q$ on $N = 3, 5, 7$</td><td>$6.29 \times 10^{-16}$</td></tr>
            <tr><td>Rahn&ndash;Doherty&ndash;Mabuchi (PRA 2002), Gottesman (1997), Beale et al. (PRL 2018)</td><td>Exact closed-form logical channels for $[[5, 1, 3]]$ depolarizing &amp; $O(\theta^5)$ coherence, Steane coherent $\mathbf{X}$ ($\operatorname{gap}\to 3$, $|\chi_{IX}| \sim \tfrac{7}{2}\theta^3$), and Shor coherent $\mathbf{Z}$ ($\operatorname{gap}\to 9$)</td><td>$&lt; 10^{-13}$</td></tr>
            <tr><td>Tillich&ndash;Z&eacute;mor (2014), Bonilla Ataides et al. (2021), Iyer&ndash;Poulin (2015)</td><td>HGP $(n, k)$ formulas, $[[9, 1, 3]]$ rotated surface vs. XZZX ($\operatorname{gap}: 2.75 \to 1.000$ at $p = 10^{-4}$), strict coset ML &lt; MPE separation on Steane</td><td>Exact</td></tr>
            <tr><td>Zero-shared-code density-matrix check &amp; 40-trial CPTP fuzzer (160 certificate checks)</td><td>Eigen-projector + Kronecker Kraus verification across $k = 1, 2, 3$ codes; random Clifford deformations &amp; non-group channels</td><td>$8.88 \times 10^{-16}$ (0 violations)</td></tr>
          </tbody>
        </table>
      </div>

      <h2 id="qldpc-scaling">Large qLDPC Scaling &amp; Clifford Deformation</h2>
      <p>
        Table 3 benchmarks bit-packed $\mathbb{F}_2$ certification and single-RREF minimal twirling across all seven bivariate bicycle codes of Bravyi et al. (Nature 2024, Table 3) under coherent $\mathbf{Z}$ noise. Applying non-CSS XZZX Clifford deformation further collapses the minimal twirl set from <strong>50/108 &rarr; 2/108</strong> on <code>[[108, 8, 10]]</code> and from <strong>138/288 &rarr; 20/288</strong> on <code>[[288, 12, 18]]</code>.
      </p>
      <div class="table-wrap">
        <div class="table-caption"><span class="table-label">Table 3.</span>Bit-packed $\mathbb{F}_2$ runtimes across all seven Bravyi et al. bivariate bicycle codes.</div>
        <table class="booktabs">
          <thead>
            <tr><th>Code $[[n, k, d]]$</th><th>$(\ell, m)$</th><th>Check wt</th><th>$\dim(\mathcal{S}\cap L)$</th><th>$\dim(\mathcal{N}(\mathcal{S})\cap L)$</th><th><code>pauli_exact</code></th><th><code>minimal_twirl_set</code></th></tr>
          </thead>
          <tbody>
            <tr><td>$[[72, 12, 6]]$</td><td>$(6, 6)$</td><td>6</td><td>30</td><td>42</td><td>~10 ms</td><td>~10 ms</td></tr>
            <tr><td>$[[90, 8, 10]]$</td><td>$(15, 3)$</td><td>6</td><td>41</td><td>49</td><td>~15 ms</td><td>~15 ms</td></tr>
            <tr><td>$[[108, 8, 10]]$</td><td>$(9, 6)$</td><td>6</td><td>50</td><td>58</td><td>~18 ms</td><td>~18 ms</td></tr>
            <tr><td>$[[144, 12, 12]]$</td><td>$(12, 6)$</td><td>6</td><td>66</td><td>78</td><td>27 ms</td><td>25 ms</td></tr>
            <tr><td>$[[288, 12, 18]]$</td><td>$(12, 12)$</td><td>6</td><td>138</td><td>150</td><td>114 ms</td><td>124 ms</td></tr>
            <tr><td>$[[360, 12, \le 24]]$</td><td>$(30, 6)$</td><td>6</td><td>174</td><td>186</td><td>193 ms</td><td>194 ms</td></tr>
            <tr><td>$[[756, 16, \le 34]]$</td><td>$(21, 18)$</td><td>6</td><td>370</td><td>386</td><td>1.89 s</td><td>1.87 s</td></tr>
          </tbody>
        </table>
      </div>
""",
    ("foundations.html", "Foundations"),
    ("examples.html", "Examples"),
    use_math=True,
)

# ==============================================================================
# 4. examples.html — Examples and Workflows
# ==============================================================================
render_page(
    "examples.html",
    "Examples",
    '<a href="index.html">Documentation</a> / Examples',
    r"""
      <h1 class="page-title">Examples and Workflows</h1>
      <p class="page-lead">
        Three short, task-driven Jupyter notebooks plus an optional under-the-hood deep dive in <code>examples/</code>, alongside the reproducible 980-point sweep script in <code>benchmarks/</code>.
      </p>

      <h2 id="nb-quickstart">1. Check, Measure, Fix (5-Minute Quickstart)</h2>
      <p>
        <a href="https://github.com/moefqy/paulicert/blob/main/examples/01_check_measure_fix.ipynb" target="_blank" rel="noopener"><code>examples/01_check_measure_fix.ipynb</code></a> walks through the core workflow end-to-end: certify a code with <code>pauli_exact</code> (both fidelity and <code>full_channel=True</code>), measure the exact true-vs-Pauli mismatch with <code>logical_channel</code>, restore exactness by twirling only the minimum subset from <code>minimal_twirl_set</code>, and see <code>PauliTwirlApproximationWarning</code> plus <code>method="exact_channel"</code> and Qiskit <code>SamplerV2</code> <code>method="aer_circuit"</code> verification in action.
      </p>
      <figure class="listing">
        <figcaption>Check Steane under coherent X noise, twirl only the minimum 3 qubits <code>(0, 1, 2)</code>, and verify <code>gap == 1.0</code>.</figcaption>
        <pre><code>import paulicert as pc

steane = pc.get_preset_code("7-1-3-steane")
noise = pc.CHANNEL_FAMILIES["coherent_x"](0.01)

# 1. Check & measure before twirling
cert = pc.pauli_exact(steane, noise)
lc = pc.logical_channel(steane, noise)
print(f"Before twirling : exact={cert.exact} | witnesses={cert.num_witnesses} | gap={lc.gap:.6f}")
# Before twirling : exact=False | witnesses=7 | gap=2.933232

# 2. Twirl only the provably minimal 3 qubits (0, 1, 2)
ts = pc.minimal_twirl_set(steane, noise)
pauli_ch = pc.pauli_channel(*pc.pauli_twirl(noise)[1:])
twirled = [pauli_ch if q in ts.qubits else noise for q in range(steane.n)]
cert_tw = pc.pauli_exact(steane, twirled)
print(f"Qubits to twirl : {ts.qubits} ({len(ts.qubits)}/{steane.n} qubits, provably_minimal={ts.provably_minimal})")
print(f"After twirling  : exact={cert_tw.exact} | witnesses={cert_tw.num_witnesses} | gap={pc.logical_channel(steane, twirled).gap:.6f}")
# Qubits to twirl : (0, 1, 2) (3/7 qubits, provably_minimal=True)
# After twirling  : exact=True | witnesses=0 | gap=1.000000</code></pre>
      </figure>

      <h2 id="nb-custom">2. Bring Your Own Code and Hardware Noise</h2>
      <p>
        <a href="https://github.com/moefqy/paulicert/blob/main/examples/02_custom_codes_and_hardware_noise.ipynb" target="_blank" rel="noopener"><code>examples/02_custom_codes_and_hardware_noise.ipynb</code></a> shows how to plug in your own stabilizers (<code>[[9, 1, 3]]</code> rotated surface code vs. XZZX deformation), per-qubit hardware T1/T2 <code>thermal_relaxation</code> calibration data, custom composite Qiskit <code>Kraus</code> channels, decoder comparisons (<code>min_weight</code>, <code>mpe</code>, <code>ml</code>), and physical-order Qiskit circuits.
      </p>
      <figure class="listing">
        <figcaption>Certify a custom rotated surface code vs. its XZZX deformation under per-qubit hardware T1/T2 thermal relaxation.</figcaption>
        <pre><code>import paulicert as pc

surf = pc.from_pauli_list(
    ["IIIIXXIXX", "XXIXXIIII", "IIIIIIXXI", "IXXIIIIII",
     "IIIZZIZZI", "IZZIZZIII", "IIIIIZIIZ", "ZIIZIIIII"],
    d=3,
)
xzzx = pc.deform_stabilizer_code(surf, {1: "H", 3: "H", 5: "H", 7: "H"})

# Per-qubit T1/T2 (us) over a 1.0 us idle cycle
t1 = [110, 95, 130, 85, 120, 105, 90, 140, 100]
t2 = [80, 70, 95, 60, 85, 75, 65, 100, 72]
hw_noise = [pc.thermal_relaxation(a, b, time=1.0) for a, b in zip(t1, t2)]

for label, code in [("CSS ", surf), ("XZZX", xzzx)]:
    cert = pc.pauli_exact(code, hw_noise)
    lc = pc.logical_channel(code, hw_noise)
    print(f"{label} -> exact={str(cert.exact):5s} | witnesses={cert.num_witnesses:2d} | gap={lc.gap:.5f}")
# CSS  -> exact=False | witnesses=15 | gap=1.03149
# XZZX -> exact=True  | witnesses= 0 | gap=1.00000</code></pre>
      </figure>
      <p>
        <em>Note on Qiskit qubit order:</em> Explanations use textbook order (<code>q0</code> on the left: <code>q0 q1 &hellip; q8</code>), whereas Qiskit strings start <code>q0</code> on the <strong>right</strong> (<code>q8 &hellip; q1 q0</code>, so plaquette <code>{0, 1, 3, 4}</code> is written <code>"IIIIXXIXX"</code>; pass <code>qiskit_order=False</code> to <code>from_pauli_list</code> to supply left-to-right strings directly).
      </p>

      <h2 id="nb-qldpc">3. Scaling to Large qLDPC Codes (37 to 360+ Qubits)</h2>
      <p>
        <a href="https://github.com/moefqy/paulicert/blob/main/examples/03_qldpc_and_clifford_deformation.ipynb" target="_blank" rel="noopener"><code>examples/03_qldpc_and_clifford_deformation.ipynb</code></a> certifies custom HGP and bivariate bicycle qLDPC codes in milliseconds, demonstrates how XZZX Clifford deformation slashes twirling overhead (e.g. <code>50/108 &rarr; 2/108</code> and <code>174/360 &rarr; 4/360</code>), and computes the minimal <code>3/144</code> twirl set for inhomogeneous noise on the <code>[[144, 12, 12]]</code> gross code.
      </p>
      <figure class="listing">
        <figcaption>XZZX deformation slashes the minimal twirl set on Bravyi et al.&rsquo;s <code>[[360, 12, &le;24]]</code> BB code from 174 to 4 qubits.</figcaption>
        <pre><code>import paulicert as pc

bb360 = pc.build_bivariate_bicycle_code(
    30, 6, [(9, 0), (0, 1), (0, 2)], [(0, 3), (25, 0), (26, 0)], d=24
)
bb360_xzzx = pc.deform_stabilizer_code(bb360, "xzzx")
noise = pc.CHANNEL_FAMILIES["coherent_z"](0.01)

ts_css = pc.minimal_twirl_set(bb360, noise)
ts_xzzx = pc.minimal_twirl_set(bb360_xzzx, noise)
print(f"CSS  qubits to twirl: {ts_css.qubits} ({len(ts_css.qubits)}/360, provably_minimal={ts_css.provably_minimal})")
print(f"XZZX qubits to twirl: {ts_xzzx.qubits} ({len(ts_xzzx.qubits)}/360, provably_minimal={ts_xzzx.provably_minimal})")
# CSS  qubits to twirl: (0, 1, ..., 186, 187) (174/360, provably_minimal=True)
# XZZX qubits to twirl: (0, 1, 6, 7) (4/360, provably_minimal=True)</code></pre>
      </figure>

      <h2 id="nb-under-hood">4. Under the Hood: Live Steane Syndrome Collisions &amp; 8-Run Sign Table</h2>
      <p>
        <a href="https://github.com/moefqy/paulicert/blob/main/examples/04_why_interference_happens.ipynb" target="_blank" rel="noopener"><code>examples/04_why_interference_happens.ipynb</code></a> is an under-the-hood statevector walkthrough that uses <code>compute_syndrome</code> to enumerate all 7 nonzero Steane Z-syndromes and colliding weight-2 X errors (<code>000110</code> &rarr; <code>IIIXIII</code>, <code>XXIIIII</code>, <code>IIXIIIX</code>, <code>IIIIXXI</code>), verifies exact 8-configuration Pauli-twirl sign cancellation on qubits <code>(0, 1, 2)</code> vs. <code>(0, 1, 3)</code>, and contrasts directly with <code>[[5, 1, 3]]</code> (zero pure-X syndrome collisions).
      </p>

      <h2 id="sweep">All Notebooks &amp; Benchmark Sweep</h2>
      <div class="table-wrap">
        <table class="booktabs">
          <thead>
            <tr><th>Artifact</th><th>Path</th><th>Best for</th></tr>
          </thead>
          <tbody>
            <tr><td>Notebook 01</td><td><a href="https://github.com/moefqy/paulicert/blob/main/examples/01_check_measure_fix.ipynb" target="_blank" rel="noopener"><code>examples/01_check_measure_fix.ipynb</code></a></td><td>5-minute quickstart: <code>pauli_exact</code>, <code>logical_channel</code>, <code>minimal_twirl_set</code>, and automatic warnings.</td></tr>
            <tr><td>Notebook 02</td><td><a href="https://github.com/moefqy/paulicert/blob/main/examples/02_custom_codes_and_hardware_noise.ipynb" target="_blank" rel="noopener"><code>examples/02_custom_codes_and_hardware_noise.ipynb</code></a></td><td>Custom codes (<code>[[9, 1, 3]]</code> surface vs. XZZX), per-qubit T1/T2 &amp; composite Kraus noise, decoders, Qiskit circuits.</td></tr>
            <tr><td>Notebook 03</td><td><a href="https://github.com/moefqy/paulicert/blob/main/examples/03_qldpc_and_clifford_deformation.ipynb" target="_blank" rel="noopener"><code>examples/03_qldpc_and_clifford_deformation.ipynb</code></a></td><td>Large HGP &amp; BB qLDPC codes (<code>[[37]]</code>&ndash;<code>[[360]]</code>), XZZX twirl reduction, inhomogeneous <code>[[144]]</code> noise.</td></tr>
            <tr><td>Notebook 04</td><td><a href="https://github.com/moefqy/paulicert/blob/main/examples/04_why_interference_happens.ipynb" target="_blank" rel="noopener"><code>examples/04_why_interference_happens.ipynb</code></a></td><td>Optional deep dive: prints all 7 Steane syndromes, colliding X errors, live 8-run sign table, and <code>[[5, 1, 3]]</code> contrast.</td></tr>
            <tr><td>Benchmark sweep</td><td><a href="https://github.com/moefqy/paulicert/blob/main/benchmarks/gap_sweep.py" target="_blank" rel="noopener"><code>benchmarks/gap_sweep.py</code></a></td><td>Generates the 980-row <code>benchmarks/data/gap_sweep.csv</code> (<code>gap</code>, <code>full_channel_exact</code>, <code>choi_distance</code>) and figures.</td></tr>
          </tbody>
        </table>
      </div>
""",
    ("benchmarks.html", "Benchmarks"),
    ("api-certify.html", "Certification"),
    use_math=False,
)

# ==============================================================================
# 5. api-certify.html — Certification API
# ==============================================================================
render_page(
    "api-certify.html",
    "Certification API",
    '<a href="index.html">Documentation</a> / API Reference / Certification',
    r"""
      <h1 class="page-title">Certification <code>paulicert.certify</code></h1>
      <p class="page-lead">
        Check whether Pauli-channel simulation is guaranteed exact for a code and noise channel, and compute the smallest set of qubits to twirl. For the underlying theorems, see <a href="foundations.html#certificate">Foundations</a>.
      </p>

      <h2 id="pauli_exact">pauli_exact</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">pauli_exact</span>(code: StabilizerCode, channel: QuantumChannel | Sequence[QuantumChannel], *, max_witnesses: int = 100, tol: float = 1e-10, full_channel: bool = False) &rarr; PauliExactness</p>
        <p>Checks whether the Pauli twirl approximation is certified exact for <code>code</code> under single-qubit CPTP <code>channel</code>. Runs in polynomial time over GF(2) and scales to codes with hundreds of qubits.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Parameter</th><th>Type</th><th>Default</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>code</code></td><td><a href="api-codes.html#StabilizerCode"><code>StabilizerCode</code></a></td><td>&mdash;</td><td>Stabilizer code of any blocklength <code>n</code>.</td></tr>
              <tr><td><code>channel</code></td><td><code>QuantumChannel | Sequence[QuantumChannel]</code></td><td>&mdash;</td><td>One single-qubit channel applied to all qubits, or a list of <code>n</code> per-qubit channels.</td></tr>
              <tr><td><code>max_witnesses</code></td><td><code>int</code></td><td><code>100</code></td><td>Maximum number of witness rows returned in <code>PauliExactness.witnesses</code>.</td></tr>
              <tr><td><code>tol</code></td><td><code>float</code></td><td><code>1e-10</code></td><td>Relative threshold below which off-diagonal process-matrix entries are treated as zero.</td></tr>
              <tr><td><code>full_channel</code></td><td><code>bool</code></td><td><code>False</code></td><td>If <code>False</code>, certifies exact logical fidelity and diagonal process-matrix entries. If <code>True</code>, also checks logical operators to certify identical full logical channels (<code>choi_distance == 0</code>).</td></tr>
            </tbody>
          </table>
        </div>
        <figure class="listing">
          <pre><code>import paulicert as pc

steane = pc.get_preset_code("7-1-3-steane")
five = pc.get_preset_code("5-1-3-perfect")
ch = pc.CHANNEL_FAMILIES["coherent_x"](0.01)

print("[[5, 1, 3]] exact       :", pc.pauli_exact(five, ch).exact)                    # True  (fidelity exact)
print("[[5, 1, 3]] full_channel:", pc.pauli_exact(five, ch, full_channel=True).exact) # False (weight-5 logical XXXXX)
cert = pc.pauli_exact(steane, ch)
print(f"Steane -> exact={cert.exact} | witnesses={cert.num_witnesses} | min_weight={cert.min_witness_weight}")
# Steane -> exact=False | witnesses=7 | min_weight=4</code></pre>
        </figure>
      </div>

      <h2 id="PauliExactness">PauliExactness</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">class </span><span class="sig-name">PauliExactness</span></p>
        <p>Frozen dataclass returned by <a href="#pauli_exact"><code>pauli_exact</code></a>.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Attribute</th><th>Type</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>exact</code></td><td><code>bool</code></td><td><code>True</code> if no witness exists (certified exact for logical fidelity, or for the full channel when <code>full_channel=True</code>).</td></tr>
              <tr><td><code>coherent_sets</code></td><td><code>tuple[str, ...]</code></td><td>Per-qubit active coherent Pauli labels (for example <code>("IZ", "IZ", ...)</code>).</td></tr>
              <tr><td><code>witness_space_dim</code></td><td><code>int</code></td><td>GF(2) dimension of the witness subspace.</td></tr>
              <tr><td><code>num_witnesses</code></td><td><code>int | None</code></td><td>Total number of witnesses, or <code>None</code> if a non-group space has dimension &gt; 20.</td></tr>
              <tr><td><code>min_witness_weight</code></td><td><code>int | None</code></td><td>Lowest Pauli weight among witnesses (computed when dimension &le; 14 for group channels or &le; 20 for non-group channels; <code>None</code> for larger spaces because exact minimum weight of a large linear code is NP-hard).</td></tr>
              <tr><td><code>witnesses</code></td><td><code>NDArray[np.uint8]</code></td><td>Array of shape <code>(m, 2n)</code> storing up to <code>max_witnesses</code> symplectic rows sorted by weight (or a basis for large spaces).</td></tr>
            </tbody>
          </table>
        </div>
      </div>

      <h2 id="minimal_twirl_set">minimal_twirl_set</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">minimal_twirl_set</span>(code: StabilizerCode, channel: QuantumChannel | Sequence[QuantumChannel], *, tol: float = 1e-10, full_channel: bool = False) &rarr; TwirlSet</p>
        <p>Returns the qubit indices whose physical Pauli twirling makes <a href="#pauli_exact"><code>pauli_exact</code></a> certify the remaining noise as exact (using a single bit-packed GF(2) RREF pass for single-axis coherence and an exact branch-and-bound minimum hitting-set solver when <code>witness_space_dim &le; 20</code>). Returns an empty set immediately if the channel is already certified exact.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Parameter</th><th>Type</th><th>Default</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>code</code></td><td><a href="api-codes.html#StabilizerCode"><code>StabilizerCode</code></a></td><td>&mdash;</td><td>Stabilizer code to analyze.</td></tr>
              <tr><td><code>channel</code></td><td><code>QuantumChannel | Sequence[QuantumChannel]</code></td><td>&mdash;</td><td>Single-qubit CPTP channel or length-<code>n</code> sequence of per-qubit channels.</td></tr>
              <tr><td><code>tol</code></td><td><code>float</code></td><td><code>1e-10</code></td><td>Relative threshold for off-diagonal process-matrix entries.</td></tr>
              <tr><td><code>full_channel</code></td><td><code>bool</code></td><td><code>False</code></td><td>If <code>True</code>, eliminates logical-operator witnesses as well so the full logical superoperator matches identically.</td></tr>
            </tbody>
          </table>
        </div>
        <figure class="listing">
          <pre><code>import paulicert as pc

shor = pc.get_preset_code("9-1-3-shor")
ts = pc.minimal_twirl_set(shor, pc.CHANNEL_FAMILIES["coherent_z"](0.01))
print(f"Qubits to twirl: {ts.qubits} ({len(ts.qubits)}/{shor.n} qubits, provably_minimal={ts.provably_minimal})")
# Qubits to twirl: (0, 1, 3, 4, 6, 7) (6/9 qubits, provably_minimal=True)</code></pre>
        </figure>
      </div>

      <h2 id="TwirlSet">TwirlSet</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">class </span><span class="sig-name">TwirlSet</span></p>
        <p>Frozen dataclass returned by <a href="#minimal_twirl_set"><code>minimal_twirl_set</code></a>.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Attribute</th><th>Type</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>qubits</code></td><td><code>tuple[int, ...]</code></td><td>Physical data-qubit indices to Pauli-twirl.</td></tr>
              <tr><td><code>provably_minimal</code></td><td><code>bool</code></td><td><code>True</code> when no smaller subset can eliminate all algebraic witnesses (<code>pauli_exact == True</code>), guaranteed for single-axis coherence (e.g. amplitude damping or X/Y/Z rotations) and whenever the exact minimum hitting-set solver completes (<code>witness_space_dim &le; 20</code>). Accidental coset cancellations (e.g. <code>[[4, 2, 2]]</code>) can still yield <code>gap == 1</code> with fewer twirled qubits.</td></tr>
              <tr><td><code>witness_space_dim</code></td><td><code>int</code></td><td>GF(2) dimension of the witness subspace (matching <code>PauliExactness.witness_space_dim</code>).</td></tr>
            </tbody>
          </table>
        </div>
      </div>
""",
    ("examples.html", "Examples"),
    ("api-analysis.html", "Analysis & Plotting"),
    use_math=False,
)

# ==============================================================================
# 6. api-analysis.html — Analysis and Circuits API
# ==============================================================================
render_page(
    "api-analysis.html",
    "Analysis & Plotting API",
    '<a href="index.html">Documentation</a> / API Reference / Analysis &amp; Plotting',
    r"""
      <h1 class="page-title">Analysis &amp; Plotting <code>paulicert.analysis</code> <code>paulicert.plotting</code></h1>
      <p class="page-lead">
        Evaluate exact decoded logical channels under true vs. Pauli-twirled noise, run logical error-rate sweeps across four simulation engines, and plot results. For definitions, see <a href="foundations.html#superop-math">Foundations</a>.
      </p>

      <h2 id="logical_channel">logical_channel</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">logical_channel</span>(code: StabilizerCode, channel: QuantumChannel | Sequence[QuantumChannel], *, decoder: str | StabilizerLUTDecoder = "min_weight") &rarr; LogicalChannel</p>
        <p>Computes the exact decoded logical channel (as a Qiskit <code>SuperOp</code>) for one round of ideal syndrome extraction and lookup-table recovery, under both the true noise and its Pauli twirl. Supports codes with <code>n &le; 10</code>.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Parameter</th><th>Type</th><th>Default</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>code</code></td><td><a href="api-codes.html#StabilizerCode"><code>StabilizerCode</code></a></td><td>&mdash;</td><td>Stabilizer code with <code>n &le; 10</code> and <code>k &ge; 1</code>.</td></tr>
              <tr><td><code>channel</code></td><td><code>QuantumChannel | Sequence[QuantumChannel]</code></td><td>&mdash;</td><td>Single-qubit channel applied to every qubit, or a length-<code>n</code> sequence of per-qubit channels.</td></tr>
              <tr><td><code>decoder</code></td><td><code>str | StabilizerLUTDecoder</code></td><td><code>"min_weight"</code></td><td>Decoding rule (<code>"min_weight"</code>, <code>"mpe"</code>, <code>"ml"</code>) or prebuilt decoder used for both true and twirled channels.</td></tr>
            </tbody>
          </table>
        </div>
        <figure class="listing">
          <pre><code>import paulicert as pc

shor = pc.get_preset_code("9-1-3-shor")
lc = pc.logical_channel(shor, pc.CHANNEL_FAMILIES["coherent_z"](0.01))
print(f"true={lc.infidelity:.4e} | PTA={lc.twirled_infidelity:.4e} | gap={lc.gap:.4f} | D_Choi={lc.choi_distance:.2e}")
# true=2.1685e-02 | PTA=2.5429e-03 | gap=8.5273 | D_Choi=4.91e-02</code></pre>
        </figure>
      </div>

      <h2 id="LogicalChannel">LogicalChannel</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">class </span><span class="sig-name">LogicalChannel</span></p>
        <p>Frozen dataclass returned by <a href="#logical_channel"><code>logical_channel</code></a>.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Attribute / Property</th><th>Type</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>superop</code></td><td><code>qiskit.quantum_info.SuperOp</code></td><td>Decoded logical superoperator under the true physical channel.</td></tr>
              <tr><td><code>twirled_superop</code></td><td><code>qiskit.quantum_info.SuperOp</code></td><td>Decoded logical superoperator under the Pauli-twirled channel.</td></tr>
              <tr><td><code>infidelity</code></td><td><code>float</code></td><td>Block logical error rate (entanglement infidelity) under the true channel.</td></tr>
              <tr><td><code>twirled_infidelity</code></td><td><code>float</code></td><td>Block logical error rate under the Pauli-twirled channel.</td></tr>
              <tr><td><code>gap</code></td><td><code>float</code></td><td>Ratio <code>infidelity / twirled_infidelity</code> (<code>1.0</code> when the Pauli model matches logical fidelity).</td></tr>
              <tr><td><code>choi_distance</code></td><td><code>float</code></td><td>Normalized Choi trace distance in <code>[0, 1]</code> between <code>superop</code> and <code>twirled_superop</code> (zero if and only if the full logical channels are identical).</td></tr>
            </tbody>
          </table>
        </div>
      </div>

      <h2 id="block_logical_error_rate">Error-Rate Sweeps &amp; Warnings</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">block_logical_error_rate</span>(code: StabilizerCode, channel: str | ChannelFamily, error_rates: Sequence[float] | NDArray[np.float64], *, decoder: str | StabilizerLUTDecoder = "min_weight", method: str = "auto", shots: int | None = None, seed: int = 42, sampler: BaseSamplerV2 | None = None) &rarr; NDArray[np.float64]</p>
        <p>Sweeps the block logical error rate across a 1D array of channel parameters (<code>p</code> in <code>[0, 1]</code> for named families, or any finite parameter for custom callables). <code>channel</code> accepts a named family in <code>CHANNEL_FAMILIES</code>, a uniform callable <code>param &rarr; QuantumChannel</code>, or a per-qubit callable <code>param &rarr; Sequence[QuantumChannel]</code> (for example, selective Pauli twirling).</p>
      </div>
      <div class="api-entry" id="logical_error_rate_per_qubit">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">logical_error_rate_per_qubit</span>(code: StabilizerCode, channel: str | ChannelFamily, error_rates: Sequence[float] | NDArray[np.float64], *, decoder: str | StabilizerLUTDecoder = "min_weight", method: str = "auto", shots: int | None = None, seed: int = 42, sampler: BaseSamplerV2 | None = None) &rarr; NDArray[np.float64]</p>
        <p>Same interface as <code>block_logical_error_rate</code>, returning the average fraction of logical qubits suffering an error (identical to block error rate when <code>k == 1</code>).</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th><code>method</code></th><th>What it simulates</th><th>Limits &amp; defaults</th></tr></thead>
            <tbody>
              <tr><td><code>"pauli_enumeration"</code></td><td>Exact sum over all Pauli errors of the twirled channel.</td><td><code>n &le; 10</code> (zero sampling noise).</td></tr>
              <tr><td><code>"pauli_sampling"</code></td><td>Monte Carlo sampling of the twirled channel.</td><td><code>r &le; 16</code>; default 10,000 shots.</td></tr>
              <tr><td><code>"exact_channel"</code></td><td>Exact decoded logical superoperator of the full physical channel.</td><td><code>n &le; 10</code> (zero sampling noise).</td></tr>
              <tr><td><code>"aer_circuit"</code></td><td>Zero-ancilla <code>(n + k)</code>-qubit Bell memory circuit via Qiskit V2 <code>BaseSamplerV2</code> + classical Pauli-frame recovery (<code>UnitaryGate</code> for unitary channels on any <code>BaseSamplerV2</code>; <code>qiskit_aer.primitives.SamplerV2</code> default for non-unitary Kraus noise; custom <code>sampler</code> sweeps submit one batched <code>run()</code> call).</td><td><code>n + k &le; 24</code>; default 4,096 shots.</td></tr>
              <tr><td><code>"auto"</code></td><td>Picks <code>"pauli_enumeration"</code> when <code>shots is None</code> and <code>n &le; 10</code>, else <code>"pauli_sampling"</code>.</td><td>&mdash;</td></tr>
            </tbody>
          </table>
        </div>
        <figure class="listing">
          <pre><code>import warnings
import paulicert as pc

steane = pc.get_preset_code("7-1-3-steane")
with warnings.catch_warnings():
    warnings.simplefilter("ignore", pc.PauliTwirlApproximationWarning)
    pta = pc.block_logical_error_rate(steane, "coherent_x", [0.01, 0.02], method="pauli_enumeration")
exact = pc.block_logical_error_rate(steane, "coherent_x", [0.01, 0.02], method="exact_channel")
full = pc.block_logical_error_rate(steane, "coherent_x", [0.01, 0.02], method="aer_circuit", shots=4096, seed=42)
print("Pauli-model error rates :", pta.round(5))    # [0.002   0.00765]
print("Exact full-channel rates:", exact.round(5))  # [0.00588 0.02192]
print("SamplerV2 circuit rates :", full.round(5))   # [0.00586 0.02148]</code></pre>
        </figure>
      </div>
      <div class="api-entry" id="PauliTwirlApproximationWarning">
        <p class="signature"><span class="sig-kw">class </span><span class="sig-name">PauliTwirlApproximationWarning</span>(UserWarning)</p>
        <p>Emitted automatically when a Pauli-only engine runs on a code and channel where <a href="api-certify.html#pauli_exact"><code>pauli_exact</code></a> returns <code>exact=False</code>.</p>
      </div>

      <h2 id="bounded_distance_estimate">Reference Estimates &amp; Plotting</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">bounded_distance_estimate</span>(error_rates: ArrayLike, n: int, t: int) &rarr; NDArray[np.float64]</p>
        <p>Computes the probability of more than <code>t</code> single-qubit errors on <code>n</code> qubits &mdash; a reference upper bound for decoders correcting all errors of weight <code>&le; t</code>.</p>
      </div>
      <div class="api-entry" id="pseudo_threshold">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">pseudo_threshold</span>(error_rates: ArrayLike, logical_rates: ArrayLike) &rarr; float | None</p>
        <p>Finds the break-even error rate where <code>logical_rate(p) == p</code> via log-log interpolation (falling back to linear interpolation when a low-<code>p</code> Monte Carlo point has <code>0.0</code> observed errors), or returns <code>None</code> if the curves do not cross.</p>
      </div>
      <span id="plotting"></span>
      <div class="api-entry" id="plot_logical_error_rates">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">plot_logical_error_rates</span>(error_rates: ArrayLike, curves: Mapping[str, ArrayLike], *, show_physical: bool = True, ylabel: str = "Logical error rate", ax: Axes | None = None) &rarr; Axes</p>
        <p>Log-log plot comparing logical error-rate curves against the physical break-even line.</p>
      </div>
      <div class="api-entry" id="plot_pauli_twirl">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">plot_pauli_twirl</span>(channel: str | ChannelFamily, error_rates: Sequence[float] | ArrayLike, *, ax: Axes | None = None) &rarr; Axes</p>
        <p>Plots the Pauli-twirl error probabilities <code>(p_X, p_Y, p_Z)</code> of a channel family across <code>error_rates</code>.</p>
      </div>
      <div class="api-entry" id="plot_stabilizer_tableau">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">plot_stabilizer_tableau</span>(code: StabilizerCode, *, ax: Axes | None = None) &rarr; Axes</p>
        <p>Draws a color-coded grid of the stabilizer generators (I, X, Y, Z).</p>
      </div>
""",
    ("api-certify.html", "Certification"),
    ("api-codes.html", "Codes & Circuits"),
    use_math=False,
)

# ==============================================================================
# 7. api-codes.html — Codes API
# ==============================================================================
render_page(
    "api-codes.html",
    "Codes & Circuits API",
    '<a href="index.html">Documentation</a> / API Reference / Codes &amp; Circuits',
    r"""
      <h1 class="page-title">Codes &amp; Circuits <code>paulicert.codes</code> <code>paulicert.circuits</code></h1>
      <p class="page-lead">
        Load built-in stabilizer and qLDPC presets, construct custom codes, apply local Clifford deformations, and synthesize physical-order Qiskit circuits. For algebraic definitions, see <a href="foundations.html#codes-math">Foundations</a>.
      </p>

      <h2 id="StabilizerCode">StabilizerCode &amp; Presets</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">class </span><span class="sig-name">StabilizerCode</span></p>
        <p>Frozen dataclass storing parity-check matrices (<code>h_x</code>, <code>h_z</code>, <code>h_sym</code>), code parameters (<code>n</code>, <code>k</code>, <code>d</code>, <code>r</code>, <code>t</code>), standard form, and physical-order logical operators (<code>x_bar</code>, <code>z_bar</code>).</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th>Method</th><th>Returns</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><a href="#from_pauli_list"><code>from_pauli_list(...)</code></a></td><td><code>StabilizerCode</code></td><td>Classmethod constructing a validated code from Pauli strings or a Qiskit <code>PauliList</code> (<code>qiskit_order=False</code> for textbook left-to-right strings).</td></tr>
              <tr><td><code>to_pauli_list()</code></td><td><code>PauliList</code></td><td>Stabilizer generators in Qiskit qubit order (rightmost character = qubit 0).</td></tr>
              <tr><td><code>logical_x_paulis()</code></td><td><code>PauliList</code></td><td>Logical X operators as a Qiskit <code>PauliList</code>.</td></tr>
              <tr><td><code>logical_z_paulis()</code></td><td><code>PauliList</code></td><td>Logical Z operators as a Qiskit <code>PauliList</code>.</td></tr>
              <tr><td><code>to_stabilizer_state()</code></td><td><code>StabilizerState</code></td><td>Encoded logical zero state in Qiskit tableau form.</td></tr>
              <tr><td><code>to_encoder_clifford()</code></td><td><code>Clifford</code></td><td>Physical-order encoding circuit as a Qiskit <code>Clifford</code>.</td></tr>
            </tbody>
          </table>
        </div>
      </div>

      <span id="PRESETS"></span>
      <div class="api-entry" id="get_preset_code">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">get_preset_code</span>(preset_id: str) &rarr; StabilizerCode</p>
        <p>Returns one of the nine built-in codes listed in <code>PRESETS</code>.</p>
        <div class="table-wrap">
          <table class="booktabs">
            <thead><tr><th><code>preset_id</code></th><th><code>[[n, k, d]]</code></th><th>Family</th><th>Description</th></tr></thead>
            <tbody>
              <tr><td><code>"3-1-1-bitflip"</code></td><td><code>[[3, 1, 1]]</code></td><td>Repetition</td><td>3-qubit bit-flip code (ZZI, IZZ).</td></tr>
              <tr><td><code>"5-1-3-perfect"</code></td><td><code>[[5, 1, 3]]</code></td><td>Non-CSS</td><td>Smallest single-error-correcting quantum code.</td></tr>
              <tr><td><code>"7-1-3-steane"</code></td><td><code>[[7, 1, 3]]</code></td><td>CSS</td><td>Self-dual Steane code from the [7,4,3] Hamming code.</td></tr>
              <tr><td><code>"8-3-3-gottesman"</code></td><td><code>[[8, 3, 3]]</code></td><td>Non-CSS</td><td>3-logical-qubit Gottesman code.</td></tr>
              <tr><td><code>"9-1-3-shor"</code></td><td><code>[[9, 1, 3]]</code></td><td>CSS</td><td>Concatenated 9-qubit Shor code.</td></tr>
              <tr><td><code>"58-16-3-hgp"</code></td><td><code>[[58, 16, 3]]</code></td><td>HGP qLDPC</td><td>Hypergraph product of the [7,4,3] Hamming code.</td></tr>
              <tr><td><code>"72-12-6-bb"</code></td><td><code>[[72, 12, 6]]</code></td><td>BB qLDPC</td><td>Bivariate bicycle code (<code>ell=6, m=6</code>).</td></tr>
              <tr><td><code>"90-8-10-bb"</code></td><td><code>[[90, 8, 10]]</code></td><td>BB qLDPC</td><td>Bivariate bicycle code (<code>ell=15, m=3</code>).</td></tr>
              <tr><td><code>"144-12-12-bb"</code></td><td><code>[[144, 12, 12]]</code></td><td>BB qLDPC</td><td>Gross bivariate bicycle code (<code>ell=12, m=6</code>).</td></tr>
            </tbody>
          </table>
        </div>
      </div>

      <h2 id="build_stabilizer_code">Custom Constructors &amp; Deformations</h2>
      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">build_stabilizer_code</span>(h_x: ArrayLike | str | None = None, h_z: ArrayLike | str | None = None, *, h_gf4: ArrayLike | str | None = None, code_type: str = "non-css", d: int | None = None, name: str | None = None) &rarr; StabilizerCode</p>
        <p>Validates commutativity and builds a <code>StabilizerCode</code> from binary <code>h_x</code> / <code>h_z</code> matrices or a GF(4) matrix <code>h_gf4</code> (entries in 0..3 for I, X, Z, Y).</p>
      </div>
      <div class="api-entry" id="from_pauli_list">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">from_pauli_list</span>(stabilizers: PauliList | Sequence[str], *, d: int | None = None, name: str | None = None, qiskit_order: bool = True) &rarr; StabilizerCode</p>
        <p>Builds a validated <code>StabilizerCode</code> directly from Pauli generator strings or a Qiskit <code>PauliList</code> (<code>qiskit_order=True</code> puts qubit 0 on the right; pass <code>qiskit_order=False</code> for left-to-right textbook strings).</p>
      </div>
      <div class="api-entry" id="deform_stabilizer_code">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">deform_stabilizer_code</span>(code: StabilizerCode, qubit_ops: str | Sequence[str] | Mapping[int, str] = "xzzx", *, name: str | None = None) &rarr; StabilizerCode</p>
        <p>Applies single-qubit Clifford Pauli-axis permutations (such as <code>"xzzx"</code>, <code>"xy_code"</code>, a per-qubit gate list, or a mapping <code>{q: "H"}</code>) to rotate <code>+1</code> stabilizers while preserving <code>[[n, k, d]]</code> (canonicalizing redundant generators via RREF if local Clifford phases frustrate a dependent row).</p>
      </div>

      <h2 id="qldpc">qLDPC Constructors</h2>
      <div class="api-entry" id="build_hypergraph_product_code">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">build_hypergraph_product_code</span>(h1: ArrayLike | str, h2: ArrayLike | str | None = None, *, d: int | None = None, name: str | None = None) &rarr; StabilizerCode</p>
        <p>Builds a hypergraph-product CSS code from one or two classical binary parity-check matrices.</p>
      </div>
      <div class="api-entry" id="build_bivariate_bicycle_code">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">build_bivariate_bicycle_code</span>(ell: int, m: int, a_terms: Sequence[tuple[int, int]], b_terms: Sequence[tuple[int, int]], *, d: int | None = None, name: str | None = None) &rarr; StabilizerCode</p>
        <p>Builds a bivariate bicycle CSS code of blocklength <code>2 * ell * m</code> from sparse shift exponent pairs <code>(a, b)</code> representing polynomial terms <code>x^a y^b</code> in <code>a_terms</code> and <code>b_terms</code>.</p>
        <figure class="listing">
          <pre><code>import paulicert as pc

hgp = pc.build_hypergraph_product_code("1 1 0\n0 1 1", d=3)
bb72 = pc.build_bivariate_bicycle_code(
    6, 6, [(3, 0), (0, 1), (0, 2)], [(0, 3), (1, 0), (2, 0)], d=6
)
print(f"HGP : n={hgp.n}, k={hgp.k}, d={hgp.d}")     # HGP : n=13, k=1, d=3
print(f"BB72: n={bb72.n}, k={bb72.k}, d={bb72.d}")  # BB72: n=72, k=12, d=6</code></pre>
        </figure>
      </div>

      <h2 id="circuits">Qiskit Circuits <code>paulicert.circuits</code></h2>
      <div class="api-entry" id="encoding_circuit">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">encoding_circuit</span>(code: StabilizerCode) &rarr; QuantumCircuit</p>
        <p>Synthesizes an <code>n</code>-qubit Clifford encoding circuit in physical qubit order. The wire indices carrying unencoded logical inputs are stored in <code>circuit.metadata["logical_inputs"]</code>.</p>
      </div>
      <div class="api-entry" id="syndrome_circuit">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">syndrome_circuit</span>(code: StabilizerCode) &rarr; QuantumCircuit</p>
        <p>Builds an <code>(n + r)</code>-qubit circuit measuring <code>r</code> independent stabilizer generators into classical register <code>syn</code>.</p>
      </div>

      <figure class="listing">
        <figcaption>Build a custom <code>[[4, 2, 2]]</code> code, apply an XZZX Clifford deformation, and synthesize physical-order circuits.</figcaption>
        <pre><code>import paulicert as pc

code422 = pc.from_pauli_list(["XXXX", "ZZZZ"], d=2, name="[[4, 2, 2]]")
xzzx = pc.deform_stabilizer_code(code422, "xzzx")

enc = pc.encoding_circuit(code422)
syn = pc.syndrome_circuit(code422)
print(f"[[{code422.n}, {code422.k}, {code422.d}]] | XZZX checks: {xzzx.to_pauli_list().to_labels()}")
# [[4, 2, 2]] | XZZX checks: ['ZXZX', 'XZXZ']
print(f"Encoder qubits={enc.num_qubits} (logical_inputs={enc.metadata['logical_inputs']}) | Syndrome qubits={syn.num_qubits}")
# Encoder qubits=4 (logical_inputs=[2, 3]) | Syndrome qubits=6</code></pre>
      </figure>
      <p>
        <em>Note on Qiskit qubit order:</em> Qiskit strings start <code>q0</code> on the <strong>right</strong> (<code>q3 q2 q1 q0</code>), so applying <code>"xzzx"</code> (Hadamard on odd qubits <code>q1, q3</code>) maps <code>"XXXX"</code> to <code>"ZXZX"</code>.
      </p>
""",
    ("api-analysis.html", "Analysis & Plotting"),
    ("api-noise-decode.html", "Noise & Decoding"),
    use_math=False,
)

# ==============================================================================
# 8. api-noise-decode.html — Noise, Decoding, and Plotting API
# ==============================================================================
render_page(
    "api-noise-decode.html",
    "Noise & Decoding API",
    '<a href="index.html">Documentation</a> / API Reference / Noise &amp; Decoding',
    r"""
      <h1 class="page-title">Noise &amp; Decoding <code>paulicert.noise</code> <code>paulicert.decode</code></h1>
      <p class="page-lead">
        Create single-qubit Qiskit <code>Kraus</code> noise channels, extract their Pauli twirl probabilities, and build syndrome lookup-table decoders. For channel formulas and Pauli-twirl tables, see <a href="foundations.html#channel-table">Foundations</a>.
      </p>

      <h2 id="channels">Single-Qubit Noise Channels</h2>

      <div class="api-entry" id="pauli_channel">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">pauli_channel</span>(px: float = 0.0, py: float = 0.0, pz: float = 0.0) &rarr; Kraus</p>
        <p>Asymmetric single-qubit Pauli channel with independent X, Y, and Z flip probabilities.</p>
        <dl class="api-meta">
          <dt>Params</dt><dd><code>px, py, pz</code> &mdash; non-negative probabilities summing to at most 1 (identity gets <code>1 - px - py - pz</code>).</dd>
          <dt>Returns</dt><dd>Qiskit <code>Kraus</code> channel (already Pauli-diagonal).</dd>
        </dl>
      </div>

      <div class="api-entry" id="depolarizing">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">depolarizing</span>(p: float) &rarr; Kraus</p>
        <p>Symmetric single-qubit depolarizing channel where X, Y, and Z each occur with probability <code>p / 3</code>.</p>
        <dl class="api-meta">
          <dt>Params</dt><dd><code>p</code> &mdash; total error probability in <code>[0, 1]</code>.</dd>
          <dt>Returns</dt><dd>Qiskit <code>Kraus</code> channel.</dd>
        </dl>
      </div>

      <div class="api-entry" id="amplitude_damping">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">amplitude_damping</span>(gamma: float) &rarr; Kraus</p>
        <p>Energy-relaxation (T1 decay) channel with decay probability <code>gamma</code> in <code>[0, 1]</code>.</p>
        <dl class="api-meta">
          <dt>Coherent set</dt><dd><code>"IZ"</code> (non-Pauli; can interfere with pure-Z stabilizers).</dd>
        </dl>
      </div>

      <div class="api-entry" id="phase_damping">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">phase_damping</span>(lam: float) &rarr; Kraus</p>
        <p>Pure dephasing channel with dephasing parameter <code>lam</code> in <code>[0, 1]</code>.</p>
        <dl class="api-meta">
          <dt>Coherent set</dt><dd><code>"I"</code> (equivalent to a Z Pauli channel; always PTA-exact).</dd>
        </dl>
      </div>

      <span id="coherent"></span>
      <div class="api-entry" id="thermal_relaxation">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">thermal_relaxation</span>(t1: float, t2: float, time: float) &rarr; Kraus</p>
        <p>Combined T1 relaxation and T2 dephasing channel over gate/idle duration <code>time</code> (requires <code>t2 &le; 2 * t1</code>).</p>
        <dl class="api-meta">
          <dt>Coherent set</dt><dd><code>"IZ"</code>.</dd>
        </dl>
      </div>

      <div class="api-entry" id="coherent_rotation">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">coherent_rotation</span>(axis: str, theta: float) &rarr; Kraus</p>
        <p>Unitary over-rotation by angle <code>theta</code> (radians) around a single Pauli axis.</p>
        <dl class="api-meta">
          <dt>Params</dt><dd><code>axis</code> &mdash; one of <code>"X"</code>, <code>"Y"</code>, or <code>"Z"</code>; <code>theta</code> &mdash; rotation angle in radians.</dd>
          <dt>Coherent set</dt><dd><code>"IX"</code>, <code>"IY"</code>, or <code>"IZ"</code> matching <code>axis</code>.</dd>
        </dl>
      </div>

      <h2 id="pauli_twirl">Pauli Twirling &amp; Channel Families</h2>

      <div class="api-entry">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">pauli_twirl</span>(channel: QuantumChannel) &rarr; tuple[float, float, float, float]</p>
        <p>Validates CPTP and extracts the diagonal Pauli-twirl error probabilities <code>(p_I, p_X, p_Y, p_Z)</code> of any single-qubit Qiskit channel.</p>
      </div>

      <span id="ChannelFamily"></span>
      <div class="api-entry" id="CHANNEL_FAMILIES">
        <p class="signature"><span class="sig-name">CHANNEL_FAMILIES</span>: Mapping[str, ChannelFamily]</p>
        <p>Built-in read-only dictionary of nine one-parameter channel factories (<code>ChannelFamily = Callable[[float], QuantumChannel | Sequence[QuantumChannel]]</code>; each built-in entry maps <code>p</code> to a <code>Kraus</code> channel): <code>"depolarizing"</code>, <code>"bit_flip"</code>, <code>"phase_flip"</code>, <code>"bit_phase_flip"</code>, <code>"amplitude_damping"</code>, <code>"phase_damping"</code>, <code>"coherent_x"</code>, <code>"coherent_y"</code>, and <code>"coherent_z"</code>.</p>
      </div>

      <h2 id="StabilizerLUTDecoder">Lookup-Table Decoders <code>paulicert.decode</code></h2>

      <div class="api-entry">
        <p class="signature"><span class="sig-kw">class </span><span class="sig-name">StabilizerLUTDecoder</span>(code: StabilizerCode, *, max_weight: int | None = None, pauli_probs: tuple[float, float, float, float] | ArrayLike | None = None, ml: bool = False)</p>
        <p>Builds a syndrome lookup table (up to <code>r &le; 18</code>) supporting three decoding rules. When <code>max_weight=None</code>, covers all <code>2^r</code> syndromes automatically for <code>n &le; 10</code> (and up to weight 4 for <code>n &le; 13</code>), emitting a <code>UserWarning</code> if default bounded-weight search leaves reachable syndromes uncovered.</p>
        <dl class="api-meta">
          <dt>Min-weight</dt><dd><code>pauli_probs=None</code> &mdash; picks a minimum-weight Pauli recovery for each syndrome.</dd>
          <dt>MPE</dt><dd><code>pauli_probs</code> given, <code>ml=False</code> &mdash; picks the single most probable error under homogeneous or per-qubit <code>(n, 4)</code> Pauli probabilities.</dd>
          <dt>Coset ML</dt><dd><code>pauli_probs</code> given, <code>ml=True</code> (<code>n &le; 10</code>) &mdash; picks the most probable logical coset (optimal for Pauli noise).</dd>
        </dl>
      </div>

      <span id="decoders"></span>
      <div class="api-entry" id="build_mpe_lut">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">build_mpe_lut</span>(code: StabilizerCode, pauli_probs: tuple[float, float, float, float] | ArrayLike, *, max_weight: int | None = None) &rarr; StabilizerLUTDecoder</p>
        <p>Builds a most-probable-error lookup-table decoder for a homogeneous <code>(p_I, p_X, p_Y, p_Z)</code> or per-qubit <code>(n, 4)</code> Pauli distribution (excluding zero-probability errors in bounded-weight tables; bounded-weight tables with <code>max_weight &lt; n</code> require <code>p_I &ge; max(p_X, p_Y, p_Z)</code>).</p>
      </div>

      <div class="api-entry" id="build_ml_decoder">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">build_ml_decoder</span>(code: StabilizerCode, pauli_probs: tuple[float, float, float, float] | ArrayLike) &rarr; StabilizerLUTDecoder</p>
        <p>Builds an exact degenerate coset maximum-likelihood decoder (<code>n &le; 10</code>) for homogeneous or per-qubit <code>(n, 4)</code> Pauli probabilities.</p>
      </div>

      <div class="api-entry" id="compute_syndrome">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">compute_syndrome</span>(h_x: ArrayLike, h_z: ArrayLike, ex: ArrayLike, ez: ArrayLike) &rarr; NDArray[np.uint8]</p>
        <p>Computes the binary syndrome vector (or batch of syndromes) for Pauli errors specified by binary arrays <code>ex</code> and <code>ez</code>.</p>
      </div>

      <div class="api-entry" id="pauli_string_to_symplectic">
        <p class="signature"><span class="sig-kw">def </span><span class="sig-name">pauli_string_to_symplectic</span>(pauli_str: str, *, qiskit_order: bool = False) &rarr; tuple[NDArray[np.uint8], NDArray[np.uint8]]</p>
        <p>Converts an <code>n</code>-qubit Pauli string (such as <code>"XZIIIII"</code>) into binary symplectic arrays <code>(ex, ez)</code>. Defaults to textbook left-to-right order (<code>qiskit_order=False</code>, qubit 0 on the left); pass <code>qiskit_order=True</code> for Qiskit labels (qubit 0 on the right, matching <a href="api-codes.html#from_pauli_list"><code>from_pauli_list</code></a>&rsquo;s default).</p>
      </div>

      <figure class="listing">
        <figcaption>Compare MPE and exact coset ML lookup-table decoders on <code>[[5, 1, 3]]</code>.</figcaption>
        <pre><code>import paulicert as pc

c5 = pc.get_preset_code("5-1-3-perfect")
probs = pc.pauli_twirl(pc.amplitude_damping(0.20))

dec_mpe = pc.build_mpe_lut(c5, probs)
dec_ml = pc.build_ml_decoder(c5, probs)
rx, rz = dec_ml.decode_batch([[1, 0, 0, 1]])
print(f"mpe.ml={dec_mpe.ml} | ml.ml={dec_ml.ml} | decoded shape={rx.shape}")
# mpe.ml=False | ml.ml=True | decoded shape=(1, 5)</code></pre>
      </figure>
""",
    ("api-codes.html", "Codes & Circuits"),
    None,
    use_math=False,
)

print(
    "Built 8 clean documentation pages (Overview, Foundations, Benchmarks, Examples, 4 API pages) in",
    WEB,
)
