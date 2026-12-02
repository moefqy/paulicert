/* ==========================================================================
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

/* ---------- Python syntax highlighting (lightweight) ---------- */
const PY_KEYWORDS = new Set([
  "from", "import", "def", "class", "return", "assert", "for", "in", "if", "elif", "else",
  "not", "and", "or", "lambda", "with", "as", "True", "False", "None"
]);

function highlightPythonCode(raw) {
  const esc = raw.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
  return esc
    .split("\n")
    .map((line) => {
      // Locate a comment "#" that is not inside a string literal.
      let inStr = null;
      let commentIdx = -1;
      for (let i = 0; i < line.length; i += 1) {
        const ch = line[i];
        if (inStr) {
          if (ch === inStr) inStr = null;
        } else if (ch === '"' || ch === "'") {
          inStr = ch;
        } else if (ch === "#") {
          commentIdx = i;
          break;
        }
      }
      let codePart = commentIdx >= 0 ? line.slice(0, commentIdx) : line;
      const commentPart = commentIdx >= 0 ? `<span class="tok-com">${line.slice(commentIdx)}</span>` : "";
      const tokens = [];
      codePart = codePart.replace(/(?:[frFR]{1,2})?(?:"[^"]*"|'[^']*')/g, (m) => {
        tokens.push(`<span class="tok-str">${m}</span>`);
        return `\u0000S${tokens.length - 1}\u0000`;
      });
      codePart = codePart.replace(
        /([A-Za-z_]\w*)|(\d+(?:\.\d+)?(?:e[-+]?\d+)?)/g,
        (m, word, num) => {
          if (word) return PY_KEYWORDS.has(word) ? `<span class="tok-kw">${word}</span>` : word;
          return `<span class="tok-num">${num}</span>`;
        }
      );
      codePart = codePart.replace(/\u0000S(\d+)\u0000/g, (_, i) => tokens[Number(i)]);
      return codePart + commentPart;
    })
    .join("\n");
}

/* ---------- Right table of contents: sections of the current page ---------- */
function buildPageToc() {
  const layout = document.querySelector(".doc-layout");
  const main = document.querySelector(".doc-main");
  if (!layout || !main) return [];

  const headings = Array.from(main.querySelectorAll("h2[id], h3[id]"));
  if (headings.length === 0) return [];

  const aside = document.createElement("aside");
  aside.className = "doc-toc";
  aside.setAttribute("aria-label", "Table of Contents");

  const label = document.createElement("p");
  label.className = "toc-label";
  label.textContent = "Table of Contents";
  aside.appendChild(label);

  const list = document.createElement("ul");
  list.className = "toc-sections";
  const links = [];

  headings.forEach((h) => {
    const li = document.createElement("li");
    li.className = h.tagName === "H2" ? "toc-h2" : "toc-h3";
    const a = document.createElement("a");
    a.href = `#${h.id}`;
    const num = h.querySelector(".sec-num");
    const clone = h.cloneNode(true);
    const cloneNum = clone.querySelector(".sec-num");
    if (cloneNum) cloneNum.remove();
    a.innerHTML = `${num ? `<span class="toc-num">${num.textContent}</span>` : ""}${clone.innerHTML.trim()}`;
    li.appendChild(a);
    list.appendChild(li);
    links.push({ heading: h, link: a });
  });

  aside.appendChild(list);
  layout.appendChild(aside);
  return links;
}

function enableScrollSpy(links) {
  if (links.length === 0) return;

  let pinnedItem = null;
  let pinnedScrollY = null;

  const setActive = (activeItem) => {
    links.forEach((item) => item.link.classList.toggle("current", item === activeItem));
    if (activeItem) {
      activeItem.link.scrollIntoView({ block: "nearest" });
    }
  };

  links.forEach((item) => {
    item.link.addEventListener("click", () => {
      pinnedItem = item;
      pinnedScrollY = null;
      setActive(item);
      requestAnimationFrame(() => {
        pinnedScrollY = window.scrollY;
      });
    });
  });

  const update = () => {
    if (pinnedItem) {
      if (pinnedScrollY === null || Math.abs(window.scrollY - pinnedScrollY) < 4) {
        setActive(pinnedItem);
        return;
      }
      pinnedItem = null;
      pinnedScrollY = null;
    }

    const doc = document.documentElement;
    const maxScroll = Math.max(0, doc.scrollHeight - window.innerHeight);
    const remaining = Math.max(0, maxScroll - window.scrollY);
    const bottomZone = Math.min(360, maxScroll);

    // Near the bottom of the page, sweep the detection line down the viewport
    // so short trailing subsections (e.g. V-B, V-C) are highlighted in turn.
    let offset = 100;
    if (bottomZone > 0 && remaining < bottomZone) {
      const progress = 1 - remaining / bottomZone;
      offset = 100 + progress * (window.innerHeight - 140);
    }

    let current = links[0];
    if (maxScroll > 0 && remaining <= 2) {
      current = links[links.length - 1];
    } else {
      for (const item of links) {
        if (item.heading.getBoundingClientRect().top - offset <= 0) current = item;
        else break;
      }
    }
    setActive(current);
  };

  window.addEventListener("scroll", update, { passive: true });
  window.addEventListener("resize", update, { passive: true });
  update();
}

document.addEventListener("DOMContentLoaded", () => {
  // 1. Code listings: keep raw text, highlight Python, add a copy button.
  document.querySelectorAll(".listing pre code").forEach((codeEl) => {
    const raw = codeEl.textContent || "";
    codeEl.dataset.rawCode = raw;
    if (!codeEl.classList.contains("lang-sh") && !codeEl.classList.contains("lang-plain")) {
      codeEl.innerHTML = highlightPythonCode(raw);
    }

    const pre = codeEl.parentElement;
    const body = document.createElement("div");
    body.className = "listing-body";
    pre.parentNode.insertBefore(body, pre);
    body.appendChild(pre);

    const btn = document.createElement("button");
    btn.className = "copy-btn";
    btn.type = "button";
    btn.innerHTML = '<i class="fa-regular fa-copy" aria-hidden="true"></i>Copy';
    btn.addEventListener("click", async () => {
      try {
        await navigator.clipboard.writeText(raw);
        btn.innerHTML = '<i class="fa-solid fa-check" aria-hidden="true"></i>Copied';
      } catch (_) {
        btn.textContent = "Error";
      }
      setTimeout(() => {
        btn.innerHTML = '<i class="fa-regular fa-copy" aria-hidden="true"></i>Copy';
      }, 1400);
    });
    body.appendChild(btn);
  });

  // 2. Table of contents (built before KaTeX so that math in headings renders in the TOC too).
  const tocLinks = buildPageToc();

  // 3. KaTeX (\tag{n} gives right-aligned equation numbers).
  if (typeof renderMathInElement === "function") {
    renderMathInElement(document.body, {
      delimiters: [
        { left: "$$", right: "$$", display: true },
        { left: "\\[", right: "\\]", display: true },
        { left: "$", right: "$", display: false },
        { left: "\\(", right: "\\)", display: false }
      ],
      ignoredTags: ["script", "noscript", "style", "textarea", "pre", "code"],
      throwOnError: false,
      trust: true,
      strict: false
    });
  }

  enableScrollSpy(tocLinks);

  // Auto-open collapsible <details> when targeted directly by URL hash (e.g. #notation).
  const openHashDetails = () => {
    if (!window.location.hash) return;
    try {
      const target = document.querySelector(window.location.hash);
      if (target && target.tagName === "DETAILS") target.open = true;
    } catch (_) {}
  };
  window.addEventListener("hashchange", openHashDetails);
  openHashDetails();

  // 4. Search.
  const searchInput = document.getElementById("globalSearchInput");
  const searchDropdown = document.getElementById("globalSearchDropdown");
  if (searchInput && searchDropdown) {
    const escapeHtml = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
    const renderResults = (query) => {
      const q = query.trim().toLowerCase();
      if (!q) {
        searchDropdown.classList.remove("open");
        searchDropdown.innerHTML = "";
        return;
      }
      const matches = PAULICERT_SEARCH_INDEX.filter(
        (item) => item.name.toLowerCase().includes(q) || item.module.toLowerCase().includes(q) || item.desc.toLowerCase().includes(q)
      ).slice(0, 10);
      searchDropdown.innerHTML = matches.length === 0
        ? `<div class="search-result-item"><div class="search-result-desc">No results for "${escapeHtml(q)}".</div></div>`
        : matches.map((m) => `
            <a href="${m.url}" class="search-result-item">
              <div class="search-result-title"><span>${escapeHtml(m.name)}</span><span class="search-result-module">${m.module}</span></div>
              <div class="search-result-desc">${escapeHtml(m.desc)}</div>
            </a>`).join("");
      searchDropdown.classList.add("open");
    };
    searchInput.addEventListener("input", (e) => renderResults(e.target.value));
    searchInput.addEventListener("focus", (e) => { if (e.target.value.trim()) renderResults(e.target.value); });
    document.addEventListener("click", (e) => {
      if (!searchInput.contains(e.target) && !searchDropdown.contains(e.target)) searchDropdown.classList.remove("open");
    });
    document.addEventListener("keydown", (e) => {
      if ((e.key === "/" || ((e.metaKey || e.ctrlKey) && e.key.toLowerCase() === "k")) && document.activeElement !== searchInput) {
        e.preventDefault();
        searchInput.focus();
      } else if (e.key === "Escape") {
        searchDropdown.classList.remove("open");
        searchInput.blur();
      }
    });
  }

  // 5. Mobile sidebar toggle & backdrop.
  const mobileBtn = document.getElementById("mobileMenuBtn");
  const sidebar = document.getElementById("docSidebar");
  const backdrop = document.getElementById("sidebarBackdrop");
  if (mobileBtn && sidebar) {
    const setMenuOpen = (open) => {
      sidebar.classList.toggle("open", open);
      if (backdrop) backdrop.classList.toggle("open", open);
      document.body.style.overflow = open ? "hidden" : "";
      const icon = mobileBtn.querySelector("i");
      if (icon) {
        icon.className = open ? "fa-solid fa-xmark" : "fa-solid fa-bars";
      }
    };
    mobileBtn.addEventListener("click", () => setMenuOpen(!sidebar.classList.contains("open")));
    if (backdrop) backdrop.addEventListener("click", () => setMenuOpen(false));
    sidebar.addEventListener("click", (e) => { if (e.target.closest("a")) setMenuOpen(false); });
    document.addEventListener("keydown", (e) => {
      if (e.key === "Escape" && sidebar.classList.contains("open")) setMenuOpen(false);
    });
    window.addEventListener("resize", () => {
      if (window.innerWidth > 900 && sidebar.classList.contains("open")) setMenuOpen(false);
    });
  }
});
