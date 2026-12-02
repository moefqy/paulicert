"""Smoke test for packaging, version metadata, and public exports."""

from __future__ import annotations

import paulicert


# Verify package version and all exported symbols exist on paulicert.
def test_version_and_exports_defined() -> None:
    """Verify package version and all exported symbols exist on paulicert."""
    assert paulicert.__version__ == "0.1.0"
    for sym in paulicert.__all__:
        assert hasattr(paulicert, sym), f"Missing exported symbol: {sym}"


# The public API is deliberately small; growing it should be a conscious decision.
def test_public_api_stays_small() -> None:
    import importlib

    assert len(paulicert.__all__) <= 40
    for sym in (
        "PauliExactness",
        "TwirlSet",
        "LogicalChannel",
        "ChannelFamily",
        "pauli_string_to_symplectic",
    ):
        assert sym in paulicert.__all__
        assert hasattr(paulicert, sym)
    submodule_names: set[str] = set()
    for name in ("analysis", "certify", "circuits", "codes", "decode", "noise", "plotting"):
        submodule_names |= set(importlib.import_module(f"paulicert.{name}").__all__)
    assert submodule_names == set(paulicert.__all__) - {"__version__"}


# README.md must render cleanly on PyPI with zero relative links or raw LaTeX dollar spans.
def test_readme_is_pypi_clean() -> None:
    import re
    from pathlib import Path

    readme = (Path(__file__).parents[1] / "README.md").read_text(encoding="utf-8")
    in_fence = False
    for lineno, line in enumerate(readme.splitlines(), 1):
        if line.strip().startswith("```"):
            in_fence = not in_fence
            continue
        if in_fence:
            continue
        assert "$" not in line, f"Unrendered PyPI LaTeX '$' on README.md line {lineno}: {line}"
        for match in re.finditer(r"\]\(([^)]+)\)", line):
            url = match.group(1).strip()
            assert url.startswith(("https://", "http://", "#")), (
                f"Relative link {url!r} on README.md line {lineno} will 404 on PyPI."
            )
    import warnings

    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            from readme_renderer.markdown import render, variants
    except ImportError:
        return
    if "GFM" in variants:
        rendered = render(readme, variant="GFM")
        assert rendered is not None and ">paulicert<" in rendered and "</h1>" in rendered


# Runtime dependencies must stay restricted to Qiskit, Qiskit Aer, NumPy, and Matplotlib.
def test_runtime_dependencies_are_qiskit_only() -> None:
    from pathlib import Path

    import pytest

    tomllib = pytest.importorskip("tomllib")  # Python >= 3.11

    deps = tomllib.loads((Path(__file__).parents[1] / "pyproject.toml").read_text())["project"][
        "dependencies"
    ]
    names = {d.split(">")[0].split("<")[0].split("=")[0].strip() for d in deps}
    assert names == {"qiskit", "qiskit-aer", "numpy", "matplotlib"}


# Legacy v0.0 symbols and parameters must remain absent from the v0.1 public API.
def test_removed_legacy_symbols_stay_absent() -> None:
    import pytest

    code = paulicert.get_preset_code("5-1-3-perfect")
    with pytest.raises(TypeError):
        paulicert.block_logical_error_rate(
            code,
            "depolarizing",
            [0.01],
            measurement_error_prob=0.01,  # type: ignore[call-arg]
        )
    with pytest.raises(ValueError, match="decoder"):
        paulicert.block_logical_error_rate(code, "depolarizing", [0.01], decoder="channel_ml")
    for name in (
        "tailor_code_for_channel",
        "build_channel_aware_lut",
        "BPOSDDecoder",
        "simulate_channel_qwer",
        "HardwareNoiseProfile",
        "plot_coding_gain_curve",
    ):
        assert not hasattr(paulicert, name)
