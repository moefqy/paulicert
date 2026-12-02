"""paulicert: when is Pauli-channel simulation of a stabilizer code exact? (Qiskit-native)

Submodules:

- :mod:`paulicert.codes`: stabilizer codes, presets, HGP and bivariate bicycle constructions.
- :mod:`paulicert.noise`: single-qubit channels (Qiskit Aer wrappers) and their Pauli twirl.
- :mod:`paulicert.decode`: syndrome look-up-table decoders (min-weight, MPE, coset ML).
- :mod:`paulicert.analysis`: logical error rates, exact logical channels, PTA warning.
- :mod:`paulicert.certify`: certificate that the Pauli twirl approximation is exact.
- :mod:`paulicert.circuits`: encoder and syndrome-extraction circuits.
- :mod:`paulicert.plotting`: three small plotting helpers.
"""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

from paulicert.analysis import (
    LogicalChannel,
    PauliTwirlApproximationWarning,
    block_logical_error_rate,
    bounded_distance_estimate,
    logical_channel,
    logical_error_rate_per_qubit,
    pseudo_threshold,
)
from paulicert.certify import PauliExactness, TwirlSet, minimal_twirl_set, pauli_exact
from paulicert.circuits import encoding_circuit, syndrome_circuit
from paulicert.codes import (
    PRESETS,
    StabilizerCode,
    build_bivariate_bicycle_code,
    build_hypergraph_product_code,
    build_stabilizer_code,
    deform_stabilizer_code,
    from_pauli_list,
    get_preset_code,
)
from paulicert.decode import (
    StabilizerLUTDecoder,
    build_ml_decoder,
    build_mpe_lut,
    compute_syndrome,
    pauli_string_to_symplectic,
)
from paulicert.noise import (
    CHANNEL_FAMILIES,
    ChannelFamily,
    amplitude_damping,
    coherent_rotation,
    depolarizing,
    pauli_channel,
    pauli_twirl,
    phase_damping,
    thermal_relaxation,
)
from paulicert.plotting import plot_logical_error_rates, plot_pauli_twirl, plot_stabilizer_tableau

try:
    __version__ = version("paulicert")
except PackageNotFoundError:  # pragma: no cover
    __version__ = "0.1.0"

__all__ = [
    "__version__",
    # codes
    "PRESETS",
    "StabilizerCode",
    "build_bivariate_bicycle_code",
    "build_hypergraph_product_code",
    "build_stabilizer_code",
    "deform_stabilizer_code",
    "from_pauli_list",
    "get_preset_code",
    # noise
    "CHANNEL_FAMILIES",
    "ChannelFamily",
    "amplitude_damping",
    "coherent_rotation",
    "depolarizing",
    "pauli_channel",
    "pauli_twirl",
    "phase_damping",
    "thermal_relaxation",
    # decode
    "StabilizerLUTDecoder",
    "build_ml_decoder",
    "build_mpe_lut",
    "compute_syndrome",
    "pauli_string_to_symplectic",
    # analysis
    "LogicalChannel",
    "PauliTwirlApproximationWarning",
    "block_logical_error_rate",
    "bounded_distance_estimate",
    "logical_channel",
    "logical_error_rate_per_qubit",
    "pseudo_threshold",
    # certify
    "PauliExactness",
    "TwirlSet",
    "minimal_twirl_set",
    "pauli_exact",
    # circuits
    "encoding_circuit",
    "syndrome_circuit",
    # plotting
    "plot_logical_error_rates",
    "plot_pauli_twirl",
    "plot_stabilizer_tableau",
]
