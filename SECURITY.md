# Security Policy

## Supported Versions

Only the latest minor release of `paulicert` receives security updates.

| Version | Supported          |
| ------- | ------------------ |
| 0.1.x   | :white_check_mark: |

## Reporting a Vulnerability

If you discover a security vulnerability in `paulicert`, please do **not** open a public issue. Instead, report it privately via email to:

- **Maintainer**: A Muh Mufqi Zuhudi (<moefqy@rocketmail.com>)
- **Repository**: `https://github.com/moefqy/paulicert`

Please include:
1. A clear description of the vulnerability and its potential impact.
2. Minimal steps or a script to reproduce the issue.
3. The versions of `paulicert`, `qiskit`, `qiskit-aer`, and Python tested.

We aim to acknowledge security reports within 72 hours and provide a fix or mitigation plan within 14 days.

## Scope Notes

- `paulicert` never uses `pickle` or `eval`; parity-check matrices are parsed from plain text by `parse_matrix` using an explicit token whitelist.
- `paulicert` runs entirely on local simulators (`qiskit.quantum_info`, `qiskit-aer`) and does not store or transmit hardware credentials.
