# EdgeFEM papers

This directory held a technical white paper (`white_paper/`, February 2026).
It was withdrawn in December 2026. Its figures were generated from analytic
curves with added random noise and hard-coded values, not from EdgeFEM
solves. Several of its claims were also wrong or unsupported: the
100 kHz-110 GHz range, an "optimal" port ABC scale of 0.5, Floquet ports,
and a validated PML. The paper remains in the git history before this
change.

Measured results, each with the command that reproduces it, are in
[docs/validation.md](../docs/validation.md) and
[docs/validation/patch_2p45ghz.md](../docs/validation/patch_2p45ghz.md).
The scope of what is and is not validated is listed there.

## Citation

If you use EdgeFEM in your research, please cite:

```bibtex
@software{hodge2026edgefem,
  author       = {Hodge, John},
  title        = {{EdgeFEM}: A 3D Finite-Element Electromagnetics Simulator for RF and mmWave},
  year         = {2026},
  month        = nov,
  version      = {1.1.0},
  publisher    = {GitHub},
  url          = {https://github.com/jman4162/EdgeFEM},
  license      = {MIT}
}
```
