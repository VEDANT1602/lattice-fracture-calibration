# When to stop a spring-network solve

I tested an early stopping rule on generated spring networks. For 854 of 1,024 strong stiffness fields, energy bounds alone settled whether a prescribed cut released more energy than the uniform network. Estimating the value is a different request. On a separate 48-field panel, those bounds reached 2% relative accuracy zero times.

![Solve times and certified scalar estimates across network sizes for strong distributed fields](study/scaling.png)

On the 42,848-unknown network, full Cholesky took 71.9 ms including setup for the first field, versus 91.9 ms for the scalar method. The scalar approach first made up its setup time on the fourth field in the recorded order. For eight fields the totals were 283.5 and 244.4 ms respectively. Those timing comparisons use one benchmark fixture and its recorded machine. [Amortization by size and field](study/scaling_amortization.csv) · [Timing environment](study/scaling_environment.json)

Run `python study/verify_threshold_compare.py` for the threshold classifications and `python study/verify_scaling.py` for the size sweep. Both read the released tables. To fit and time the solvers on another machine, use the [study environment and commands](study/README.md). The root solver runs the earlier uniform-lattice experiment.

Numerical benchmark by Vedant Thaker. [Edition history](study/PREPARATION.md) · [Technical-report catalog](https://github.com/VEDANT1602/research-library/blob/main/CATALOG.md)

[Paper (PDF)](manuscript.pdf) · [Editable text](manuscript.md) · [Methods and study files](study/README.md) · [Manuscript history](study/VERSION.md)

[Author-owned software license](LICENSE) · [Third-party terms](LICENSING.md) · [Previous version](https://github.com/VEDANT1602/lattice-fracture-calibration/tree/45bda5e498f6dff7bac53908eb15554cc19d9c74)
