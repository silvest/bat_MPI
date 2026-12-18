BAT - Bayesian Analysis Toolkit - MPI fork
==========================================

The Bayesian Analysis Toolkit is a software analysis package which allows
to address the main goals of a typical data analysis:

 - compare model predictions with data,
 - draw conclusions on the validity of the model as a representation
   of the data and
 - extract the possible values of parameters within the context of
   a model.

The BAT is based on Bayes' Theorem and is realized with the use of Markov
Chain Monte Carlo. This gives access to the full posterior probability
distribution and enables straightforward parameter estimation, limit
setting and uncertainty propagation.

The BAT is implemented in C++ on top of CERN's ROOT with emphasis put
on flexibility and modularity in defining models while keeping in mind
the reliability and speed requirements of the numerical operations.

Authors
--------

See `doc/CREDITS` file for list of contributors to BAT. This fork was adapted for HEPfit by the HEPfit contributors.

Availability
-------------

The latest code and official bat_MPI releases are published online at
https://github.com/silvest/bat_MPI. BAT is open-source software under the LGPLv3 or later.
See `doc/COPYING` and `doc/LICENSE` for licensing details.

Documentation
-------------

CMake is the primary build system. See [INSTALL.md](INSTALL.md) for dependencies,
installation, exported CMake targets, optional features, tests and cluster setup.
Autotools is deprecated and retained during the migration.

```sh
cmake -S . -B build-cmake -DCMAKE_INSTALL_PREFIX="$HOME/opt/bat-pt"
cmake --build build-cmake -j 4
cmake --install build-cmake
```

Contents
---------

Directory `bat/`:

* `doc/`: documentation about BAT
* `examples/`: well commented example programs, see `examples/README.md`
* `BAT/`: BAT header files
* `src/`: source files of the BAT core library
* `models`: models for specific data-analysis problems: fast fitters
  in `base/` and the multi-template fitter in `mtf`
* `benchmarks`: performance test suite with html output
* `test`: unit tests
* `tools`: template script to generate a BAT project and build utilities

Other files distributed with BAT are part of the configuration and
build system.

## Production MCMC diagnostics

PT runs can record configuration round trips and per-ladder swap counts.
`diagnostics/analyze_mcmc.py` analyzes cold ROOT samples with ArviZ for modern
R-hat, ESS, MCSE, and configurable region occupancy. See
[diagnostics/README.txt](diagnostics/README.txt) for installation, examples,
interpretation, and regression tests. Python dependencies are optional and
are not needed by the sampler itself.

The optional staged warmup policy bounds proposal adaptation and adds discarded
fixed-proposal settling before production. Legacy stopping remains the default.
See [diagnostic documentation](diagnostics/README.txt) for the API, status output
and limitations; completing warmup does not establish posterior convergence.

Smooth scale adaptation is independently selectable with `SetScaleAdaptation`;
legacy scale updates remain the default. See the diagnostic documentation for
the diminishing log-scale rule and recorded comparison settings.

For selected one-dimensional marginals, call `SetConvergenceChecks` and
`SetProductionPolicy` before initialization. Supply exact free parameter names
in `ProductionPolicy::targets` and optional equal-width histogram axes.
`SetNIterationsRun()` sets the first check. Positive `check_interval` and
`max_iterations` enable cumulative fixed-proposal extensions up to the latter
total per chain. With empty targets the original all-parameter check applies.

Each checkpoint computes rank R-hat, bulk and tail ESS, and the 68.27% and
95.45% highest-density regions. ESS can be advisory. Compare the time
halves and each distinct grouping of whole chains by flagged nuisance
means. If a single grouping fails while the time and range checks pass,
the next checkpoint tests the same chain IDs again, even if the rankings
change. A single failure first seen at the cap remains unconfirmed and
blocks acceptance. A change in whether the 95.45% region contains zero
can pass with a warning only when a pooled endpoint is within one bin
of zero and all other region checks pass. Treat the exclusion of zero
as unresolved in that case.

Moving chains with high target R-hat continue up to the cap. A frozen
chain can request earlier retuning. Undefined diagnostics always fail.
See `GetPreRunStatus().production_decision` and `production_accepted` for the
selected marginals. The separate `posterior_convergence_passed` includes
the strict checks on every parameter. On `retune`, use a saved proposal
for fresh adaptation, discarded settling and new production. Never pool
production from different attempts.
