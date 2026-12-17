Production MCMC diagnostics for bat_MPI
======================================

This directory contains the generic analyzer, its Python dependencies and
a generic JSON schema example. Model-specific parameter names, partitions
and mode definitions belong in the corresponding model repository. Pass
that repository's JSON file to the analyzer with --regions.

New sampler tracking
--------------------
PT clients can call WriteParallelTemperingTransport(prefix) after production
sampling to save:
  <prefix>pt_roundtrips.csv
  <prefix>pt_swaps_by_ladder.csv
The existing WriteParallelTemperingDiagnostics(filename) saves aggregate
adjacent-temperature swap statistics. These explicit writers remain available. Streaming output, described below,
automatically refreshes the production snapshots during sampling. MCMC ROOT trees also contain a Replica
branch identifying configurations arriving at cold temperature slots.

Physical replica IDs move with configurations through accepted exchanges;
RNGs, proposal matrices and iteration counters stay with temperature slots.
Statistics reset at production start, excluding adaptation and discarded
loaded-proposal warm-up. A hot-origin replica must visit cold before it can
start a counted cold -> hottest -> cold round trip.

Trip durations are full sampler sweeps, including time waiting at cold.
They are not per-parameter Iteration counts in factorized runs. Missing
durations are nan. journey_stage is 0 before the first cold visit, 1 after
cold but before subsequently reaching hottest, and 2 after hottest until
returning cold. Replica IDs are assigned when MCMC is initialized (ID = slot)
and then follow configurations through prerun, warmup and production: phase
boundaries restart counters, durations and journeys, never the labels, so the
last trace row of one phase and the first of the next show the same IDs and
log likelihoods. (Earlier versions relabelled IDs = slots at every phase start,
which made displaced replicas appear to jump between temperatures there.) At
a phase start the replica in each cold slot begins a journey; all others must
first visit cold. Without streaming output the full hot
path is not saved; round trips are accumulated inside the sampler and
cannot be reconstructed retrospectively from cold samples alone.

Install
-------
Use Python 3.10 or newer. From the bat_MPI repository:

  python3 -m venv diagnostics-env
  source diagnostics-env/bin/activate
  python -m pip install -r diagnostics/requirements.txt

Python is not a runtime dependency of the C++ sampler. Reports may be
produced on a workstation after copying the cluster's ROOT/CSV files.
The implementation uses ArviZ's maintained rank-normalized split/folded
R-hat, bulk/tail ESS and mean ESS/MCSE estimators.

Analyze
-------
  python diagnostics/analyze_mcmc.py /path/to/run_cold_chains.root \
    --regions /path/to/model/diagnostics/regions.json \
    --output /path/to/report

If the filename ends in cold_chains.root, the preceding prefix is used to
find PT transport CSVs. Otherwise provide --transport-prefix /path/to/run_.
Use --tree NAME when there is more than one MCMC tree in a ROOT file.

Multiple independent runs may be compared by giving several ROOT files.
Their chains keep separate run:chain identities. Do not treat successive
pieces of one continuing chain as independent runs. Repeated explicit
--transport-prefix arguments must follow the same order as the input files.

Only Phase=1 production samples are analyzed. Rejections remain in the
sample sequence. Chain ordering is preserved; unequal chain lengths,
duplicate/nonmonotonic/irregular iterations and explicitly heated input
are rejected. All recorded draws are used for statistical calculations;
only plotted/cumulative traces are decimated for large outputs.

All saved numerical parameter, observable and log-density branches are
considered by default. Use --var NAME repeatedly to restrict this set.
A histogram alone cannot supply ESS or MCSE because sample order is lost.
Variables ending in _arg additionally get sin/cos diagnostics; use
--angular NAME for other radian variables. Check circular transforms when
a phase branch cut makes raw-angle diagnostics misleading.

Output
------
  summary.txt / summary.json              Issues, thresholds and provenance
  diagnostics.csv                        R-hat, bulk/tail/mean ESS, MCSE
  region_weights.csv                     Pooled weights and indicator ESS/MCSE
  region_weights_by_chain.csv            Per-chain occupancy and uncertainty
  region_weights_by_block.csv            Occupancy in successive time blocks
  region_weights_cumulative.csv          Cumulative occupancy per chain
  swaps.csv / round_trips.csv             Available transport data by run
  traces.png / rank_plots.png             Parameter traces and rank distributions
  region_traces.png                      Region indicators and cumulative weights
  swap_acceptance.png / round_trips.png   Replica transport plots

Plots show up to eight variables/region entries; tables cover all requested
quantities. Flagged, nonconstant variables get priority in trace/rank plots.
Use a separate report directory for each analysis: generated files in the
chosen output directory are replaced. --no-plots produces tables only.

Model-owned region configurations
---------------------------------
A generic example is provided at diagnostics/regions.example.json. Replace
the example parameter x and its zero threshold with definitions appropriate
to your model; the tool does not automatically discover physical modes.

An explicitly disjoint regions list defines joint mode bins:
{
  "regions": [
    {"name": "negative_x", "conditions": [
      {"parameter": "x", "op": "<", "value": 0}
    ]},
    {"name": "nonnegative_x", "conditions": [
      {"parameter": "x", "op": ">=", "value": 0}
    ]}
  ]
}

Conditions within a region are ANDed. Overlap is rejected and uncovered
samples are labeled other. Explicitly declared unvisited regions remain
in the report. Supported transforms are identity, sin and cos; comparisons
are <, <=, >, >= and ==. No Python expressions are evaluated.

Alternatively, a partitions list defines separate binary diagnostic views:
{
  "partitions": [
    {"name": "real_part_sign", "conditions": [
      {"parameter": "phase", "transform": "cos", "op": ">=", "value": 0}
    ], "true_label": "positive", "false_label": "negative", "optional": true}
  ]
}

Each partition's two probabilities sum to one. Different partitions overlap:
do not add their probabilities or interpret them as joint mode weights.
Optional partitions with absent parameters are skipped and listed. An
unvisited bin outside the selected prior's support may be impossible by
construction; interpret flags with the actual sampling domain in mind.

Interpretation
--------------
Configurable defaults:
  --rhat-limit 1.01
  --ess-per-chain 100
  --region-mcse 0.01         Absolute standard error of a region weight
  --blocks 10

Region indicator ESS/MCSE refer to the mean of the raw 0/1 indicator, not
to the rank-normalized bulk ESS. A never-visited region or a chain without
region transitions is not assigned a misleading zero MCSE. Fixed parameter
metadata distinguish known constants from potentially stuck variables.
CSV nan denotes unavailable results; JSON uses null for nonfinite numbers.

Report status:
  attention          Some computed checks are flagged.
  incomplete         No computed flags, but region/transport checks missing.
  screening_passed   Configured, available checks passed the selected limits.

None establishes that every relevant mode was discovered. No universal
swap acceptance threshold is imposed. Zero swaps and missing round trips
are flagged; examine all rates, trip counts/durations, mode visits and
weight stability. A few trips alone do not establish mixing.

The tool normally exits 0 after successfully writing a report. With
--fail-on-warning, attention/incomplete exits 2. Invalid input exits 1.
Older cold ROOT files support statistical/region checks, and aggregate
swap CSVs are read as a fallback. Missing historical round trips are
explicitly reported as unavailable.

Tests
-----
  python test/test_mcmc_diagnostics.py

This runs statistical and streaming regression tests, including healthy/shifted/stuck/autocorrelated chains,
ROOT ordering/production filtering, fixed metadata, angular transforms,
region boundaries/overlap, transport provenance and report generation.
The C++ PTTransport_MPI_TEST covers configuration IDs, accepted/rejected
swaps, cold-hot-cold cycles, hot-origin exclusion, durations and reset.

To include the Python suite in CTest:
  cmake -S . -B build-pt -DBAT_BUILD_PT_TESTS=ON \
    -DBAT_DIAGNOSTICS_PYTHON=/absolute/path/to/diagnostics-env/bin/python
  cmake --build build-pt -j 4
  ctest --test-dir build-pt --output-on-failure

References
----------
Modern R-hat and ESS: https://arxiv.org/abs/1903.08008
PT round trips: https://arxiv.org/abs/cond-mat/0602085
ArviZ: https://python.arviz.org/

All-temperature streaming diagnostics
--------------------------------------
Rebuild and install BAT, then rebuild every application against those same
headers and libraries. The engine layout and public API have changed; an
old mainGM/HEPfit binary cannot be mixed with the new library. CMake exports
BAT_HAS_PT_STREAMING_DIAGNOSTICS; bat-config --features includes pt-streaming.

Before initialization, after SetParallelTempering, clients enable output:
  model.SetPTDiagnosticsOutput("results/run_", 1000, 100);
The first interval is the number of full sweeps between saved counter blocks.
The second is the state trace stride; 0 disables traces but retains counters.
An empty prefix disables tracking. Parent directories must already exist.
Do not share a prefix between simultaneous runs. Reusing a prefix replaces
its previous diagnostics. Output settings are intentionally not copied when
a model is copied. Only rank 0 writes files.

Saved counters cover every temperature and independent ladder:
  pt_local_moves.csv          Proposal attempts, accepts, invalid proposals,
                              nonfinite evaluations; factorized/joint separate
  pt_region_occupancy.csv     Each partition/region's post-sweep occupancy
  pt_region_transitions.csv  All region changes, cause=local or cause=swap
  pt_swaps_by_block.csv       Adjacent-link attempts/accepts in each time block
  pt_roundtrip_regions.csv   Region at cold departure and cold return, by walker
  pt_partitions.csv          Model-provided partition and region label schema
  pt_states.csv              Decimated slot, walker ID, T, log L, log prior,
                              and region indices (not full parameter vectors)
  pt_checkpoints.csv         Commit ledger for complete counter blocks
  pt_progress_PHASE.csv      Latest saved sweep and phase completion status

PHASE is prerun (adaptive tuning), warmup (discarded fixed-proposal settling sweeps)
or production. Staged fresh warmup also uses warmup for fixed settling.
Sweep numbering and block counters restart in each phase.
An ordinary run has prerun and production; a loaded-proposal run has warmup
and production. Never combine prerun/warmup with posterior draws. Trace
files include sweep 0 and the final sweep when enabled. Occupancy counts
start at sweep 1, after local updates and any scheduled swaps.

A factorized attempt is one coordinate proposal; a multivariate attempt is
one joint proposal. A sweep contains all coordinate proposals or one joint
proposal per slot. Local crossings count every accepted proposal's label
change, including brief excursions invisible in decimated traces. A rejected
proposal cannot change a region. Accepted swaps can change both slots'
labels and are counted separately. A physical walker carries its identity
through swaps; proposals and RNGs stay with slots. Same-label exchanges
still count as accepted swaps but cause no region transition.

Round-trip region pairs use the actual last cold departure before visiting
the hottest level and returning to cold. Hot-origin walkers must first visit
cold. Different endpoint labels establish a change during the excursion;
they do not locate the change in temperature or establish that the hottest
local kernel crossed. Same-region returns are also retained. Production
journey counters reset independently of prerun/warmup.

Each saved block is flushed and closed before its ledger entry is appended.
The analyzer ignores uncommitted trailing rows after an interruption. At
most the unfinished checkpoint window is lost from the exact counters.
The legacy production swap/round-trip snapshots are also refreshed at these
checkpoints using atomic file replacement. This protects against process
interruption; it is not a power-loss durability or sampler-restart guarantee.
Fixed-size sampler counters do not grow with run length. Disk usage grows
with saved blocks and decimated traces. Full-run ROOT statistical analysis
still loads cold samples into memory; --pt-only streams the CSV counters.

Model-independent hooks
-----------------------
BAT has no model-specific parameter names or cuts. A model may override:
  DefinePTDiagnosticPartitions() const
  ClassifyPTDiagnosticRegions(parameters, labels) const
The first returns unique partition names with unique nonempty label lists.
The classifier fills exactly one valid unsigned label index per partition,
in the same order. It must be deterministic and must not alter model state,
RNGs, likelihood caches or observables. Cache parameter indices when defining
the schema. With no partitions, generic proposal/swap/trajectory diagnostics
still work; regional mixing cannot be evaluated. Label counts are capped at
1024 per partition and transition counters scale quadratically in that count.

Analyze streaming diagnostics
-----------------------------
The normal cold ROOT analysis automatically discovers these files from its
transport prefix. It adds streaming_pt to summary.json and flags transport
problems alongside the existing cold-chain checks. Explicit --regions JSON
still controls posterior-region ESS/MCSE; sampler labels describe transport.
For an ongoing/crashed run, or without a readable cold ROOT file:

  python diagnostics/analyze_mcmc.py --pt-only \
    --transport-prefix results/run_ --output results/run_transport

This reads only committed windows. A partial phase is reported explicitly.
A completed transport-only report has status transport_checked, never
screening_passed: cold-chain R-hat/ESS/posterior weights were not checked.
--fail-on-warning exits 2 for transport-only reports as those checks are
incomplete. --no-plots gives tables only. Older runs without the streaming
files remain supported by the ordinary cold-chain analysis, with
streaming_pt.available=false. The new events cannot be recovered afterwards.

New report tables (all phases, runs, ladders and partitions):
  pt_local_acceptance.csv    Cumulative proposal counters/rates by kernel/T
  pt_swap_acceptance.csv     Cumulative link counters/rates per ladder
  pt_occupancy.csv           Occupancy by temperature and independent ladder
  pt_region_crossings.csv    Exact local versus swap-induced label changes
  pt_region_returns.csv      Round-trip endpoint pairs and changed_region
  pt_*_blocks.csv            Committed source counter windows, with run ID
Plots: pt_local_acceptance.png, pt_swap_history.png, pt_regions_runN.png,
pt_paths_runN.png. Region plots show at most eight partitions; trajectory
plots show at most eight walkers from the first ladder. Tables retain all.
Trajectory and block-history plot points are bounded/decimated; event counts
are exact through the last committed sweep. The hottest/cold diagnostic views
prefer production, falling back to prerun or warmup while a run is ongoing.

Interpret the findings together:
- No hot local crossings plus disagreeing hot-ladder occupancies suggests
  inadequate exploration at the top of the ladder. No hot crossings alone
  does not establish trapping: one region may dominate that tempered target.
- Hot crossings with separated, noncrossing cold ladders suggests a transport
  problem. Inspect swap histories, intermediate occupancies and replica paths.
- Round trips that repeatedly return to the same region can coexist with
  good temperature movement and poor global mixing. Changed-region returns
  are useful evidence, but still require stable cold weights and R-hat/ESS.
Heated occupancies belong to different tempered distributions. Never pool
hot samples or interpret their weights as cold posterior probabilities.

Regression coverage
--------------------
PT_streaming tests exact local/swap attribution, brief crossings, region
pairs on round trips, interrupted checkpoints, phase isolation, disabled
traces, bounded counters, and identical fixed-seed sample paths with tracking
on/off for factorized and multivariate kernels. Proposal_pt covers the
separate loaded warmup phase. The Python suite includes streaming reports,
committed-window validation, partial trailing output, phase/run identities,
transport-only analysis and plotting, alongside the statistical tests.

MPI process allocation
----------------------
Likelihood evaluation is batched over all MPI ranks, including rank 0. With
R replica slots and P launched processes, each coordinate or joint proposal
requires ceil(R/P) batches; extra ranks beyond R have no likelihood task.
For four PT ladders and 17 temperatures, R=68: 35 processes require two batches,
68 or 69 require one. Statistics, histogram filling and application callbacks
on rank 0 may limit overall speedup.

The sampler startup summary reports the actual process/replica/batch counts,
including when loading a tuned proposal. A scheduler allocation does not launch
MPI processes itself. PBS job scripts must pass the CPU-slot count from
PBS_NODEFILE to mpiexec -n, rather than the number of unique hostnames. GoldenModes
ships a tested PBS launcher and an allocation-mismatch guard. The MPI regression
tests count likelihood evaluations on every rank, including partial batches and
surplus ranks, and check each usable rank actually receives work.

Selectable staged warmup
------------------------
Legacy stopping remains the default. The staged policy separates tuning,
discarded settling and production; it does not assess posterior convergence.
It works with ordinary MCMC and PT, with factorized or multivariate proposals.

Before initialization:
  model.SetNIterationsPreRunMax(adaptation_sweeps);
  model.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, settling_sweeps);
  model.SetPreRunStatusOutput("results/run_warmup_status.csv"); // optional

For staged policy, NIterationsPreRunMax is an EXACT adaptation budget. Legacy
minimum-sweep, efficiency and R-value early-stop gates do not extend or shorten
it. Scale/covariance update algorithms and their check interval are unchanged
in this first patch. Adaptation is followed by the requested number of fixed-
proposal settling sweeps, in addition to that budget. Settling uses the final
kernel even when its sweep count is smaller than the factorized tuning length.
Proposal scales, covariance matrices and transforms are fixed; PT exchanges
continue. Settling draws do not enter production histograms, ROOT trees, user
iteration callbacks or production statistics. Production starts with fresh
efficiency, swap and journey counters. Zero settling is supported explicitly;
a settling length sufficient for a particular target is not guaranteed.

Both lengths must be nonnegative (adaptation strictly positive), and their
sum must fit INT_MAX. Multivariate adaptation must extend beyond its factorized
phase; a zero-joint-sweep configuration is rejected before initialization.
Changing the policy after initialization is rejected. GetNIterationsPreRun()
returns adaptation plus settling for staged runs. The legacy getter behavior
is retained for legacy tuning.

SetPreRunPolicy(kPreRunLegacy) selects the old stopping rule. Existing clients
that make no policy call keep legacy behavior. Rebuild all clients after this
BAT upgrade: the engine layout/API changed. CMake exports BAT_HAS_STAGED_WARMUP
and bat-config --features reports staged-warmup.

GetPreRunStatus() and the optional atomic CSV distinguish:
- stage: not_started, adapting, settling, complete;
- stop_reason: pending, adaptation_budget_exhausted, legacy_criteria_met,
  legacy_maximum_reached, loaded_proposal;
- actual adaptation/settling sweeps and completion flags;
- acceptance estimates outside the target and zero-acceptance kernels in the
  final adaptation window and during settling (settling estimates accumulate
  over that whole phase);
- legacy_rvalue_checked/passed: legacy, non-rank-normalized diagnostic from
  adaptive samples, never a production precision claim;
- posterior_convergence_assessed: false, because BAT did not run that assessment.

Counts are parameter/slot pairs for factorized proposals, or joint-kernel/slot
pairs for multivariate proposals. These are local proposal diagnostics. A
zero count at a fixed parameter is not a problem: fixed parameters are omitted.
Acceptance outliers and zero-movement kernels are reported without causing
endless adaptation. Budget exhaustion permits collection of candidate
production samples with warnings; it does not certify that those samples
are ready for inference. Examine proposal and transport problems, then check
cold production R-hat, ESS and region-weight MCSE in the Python analyzer.
An output filename requires an existing parent directory. Output filenames
are not copied with an engine; policy/settings/status are copied. CSV progress
is refreshed at adaptation checks and periodically during settling. Files are
diagnostic snapshots, not complete restart checkpoints.

PT streaming keeps all three phases: prerun (adaptation), warmup (fixed settling)
and production. The analyzer prefers the latest available phase in that order,
so an active settling phase takes precedence over completed adaptation. Its
summary also includes warmup_status when that optional CSV is present. Older
runs without that file remain supported. Model-specific cuts stay in model code.

LoadProposalFunction(file, warmup) runs the requested number of fixed sweeps.
Status records loaded_proposal, zero adaptation sweeps and the discarded warmup.
ResumeProposalFunction(file) runs the configured adaptive pre-run from the
saved kernel and positions. Status records proposal_loaded in both cases, and
reports the sweeps, scale updates and stopping reason of the current run.
Automatic proposal output captures the resulting kernel and positions at the
end of pre-run.

Each pre-run R check reports the number of samples per cold chain. On
reload, a version 4 proposal supplies the previous pre-run estimate for
comparison. SetResumeRValueHistory(true) with ResumeProposalFunction also
reports R computed from the saved and new per-chain moments. The fresh
estimate determines legacy convergence. PROPOSAL_REUSE.txt describes how
to continue the diagnostic across runs of the same target.

Regression tests Warmup_factorized, Warmup_multivariate and Warmup_pt exercise
real MPI evaluations, exact budgets despite unmet R/efficiency/minimum gates,
frozen kernels through settling and production, short/zero settling, cold-only
ROOT/histograms with lag, proposal-cache round trips, reported stuck proposals,
configuration validation and legacy early stopping. The Python suite verifies
that settling phase selection and status metadata are preserved.

Optional smooth scale adaptation (independent second patch)
-----------------------------------------------------------
Scale adaptation and prerun stopping are separate controls. The default scale
method remains legacy, including when the staged policy is selected. To opt in:
  model.SetScaleAdaptation(BCEngineMCMC::kScaleSmooth);
The C++ setter also accepts target, gain and decay (defaults 0.25, 2.0, 0.6).
All must be finite; target is in (0,1), gain positive, decay in (0.5,1]. Configure
before initialization. kScaleLegacy explicitly selects the old scale updates.

For each measured acceptance window, smooth tuning uses:
  eta_k = gain / k^decay
  delta = clamp(eta_k * (acceptance - target), -0.5, 0.5)
  log(proposal standard deviation) += delta
The schedule starts at k=1 and has independent counters for factorized and
joint-proposal windows. Coordinate scales already represent standard deviation.
BAT's joint multiplier multiplies covariance, so its log increment is 2*delta.
Updates honor native scale bounds and retain positive finite scales, with a
machine-normal positive floor when the configured lower limit is zero. Fixed
coordinate parameters are skipped. A fixed first coordinate still needs a
positive active joint variance multiplier; smooth joint warmup initializes that
case with 2.38^2 / number_of_free_parameters.

Smooth tuning makes small updates even when acceptance is inside the legacy
15-35% reporting band. That band remains a diagnostic; the tuning target is a
separate configurable objective. The default 0.25 is an experimental starting
point consistent with the midpoint of the existing band, not a universal
optimal acceptance rate. The covariance-shape update is unchanged. The finite
adaptation budget and fixed settling phase remain controlled by the prerun policy.
No scale or covariance adaptation occurs during settling or production.

Use the SAME NIterationsPreRunCheck (--nUpdateMax in mainGM) for a controlled
comparison with patch one. This flag does not silently increase the acceptance
window. In multivariate runs, smooth windows stop exactly at the end of the
factorized phase so that coordinate and joint acceptance statistics are not
mixed. The joint learning-rate counter then starts afresh. Changing the check
interval changes the number of learning-rate updates and is another experiment.

warmup_status.csv records scale_adaptation=legacy|smooth, scale_target,
scale_gain, scale_decay, scale_max_log_step, factorized_scale_updates and
joint_scale_updates. The analyzer includes these as typed metadata in summary.json.
Counters count update WINDOWS, not individual parameter/replica updates.
CMake exports BAT_HAS_SMOOTH_SCALE_ADAPTATION; bat-config --features reports
smooth-adaptation. Rebuild BAT and clients against matching headers/libraries.
LoadProposalFunction uses a fixed kernel. Its scale-method metadata describes
the current run and its new scale-update counter is zero. ResumeProposalFunction
continues tuning the cached kernel. The cache also records the smooth gain
counters for subsequent adaptive runs.

Smooth_scale checks update direction, bounded steps, diminishing gain,
standard-deviation versus variance units, fixed coordinates, invalid settings,
no tuning after freezing, and known Gaussian moments under coordinate/joint
sampling with and without PT. Warmup_smooth_* additionally exercises real MPI
worker batches, exact lifecycle budgets, discarded settling, unchanged cached
kernels and cold-only production. Existing Warmup_* tests retain the legacy
scale method, giving direct coverage of the two separate options.

Method references:
https://github-pages.ucl.ac.uk/rmcmc/reference/stochastic_approximation_scale_adapter.html
https://doi.org/10.1080/03610926.2014.936562


Optional prerun temperature optimization
---------------------------------------
Syed et al., "Non-Reversible Parallel Tempering: a Scalable Highly Parallel
MCMC Scheme", https://arxiv.org/abs/1905.02939, Sections 5.1, 5.2 and 5.4,
provides the communication-barrier schedule optimization used here. BAT already
uses deterministic even/odd adjacent exchanges. This implementation optimizes
spacing only: the number of temperatures/ladders, T=1, Tmax and swap interval
stay fixed. It uses monotone piecewise-linear barrier interpolation, rather
than the paper's example cubic interpolation, and bounded damped updates.
It does not implement automatic replica-count selection or path optimization.

Configure before initialization:
  model.SetParallelTempering({1., 2., 4., 8., 16.}, 4, 10);
  model.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 2000);
  model.SetNIterationsPreRunMax(50000);
  model.SetNIterationsPreRunCheck(1000);
  model.SetNIterationsPreRunFactorized(10000);
  model.SetPTTemperatureAdaptation(true, 1000, 4, 0.5);
  model.SetPTTemperatureAdaptationOutput("fit_pt_temperature_adaptation.csv");
  model.SetProposalFunctionOutput("fit_proposal.txt");

Disabled by default. Requires at least three temperatures, staged warmup,
positive settling and a positive proposal-check interval. It can run during
fresh training or when using ResumeProposalFunction.
The initial batch must include an exchange round. Four doubling batches of
1000, 2000, 4000 and 8000 sweeps update the ladder at sweeps 1000, 3000, 7000
and 15000. The sum initial_sweeps*(2^rounds-1), and the factorized phase when
using joint proposals, must each leave at least one FULL proposal-check window
within the adaptation budget. Rounds are in [1,30]; damping is finite in (0,1].
These are minimum valid budgets, not evidence of adequate mixing.

Before any swaps in each exchange round, BAT estimates rejection probability
for EVERY neighboring pair, pooling independent ladders. This uses existing
untempered log likelihoods, with no extra likelihood evaluation or random draw.
Summed mean rejections approximate the cumulative communication barrier. The
new grid has equal increments in the estimated barrier, blended with the old
grid; every inverse-temperature gap changes by at most exp(+/-0.5). A tiny
positive floor regularizes zero-rejection intervals. The first and last
temperatures are preserved exactly. Endpoints at finite Tmax mean these are
estimates over the chosen temperature interval, not a guarantee that the
hottest chain explores all modes or samples the prior independently.

Proposal scales and covariance shapes continue adapting after each grid
change. Old-grid moments are cleared and the covariance learning-rate counter
restarts; current proposals are retained as starting guesses. Smooth scale
updates retain their diminishing-gain counters. After the last grid update,
proposals train for the remaining budget, then both grid and proposals stay
fixed throughout discarded settling and production. Production counts and
histograms exclude all adaptation and settling samples.

History CSV rows record update (0=initial), sweep, temperature index, old/new
temperature, expected rejection to the next OLD temperature, observation count,
summed barrier, actual damping and frozen flag. The last temperature has no
next-edge rejection. Streaming diagnostics enable this history automatically;
SetPTTemperatureAdaptationOutput also works without streaming. The atomic
warmup status adds temperature_adaptation, temperature_updates,
last_temperature_update and temperatures_frozen. Blocks are committed BEFORE
changing the grid, so each block uses its actual temperatures. The analyzer
retains those historical rows and reports adaptation metadata in summary.json;
prerun occupancies are never posterior weights. pt_temperatures.csv reflects
the current grid when streaming is enabled. Production uses only the final grid.

Optimized-grid proposals store a PT_LADDER header with the number of independent
ladders and the ordered temperatures. Reloading restores the optimized
intermediate temperatures and the proposal for each slot before reevaluating
the starting points. Configure the same number of temperatures, independent
ladders and endpoints. The configured intermediate temperatures may differ.
Proposals saved on an unoptimized grid require an exact ladder match. BAT
reads both older cache formats (v1 for a fixed grid and v2 for an optimized
grid). Version 3 also records the smooth scale adaptation update counts so
the gain schedule can continue on reload. Version 4 additionally stores
cold-chain pre-run R-value history when available.

LoadProposalFunction uses the saved proposals and ladder for fixed warmup and
production. Leave temperature adaptation disabled for this mode.
ResumeProposalFunction trains every slot's saved proposal on the restored grid.
To also tune the ladder, enable SetPTTemperatureAdaptation and use staged
warmup. The configured batches start at sweep zero on the restored grid.
Rejection estimates and swap statistics use samples from the current run.
After the last update, both settling and production use the final ladder.

Validate improvements at equal computational cost using cold-chain R-hat,
ESS/hour (including region indicators), region-weight MCSE and agreement across
independent ladders. Round-trip rates and local/region transport are supporting
diagnostics; improved swaps alone do not demonstrate improved posterior mixing.
Regression tests PT_temperature_factorized and PT_temperature_joint cover an
analytic non-flat-prior Gaussian target, bounded inversion, exact batch budgets,
frozen production kernels, committed diagnostic boundaries, v2 cache restoration
and invalid configurations. Existing v1, ordinary-MCMC and staged tests remain.

Optional prerun reseeding of stuck replicas
-------------------------------------------
In high-dimensional fits started from one point, hot replicas can relax into a
poor local basin while colder ones find the posterior bulk. Their local moves
keep being accepted, but exchanges across the gap never are, so the ladder is
cut and no round trip happens. Lowering Tmax does not help when the trap exists
at every temperature above some threshold. Reseeding repairs the ladder during
the discarded adaptive prerun:

  model.SetPTPreRunReseeding(true, 10., 20);  // threshold c, min swap attempts
  model.SetPreRunReseedingOutput("fit_pt_reseeds.csv");  // optional, both modes

At the end of every adaptive prerun check window (this includes every
temperature-adaptation checkpoint) each ladder is walked up from its cold
slot. Slot k (temperature T_k) copies slot k-1 when at least min_swap_attempts
exchanges between them were attempted since the pair was last examined, none
was accepted, and logL(k-1) - logL(k) > c * T_k * sqrt(d), with d the number of
free parameters. At equilibrium adjacent slots differ by about
(T_k - T_{k-1}) * d / 2 in mean logL with spread ~T_k*sqrt(d/2), so c=10 is
far from healthy ladders for d up to a few hundred; the zero-acceptance gate
alone already identifies a cut link. After a reseed, the slots above it in the
same ladder are judged by the likelihood criterion only, since their swap
counts refer to a vanished state; one check thus repairs a whole trapped tail.

The copy takes the parameters, observables and cached log likelihood/prior of
slot k-1, and its joint proposal covariance scaled by T_k/T_{k-1} (Cholesky
factor by the square root). Slot k keeps its own scale factors, RNG and
efficiency counters; its sample moments are cleared so the next covariance
update does not mix in the abandoned basin. The replica label of slot k stays,
but its journey restarts (it must revisit cold before a trip counts). Cold
slots are never changed. No likelihood evaluation or random draw is used.

Reseeding never happens on the final adaptive check (budget exhausted, or
legacy stopping already satisfied), so another discarded adaptive window
always follows a reseed. Nor does it happen in fixed-kernel settling or in
production (ReseedStuckReplicas refuses with logic_error).
All prerun samples are discarded and the production kernel is a fixed
Metropolis + exchange kernel that preserves the tempered targets from any
start, so reseeding affects only the production starting point and proposal,
like any other adaptation, and not detailed balance.

Disabled by default, so existing runs are unchanged. The warmup status adds
replica_reseeding, replica_reseeds and last_replica_reseed. Each event is
logged and written to the history CSV (default <prefix>pt_reseeds.csv with
streaming diagnostics): kind (ladder or chain), sweep, ladder, slot, T, source
slot/T, replica, logL before/after, gap, limit, swap attempts/accepts,
consecutive stuck checks (chain kind) and a cascade flag.
Prerun state traces show the jump; the analyzer reports the count in
summary.json. If a hot slot is reseeded at every check, the trap is
entropically favoured at that temperature: inspect the tempered targets
rather than raising c.

Regression tests PT_reseed_unit, PT_reseed_fixed and PT_reseed_adaptive use a
two-basin target behind a likelihood wall: without reseeding the hot slots stay
in the bad basin through production; with it they are reseeded only during
prerun, the production ladder exchanges across the former gap, and trace IDs
are continuous across phase boundaries.

Optional prerun reseeding of whole chains (ordinary MCMC and PT cold slots)
---------------------------------------------------------------------------
Ordinary multi-chain runs can leave a whole chain in a poor basin, and in PT a
whole ladder, cold slot included, can be trapped; the ladder pass above never
changes cold slots. Chain reseeding compares chains with each other (without PT:
all chains; with PT: the cold slots of the independent ladders):

  model.SetPreRunPolicy(BCEngineMCMC::kPreRunStaged, 2000);  // required
  model.SetPreRunChainReseeding(true, 2., 3, 1);  // threshold, patience, cap

Every NIterationsPreRunCheck sweeps of the adaptive prerun, chain c is flagged when
  median over the other chains of logL - logL(c) > threshold * d.
There is no exchange to show that a link is cut, so the gate is stricter than
the ladder one and scales with d rather than sqrt(d): a lower mode can carry
comparable posterior mass only if it is wider, and a gap of threshold*d needs
every width to be larger by exp(threshold) (7.4x for the default 2). A chain is
reseeded after `patience` consecutive flagged checks in which its logL did not
rise by more than sqrt(d) per check (a slowly relaxing chain is not trapped),
at most `cap` times; a chain stuck again after its cap produces a warning, as
it may sit in a genuine mode. Sources rotate among unflagged chains. Nothing is
reseeded while more than half of the chains are flagged: a basin holding most
chains is not called a trap, and a warning asks to inspect the run (with two
chains the lower one may still copy the other).

The copy is the same as for ladders (state and covariance; scale factors stay).
After a chain reseed the moments of all cold chains and the saved R-value
history restart, so later R-values compare equal sample counts. In PT the new cold occupant starts a journey and its link to
T_1 restarts its swap counts, so the ladder pass repairs the hot slots above it
at later checks once their exchanges with the new cold state fail.

The staged policy with positive settling is required, and MetropolisPreRun
rejects anything else: a copied chain starts correlated with its source, so
legacy R-hat early stopping would be optimistic. For the same reason, each chain
reseed is reported (chain_reseeding, chain_reseeds, last_chain_reseed in the
warmup status; kind=chain in the history; an issue line in the analyzer when PT
streaming is on): weigh between-chain diagnostics accordingly and keep settling
long enough for copies to decorrelate. Discarded-prerun arguments for detailed
balance are as above. Disabled by default.

Regression tests: PT_reseed_unit (patience, spacing, cap, relaxation, trapped
majority with odd and even groups, source rotation, moment and R-value history
restart, phase and policy guards), PT_reseed_chains (one of four ordinary
chains trapped) and PT_reseed_cold (a whole PT ladder trapped: its cold slot is
reseeded across ladders, then its hot slots by the ladder pass).


Gap crossing for disjoint flat priors
-------------------------------------
A parameter with a BCDisjointFlatPrior (a flat density on a union of disjoint
intervals, e.g. a sign-gap prior [-1.5,-0.5] U [0.5,1.5]) is proposed in its
gap-free coordinate u: the intervals laid end to end, u (the allowed width
below x) in [0, total width]; starting at 0 keeps its resolution set by the
widths, however far from 0 the intervals lie. Each interval is a
translation of a piece of that range, so the map has unit Jacobian: a flat
density in u is the prior and a symmetric step in u is a symmetric proposal
on the union. The Metropolis acceptance is unchanged, chains step straight
across a gap, and no proposal lands in one.

Before this, proposals stepped in the original coordinate. A joint proposal in
many dimensions has small steps, so chains stayed in the intervals they
started in. Parallel tempering does not help: only the likelihood is tempered,
so a gap in the prior is excluded at every temperature.

Factorized steps are scaled by the allowed width within the parameter's
limits instead of the bounding range (support outside the limits is never
accepted). Multivariate proposal covariances, starting from a diagonal of
that width^2/12, are learned from samples in the u coordinates; the
posterior statistics, histograms, trees and mode stay in the original
coordinates. A proposal cache written before this change holds covariances in
the original coordinates; reloading one gives a valid but worse-scaled
proposal for these parameters until adaptation retunes it.

CMake exports BAT_HAS_CONTIGUOUS_DISJOINT_PROPOSALS; bat-config --features
reports contiguous-disjoint-proposals; BCDisjointFlatPrior.h defines the
macro BAT_HAS_CONTIGUOUS_DISJOINT_PROPOSALS. Disjoint_factorized,
Disjoint_multivariate and Disjoint_pt start 20 sign-gap parameters with all
signs negative and check repeated crossings and exact sign probabilities;
Disjoint_limits repeats the factorized case with priors reaching far beyond
the parameter limits and checks that the step scale adapts as for the narrow
prior. The test also checks the coordinate map far from the origin.

Interval jumps (sign flips) for disjoint flat priors
----------------------------------------------------
The gap-free coordinate lets a local move cross a gap only through the joint
of two intervals, |c| at its lower bound for a sign-gap prior. When the
likelihood is small there, chains keep their sign sectors: in a 155-parameter
fit with 76 sign-gap coefficients the cold chains of independent PT ladders
stayed in different sectors after 100k sweeps. The optional interval-jump move
proposes the corresponding point of another interval directly:

  model.SetIntervalJumps(true, /*probability=*/0.1, /*max_block=*/1,
                         BCEngineMCMC::kIntervalJumpMirror);
  model.SetIntervalJumpOutput("fit_pt_interval_jumps.csv"); // optional

Once per sweep, after the local moves and before replica exchange, every
replica (every temperature, every ladder; prerun, settling and production)
attempts a jump with the given probability, in (0, 1). Probability 1 is
rejected: for a symmetric two-sector target with local moves that never change
sector, every jump is accepted, the sector alternates deterministically and an
even lag (SetNLag) keeps a single sector. A jump draws a block size m
uniformly in 1..min(max_block, n), m distinct eligible parameters uniformly,
and for each a target interval uniformly among the other intervals of its prior
that overlap its limits; all of them move at once, and the jump is accepted
with min(1, exp[(logL'-logL)/T + log prior' - log prior]) at the replica's
temperature T. Maps from interval k = [a_k,b_k] to j = [a_j,b_j]:

  mirror (default)  x -> a_j + (w - (x - a_k))   c -> -c for [-b,-a] U [a,b]
  translate         x -> a_j + (x - a_k)

where w is the common width (BCEngineMCMC::IntervalJumpTarget).

Supported layouts: a free parameter is eligible when two or more intervals of
its prior overlap its limits, and those must have equal widths (relative
tolerance 1e-9). Within the tolerance both maps use the smallest width w in
both directions, and a point more than w above the lower end of its interval
(only possible in a slightly wider interval) is never moved, so the map stays a
bijection between [a_k, a_k + w] and [a_j, a_j + w] and its reverse returns to
the starting point to rounding. Then both maps have unit Jacobian and the map from j back to k
inverts the one from k to j, so with the uniform choices the proposal is
symmetric and Metropolis acceptance gives detailed balance (for two intervals
the mirror map is an involution). Intervals outside the limits are never
targets, whatever their width; a target that leaves the limits inside an
overlapping interval is rejected without evaluation. Unequal widths would need
a Jacobian factor: SetIntervalJumps(true, ...) throws std::invalid_argument
naming the parameter, as it does when no parameter is eligible. The check runs
when the move is configured (if the parameters exist) and again at MCMC
initialization. Disabled by default: no random numbers, evaluations or files,
so runs without it are unchanged.

The mirror map keeps |c|, so it is the natural sign flip when the likelihood
depends on |c| at leading order; translate keeps the position within the
interval. Jumps of single parameters are accepted only when the other
coordinates are compatible with the new sign; when signs are correlated, allow
blocks (max_block > 1). Jump statistics are kept apart from the local-move
efficiencies that drive scale adaptation. MCMCCurrentPointInterface() is called
for every attempted jump, accepted or not, as for local proposals.
SetPrecision(other) copies the four settings and finds the eligible parameters
again from the destination's own priors, limits and fixed parameters.

Statistics: <prefix>pt_interval_jumps.csv by default with PT diagnostics (or
the file given to SetIntervalJumpOutput), rewritten at every PT diagnostics
checkpoint (every 1000 sweeps otherwise) and at the end of each phase:

  phase,sweeps,parameter_index,parameter,temperature_index,temperature,
  attempts,accepted,acceptance_rate,invalid_proposals,nonfinite_evaluations,
  block_attempts,block_accepted

one row per phase, temperature slot (summed over ladders; temperature is the
slot's current value) and eligible parameter. A parameter counts an attempt for
every jump that includes it; block_* count jumps of more than one parameter.
GetIntervalJumpStatistics(phase) returns the same counters. In the PT region
diagnostics, region changes made by accepted jumps count as local changes.

CMake exports BAT_HAS_INTERVAL_JUMPS; bat-config --features reports
interval-jumps; BCEngineMCMC.h defines the macro BAT_HAS_INTERVAL_JUMPS.
IntervalJump_* tests use parameters with prior [-1.5,-0.5] U [0.5,1.5] and a
likelihood that is a Gaussian in |c| mirrored between the sectors with unequal
weights, so P(c>0) = w+/(w+ + w-) and, at stationarity, the mirror jump is
accepted at the rate 2 min(w+,w-)/(w+ + w-) (w -> w^(1/T) at temperature T).
All chains start with every sign negative. plain: without jumps no chain ever
leaves that sector; jump and pt (3 temperatures, staged warmup, CSV): every
cold chain reaches the exact sector weights and the acceptance rates match the
detailed-balance prediction at every temperature; block: two parameters whose
signs are tied so that only joint flips change them (translate map); three:
three equal-width intervals with weights 1:2:3, plus a sign-gap parameter with
a third, wider interval outside its limits; lag: one symmetric parameter
whose jumps are always accepted, thinned with lag 2 at probability 0.95, keeps
both signs in equal shares; config: validation (including probability 1), the
round trip of both maps for widths that differ within the tolerance,
SetPrecision between initialized models with different fixed parameters, and an
engine with the move switched off reproduces the chain exactly. jump and pt also
check one MCMCCurrentPointInterface() call per local proposal and per jump.

Gap filling in hot replicas (parallel tempering)
------------------------------------------------

  model.SetParallelTempering({1., 3., 10., 30.}, ladders, 1);
  model.SetPTGapFill({0., 0.05, 0.3, 1.});          // every eligible parameter
  model.SetPTGapFill({0., 0.05, 0.3, 1.}, {"c1"});  // or only these
  model.SetPTGapFillOutput("fit_pt_gap_fill.csv");  // optional

Tempering flattens only the likelihood: the gaps of a BCDisjointFlatPrior keep
zero density at every temperature. When a sign flip is costly for the
likelihood unless other parameters change with it (say, a coefficient whose
vanishing decouples them), the route between sectors runs through the gap,
which no replica can enter. Gap filling opens it in the hot replicas only. At
temperature index t the replicas sample

  pi_t(x) ~ L(x)^(1/T_t) p(fold(x)) w_t^n(x),

where n(x) counts the filled coordinates strictly inside a gap between two
intervals overlapping the limits, and fold(x) moves each of them to the nearest
edge of an adjacent interval (ties to the lower one). A filled parameter is
therefore flat across a gap with w_t times its density on the intervals. The
weights (one per temperature, in [0,1], non-decreasing, w_0 = 0, at least one
positive) are checked when configured; the filled parameters (free, prior
BCDisjointFlatPrior with at least two intervals overlapping the limits, unequal
widths allowed) when configured if they exist and again at MCMC
initialization, together with PT and the number of weights. The prior must
factorize over the filled parameters, as with BCModel's LogAPrioriProbability().

Moves. Hot replicas propose a filled parameter in the parameter itself, cold
ones (and any slot with w = 0) in the gap-free coordinate as before; proposal
covariances, scale initialization and the proposal-coordinate statistics follow
each slot's choice. A point with a filled coordinate inside a gap is sent to
the MPI workers with evaluation code BCEngineMCMC::kGapFillEvaluation (6), not 1,
and the worker must answer LogLikelihood() alone (BCModel's
LogLikelihoodForGapFill() does so on rank 0); rank 0 adds log p(fold(x)) +
n log w_t. A point inside a gap at w = 0, or whose folded prior is zero, is
rejected without evaluation (it counts as a valid proposal with a non-finite
posterior, as before). Interval jumps evaluate in the same way; a jump of a
filled parameter that lies inside a gap has no interval to start from and
counts as an invalid proposal in the jump statistics. An exchange of
x_a and x_b between indices a and b gains n(x_b)(log w_a - log w_b) +
n(x_a)(log w_b - log w_a) in the log acceptance ratio, and the cached log prior
of each state is shifted by its own term after the exchange; a state inside a
gap never enters an index with w = 0. Prerun reseeding copies colder states into
hotter slots (or between cold slots) and shifts the copied log prior the same
way. Every pi_t is a valid target and pi_0 is the posterior, so the cold chains
are exact; the weights set how states travel. A state with n coordinates inside
gaps moves from weight w_hi to w_lo with probability ~ (w_lo/w_hi)^n: with many
filled parameters at w = 1, about a third of each sits in its gap and exchanges
stall, so fill only the parameters that need it, or use small weights.

Temperature adaptation moves temperatures, not weights: w_t stays with index t.
The PT diagnostics report each state's log prior including n log w_t. Proposal
caches may hold hot positions inside gaps; when such a cache is loaded into a
run that does not fill that gap at that slot (gap filling off, another list, or
w = 0), the coordinate starts from the nearest interval edge instead (logged),
since saved positions are only initial guesses. Disabled by default (empty
weights): no evaluations, random numbers or files change. SetPrecision(other)
copies the weights and names and finds the filled parameters again in the
destination.

Statistics: <prefix>pt_gap_fill.csv by default with PT diagnostics (or the file
given to SetPTGapFillOutput), rewritten at every PT diagnostics checkpoint
(every 1000 sweeps otherwise) and at the end of each phase:

  phase,sweeps,temperature_index,temperature,weight,replica_sweeps,
  sweeps_in_gap,fraction_in_gap,mean_gap_coordinates

one row per phase and temperature index, counted after the exchanges of every
sweep and summed over ladders. GetPTGapFillStatistics(phase) returns the same
counters. The log summarizes the fraction per index at the end of each phase.

CMake exports BAT_HAS_PT_GAP_FILL; bat-config --features reports pt-gap-fill;
BCEngineMCMC.h defines the macro BAT_HAS_PT_GAP_FILL.
PTGapFill_* tests use x with prior [-1.5,-0.5] U [0.5,1.5], y flat, and
log L = -(y - clamp(4x,-2,2))^2/(2 0.05^2) + [x>0] log 3: the sectors meet
only through the gap along y = 4x. At index t, P(x>0) = a/(1+a) with a = 3^(1/T)
and P(x in the gap) = (w/2)/(1 + w/2) exactly. All chains start at x < 0.
plain: without gap filling no replica crosses, even at T = 30; fill (factorized)
and fillmv (joint proposals, staged warmup, temperature adaptation, reseeding):
the cold chains reach the other sector without entering the gap, every index
matches the exact gap occupancy (ignoring the weight factor in exchanges puts
T = 3 at 0.26 instead of 0.024), fillmv also the exact sector weights at every
index, and every production sweep checks the cached prior, likelihood and the
engine's counters; an unfilled parameter with the same prior never enters its
gap. config: validation, folding, SetPrecision, and switching the feature off
reproduces the chains exactly. cache: a saved proposal with a hot replica inside
the gap loads with and without gap filling.

Proposal transforms (log, logit)
--------------------------------

  model.SetProposalTransform("mstar", BCEngineMCMC::kProposalLogit); // t = log((x - lo)/(hi - x))
  model.SetProposalTransform("gstar", BCEngineMCMC::kProposalLog);   // t = log x; lower limit >= 0

Local Metropolis moves of a transformed parameter step in t(x) instead of x. The
multivariate proposal draws t' = t + L z and learns its covariance in t; the
factorized one draws t' = t + s r w, with w the width of t over the central 98%
of the limits. A step symmetric in t is not symmetric in x, so the acceptance is
min(1, [pi(x')/pi(x)] J(x')/J(x)) with J = dx/dt (x for log, (x - lo)(hi - x)/(hi
- lo) for logit); with parallel tempering only the likelihood is tempered, never
J. The posterior, every sample and every output stay in x: only the moves change.
logit sends both limits to infinity, so no step of that parameter leaves its
range and a posterior pressed against a limit is sampled with ordinary steps; log
turns a product of positive parameters into a sum.

Parameters with a BCDisjointFlatPrior keep their gap-free coordinate and cannot
be transformed. Interval jumps, gap filling and replica exchanges move other
parameters or whole states and are unaffected. A random initial point on a bound
of a transformed coordinate is drawn again; a user-defined one is refused. A
proposal cache written with transforms has version 5: a TRANSFORMS record (index
and kind of each transformed parameter) follows ADAPTATION, and the R-value
history is optional. It is loaded only by a run with the same transforms; caches
of versions 1-4 load as before into a run without any.

Every saved starting point must have finite proposal coordinates. A cache
with a zero log parameter or a logit endpoint is rejected before the chains
are initialized, so another cache can be tried on the same engine. When
continuing a ROOT tree, this requirement applies to every imported row.
Earlier points contribute to the proposal covariance even if the last point
is interior. The error identifies the entry, chain and parameter.

ProposalTransform_* tests use a parameter piled against its upper limit (logit),
a log-normal one (log) and a Gaussian control. multivariate, factorized, pt:
the moments of the cold (and, with PT, hot) chains against their exact values,
which fail if the Jacobian is dropped or tempered. The config case checks
settings, errors, SetPrecision, narrow ranges, ROOT tree continuation and
the version-5 cache round trip, including retry after an invalid position.
CMake exports BAT_HAS_PROPOSAL_TRANSFORMS; bat-config --features reports
proposal-transforms; BCEngineMCMC.h defines the macro BAT_HAS_PROPOSAL_TRANSFORMS.

Mode jumps between the modes of a library
-----------------------------------------

  model.SetModeJumps("modes.txt", /*probability=*/0.1);   // library file
  model.SetModeJumps(names, modes, radius, 0.1);          // or in memory
  model.SetModeJumpOutput("fit_pt_mode_jumps.csv", "fit_pt_mode_occupancy.csv"); // optional

Tempering, interval jumps and gap filling connect modes only through some
temperature. When modes differ jointly in many parameters (a block of
coefficient signs together with continuous parameters that set their scale),
no rung of a practical ladder may connect them, and every cold chain keeps the
mode it started in: four PT ladders of a 155-parameter fit kept four different
sign sectors of 11 coefficients, and different values of three continuous
parameters, through 80k sweeps with gap filling. The mode-jump move proposes the
corresponding point of another known mode directly ("darting").

The library names d free parameters S, a radius r and K >= 2 modes, each with a
center m_k and a lower-triangular Cholesky factor L_k over S. The dart of mode k
is |z_k(x)| < r, with z_k(x) = L_k^-1 (y(x_S) - m_k), where y is the library
coordinate: the parameter itself, or, for a parameter whose library entry lists
the intervals of its BCDisjointFlatPrior, its gap-free coordinate (the allowed
width below x, as BCDisjointFlatPrior::ToContiguous). That map is a translation
on each interval, so it has unit Jacobian; mapped points never land in a gap, and
a mode in which a coefficient takes both signs is one Gaussian in the gap-free
coordinate, not two pieces around a gap. A state inside a gap (a hot replica
with gap filling) lies in no dart. Once per sweep, after the
local moves and interval jumps and before replica exchange, every replica
attempts a jump with the given probability, in (0, 1). From a state in the dart
of mode i alone, it draws j != i uniformly and proposes

  y(x'_S) = m_j + L_j z_i(x),   every other parameter unchanged,

accepted with min(1, exp[(logL'-logL)/T + log prior' - log prior] |L_j|/|L_i|),
|L| the product of the diagonal. States in no dart or in several do not move;
a proposal outside the limits or the gap-free range, with zero prior (inside a
gap at gap-filling weight 0) or inside another dart besides j's is rejected
without evaluation;
hot replicas inside a filled gap are evaluated with the likelihood alone.

Which states a mode owns (SetModeJumpRegions): with kModeJumpExclusive
(default) the states in its dart alone, as above; with kModeJumpNearest the
states in its dart whose |z_k| is smaller than their |z| for every other dart
containing them. In d dimensions nearly every point of a mode lies at |z| close
to sqrt(d), so a dart that holds a mode (r^2 near the chi-square quantile)
overlaps the darts of modes only a few widths away; in the 155-parameter CH fit
the exclusive rule left up to 99% of a mode's samples in several darts, the
nearest rule assigned 74-100% of them to their own mode. A proposal must then
land in the region of j, and the log reports which rule is used.

Detailed balance holds for every library: the map keeps z, so it maps dart i
onto dart j and the map from j back to i inverts it; keeping only proposals
that lie in dart j alone makes it a bijection between the parts of the two darts
that lie in no other dart; the target mode is drawn uniformly both ways; and the
Jacobian |L_j|/|L_i| enters the ratio. The nearest rule is another partition
of the darts into disjoint regions, and the same argument applies. The library
sets only the efficiency.
For a Gaussian mode with the exact center and factor, a jump from i to j is
accepted with min(1, (w_j/w_i)^(1/T) (|L_j|/|L_i|)^(1-1/T)) for mode weights w,
whatever z is. Shapes that differ from the posterior lower the acceptance; a
mode missing from the library is reached only by the other moves.

The library file is plain text (BCEngineMCMC::ReadModeJumpLibrary):

  BAT_MODE_JUMPS 1      (or 2)
  PARAMETERS d          then d lines, each a parameter name in double quotes;
                        in version 2 followed by n >= 0 and the n intervals
                        a1 b1 ... an bn of a parameter described in its
                        gap-free coordinate (n = 0: the parameter itself)
  RADIUS r
  MODES K               then K blocks of
  MODE "label"          one line with the d center values, and d lines with
                        row i of L (0-based): its first i + 1 entries
  END

build_mode_library.py writes it from earlier production samples: modes are the
groups of samples with the same sign pattern of --sectors parameters (and/or the
same chain, --by-chain) with at least --min-samples samples; each gets the
sample mean and the Cholesky factor of the sample covariance of --parameters;
the radius holds --coverage of every mode's own samples. Chains that mixed
poorly within a mode underestimate its widths: --shrink blends each covariance
with the pooled within-mode one, --inflate widens every factor. The report gives
each mode's samples, chains and log |L|, the samples in no dart or several, and
the share of mapped points that stay within the limits (and outside a sign gap,
--forbid LO,HI, of the --forbid-parameters: by default the --sectors).

Sample covariances need many independent samples per mode. In a fit with many
parameters and poor mixing within each mode they are rank-deficient and miss
most widths: with about ten independent samples per mode, a 155-parameter CH
fit gave darts that held 2% of held-out samples of their own mode, and no jump
was accepted at T = 1. build_hessian_library.py builds each mode from the
curvature of the log posterior at one point of the mode instead, in two steps.
"points" writes one interior point per mode (the sign-pattern groups of
--sectors, as above) as a CSV file for HEPfit's HessianPoints option
(ComputeHessianOnly true), which computes the gradient and Hessian at each
point and writes them to HessianPointsResults<JobTag>.txt. "library" combines
each Hessian H with the flat priors, which it does not see: a flat prior of
width w becomes a Gaussian of variance w^2/12 around its center c (precisions
D), giving the precision P = H+ + D and the center P^-1 (H+ x + g+ + D c), with
H+ the positive part of H and g+ the gradient along it (a Newton step only where
the expansion curves). Parameters with disjoint flat intervals are described in
their gap-free coordinate (library version 2), with the whole gap-free range as
their support in a mode whose samples take values in several intervals
(--span-fraction), and the interval of the point otherwise. The radius is the
chi-square quantile --coverage for d degrees of freedom. The report compares
each mode with its own samples (mean squared whitened norm per dimension, near 1
for a matching shape; share in its own dart) and maps samples to the other
modes (share inside the prior supports, and alone in the target dart).

The parameters must exist and be free (checked when configured, if they exist,
and again at MCMC initialization). Disabled by default (DisableModeJumps()): no
random numbers, evaluations or files change. Jump statistics are kept apart from
the local-move efficiencies; MCMCCurrentPointInterface() is called for every
jump with a proposal, accepted or not; accepted jumps count as local changes in
the PT region diagnostics. SetPrecision(other) copies the library and the
probability and finds the parameters in the destination; once sampling has
started it refuses a different library (the counters are sized by it).

Statistics: <prefix>pt_mode_jumps.csv and <prefix>pt_mode_occupancy.csv by
default with PT diagnostics (or the files given to SetModeJumpOutput; an empty
name skips a file), rewritten at every PT diagnostics checkpoint (every 1000
sweeps otherwise) and at the end of each phase:

  phase,sweeps,temperature_index,temperature,from_mode,from_label,to_mode,
  to_label,attempts,accepted,acceptance_rate,invalid_proposals,
  nonfinite_evaluations,log_jacobian,mean_log_ratio,max_log_ratio

one row per phase, temperature slot (summed over ladders) and ordered pair of
modes, and

  phase,sweeps,temperature_index,temperature,mode,label,replica_sweeps,
  fraction,attempts,accepted

one row per phase, slot and mode, then mode -1 ("none": in no dart) and -2
("several"). Every replica is classified at every sweep, before the jump step;
attempts are the sweeps that tried a jump from there (from "none" or "several"
they do not move). log_jacobian is log|L_to| - log|L_from|; mean_log_ratio and
max_log_ratio summarize the log Metropolis ratio (tempered target ratio plus
log_jacobian) over the proposals evaluated with a finite result (nan without
one). Both tell how far rejected jumps are from acceptance: a mean far below 0
with a maximum near 0 points to the library's shapes, a maximum far below 0 to
parameters outside the library that differ between the modes, or to wrong
centers. GetModeJumpStatistics(phase) and GetModeOccupancy(phase)
return the same counters. The log reports the acceptance and the T = 1
occupancy at the end of each phase.

CMake exports BAT_HAS_MODE_JUMPS; bat-config --features reports mode-jumps;
BCEngineMCMC.h defines the macro BAT_HAS_MODE_JUMPS. ModeJump_* tests use a
mixture of three Gaussians in three parameters with weights 0.6, 0.3, 0.1 and
different covariances, at least ten widths apart, so that factorized local
moves never leave a mode; at temperature T the mode masses are proportional to
w_k^(1/T) |L_k|^(1-1/T). All chains start in mode 0. plain: no chain leaves it;
jump (exact library) and pt (temperatures 1, 2, 4, staged warmup, CSVs): every
cold chain reaches the exact masses, and every ordered pair at every temperature
is accepted at the rate predicted above; rough: shifted, widened and rotated
modes, a mode without mass, a dart overlapping a mode's tail and a dart beyond
the limits still give the exact masses; config: validation, library files
(round trip, quoting, malformed input), classification, a parameter fixed
after configuration, SetPrecision, and switching the move off reproduces the
chain exactly. jump, rough and pt also check one MCMCCurrentPointInterface()
call per local proposal and per jump with a proposal.
