#ifndef __BCENGINEMCMC__H
#define __BCENGINEMCMC__H

/**
 * @class BCEngineMCMC
 * @brief An engine class for Markov Chain Monte Carlo
 * @author Daniel Kollar
 * @author Kevin Kr&ouml;ninger
 * @version 1.0
 * @date 08.2008
 * @details This class represents an engine class for Markov Chain
 * Monte Carlo (MCMC). One or more chains can be defined
 * simultaneously.
 */

/*
 * Copyright (C) 2007-2013, the BAT core developer team
 * All rights reserved.
 *
 * For the licensing terms see doc/COPYING.
 * For documentation see http://mpp.mpg.de/bat
 */

// ---------------------------------------------------------

#include "BCH1D.h"
#include "BCH2D.h"
#include "BCLog.h"
#include "BCObservable.h"
#include "BCParameter.h"
#include "BCParameterSet.h"

#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TRandom3.h>
#include <TVectorD.h>

#include <algorithm>
#include <functional>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

// ROOT classes
class TF1;
class TFile;
class TH1;
class TH2;
class TTree;

class BCVariable;
class BCDisjointFlatPrior;

/** Defined when BCEngineMCMC offers interval-jump moves for disjoint flat priors
 * (SetIntervalJumps). */
#define BAT_HAS_INTERVAL_JUMPS 1

/** Defined when BCEngineMCMC can fill the gaps of disjoint flat priors in hot
 * parallel-tempering replicas (SetPTGapFill). */
#define BAT_HAS_PT_GAP_FILL 1

/** Defined when BCEngineMCMC offers local proposals in log or logit coordinates
 * (SetProposalTransform). */
#define BAT_HAS_PROPOSAL_TRANSFORMS 1

/** Defined when BCEngineMCMC offers mode-jump moves between the modes of a library
 * (SetModeJumps). */
#define BAT_HAS_MODE_JUMPS 1

// ---------------------------------------------------------

class BCEngineMCMC
{

public:

    /** \name Enumerators  */
    /** @{ */

    /** An enumerator for the status of a test.
     * See BCEngineMCMC::SetPrecision for full details*/
    enum Precision {
        kLow,
        kQuick,
        kMedium,
        kHigh,
        kVeryHigh
    };

    /** An enumerator for the phase of the Markov chain.
     * Negative values are in pre-run, 0 is unset, positive is main run. */
    enum Phase {
        kPreRun     = -1, ///< In pre-run
        kUnsetPhase =  0, ///< Unset
        kMainRun    = +1  ///< In main run
    };

    /** An enumerator for markov-chain position initialization. */
    enum InitialPositionScheme {
        kInitCenter           =  0, ///< select centers of parameter ranges
        kInitRandomUniform    =  1, ///< randomly distribute uniformly over parameter ranges
        kInitUserDefined      =  2, ///< initialize to user-provided points
        kInitRandomPrior      =  3  ///< randomly distribute according to factorized priors
    };

    /** @} */
    /** \name Structs */
    /** @{ */

private:
    // grant friendship to BCModel to access the ThreadLocalStorage
    friend class BCModel;

    /**
     * Keeps variables that need to be both members and thread local.
     */
    struct ThreadLocalStorage {
        /**
         * Store local proposal point  */
        std::vector<double> parameters;

        /**
         * Store log_prior of local proposal point */
        double log_prior;

        /**
         * Store log_likelihood of local proposal point */
        double log_likelihood;

        /**
         * Store log_probability of local proposal point */
        double log_probability;

        /**
         * Random number generator */
        TRandom3* rng;

        /**
         * Temp vector for matrix multiplication in multivariate proposal */
        TVectorD yLocal;

        /**
         * Constructor
         * @param dim Dimension of a temporary parameter vector
         */
        ThreadLocalStorage(unsigned dim);

        /**
         * Copy constructor. */
        ThreadLocalStorage(const ThreadLocalStorage& other);

        /**
         * Assignment operator */
        ThreadLocalStorage& operator = (ThreadLocalStorage other);

        /** swap, can't be a friend this time because this struct is private */
        void swap(BCEngineMCMC::ThreadLocalStorage& A, BCEngineMCMC::ThreadLocalStorage& B);

        /**
         * Destructor */
        virtual ~ThreadLocalStorage();

        /**
         * Scale a Gaussian random variate such that it becomes a student's t variate;
         * i.e. return `sqrt(dof / chi2)`, where `chi2` is a variate from a chi2 distribution
         * with `dof` degrees of freedom.
         *
         * If `dof <= 0`, simply return 1 to keep the Gaussian distribution.
         */
        double scale(double dof);
    };

public:

    /** A struct for holding a state in a Markov chain. */
    struct ChainState {
        unsigned iteration;     ///< iteration number
        std::vector<double> parameters; ///< parameter point
        std::vector<double> observables; ///< observables at parameter point
        double log_probability; ///< log(probability)
        double log_likelihood;  ///< log(likelihood)
        double log_prior;       ///< log(prior)

        /** Constructor */
        ChainState(int n_obs = 0) : iteration(0),
            observables(std::vector<double>(n_obs, 0.)),
            log_probability(-std::numeric_limits<double>::infinity()),
            log_likelihood(-std::numeric_limits<double>::infinity()),
            log_prior(-std::numeric_limits<double>::infinity())
        {}

        /** assignment */
        ChainState& operator=(const ThreadLocalStorage& tls)
        {
            parameters = tls.parameters;
            log_prior = tls.log_prior;
            log_likelihood = tls.log_likelihood;
            log_probability = tls.log_probability;
            return *this;
        }
    };

    /** A struct for holding statistical information about samples. */
    struct Statistics {

        /** Constructor.
         * @param n_par number of parameters to calculate statistics for.
         * @param n_obs number of observables to calculate statistics for (sans efficiencies). */
        Statistics(unsigned n_par = 0, unsigned n_obs = 0);

        unsigned n_samples;                           ///< number of samples used to calculate statistics
        std::vector<double> mean;                     ///< means of all variables
        std::vector<double> variance;                 ///< variances of all variables
        std::vector<double> stderrpar;                ///< sqrt(variance) of all parameters
        std::vector<double> stderrobs;                ///< sqrt(variance) of all observables
        std::vector<std::vector<double> > covariance; ///< covariances of all pairs of variables
        std::vector<double> minimum;                  ///< minimum value of variables
        std::vector<double> maximum;                  ///< maximum value of variables
        double probability_mean;                      ///< mean of probability
        double probability_variance;                  ///< variance of probability
        std::vector<double> modepar;                  ///< mode of parameters
        std::vector<double> modeobs;                  ///< mode of observables
        double probability_at_mode;                   ///< mode of probability
        unsigned n_samples_efficiency;                ///< number of samples used to calculate efficiencies
        std::vector<double> efficiency;               ///< efficiencies for each parameter (NB: not stored for observables)

        /** clear all members.
         * @param clear_mode Flag for clearing information about mode
         * @param clear_efficiency Flag for clearing information about efficiencies */
        void Clear(bool clear_mode = true, bool clear_efficiency = true);

        /** init all members
         * @param n_par number of parameters
         * @param n_obs number of observables. */
        void Init(unsigned n_par, unsigned n_obs);

        /** reset all members
         * @param reset_mode flag for resetting information about mode.
         * @param reset_efficiency flag for resetting information about efficiencies. */
        void Reset(bool reset_mode = true, bool reset_efficiency = true);

        /** reset efficiencies */
        void ResetEfficiencies();

        /** addition assignment operator. */
        Statistics& operator += (const Statistics& rhs);

        /**
         * update statistics given a new chain state */
        void Update(const ChainState& cs);
    };

    /** @} */
    /** \name Constructors and destructor */
    /** @{ */

    /**
     * Default constructor. */
    BCEngineMCMC(const std::string& name = "model");

    /**
     * Copy constructor. */
    BCEngineMCMC(const BCEngineMCMC& enginemcmc);

    /**
     * Read in MCMC constructor.
     * @param filename Path of file holding model.
     * @param name Name of model (file should contain TTree's [name]_mcmc and [name]_parameters.\n
     * if empty string is given, properly matching TTrees are searched for in the file.
     * @param loadObservables Flag for whether to load observables for file (true; default) or to let user respecify observables.*/
    BCEngineMCMC(const std::string& filename, const std::string& name, bool loadObservables = true);

    /**
     * Copy-assignment operator */
    BCEngineMCMC& operator=(const BCEngineMCMC&);

    /**
     * Destructor. */
    virtual ~BCEngineMCMC();

    /** \name Getters */
    /** @{ */

    /**
     * @return The name of the engine. */
    const std::string& GetName() const
    { return fName; }

    /**
     * @return The name of the engine with spaces removed. */
    const std::string& GetSafeName() const
    { return fSafeName; }

    /**
     * @return number of Markov chains */
    unsigned GetNChains() const
    { return fMCMCNChains; }

    /** Configure independent ladders, ordered from cold to hot.
     * Each slot samples prior * likelihood^(1/T). Call before running MCMC.
     * GetNChains() includes hot slots; output contains only the cold slots.
     * A single temperature {1} disables exchanges. */
    void SetParallelTempering(const std::vector<double>& temperatures,
                              unsigned ladders = 2, unsigned swap_interval = 10);

    bool GetParallelTempering() const { return fPT.temperatures.size() > 1; }
    unsigned GetNColdChains() const
    { return fPT.temperatures.empty() ? fMCMCNChains : fMCMCNChains / fPT.temperatures.size(); }
    bool IsColdChain(unsigned chain) const { return chain < GetNColdChains(); }
    double GetChainTemperature(unsigned chain) const;
    const std::vector<double>& GetTemperatures() const { return fPT.temperatures; }
    /** Optional Syed et al. communication-barrier schedule tuning. Configure before
     * initialization; requires PT with >=3 temperatures and staged warmup.
     * Batches last initial_sweeps, 2*initial_sweeps, ...; all updates must leave
     * at least one proposal-check window on the final grid before fixed settling.
     * Endpoints, replica count and swap interval remain fixed. Damping is in (0,1];
     * each inverse-temperature gap changes by at most exp(+/-0.5) per update.
     * Disabled by default. With ResumeProposalFunction the batches start on
     * the saved ladder. LoadProposalFunction uses a fixed ladder. */
    void SetPTTemperatureAdaptation(bool enabled = true, unsigned initial_sweeps = 1000,
                                    unsigned rounds = 4, double damping = 0.5);
    bool GetPTTemperatureAdaptation() const { return fPTTuning.enabled; }
    /** Optional history CSV (also written automatically when PT streaming is enabled).
     * Not copied with an engine. */
    void SetPTTemperatureAdaptationOutput(const std::string& filename);
    /** Optional prerun-only reseeding of replicas stuck far below their colder neighbour.
     * At the end of every adaptive prerun check window (this includes every
     * temperature-adaptation checkpoint) each ladder is walked up from its cold slot.
     * Slot k (temperature T_k) is reseeded from slot k-1 when
     *  - at least min_swap_attempts exchanges were attempted between k-1 and k since
     *    that pair was last examined and none was accepted, and
     *  - logL(k-1) - logL(k) > threshold * T_k * sqrt(d), d = number of free parameters.
     * Once a slot of a ladder has been reseeded, the slots above it in the same
     * check are examined with the likelihood criterion only, because their swap
     * statistics were measured against a state that no longer exists.
     * Reseeding copies the parameters, observables and cached log-likelihood/prior of
     * slot k-1 into slot k, and its joint proposal covariance scaled by T_k/T_{k-1}
     * (the Cholesky factor by the square root); slot k keeps its own scale factors.
     * Slot k's sample moments are cleared and its replica must revisit the cold end
     * before a new round trip is counted. Cold slots are never changed.
     * Reseeding never happens in the final prerun check (the adaptation budget is
     * exhausted, or legacy stopping is satisfied), during fixed-kernel settling, or
     * in production, so at least one discarded adaptive window follows every reseed. Since all prerun samples are discarded it does
     * not affect the detailed balance of the production chain: it only changes the
     * production starting point and proposal, exactly like any other adaptation.
     * Disabled by default; configure before MCMC initialization. */
    void SetPTPreRunReseeding(bool enabled = true, double threshold = 10.,
                              unsigned min_swap_attempts = 20);
    bool GetPTPreRunReseeding() const { return fPTReseed.enabled; }
    /** Optional prerun-only reseeding of whole chains stuck far below the others, for
     * ordinary multi-chain MCMC and for the cold slots of independent PT ladders.
     * Requires the staged prerun policy with positive settling: a copied chain
     * starts correlated with its source, so legacy R-hat stopping would be optimistic.
     * Every NIterationsPreRunCheck sweeps of the adaptive prerun, chain c is flagged when
     *   median_{c' != c} logL(c') - logL(c) > threshold * d,  d = number of free parameters.
     * Without exchanges, logL is the only evidence, and a lower mode can still carry
     * comparable posterior mass if it is wider: a gap of threshold*d requires every
     * width to be exp(threshold) times larger (7.4x at the default 2). A chain is
     * reseeded only after `patience` consecutive flagged evaluations during which its
     * logL did not rise by more than sqrt(d) per evaluation (slow relaxation is not
     * a trap), at most max_per_chain times; sources rotate among unflagged chains.
     * Nothing is reseeded while more than half of the chains are flagged: a basin
     * holding most chains is not called a trap (with two chains, the lower one may
     * still copy the other).
     * The copy takes the state and the joint proposal covariance of the source; the
     * target keeps its scale factors. After a reseed the moments of all cold chains
     * and the saved R-value history restart, so R-values keep equal sample counts. Reseeding never
     * happens after the last adaptive window, during settling or in production, so
     * the production kernel and its detailed balance are unchanged. Every chain still
     * reaching production from a copy is reported in the warmup status; treat
     * between-chain diagnostics accordingly. Disabled by default; configure before
     * MCMC initialization. */
    void SetPreRunChainReseeding(bool enabled = true, double threshold = 2.,
                                 unsigned patience = 3, unsigned max_per_chain = 1);
    bool GetPreRunChainReseeding() const { return fChainReseed.enabled; }
    /** Optional reseed event CSV for both modes; defaults to prefix + "pt_reseeds.csv"
     * with PT diagnostics. Not copied with an engine. */
    void SetPreRunReseedingOutput(const std::string& filename);
    void SetPTPreRunReseedingOutput(const std::string& filename) { SetPreRunReseedingOutput(filename); }
    /** How an interval jump maps a point of interval k = [a_k,b_k] to interval j = [a_j,b_j]. */
    enum IntervalJumpMap {
        kIntervalJumpMirror,   ///< x -> a_j + (b_k - x): reverses orientation; c -> -c for +-[a,b]
        kIntervalJumpTranslate ///< x -> a_j + (x - a_k): keeps orientation
    };
    /** Optional interval-jump ("sign-flip") Metropolis move for parameters with a
     * BCDisjointFlatPrior, in every phase (prerun, warmup/settling, production) and
     * in every replica at every temperature.
     *
     * Once per sweep, after the local moves and before replica exchange, each replica
     * independently attempts a jump with the given probability, in (0, 1). Probability 1
     * is rejected: with a symmetric two-sector target and local moves that never change
     * sector, every jump would be accepted, the sector would alternate deterministically
     * and an even lag (SetNLag) would keep only one sector. A jump picks a block
     * size m uniformly in {1, ..., min(max_block, n)} (n = eligible parameters), m
     * distinct eligible parameters uniformly, and for each a target interval uniformly
     * among the other intervals of its prior that overlap the parameter limits. Every
     * parameter of the block is moved at once by the affine map of `map`; the move is
     * accepted with the Metropolis ratio of the replica's tempered target,
     *   min(1, exp[(logL' - logL)/T + log prior' - log prior]).
     * A target outside the parameter limits is rejected without evaluation.
     *
     * Supported layouts: a free parameter is eligible when at least two intervals of
     * its prior overlap its limits, and all of those must have the same width (relative
     * tolerance 1e-9; both maps then use the smallest width w, and a point more than w
     * from the lower end of its interval is never moved, see IntervalJumpTarget()). Both
     * maps are then bijections with unit Jacobian, and the map
     * from j back to k inverts the map from k to j, so with the uniform choice of block
     * and targets the proposal is symmetric and plain Metropolis acceptance gives
     * detailed balance. For two intervals the mirror map is an involution (c -> -c
     * for +-[a,b]). Unequal widths would need a Jacobian factor and are rejected:
     * enabling the move throws std::invalid_argument if any eligible-looking parameter
     * (two or more overlapping intervals) has unequal widths, or if no parameter is
     * eligible. Parameters are checked here when they already exist, and again at MCMC
     * initialization. Fixed parameters are never moved.
     *
     * The move adds no random numbers, evaluations or output when disabled (default),
     * so existing runs are unchanged. Acceptance counts are kept per phase, temperature
     * slot (summed over ladders) and parameter, apart from the local-move efficiencies
     * used for scale adaptation; see GetIntervalJumpStatistics() and SetIntervalJumpOutput().
     * In the PT region diagnostics, region changes made by jumps count as local moves.
     * MCMCCurrentPointInterface() is called for every attempted jump, accepted or not,
     * as for local proposals. Configure before MCMC initialization. */
    void SetIntervalJumps(bool enabled = true, double probability = 0.1, unsigned max_block = 1,
                          IntervalJumpMap map = kIntervalJumpMirror);
    bool GetIntervalJumps() const { return fIntervalJumps.enabled; }
    double GetIntervalJumpProbability() const { return fIntervalJumps.probability; }
    unsigned GetIntervalJumpMaxBlock() const { return fIntervalJumps.max_block; }
    IntervalJumpMap GetIntervalJumpMap() const { return fIntervalJumps.map; }
    /** Optional statistics CSV, rewritten at every PT diagnostics checkpoint (every 1000
     * sweeps without PT diagnostics) and at the end of each phase. Defaults to the PT
     * diagnostics prefix + "pt_interval_jumps.csv"; otherwise no file is written.
     * Columns: phase, sweeps, parameter_index, parameter, temperature_index, temperature,
     * attempts, accepted, acceptance_rate, invalid_proposals, nonfinite_evaluations,
     * block_attempts, block_accepted. A parameter counts one attempt for every jump that
     * includes it; block_* count the jumps with more than one parameter; invalid
     * proposals (target outside the limits) are rejected attempts. Not copied with an engine. */
    void SetIntervalJumpOutput(const std::string& filename);
    /** Counters of one parameter at one temperature slot. */
    struct IntervalJumpCounts {
        unsigned long long attempts = 0, accepted = 0, invalid = 0, nonfinite = 0;
        unsigned long long block_attempts = 0, block_accepted = 0;
    };
    /** Image of x under an interval jump from interval `from` to interval `to`, both
     * mapped over the common `width` (the smallest width of the parameter's eligible
     * intervals): to.first + (width - (x - from.first)) for the mirror map, or
     * to.first + (x - from.first) for the translation. Returns NaN, i.e. the jump is
     * rejected, when x - from.first lies outside [0, width] or the image outside `to`.
     * The map from `to` back to `from` inverts it to rounding. */
    static double IntervalJumpTarget(double x, const std::pair<double, double>& from,
                                     const std::pair<double, double>& to, double width, IntervalJumpMap map);
    /** Free parameters eligible for jumps, as found at the last MCMC initialization
     * (or at SetPrecision()). */
    const std::vector<unsigned>& GetIntervalJumpParameters() const { return fIntervalJumps.parameters; }
    /** Counters of a phase ("prerun", "warmup", "production"), indexed by
     * temperature slot * GetNParameters() + parameter; empty if that phase did not run. */
    std::vector<IntervalJumpCounts> GetIntervalJumpStatistics(const std::string& phase) const;
    /** Write the statistics CSV described at SetIntervalJumpOutput(). */
    void WriteIntervalJumpStatistics(const std::string& filename) const;
    /** Optional gap filling for parallel tempering: hot replicas may sample inside the
     * gaps of BCDisjointFlatPrior parameters, so they cross from one interval to another
     * with ordinary local moves, while the cold replicas keep the true prior.
     *
     * `weights` has one entry per temperature, in the order of SetParallelTempering():
     * at temperature index t, the prior density of each filled parameter inside a gap
     * between two of its intervals is weights[t] times its density on the intervals.
     * weights[0] must be 0, so T = 1 samples the true prior; the weights must not
     * decrease, must lie in [0, 1], and at least one must be positive. The replicas at
     * index t then sample
     *   pi_t(x) ~ L(x)^(1/T_t) p(fold(x)) weights[t]^n(x),
     * where n(x) counts the filled coordinates inside a gap and fold(x) moves each of
     * them to the nearest edge of an adjacent interval, where the flat density is the
     * same. This assumes the prior factorizes over the filled parameters, as with one
     * BCDisjointFlatPrior per parameter and BCModel's default LogAPrioriProbability().
     * Local moves, interval jumps, replica exchanges and prerun reseeding all use the
     * replica's own pi_t; where w_t > 0, local moves propose a filled parameter in the
     * parameter itself rather than in its gap-free coordinate. An exchange between
     * indices a and b gains the prior factor
     * (w_a/w_b)^(n(x_b) - n(x_a)), so a state with a coordinate inside a gap never
     * enters an index with weight 0. Every pi_t is a valid target and pi_0 is the
     * posterior, so the cold chains stay exact; the weights only change how states
     * travel. Keep them small next to the cold end: a state with n coordinates in gaps
     * moves down from weight w_hot to w_cold with probability ~ (w_cold/w_hot)^n.
     *
     * `parameters` names the filled free parameters; each needs a BCDisjointFlatPrior
     * with at least two intervals overlapping its limits (unequal widths are allowed).
     * Empty means every such parameter. Temperature tuning (SetPTTemperatureAdaptation)
     * moves the temperatures, not the weights: weights stay with the temperature index.
     * Its rejection estimates use the full exchange ratio, gap factor included.
     *
     * A point with a filled coordinate inside a gap is evaluated with
     * LogLikelihoodForGapFill(): MPI workers receive evaluation code
     * kGapFillEvaluation (6) instead of 1 and must answer with the log-likelihood alone.
     * Proposals inside a gap at weight 0 are rejected without evaluation, as before.
     * Statistics per phase and temperature index go to SetPTGapFillOutput(). The log
     * prior written to the PT diagnostics includes the n(x) log(weight) term. A saved
     * proposal cache may hold hot positions inside gaps; loaded into a run that does
     * not fill that gap at that slot, they start from the nearest interval edge.
     * Empty weights disable the feature (default): no evaluations, random numbers or
     * files change. Configure before MCMC initialization; the parameters
     * are checked here when they exist, and again at MCMC initialization.
     * SetPrecision() copies these settings, but refuses to change them, or the number
     * of temperatures and replicas, on an engine that has started sampling. */
    void SetPTGapFill(const std::vector<double>& weights,
                      const std::vector<std::string>& parameters = std::vector<std::string>());
    bool GetPTGapFill() const { return !fGapFill.weights.empty(); }
    const std::vector<double>& GetPTGapFillWeights() const { return fGapFill.weights; }
    /** Filled free parameters, as found at the last MCMC initialization (or at
     * SetPTGapFill() or SetPrecision()). */
    const std::vector<unsigned>& GetPTGapFillParameters() const { return fGapFill.parameters; }
    /** MPI evaluation code for a point with a filled coordinate inside a gap: the
     * worker returns LogLikelihood() alone. Code 1 asks for LogEval(), 0 for nothing. */
    static constexpr double kGapFillEvaluation = 6.;
    /** Log-likelihood alone, for points whose prior is replaced by gap filling.
     * BCModel returns LogLikelihood(); the default throws std::logic_error. */
    virtual double LogLikelihoodForGapFill(const std::vector<double>& parameters);
    /** Number of filled coordinates of x strictly inside a gap between two of their
     * intervals. If `folded` is given, it receives x with each of them moved to the
     * nearest edge of an adjacent interval. */
    unsigned CountGapCoordinates(const std::vector<double>& x, std::vector<double>* folded = nullptr) const;
    /** Optional statistics CSV, rewritten at every PT diagnostics checkpoint (every 1000
     * sweeps without PT diagnostics) and at the end of each phase. Defaults to the PT
     * diagnostics prefix + "pt_gap_fill.csv"; otherwise no file is written. Columns:
     * phase, sweeps, temperature_index, temperature, weight, replica_sweeps,
     * sweeps_in_gap, fraction_in_gap, mean_gap_coordinates, counted after the exchanges
     * of every sweep and summed over ladders. Not copied with an engine. */
    void SetPTGapFillOutput(const std::string& filename);
    struct GapFillCounts {
        unsigned long long replica_sweeps = 0; ///< replicas x sweeps at this index
        unsigned long long sweeps_in_gap = 0;  ///< of which with a filled coordinate inside a gap
        unsigned long long gap_coordinates = 0;///< sum of n(x) over them
    };
    /** Counters of a phase ("prerun", "warmup", "production") per temperature index;
     * empty if that phase did not run. */
    std::vector<GapFillCounts> GetPTGapFillStatistics(const std::string& phase) const;
    /** Write the statistics CSV described at SetPTGapFillOutput(). */
    void WritePTGapFillStatistics(const std::string& filename) const;
    /** Coordinate in which the local proposals step along a parameter (SetProposalTransform). */
    enum ProposalTransform {
        kProposalLinear, ///< the parameter itself (default)
        kProposalLog,    ///< t = log x; needs a lower limit >= 0
        kProposalLogit   ///< t = log((x - lo)/(hi - x)), lo and hi the parameter's limits
    };
    /** Make the local Metropolis proposals of a free parameter step in t(x) rather than in x.
     *
     * Both kinds of proposal step in t: the multivariate proposal draws t' = t + L z, the
     * factorized one t' = t + s r w, with w the width of t over the central 98% of the
     * limits. A step that is symmetric in t is not symmetric in x, so the acceptance
     * includes the Jacobian: min(1, [pi(x')/pi(x)] J(x')/J(x)), J = dx/dt (x for log,
     * (x - lo)(hi - x)/(hi - lo) for logit); with parallel tempering only the likelihood
     * is tempered, never J. The target, every sample, statistic and output stay in x:
     * only the moves change. The adapted covariance of the multivariate proposal is
     * learnt in t, so that it follows where the parameter piles up: logit makes a bound
     * unreachable (t = +-inf), which helps a posterior pressed against it; log turns a
     * product of positive parameters into a sum. A proposal whose x leaves the limits,
     * or rounds onto a logit bound, is rejected without evaluation.
     *
     * Not for parameters with a BCDisjointFlatPrior (they step in their gap-free
     * coordinate), nor for the parameters of a mode-jump library (SetModeJumps).
     * Interval jumps, gap filling and replica exchanges do not move
     * transformed parameters, or move whole states, and are unaffected. A proposal
     * cache (SaveProposalFunction) records the transforms and is loaded only by a run
     * with the same ones. kProposalLinear removes a transform. Parameters are named, as
     * their names are when the MCMC starts; the names and the kinds are checked then (a
     * fixed parameter is ignored). Configure before MCMC initialization. SetPrecision()
     * copies the transforms, but refuses to change them on an engine that has started
     * sampling. */
    void SetProposalTransform(const std::string& parameter, ProposalTransform transform);
    /** The transform of a parameter, by name. */
    ProposalTransform GetProposalTransform(const std::string& parameter) const;
    /** All transforms that are not linear, by parameter name. */
    const std::map<std::string, ProposalTransform>& GetProposalTransforms() const { return fProposalTransformNames; }
    /** One mode of a mode-jump library (SetModeJumps): a label, the center `mean` and the
     * lower-triangular Cholesky factor L of a covariance (`cholesky`, d*d values row by
     * row), both over the library's d parameters in their order. Entries above the
     * diagonal must be 0, the diagonal positive. */
    struct ModeJump {
        std::string label;
        std::vector<double> mean;
        std::vector<double> cholesky;
    };
    /** Intervals of a library parameter with a disjoint flat prior, in increasing order.
     * The library then describes that parameter in its gap-free coordinate u, the
     * allowed width below x (as BCDisjointFlatPrior::ToContiguous()): u runs over [0, total
     * width] and each interval is a translation of a piece of it. Empty: the parameter
     * itself. */
    typedef std::vector<std::pair<double, double> > ModeJumpIntervals;
    /** Optional mode-jump ("darting") Metropolis move between known, well separated
     * modes of the posterior, in every phase (prerun, warmup/settling, production) and
     * in every replica at every temperature.
     *
     * The library names d free parameters S, a radius r > 0 and K >= 2 modes, each with a
     * center m_k and a Cholesky factor L_k over S. The dart of mode k is the ellipsoid
     * |z_k(x)| < r of the whitened coordinate z_k(x) = L_k^{-1} (y(x_S) - m_k), where y is
     * the library coordinate: the parameter itself, or, for a parameter given `intervals`
     * (which must equal those of its BCDisjointFlatPrior), its gap-free coordinate. That
     * map has unit Jacobian, so it changes no ratio, and mapped points never land in a
     * gap: a library can then span the gaps of many such parameters at once. A state
     * inside a gap (a hot replica with gap filling) lies in no dart. Once per
     * sweep, after the local moves and interval jumps and before replica exchange, each
     * replica independently attempts a jump with the given probability, in (0, 1). From
     * a state inside the dart of mode i alone, it draws another mode j uniformly and
     * proposes the point with the same whitened coordinate in mode j,
     *   y(x'_S) = m_j + L_j L_i^{-1} (y(x_S) - m_i),   every other parameter unchanged,
     * accepted with the Metropolis ratio of the replica's tempered target times the
     * Jacobian, min(1, exp[(logL' - logL)/T + log prior' - log prior] |det L_j|/|det L_i|).
     * A state in no dart, or in several, does not move. A proposal outside the
     * parameter limits, with zero prior (inside a gap at gap-filling weight 0) or inside
     * another dart besides that of j is rejected without evaluation.
     *
     * Detailed balance holds for every library. The map is a bijection between the
     * parts of darts i and j that lie in no other dart, the map from j back to i is its
     * inverse (both keep z), the target mode is drawn uniformly in both directions, and
     * the Jacobian enters the ratio. Attempting the move with a fixed probability per
     * sweep is a state-independent mixture with the identity. The library only sets the
     * efficiency: build it from earlier chains (diagnostics/build_mode_library.py), with
     * modes whose covariances match the posterior and darts that hold most samples of
     * each mode. Within the darts, the move weighs the modes against each other, so their
     * relative masses come out right even where nothing else crosses between them; a
     * mode missing from the library is reached only by the other moves.
     *
     * The parameters must exist and be free; they are checked here when the model has
     * parameters, and again at MCMC initialization. Acceptance and occupancy counts are
     * kept per phase and temperature slot (summed over ladders), apart from the
     * local-move efficiencies; see GetModeJumpStatistics(), GetModeOccupancy() and
     * SetModeJumpOutput(). Accepted jumps count as local changes in the PT region
     * diagnostics, and MCMCCurrentPointInterface() is called for every jump with a
     * proposal, accepted or not. Off by default: no random numbers, evaluations or files
     * then change. Configure before MCMC initialization. */
    void SetModeJumps(const std::vector<std::string>& parameters, const std::vector<ModeJump>& modes,
                      double radius, double probability = 0.1,
                      const std::vector<ModeJumpIntervals>& intervals = std::vector<ModeJumpIntervals>());
    /** As above, with the library read by ReadModeJumpLibrary(). */
    void SetModeJumps(const std::string& library, double probability = 0.1);
    /** Switch mode jumps off (default). */
    void DisableModeJumps();
    bool GetModeJumps() const { return fModeJumps.enabled; }
    double GetModeJumpProbability() const { return fModeJumps.probability; }
    double GetModeJumpRadius() const { return fModeJumps.radius; }
    const std::vector<std::string>& GetModeJumpParameterNames() const { return fModeJumps.names; }
    const std::vector<ModeJump>& GetModeJumpModes() const { return fModeJumps.modes; }
    /** Intervals per library parameter (empty: none in the gap-free coordinate). */
    const std::vector<ModeJumpIntervals>& GetModeJumpIntervals() const { return fModeJumps.intervals; }
    /** Which states a mode owns. kModeJumpExclusive (default): the states in its dart
     * and in no other. kModeJumpNearest: the states in its dart whose whitened distance
     * |z_k| to it is smaller than to every other mode whose dart contains them (ties go
     * to the lower index). Both partition the darts into disjoint regions, which is all
     * detailed balance needs: a jump from region i is kept only if it lands in region j,
     * and the map from j back to i inverts it. In many dimensions every point lies at
     * |z| close to sqrt(d), so darts large enough to hold a mode overlap those of modes
     * a few widths away, and the exclusive rule leaves many states unable to jump; the
     * nearest rule assigns them. Configure before MCMC initialization. */
    enum ModeJumpRegions { kModeJumpExclusive, kModeJumpNearest };
    void SetModeJumpRegions(ModeJumpRegions regions);
    ModeJumpRegions GetModeJumpRegions() const { return fModeJumps.regions; }
    /** Indices of the library parameters, as found at the last MCMC initialization (or
     * at SetModeJumps() or SetPrecision()). */
    const std::vector<unsigned>& GetModeJumpParameters() const { return fModeJumps.parameters; }
    /** Mode-jump library file, plain text:
     *   BAT_MODE_JUMPS 1 (or 2)
     *   PARAMETERS d        then d lines, each a parameter name in double quotes; in
     *                       version 2 followed by n >= 0 and the n intervals a1 b1 ... an bn
     *                       of a parameter in its gap-free coordinate (n = 0: none)
     *   RADIUS r
     *   MODES K             then K blocks:
     *   MODE "label"        a line with the d values of the center, and d lines with
     *                       row i (0-based) of L: its first i + 1 entries
     *   END
     * A double quote inside a name or label is written twice. Reading checks the
     * library as SetModeJumps() does and throws std::invalid_argument (std::runtime_error
     * if the file cannot be opened), also for a file with intervals read without
     * `intervals`. Writing uses version 1 unless some parameter has intervals. */
    static void ReadModeJumpLibrary(const std::string& filename, std::vector<std::string>& parameters,
                                    std::vector<ModeJump>& modes, double& radius,
                                    std::vector<ModeJumpIntervals>* intervals = nullptr);
    static void WriteModeJumpLibrary(const std::string& filename, const std::vector<std::string>& parameters,
                                     const std::vector<ModeJump>& modes, double radius,
                                     const std::vector<ModeJumpIntervals>& intervals = std::vector<ModeJumpIntervals>());
    /** Optional statistics CSVs, rewritten at every PT diagnostics checkpoint (every 1000
     * sweeps without PT diagnostics) and at the end of each phase. Default to the PT
     * diagnostics prefix + "pt_mode_jumps.csv" and "pt_mode_occupancy.csv"; otherwise no
     * file is written. An empty name skips that file.
     * Jumps: phase, sweeps, temperature_index, temperature, from_mode, from_label,
     * to_mode, to_label, attempts, accepted, acceptance_rate, invalid_proposals,
     * nonfinite_evaluations, log_jacobian, mean_log_ratio, max_log_ratio; one row per
     * ordered pair of modes. The log ratio is the log Metropolis ratio of an evaluated
     * proposal with a finite target (Jacobian included); its mean and maximum are nan
     * without one.
     * Occupancy: phase, sweeps, temperature_index, temperature, mode, label,
     * replica_sweeps, fraction, attempts, accepted; one row per mode, then mode -1
     * (label "none": in no dart) and -2 ("several"). Replicas are classified at every
     * sweep, before the jump step; attempts are the sweeps that tried a jump from there.
     * Not copied with an engine. */
    void SetModeJumpOutput(const std::string& jumps, const std::string& occupancy);
    /** Counters of one ordered pair of modes at one temperature slot. */
    struct ModeJumpCounts {
        unsigned long long attempts = 0, accepted = 0, invalid = 0, nonfinite = 0;
        /** Over the finite evaluations (attempts - invalid - nonfinite): sum and maximum
         * of the log Metropolis ratio, Jacobian included. */
        double sum_log_ratio = 0., max_log_ratio = -std::numeric_limits<double>::infinity();
    };
    /** Counters of one mode (or no dart, several darts) at one temperature slot. */
    struct ModeOccupancyCounts {
        unsigned long long replica_sweeps = 0, attempts = 0, accepted = 0;
    };
    /** Jump counters of a phase, indexed by (temperature slot * K + from) * K + to; empty
     * if that phase did not run. */
    std::vector<ModeJumpCounts> GetModeJumpStatistics(const std::string& phase) const;
    /** Occupancy counters of a phase, indexed by temperature slot * (K + 2) + mode, where
     * mode K means no dart and K + 1 several darts; empty if that phase did not run. */
    std::vector<ModeOccupancyCounts> GetModeOccupancy(const std::string& phase) const;
    /** Write the CSVs described at SetModeJumpOutput(); an empty name skips that file. */
    void WriteModeJumpStatistics(const std::string& jumps, const std::string& occupancy) const;
    /** Mode whose region contains x (see SetModeJumpRegions()): 0..K-1, K if no dart does
     * (or x lies in a gap of a parameter with intervals), K+1 if several do under the
     * exclusive rule. With z, also its whitened coordinate (left unchanged otherwise).
     * Uses the parameter indices of GetModeJumpParameters(); K if there are none. */
    unsigned ClassifyModeJumpPoint(const std::vector<double>& x, std::vector<double>* z = nullptr) const;
    const std::vector<unsigned long long>& GetSwapAttempts() const { return fPT.attempts; }
    const std::vector<unsigned long long>& GetSwapAccepts() const { return fPT.accepts; }
    /** Main-run swap statistics, aggregated over independent ladders. */
    void WriteParallelTemperingDiagnostics(const std::string& filename) const;
    /** Production-only transport diagnostics: prefix + pt_roundtrips.csv and
     * pt_swaps_by_ladder.csv. Replica IDs follow configurations through swaps. */
    void WriteParallelTemperingTransport(const std::string& prefix) const;
    const std::vector<unsigned>& GetReplicaIDs() const { return fPT.replica_ids; }
    const std::vector<unsigned long long>& GetReplicaRoundTrips() const { return fPT.round_trips; }


    /** A model-owned partition of parameter space. Labels must be nonempty and unique. */
    struct PTDiagnosticPartition {
        std::string name;
        std::vector<std::string> labels;
        PTDiagnosticPartition() {}
        PTDiagnosticPartition(const std::string& n, const std::vector<std::string>& l) : name(n), labels(l) {}
    };
    /** Enable bounded-memory, all-temperature diagnostics before MCMC initialization.
     * Empty prefix disables. Checkpoints are in full sweeps, independent of lag.
     * trace_sweeps=0 disables decimated state traces. Files are recreated for each run.
     * Output settings are deliberately not copied with an engine. */
    void SetPTDiagnosticsOutput(const std::string& prefix, unsigned checkpoint_sweeps = 1000,
                                unsigned trace_sweeps = 100);
    /** Model-specific definitions; the generic default records acceptance/transport only. */
    virtual std::vector<PTDiagnosticPartition> DefinePTDiagnosticPartitions() const
    { return std::vector<PTDiagnosticPartition>(); }
    /** Classify a parameter vector without changing model state or consuming randomness.
     * Fill one zero-based label index per partition. Called at phase initialization
     * and after accepted local moves. */
    virtual void ClassifyPTDiagnosticRegions(const std::vector<double>& parameters,
                                             std::vector<unsigned>& labels) const
    { labels.clear(); }

    /** Prerun stopping policy. Legacy remains the default. */
    enum PreRunPolicy { kPreRunLegacy, kPreRunStaged };
    /** Scale tuning is independent of the prerun stopping policy. */
    enum ScaleAdaptation { kScaleLegacy, kScaleSmooth };
    /** Warmup progress is distinct from an assessment of posterior convergence.
     * Efficiency counts describe the final measured window, not a convergence test. */
    struct PreRunStatus {
        PreRunPolicy policy = kPreRunLegacy;
        ScaleAdaptation scale_adaptation = kScaleLegacy;
        double scale_target = 0.25, scale_gain = 2., scale_decay = 0.6;
        unsigned long long factorized_scale_updates = 0, joint_scale_updates = 0;
        std::string stage = "not_started", stop_reason = "not_started";
        unsigned adaptation_sweeps = 0, settling_sweeps = 0;
        unsigned adaptation_efficiency_outliers = 0, adaptation_zero_acceptance = 0;
        unsigned settling_efficiency_outliers = 0, settling_zero_acceptance = 0;
        bool adaptation_complete = false, settling_complete = false, proposal_loaded = false;
        bool legacy_rvalue_checked = false, legacy_rvalue_passed = false;
        bool posterior_convergence_assessed = false;
        bool temperature_adaptation = false, temperatures_frozen = true;
        unsigned temperature_updates = 0, last_temperature_update = 0;
        bool replica_reseeding = false;
        unsigned replica_reseeds = 0, last_replica_reseed = 0;
        bool chain_reseeding = false;
        unsigned chain_reseeds = 0, last_chain_reseed = 0;
    };
    /** Select before initialization. Staged tuning lasts exactly
     * GetNIterationsPreRunMax() sweeps, ignoring the legacy minimum and early-stop
     * gates, followed by settling_sweeps discarded sweeps with fixed proposals.
     * The multivariate budget must include at least one joint-proposal sweep.
     * LoadProposalFunction bypasses tuning and uses its own warmup argument.
     * ResumeProposalFunction uses the selected policy and settling budget. */
    void SetPreRunPolicy(PreRunPolicy policy, unsigned settling_sweeps = 1000);
    /** Select before initialization. Smooth updates act on log proposal standard
     * deviation with diminishing gain and a +/-0.5 maximum log step per window.
     * Joint BAT scale factors multiply covariance, so their log update is doubled.
     * Target/gain/decay must be finite, target in (0,1), gain > 0, decay in (0.5,1].
     * This changes neither the stopping policy nor the covariance-shape update. */
    void SetScaleAdaptation(ScaleAdaptation method, double target = 0.25,
                            double gain = 2., double decay = 0.6);
    ScaleAdaptation GetScaleAdaptation() const { return fWarmup.scale_adaptation; }
    PreRunPolicy GetPreRunPolicy() const { return fWarmup.policy; }
    unsigned GetNIterationsSettling() const { return fWarmup.settling_sweeps; }
    const PreRunStatus& GetPreRunStatus() const { return fWarmup.status; }
    /** Optional atomic progress CSV. Parent directory must exist. Not copied with
     * an engine. Empty filename disables automatic snapshots. */
    void SetPreRunStatusOutput(const std::string& filename);
    void WritePreRunStatus(const std::string& filename) const;

    /** Schedule saving the tuned proposal at the end of pre-run (empty disables). */
    void SetProposalFunctionOutput(const std::string& filename)
    { fProposalCache.output = filename; }
    /** Schedule loading instead of adaptation on the next fresh MCMC run.
     * Restores per-replica proposals and starting positions, re-evaluates the
     * target, and discards warmup sweeps with fixed proposals. Not an RNG checkpoint. */
    void LoadProposalFunction(const std::string& filename, unsigned warmup = 1000);
    /** Schedule adaptive pre-run starting from the saved per-replica proposals
     * and positions. The usual pre-run budgets apply to this run. A saved
     * multivariate proposal starts directly in the joint kernel. */
    void ResumeProposalFunction(const std::string& filename);
    /** During adaptive resume, also report R using the saved and current
     * cold-chain moments. The legacy stopping check uses current-run draws. */
    void SetResumeRValueHistory(bool enabled = true);
    /** Draws per cold chain underlying the last available diagnostic snapshot. */
    unsigned long long GetPreRunRValueHistorySamples() const { return fRValueHistory.samples; }
    /** Last diagnostic R per parameter, with NaN for fixed parameters.
     * Returns an empty vector before a diagnostic snapshot is available. */
    std::vector<double> GetPreRunRValueHistory() const;
    /** Save the current proposal and replica positions immediately. Throws
     * std::logic_error if the scale factors are joint multipliers while factorized
     * proposals are selected: after such a switch, take a step before saving. */
    void SaveProposalFunction(const std::string& filename) const;
    bool GetProposalFunctionLoaded() const { return fProposalCache.loaded; }

    /**
     * @return lag of the Markov chains */
    unsigned GetNLag() const
    { return fMCMCNLag; }

    /**
     * @return current iterations */
    int GetCurrentIteration() const
    { return fMCMCCurrentIteration; }

    /**
     * @return current chain index. If no chain is currently selected
     * (for example, not within mcmc), return 0. */
    unsigned GetCurrentChain() const;

    /**
     * @return number of iterations needed for all chains to converge simultaneously.
     * A value of -1 indicates that the chains did not converge during a prerun.
     * A value of 0 indicates that chain criteria were set by hand and convergence was not checked. */
    int GetNIterationsConvergenceGlobal() const
    { return fMCMCNIterationsConvergenceGlobal; }

    /**
     * @return the number of iterations the prerun actually took. If
     * the prerun wasn't run, that's 0. For staged warmup this includes the
     * adaptation budget and discarded settling. For a loaded proposal the count
     * includes adaptation and settling sweeps performed by the current run.
     */
    unsigned GetNIterationsPreRun() const;

    /**
     * @return minimum number of pre-run iterations for a Markov chain */
    unsigned GetNIterationsPreRunMin() const
    { return fMCMCNIterationsPreRunMin; }

    /**
     * @return maximum number of pre-run iterations for a Markov chain */
    unsigned GetNIterationsPreRunMax() const
    { return fMCMCNIterationsPreRunMax; }

    /**
     * @return number of iterations for a Markov chain */
    unsigned GetNIterationsRun() const
    { return fMCMCNIterationsRun; }

    /**
     * @return number of iterations between scale adjustments and convergence checking during pre-run. */
    unsigned GetNIterationsPreRunCheck() const
    { return fMCMCNIterationsPreRunCheck; }

    /**
     * @return number of iterations with individual parameter adjustments before switching
     * to multivariate proposal function. */
    unsigned GetNIterationsPreRunFactorized() const
    { return fMCMCNIterationsPreRunFactorized; }

    /**
     * @return number of iterations between clearings of statistics for convergence checking. */
    unsigned GetPreRunCheckClear()
    { return fMCMCPreRunCheckClear; }

    /**
     * @return minimum efficiency required for a chain. */
    double GetMinimumEfficiency() const
    { return fMCMCEfficiencyMin; }

    /**
     * @return maximum efficiency required for a chain. */
    double GetMaximumEfficiency() const
    { return fMCMCEfficiencyMax; }

    /**
     * @return proposal function scale factor lower limit */
    double GetScaleFactorLowerLimit() const
    { return fMCMCScaleFactorLowerLimit; }

    /**
     * @return proposal function scale factor upper limit */
    double GetScaleFactorUpperLimit() const
    { return fMCMCScaleFactorUpperLimit; }

    /**
     * @return scale factor for all parameters and chains */
    const std::vector<std::vector<double> >& GetScaleFactors() const
    { return fMCMCProposalFunctionScaleFactor; }

    /**
     * @param c index of the Markov chain
     * @return state of chains */
    const ChainState& GetChainState(unsigned c) const
    { return fMCMCStates.at(c); }

    /**
     * @param c index of the Markov chain
     * @return current point of the Markov chain */
    const std::vector<double>& Getx(unsigned c) const
    { return fMCMCStates.at(c).parameters; }

    /**
     * @param c chain index
     * @param p parameter index
     * @return parameter of the Markov chain */
    double Getx(unsigned c, unsigned p) const
    { return fMCMCStates.at(c).parameters.at(p); }

    /**
     * @return log of the probability of the current points of the Markov chain.
     * @param c chain index */
    double GetLogProbx(unsigned c) const
    { return fMCMCStates.at(c).log_probability; }

    /**
     * @return pointer to the phase of a run. */
    BCEngineMCMC::Phase GetPhase() const
    { return fMCMCPhase; }

    /**
     * @return flag which defined initial position */
    BCEngineMCMC::InitialPositionScheme GetInitialPositionScheme() const
    { return fInitialPositionScheme; }

    /**
     * @return maximum number of allowed attempts to set the initial position */
    unsigned GetInitialPositionAttemptLimit() const
    { return fInitialPositionAttemptLimit; }

    /**
     * @return whether to use a multivariate proposal function. */
    bool GetProposeMultivariate() const
    { return fMCMCProposeMultivariate; }

    /**
     * @return Degree of freedom of multivariate proposal
     * function. Anything >0 is the degree of freedom of a
     * multivariate Student's t distribution, <= 0 is a multivariate
     * Gaussian */
    double GetProposalFunctionDof() const
    { return fMCMCProposalFunctionDof; }

    /**
     * @return number of updates to multivariate-proposal-function covariance performed. */
    unsigned GetMultivariateCovarianceUpdates() const
    { return fMultivariateCovarianceUpdates; }

    /*
     * @return weighting parameter for multivariate proposal function covariance update. */
    double GetMultivariateCovarianceUpdateLambda() const
    { return fMultivariateCovarianceUpdateLambda; }

    /**
     * @return multivariate-proposal-function Cholesky decomposition nudge size. */
    double GetMultivariateEpsilon() const
    { return fMultivariateEpsilon; }

    /**
     * @return multivariate-proposal-function scale multiplier. */
    double GetMultivariateScaleMultiplier() const
    { return fMultivariateScaleMultiplier; }

    /**
     * @return R-value criterion for parameters */
    double GetRValueParametersCriterion() const
    { return fMCMCRValueParametersCriterion; }

    /**
     * @return vector of R values for parameters */
    const std::vector<double>& GetRValueParameters() const
    { return fMCMCRValueParameters; }

    /**
     * @return R-value for a parameter
     * @param index parameter index */
    double GetRValueParameters(unsigned index) const
    { return fMCMCRValueParameters.at(index); }

    /** Flag for correcting convergence checking for initial sampling variability. */
    bool GetCorrectRValueForSamplingVariability() const
    { return fCorrectRValueForSamplingVariability; }

    /**
     * @return if MCMC has been performed or not */
    bool GetFlagRun() const
    { return fMCMCPhase == kMainRun; }

    /**
     * Retrieve the tree containing the Markov chain. */
    TTree* GetMarkovChainTree() const
    { return fMCMCTree;}

    /**
     * Retrieve the tree containing the parameter information. */
    TTree* GetParameterTree() const
    { return fParameterTree;}

    /**
     * Retrieve output file for MCMC. */
    TFile* GetOutputFile() const
    { return fMCMCOutputFile; }

    /**
     * Get combined statistics for all chains. */
    const BCEngineMCMC::Statistics& GetStatistics() const
    { return fMCMCStatistics_AllChains; }

    /**
     * Get MCMC statistics for one chain.
     * @param c Chain to get statistics of. */
    const BCEngineMCMC::Statistics& GetStatistics(unsigned c) const
    { return fMCMCStatistics.at(c); }

    /**
     * Get vector of MCMC statistics for each chain separately. */
    const std::vector<BCEngineMCMC::Statistics>& GetStatisticsVector() const
    { return fMCMCStatistics; }

    /**
     * @return Flag for whether to rescale histogram ranges to fit MCMC reach after pre-run. */
    bool GetRescaleHistogramRangesAfterPreRun() const
    { return fRescaleHistogramRangesAfterPreRun; }

    /**
     * @return Factor by which to enlarge histogram ranges when rescaling to add padding beyond range. */
    double GetHistogramRescalePadding() const
    { return fHistogramRescalePadding; }

    /**
     * @return vector indices for order of printing 1D histograms. */
    virtual std::vector<unsigned> GetH1DPrintOrder() const;

    /**
     * @return vector of index pairs for order of printing 2D histograms. */
    virtual std::vector<std::pair<unsigned, unsigned> > GetH2DPrintOrder() const;

    /**
     * @param index Index of histogram of which to check existence
     * @return Whether the marginalized histogram exists. */
    bool MarginalizedHistogramExists(unsigned index) const
    { return index < fH1Marginalized.size() and fH1Marginalized[index]; }

    /**
     * @param index1 X Index of histogram of which to check existence.
     * @param index2 Y Index of histogram of which to check existence.
     * @return Whether the marginalized histogram exists. */
    bool MarginalizedHistogramExists(unsigned index1, unsigned index2) const
    { return index1 < fH2Marginalized.size() and index2 < fH2Marginalized[index1].size() and fH2Marginalized[index1][index2]; }

    /**
     * Obtain the individual marginalized distributions
     * with respect to one parameter as a ROOT TH1
     * @note The most efficient method is to access by index.
     * @param name The parameter's name
     * @return 1D marginalized probability */
    TH1* GetMarginalizedHistogram(const std::string& name) const
    { return GetMarginalizedHistogram(fParameters.Index(name)); }

    /**
     * Obtain the individual marginalized distributions
     * with respect to one parameter as a ROOT TH1
     * @param index The parameter index
     * @return 1D marginalized probability */
    TH1* GetMarginalizedHistogram(unsigned index) const;

    /**
     * Obtain the individual marginalized distributions
     * with respect to two parameters as a ROOT TH2.
     * @note The most efficient method is to access by indices.
     * @param name1 Name of first parameter
     * @param name2 Name of second parameter
     * @return 2D marginalized probability */
    TH2* GetMarginalizedHistogram(const std::string& name1, const std::string& name2) const
    { return GetMarginalizedHistogram(fParameters.Index(name1), fParameters.Index(name2)); }

    /**
     * Obtain the individual marginalized distributions
     * with respect to two parameters as a ROOT TH2.
     * @param index1 Index of first parameter
     * @param index2 Index of second parameter
     * @return 2D marginalized probability */
    TH2* GetMarginalizedHistogram(unsigned index1, unsigned index2) const;

    /**
     * Obtain the individual marginalized distributions
     * with respect to one parameter.
     * @note The most efficient method is to access by index.
     * @param name The parameter's name
     * @return 1D marginalized probability */
    BCH1D GetMarginalized(const std::string& name) const
    { return GetMarginalized(fParameters.Index(name)); }

    /**
     * Obtain the individual marginalized distributions
     * with respect to one parameter.
     * @param index The parameter index
     * @return 1D marginalized probability */
    BCH1D GetMarginalized(unsigned index) const;

    /**
     * Obtain the individual marginalized distributions
     * with respect to two parameters.
     * @note The most efficient method is to access by indices.
     * @param name1 Name of first parameter
     * @param name2 Name of second parameter
     * @return 2D marginalized probability */
    BCH2D GetMarginalized(const std::string& name1, const std::string& name2) const
    { return GetMarginalized(fParameters.Index(name1), fParameters.Index(name2)); }

    /**
     * Obtain the individual marginalized distributions
     * with respect to two parameters.
     * @param index1 Index of first parameter
     * @param index2 Index of second parameter
     * @return 2D marginalized probability */
    BCH2D GetMarginalized(unsigned index1, unsigned index2) const;

    /**
     * @param observables Whether to check max length of user-defined observable names.
     * @return length of longest parameter name. */
    unsigned GetMaximumParameterNameLength(bool observables = true) const
    { return (observables) ? std::max(fParameters.MaxNameLength(), fObservables.MaxNameLength()) : fParameters.MaxNameLength(); }

    /**
     * @param index The index of the variable running first over
     * 0,...,N_parameters in the ParameterSet, and then over
     * N_parameters,...,N_parameters+N_observables in the ObservableSet
     * @return The variable. */
    BCVariable& GetVariable(unsigned index)
    { return (index < GetNParameters()) ? static_cast<BCVariable&>(fParameters[index]) : static_cast<BCVariable&>(fObservables.At(index - GetNParameters())); }

    /**
     * @param index The index of the observable running first over
     * 0,...,N_parameters in the ParameterSet, and then over
     * N_parameters,...,N_parameters+N_observables in the ObservableSet
     * @return The observable. */
    const BCVariable& GetVariable(unsigned index) const
    { return (index < GetNParameters()) ? static_cast<const BCVariable&>(fParameters[index]) : static_cast<const BCVariable&>(fObservables.At(index - GetNParameters())); }

    /**
     * @return The number of parameters of the model. */
    unsigned GetNVariables() const
    { return fParameters.Size() + fObservables.Size(); }

    /**
     * @return Parameter set. */
    BCParameterSet& GetParameters()
    { return fParameters; }

    /**
     * @return Parameter set. */
    const BCParameterSet& GetParameters() const
    { return fParameters; }

    /**
     * @deprecated Instead call GetParameters().At(index)
     * @param index The index of the parameter in the parameter set.
     * @return The parameter. */
    BCParameter& GetParameter(unsigned index)
    { return fParameters.At(index); }

    /**
     * @deprecated Instead call GetParameters().At(index)
     * @param index The index of the parameter in the parameter set.
     * @return The parameter. */
    const BCParameter& GetParameter(unsigned index) const
    { return fParameters.At(index); }

    /**
     * @deprecated Instead call GetParameters().Get(name)
     * @param name The name of the parameter in the parameter set.
     * @return The parameter. */
    BCParameter& GetParameter(const std::string& name)
    { return fParameters.Get(name); }

    /**
     * @deprecated Instead call GetParameters().Get(name)
     * @param name The name of the parameter in the parameter set.
     * @return The parameter. */
    const BCParameter& GetParameter(const std::string& name) const
    { return fParameters.Get(name); }

    /**
     * @return The number of parameters of the model. */
    unsigned GetNParameters() const
    { return fParameters.Size(); }

    /**
     * @deprecated Instead call GetParameters().GetNFixedParameters()
     * @return The number of fixed parameters. */
    unsigned GetNFixedParameters() const
    { return fParameters.GetNFixedParameters(); }

    /**
     * @deprecated Instead call GetParameters().GetNFreeParameters()
     * @return The number of free parameters. */
    unsigned GetNFreeParameters() const
    { return fParameters.GetNFreeParameters(); }

    /**
     * @return Observable set. */
    BCObservableSet& GetObservables()
    { return fObservables; }

    /**
     * @return Observable set. */
    const BCObservableSet& GetObservables() const
    { return fObservables; }

    /**
     * @deprecated Instead call GetObservables().At(index)
     * @param index The index of the observable in the observable set.
     * @return The user-defined observable. */
    BCObservable& GetObservable(unsigned index)
    { return fObservables.At(index); }

    /**
     * @deprecated Instead call GetObservbles().At(index)
     * @param index The index of the observable in the observable set.
     * @return The user-defined observable. */
    const BCObservable& GetObservable(unsigned index) const
    { return fObservables.At(index); }

    /**
     * @deprecated Instead call GetObservables().Get(name)
     * @param name The name of the observable in the observable set.
     * @return The user-defined observable. */
    BCObservable& GetObservable(const std::string& name)
    { return fObservables.Get(name); }

    /**
     * @deprecated Instead call GetObservables().Get(name)
     * @param name The name of the observable in the observable set.
     * @return The user-defined observable. */
    const BCObservable& GetObservable(const std::string& name) const
    { return fObservables.Get(name); }

    /**
     * @return The number of user-defined observables. */
    unsigned GetNObservables() const
    { return fObservables.Size(); }

    /**
     * @return vector of parameter values at global mode. */
    virtual const std::vector<double>& GetBestFitParameters() const;

    /**
     * @return vector of standard errors (sqrt(variance)) of 1D marginals */
    virtual const std::vector<double>& GetBestFitParameterErrors() const;

    /**
     * @return vector of the local modes of parameters and observables
     * @param force_recalculation flag for forcing recalculation of local modes from histograms. */
    const std::vector<double>& GetLocalModes(bool force_recalculation = false);

    /**
     * @return The log of the value at the mode. */
    virtual double GetLogMaximum() const
    { return fMCMCStatistics_AllChains.probability_at_mode; };

    /**
     * @return Flag whether to reuse user-defined observables from MCMC tree when looping through it. */
    bool GetReuseObservables() const
    { return fMCMCTreeReuseObservables; }

    /**
     * @return BCH1D object that stores drawing options for all BCH1D's. */
    BCH1D& GetBCH1DdrawingOptions()
    { return fBCH1DdrawingOptions; }

    /**
     * @return BCH2D object that stores drawing options for all BCH2D's. */
    BCH2D& GetBCH2DdrawingOptions()
    { return fBCH2DdrawingOptions; }

    /** @} */
    /** \name Setters */
    /** @{ */

    /**
     * Sets the name of the engine.
     * @param name Name of the engine */
    void SetName(const std::string& name);

    /**
     * Set scale factor lower limit */
    void SetScaleFactorLowerLimit(double l)
    { fMCMCScaleFactorLowerLimit = l; }

    /**
     * Set scale factor upper limit */
    void SetScaleFactorUpperLimit(double l)
    { fMCMCScaleFactorUpperLimit = l; }

    /**
     * Set the initial scale factors for the factorized proposal function.
     * The same factors are used for every chain and get updated during the pre-run.
     * @param scale a vector of doubles containing the scale factors for each parameter. */
    void SetInitialScaleFactors(const std::vector<double>& scale)
    { fMCMCInitialScaleFactors = scale; }

    /**
     * Sets the number of Markov chains which are run in parallel. */
    void SetNChains(unsigned n)
    { fMCMCNChains = n; }

    /**
     * Sets the lag of the Markov chains */
    void SetNLag(unsigned n);

    /**
     * Sets the maximum number of iterations in the pre-run. */
    void SetNIterationsPreRunMax(unsigned n)
    { fMCMCNIterationsPreRunMax = n; }

    /**
     * Sets the number of iterations. */
    void SetNIterationsRun(unsigned n)
    { fMCMCNIterationsRun = n; }

    /**
     * Sets the minimum number of iterations in the pre-run */
    void SetNIterationsPreRunMin(unsigned n)
    { fMCMCNIterationsPreRunMin = n; }

    /**
     * Sets the number of iterations between scale adjustments and
     * convergence checks in the pre-run. */
    void SetNIterationsPreRunCheck(unsigned n)
    { fMCMCNIterationsPreRunCheck = n; }

    /**
     * Sets the number of iterations with individual parameter adjustments before switching
     * to multivariate proposal function. */
    void SetNIterationsPreRunFactorized(unsigned n)
    { fMCMCNIterationsPreRunFactorized = n; }

    /**
     * Sets the number of prerun checks to make inbetween statistics clearing. */
    void SetPreRunCheckClear(unsigned n)
    { fMCMCPreRunCheckClear = n; }

    /**
     * Sets the minimum efficiency required for a chain. */
    void SetMinimumEfficiency(double efficiency)
    { fMCMCEfficiencyMin = efficiency; }

    /**
     * Sets the maximum efficiency required for a chain. */
    void SetMaximumEfficiency(double efficiency)
    { fMCMCEfficiencyMax = efficiency; }

    /**
     * Set the random number seed */
    void SetRandomSeed(unsigned seed);

    /**
     * Sets the initial positions for all chains.
     * @param x0s initial positions for all chains. */
    void SetInitialPositions(const std::vector<double>& x0s);

    /**
     * Sets the initial positions for all chains.
     * @param x0s initial positions for all chains. */
    void SetInitialPositions(const std::vector< std::vector<double> >& x0s)
    { fMCMCInitialPosition = x0s; SetInitialPositionScheme(BCEngineMCMC::kInitUserDefined); }

    /**
     * Sets flag which defines initial position.  */
    void SetInitialPositionScheme(BCEngineMCMC::InitialPositionScheme scheme)
    { fInitialPositionScheme = scheme; }

    /**
     * Sets maximum number of attempts to find a valid initial position. */
    void SetInitialPositionAttemptLimit(unsigned n)
    { fInitialPositionAttemptLimit = n; }

    /**
     * Set `flag` to `true` to turn on the multivariate proposal for
     * MCMC based on (Haario et al., 2001) where the covariance is
     * learned from the prerun.
     *
     * If `flag == false`, use a factorized proposal in which every
     * parameter is varied individually, one after the other. This
     * means for N parameters, N calls to the target density occur
     * until every parameter has been (attempted to be) varied exactly
     * once. In contrast, with the multivariate proposal all
     * parameters are varied simultaneously and a move can occur for a
     * single call to the target density.
     *
     * For both multivariate and factorized proposal, the acceptance
     * rate of the Markov chain is tuned to lie within the limits
     * given by SetMinimumEfficiency() and SetMaximumEfficiency().*/
    void SetProposeMultivariate(bool flag)
    {
        if (flag != fMCMCProposeMultivariate && fMCMCPhase != kUnsetPhase)
            BCLog::OutWarning("You have changed the proposal function flag, but not required the prerun be rerun.");
        fMCMCProposeMultivariate = flag;
    }

    /**
     * Set the degree of freedom of the proposal function for MCMC.
     *
     * The default `dof == 1` represents a Cauchy distribution. For
     * any positive value of `dof`, a Student's t distribution with
     * the corresponding degree of freedom is used. For `dof <= 0`,
     * a Gaussian is used.
     *
     * A small positive degree of freedom leads to fat tails in the
     * proposal. This makes it easier to make a large jump in a single
     * iteration but generally leads to a lower acceptance rate being optimal.
     */
    void SetProposalFunctionDof(double dof = 1)
    {
        fMCMCProposalFunctionDof = dof;
    }

    /**
     * Set weighting for multivariate proposal function covariance update.
     * value forced into [0, 1] */
    void SetMultivariateCovarianceUpdateLambda(double l)
    { fMultivariateCovarianceUpdateLambda = std::max<double>(0, std::min<double>(1, l)); }

    /**
     * Sets multivariate-proposal-function cholesky-decomposition nudge. */
    void SetMultivariateEpsilon(double epsilon)
    { fMultivariateEpsilon = epsilon; }

    /**
     * Sets multivariate-proposal-function scale multiplier. */
    void SetMultivariateScaleMultiplier(double s)
    { fMultivariateScaleMultiplier = s; }

    /** Sets whether to fill histograms.
     * Applies to 1D and 2D histogams of all parameters and observables so far added. */
    void SetFlagFillHistograms(bool flag)
    { fParameters.FillHistograms(flag); fObservables.FillHistograms(flag); }

    /** Sets the whether to fill histograms.
     * Applies to all parameters and observables so far added. */
    void SetFlagFillHistograms(bool flag_1d, bool flag_2d)
    { fParameters.FillHistograms(flag_1d, flag_2d); fObservables.FillHistograms(flag_1d, flag_2d); }

    /** Sets whether to fill particular H2 histogram: par(y) vs. par(x)
     * @param x Index of parameter for horizontal axis.
     * @param y Index of parameter for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramParPar(unsigned x, unsigned y, bool flag = true)
    { SetFillHistogram(x, y, flag); }

    /** Sets whether to fill particular H2 histogram: par(y) vs. par(x)
     * @param x Name of parameter for horizontal axis.
     * @param y Name of parameter for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramParPar(const std::string& x, const std::string& y, bool flag = true)
    { SetFillHistogramParPar(fParameters.Index(x), fParameters.Index(y), flag); }

    /** Sets whether to fill particular H2 histogram: obs(y) vs. par(x)
     * @param x Index of parameter for horizontal axis.
     * @param y Index of observable for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramParObs(unsigned x, unsigned y, bool flag = true)
    { SetFillHistogram(x, -(y + 1), flag); }

    /** Sets whether to fill particular H2 histogram: obs(y) vs. par(x)
     * @param x Name of parameter for horizontal axis.
     * @param y Name of observable for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramParObs(const std::string& x, const std::string& y, bool flag = true)
    { SetFillHistogramParObs(fParameters.Index(x), fObservables.Index(y), flag); }

    /** Sets whether to fill particular H2 histogram: obs(y) vs. obs(x)
     * @param x Index of observable for horizontal axis.
     * @param y Index of observable for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramObsObs(unsigned x, unsigned y, bool flag = true)
    { SetFillHistogram(-(x + 1), -(y + 1), flag); }

    /** Sets whether to fill particular H2 histogram: obs(y) vs. obs(x)
     * @param x Name of observable for horizontal axis.
     * @param y Name of observable for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramObsObs(const std::string& x, const std::string& y, bool flag = true)
    { SetFillHistogramObsObs(fObservables.Index(x), fObservables.Index(y), flag); }

    /** Sets whether to fill particular H2 histogram: par(y) vs. obs(x)
     * @param x Index of observable for horizontal axis.
     * @param y Index of parameter for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramObsPar(unsigned x, unsigned y, bool flag = true)
    { SetFillHistogram(-(x + 1), y, flag); }

    /** Sets whether to fill particular H2 histogram: par(y) vs. obs(x)
     * @param x Name of observable for horizontal axis.
     * @param y Name of parameter for vertical axis.
     * @param flag Whether to fill histogram. */
    void SetFillHistogramObsPar(const std::string& x, const std::string& y, bool flag = true)
    { SetFillHistogramObsPar(fObservables.Index(x), fParameters.Index(y), flag); }

    /** Set if a (new) prerun should be performed. */
    void SetFlagPreRun(bool flag)
    { if (flag) fMCMCPhase = kUnsetPhase; }

    /**
     * Sets the parameter R-value criterion for convergence of all chains */
    void SetRValueParametersCriterion(double r)
    { fMCMCRValueParametersCriterion = r; }

    /** Set flag to correct convergence checking for initial sampling variability. */
    void SetCorrectRValueForSamplingVariability(bool flag = true)
    { fCorrectRValueForSamplingVariability = flag; }

    /**
     * Set the precision for the MCMC run. */
    void SetPrecision(BCEngineMCMC::Precision precision);

    /**
     * Copy precision for the MCMC run from other model. */
    void SetPrecision(const BCEngineMCMC* other)
    { if (other) SetPrecision(*other); }

    /**
     * Copy precision for the MCMC run from other model. Interval-jump and gap-filling
     * settings are copied, but the eligible parameters are found again from this model's
     * own parameters (which throws std::invalid_argument for an unsupported layout).
     * Gap filling changes the hot targets, and an engine whose states MCMC initialization
     * has filled (also by MCMCInitialize() alone, for manual stepping) keeps its states and
     * cached densities until ResetResults(): there a different gap-filling configuration
     * (weights or filled parameters) throws std::logic_error, and so does, with gap
     * filling on, a different number of temperatures or replicas (the temperatures
     * themselves may change). These checks run before anything is changed. Of the
     * parallel-tempering state, the temperatures and the swap interval are copied; the
     * replica identities and exchange counters stay this engine's own while its states
     * exist and the ladder layout is unchanged, and are reset for its layout otherwise. */
    void SetPrecision(const BCEngineMCMC& other);

    /**
     * Set the number of bins for the marginalized distribution of all parameters
     * @param nbins Number of bins */
    void SetNbins(unsigned int nbins)
    { fParameters.SetNBins(nbins); fObservables.SetNBins(nbins); }

    /**
     * @param flag Flag whether to reuse user-defined observables from MCMC tree when looping through it. */
    void SetReuseObservables(bool flag)
    { fMCMCTreeReuseObservables = flag; }

    /**
     * Set flag for rescaling histogram ranges after pre-run. */
    void SetRescaleHistogramRangesAfterPreRun(bool flag = true)
    { fRescaleHistogramRangesAfterPreRun = flag; }

    /**
     * Set enlargement factor of range for when rescaling. */
    void SetHistogramRescalingPadding(double factor)
    { fHistogramRescalePadding = factor; }

    /**
     * Turn on/off writing of Markov chain to root file.
     * If setting true, you must first set filename with function with filename arguments.
     * @param flag Flag for writing Markov chain (run and prerun) to ROOT file. */
    void WriteMarkovChain(bool flag)
    { WriteMarkovChainRun(flag); WriteMarkovChainPreRun(flag); }

    /**
     * Turn on/off writing of Markov chain to root file during run.
     * If setting either true, you must first set filename with function with filename arguments.
     * @param flag Flag for writing run Markov chain to ROOT file (true) or not (false). */
    void WriteMarkovChainRun(bool flag);

    /**
     * Turn on/off writing of Markov chain to root file during prerun.
     * If setting either true, you must first set filename with function with filename arguments.
     * @param flag Flag for writing prerun Markov chain to ROOT file (true) or not (false). */
    void WriteMarkovChainPreRun(bool flag);

    /**
     * Turn on writing of Markov chain to root file.
     * @param filename Name of file to write chain to.
     * @param option file-open options (TFile), must be "NEW", "CREATE", "RECREATE", or "UPDATE" (i.e. writeable).
     * @param flag_run Flag for writing run Markov chain to ROOT file (true) or not (false).
     * @param flag_prerun Flag for writing prerun Markov chain to ROOT file (true) or not (false). */
    void WriteMarkovChain(const std::string& filename, const std::string& option, bool flag_run = true, bool flag_prerun = true);

    /** @} */

    /** \name Prior setting functions (all deprecated).
     * \brief The priors are not used for the likelihood calculation by
     * BCEngineMCMC, but are used for initializing the positions of the
     * chains. */
    /** @{ */

    /**
     * @deprecated Instead call: GetParameter(index)->SetPriorConstant()
     * Set constant prior for this parameter
     * @param index the index of the parameter */
    void SetPriorConstant(unsigned index)
    { fParameters.At(index).SetPriorConstant(); }

    /**
     * @deprecated Instead call: GetParameter(name)->SetPriorConstant()
     * Set constant prior for this parameter
     * @param name the name of the parameter */
    void SetPriorConstant(const std::string& name)
    { SetPriorConstant(fParameters.Index(name)); }

    /**
     * @deprecated Instead call: GetPrarameter(index)->SetPrior(new BCTF1Prior(f))
     * Set prior for a parameter.
     * @param index The parameter index
     * @param f A function describing the prior
     * @param logL Whether function is of log of prior (true) or just prior (false)*/
    void SetPrior(unsigned index, TF1& f, bool logL = true);

    /**
     * @deprecated Instead call: GetParameter(name)->SetPrior(new BCTF1Prior(f))
     * Set prior for a parameter.
     * @param name The parameter name
     * @param f A function describing the prior
     * @param logL Whether function is of log of prior (true) or just prior (false)*/
    void SetPrior(const std::string& name, TF1& f, bool logL = true)
    { return SetPrior(fParameters.Index(name), f, logL); }

    /**
     * @deprecated Instead call: GetParameter(index)->Fix(value)
     * Fixes parameter to value.
     * @param index The parameter index
     * @param value The position of the delta function. */
    void SetPriorDelta(unsigned index, double value)
    { fParameters.At(index).Fix(value); }

    /**
     * @deprecated Instead call: GetParameter(name)->Fix(value)
     * Fixes parameter to value.
     * @param name The parameter name
     * @param value The position of the delta function. */
    void SetPriorDelta(const std::string& name, double value)
    { SetPriorDelta(fParameters.Index(name), value); }

    /**
     * @deprecated Instead call: GetParameter(index)->SetPrior(new BCGaussianPrior(mean,sigma))
     * Set Gaussian prior for a parameter.
     * @param index The parameter index
     * @param mean The mean of the Gaussian
     * @param sigma The sigma of the Gaussian */
    void SetPriorGauss(unsigned index, double mean, double sigma);

    /**
     * @deprecated Instead call: GetParameter(name)->SetPrior(new BCGaussianPrior(mean,sigma))
     * Set Gaussian prior for a parameter.
     * @param name The parameter name
     * @param mean The mean of the Gaussian
     * @param sigma The sigma of the Gaussian */
    void SetPriorGauss(const std::string& name, double mean, double sigma)
    { SetPriorGauss(fParameters.Index(name), mean, sigma); }

    /**
     * @deprecated Instead call: GetParameter(index)->SetPrior(new BCSplitGaussianPrior(mode,sigma_below,sigma_above))
     * Set Gaussian prior for a parameter with two different widths.
     * @param index The parameter index
     * @param mode The mode of the Gaussian
     * @param sigma_below Standard deviation below mode.
     * @param sigma_above Standard deviation above mode. */
    void SetPriorGauss(unsigned index, double mode, double sigma_below, double sigma_above);

    /**
     * @deprecated Instead call: GetParameter(name)->SetPrior(new BCSplitGaussianPrior(mode,sigma_below,sigma_above))
     * Set Gaussian prior for a parameter with two different widths.
     * @param name The parameter name
     * @param mode The mode of the Gaussian
     * @param sigma_below Standard deviation below mode.
     * @param sigma_above Standard deviation above mode. */
    void SetPriorGauss(const std::string& name, double mode, double sigma_below, double sigma_above)
    {	SetPriorGauss(fParameters.Index(name), mode, sigma_below, sigma_above); }

    /**
     * @deprecated Instead call: GetParameter(index)->SetPrior(new BCTH1Prior(h,interpolate))
     * Set prior for a parameter.
     * @param index parameter index
     * @param h histogram describing the prior
     * @param interpolate whether or not to use linear interpolation */
    void SetPrior(unsigned index, TH1& h, bool interpolate = false);

    /**
     * @deprecated Instead call: GetParameter(name)->SetPrior(new BCTH1Prior(h,interpolate))
     * Set prior for a parameter.
     * @param name parameter name
     * @param h histogram describing the prior
     * @param interpolate whether or not to use linear interpolation
     * @return success of action. */
    void SetPrior(const std::string& name, TH1& h, bool interpolate = false)
    { SetPrior(fParameters.Index(name), h, interpolate); }

    /**
     * @deprecated Instead call: GetParameters().SetPriorConstantAll() */
    void SetPriorConstantAll()
    { fParameters.SetPriorConstantAll(); }

    /** @} */

    /** \name Output functions */
    /** @{ */

    /**
     * Write marginalization histograms to file.
     * @param filename Path to write file to.
     * @param option Options passed to ROOT's TFile::Open.
     * @param closeExistingFile if file is already open, whether to close it after writing. */
    void WriteMarginalizedDistributions(const std::string& filename, const std::string& option, bool closeExistingFile = false);

    /**
     * Prints a summary to the logs. */
    virtual void PrintSummary() const;

    /**
     * Print parameters
     * @param P vector of the parameter values to be printed
     * @param output pointer to the output function to be used, which defaults to BCLog::OutSummary */
    void PrintParameters(const std::vector<double>& P, void (*output)(const std::string&) = BCLog::OutSummary) const;

    /**
     * Print all marginalizations.
     * @param filename Path to file to print to
     * @param hdiv Number of columns of plots per page
     * @param vdiv Number of rows of plots per page
     * @return Number of plots printed */
    unsigned PrintAllMarginalized(const std::string& filename, unsigned hdiv = 1, unsigned vdiv = 1) const;

    /**
     * Print a summary plot for the parameters and user-defined observables.
     * @param filename Path to filename to print to.
     * @param npar Number of parameters per page, print all on one page if set to zero or negative
     * @param interval_content Probability mass to display in smallest X interval band
     * @param quantile_values Vector of quantile values to draw
     * @param rescale_ranges Flag for rescaling to range surveyed by MCMC chains
     * @return Number of pages printed. */
    unsigned PrintParameterPlot(const std::string& filename, int npar = 10, double interval_content = 68e-2, std::vector<double> quantile_values = std::vector<double>(0), bool rescale_ranges = true) const;

    /**
     * Draw a summary plot for the parameters in the range provided to current pad
     * @param i0 Index of first parameter to print.
     * @param npar Number of parameters to print, set to 0 to print all.
     * @param interval_content Probability mass to display in smallest X interval band
     * @param quantile_values Vector of quantile values to draw
     * @param rescale_ranges Flag for rescaling to range surveyed by MCMC chains
     * @return Success of action. */
    bool DrawParameterPlot(unsigned i0, unsigned npar = 0, double interval_content = 68e-2, std::vector<double> quantile_values = std::vector<double>(0), bool rescale_ranges = true) const;

    /**
     * Print a correlation matrix for the parameters.
     * @param filename Path to file to print correlation matrix to.
     * @return Success of action. */
    bool PrintCorrelationMatrix(const std::string& filename = "matrix.pdf") const;

    /**
     * Print a correlation plot for the parameters.
     * @param filename Path to file to print correlation plot to.
     * @param include_observables Flag for including observables (default: true)
     * @return Success of action. */
    bool PrintCorrelationPlot(const std::string& filename = "correlation.pdf", bool include_observables = true) const;

    /**
     * Print a LaTeX table of the parameters.
     * @param filename Path to file tp print LaTeX table of parameters to.
     * @return Success of action. */
    bool PrintParameterLatex(const std::string& filename) const;

    /** @} **/
    /** \name Miscellaneous methods */
    /** @{ */

    /**
     * Create histograms from parameter and observable sets.
     * @param rescale_ranges Rescale axis ranges to range reached by MCMC tree if true */
    virtual void CreateHistograms(bool rescale_ranges = false);

    /**
     * Initialize the trees containing the Markov chains and parameter info.
     * @param replacetree Flag to delete and recreate tree object if already existing.
     * @param replacefile Flag to delete and recreate file object if already existing.*/
    virtual void InitializeMarkovChainTree(bool replacetree = false, bool replacefile = false);

    /**
     * @deprecated Instead use GetParameters().Add(...)
     * Adds a parameter.
     * @param name Name of parameter
     * @param min minimum value of the parameter
     * @param max maximum value of the parameter
     * @param latexname Optional latexname used for plotting
     * @param unitstring Unit string to be printed for parameter.
     * @return Success of action. */
    virtual bool AddParameter(const std::string& name, double min, double max, const std::string& latexname = "", const std::string& unitstring = "")
    { return fParameters.Add(name, min, max, latexname, unitstring); }

    /**
     * @deprecated Instead use GetParameters().Add(parameter)
     * Adds a parameter to the model.
     * @param parameter A model parameter
     * @return Success of action. */
    virtual bool AddParameter(BCParameter& parameter)
    { return fParameters.Add(parameter); }

    /**
     * @deprecated Instead use GetObservables().Add(...)
     * Adds a user-calculated observable.
     * @param name name of observable
     * @param min minimum value of the observable
     * @param max maximum value of the observable
     * @param latexname Optional latexname used for plotting
     * @param unitstring Unit string to be printed for observable.
     * @return Success of action. */
    virtual bool AddObservable(const std::string& name, double min, double max, const std::string& latexname = "", const std::string& unitstring = "")
    { return fObservables.Add(name, min, max, latexname, unitstring); }

    /**
     * @deprecated Instead use GetObservables().Add(obs)
     * Adds a user-calculated observable to the model.
     * @param obs A user-calculated observable
     * @return Success of action. */
    virtual bool AddObservable(BCObservable& obs)
    { return fObservables.Add(obs); }

    /**
     * Evaluates user-defined observables at current state of all
     * chains and stores results in fMCMCState*/
    virtual void EvaluateObservables();

    /**
     * Evaluates user-defined observables at current state of chain
     * and stores results in fMCMCState
     * @param chain Chain to evaluate observables for. */
    virtual void EvaluateObservables(unsigned chain);

    /**
     * Evaluates user-defined observables. To be overloaded by user
     * to calculate user observables.
     * @param pars Parameter set to evaluate observables for. */
    virtual void CalculateObservables(const std::vector<double>& pars)
    { (void)pars; }

    /**
     * The default proposal function is a
     * Breit-Wigner random walk. It can be overloaded by the user to set the proposal
     * function.
     * @param ichain the chain index
     * @param ipar the parameter index
     * @return the unscaled proposal point */
    virtual double ProposalFunction(unsigned ichain, unsigned ipar);

    /**
     * Return a proposal point for the Metropolis algorithm.
     * @param chain chain index
     * @param x proposal point
     * @return flag indicating whether the new point lies within the allowed range */
    bool GetProposalPointMetropolis(unsigned chain, std::vector<double>& x);

    /**
     * Return a proposal point for the Metropolis algorithm.
     * @param chain chain index
     * @param parameter Index of single parameter to update.
     * @param x proposal point
     * @return flag indicating whether the new point lies within the allowed range */
    bool GetProposalPointMetropolis(unsigned chain, unsigned parameter, std::vector<double>& x);

    /**
     * The disjoint flat prior of a free parameter, whose proposals are made in
     * its gap-free (contiguous) coordinate, or NULL for any other parameter. */
    const BCDisjointFlatPrior* GetContiguousProposalPrior(unsigned parameter) const;

    /**
     * As GetContiguousProposalPrior(), for the proposals of one chain: NULL for a
     * parameter whose gaps that chain fills (SetPTGapFill), which it proposes in the
     * parameter itself. */
    const BCDisjointFlatPrior* GetChainContiguousProposalPrior(unsigned chain, unsigned parameter) const;

    /**
     * Whether any free parameter is proposed in a contiguous coordinate. */
    bool HasContiguousProposals() const;

    /**
     * Whether any free parameter is proposed in a coordinate other than itself: gap-free
     * (disjoint flat prior) or transformed (SetProposalTransform). */
    bool HasProposalCoordinates() const;

    /**
     * Transform of a parameter as resolved at the last MCMC initialization
     * (kProposalLinear for none, and for fixed parameters). */
    ProposalTransform GetResolvedProposalTransform(unsigned parameter) const;

    /**
     * Resolve the transforms of SetProposalTransform() to parameter indices and check
     * them: at MCMC initialization and before a proposal cache is read. */
    void InitializeProposalTransforms();

    /**
     * t(x) of a transformed parameter. */
    double ToProposalTransform(unsigned parameter, double x) const;

    /**
     * x(t) of a transformed parameter; false if x is not finite, lies outside the
     * limits, or rounds onto a bound of a logit coordinate. */
    bool FromProposalTransform(unsigned parameter, double t, double& x) const;

    /**
     * Sum of log(dx/dt) over the transformed parameters at x (0 without any): the
     * Jacobian term of the acceptance of a local move. */
    double ProposalLogJacobian(const std::vector<double>& x) const;

    /**
     * Index of the first transformed parameter of x on a bound of its coordinate
     * (t = -inf or +inf), where a chain could never move; GetNParameters() if none. */
    unsigned FindProposalTransformBound(const std::vector<double>& x) const;

    /**
     * Width of t over the central 98% of the limits: the unit of factorized steps. */
    double ProposalTransformWidth(unsigned parameter) const;

    /**
     * Variance of t for x flat between the limits: the initial multivariate covariance. */
    double ProposalTransformVariance(unsigned parameter) const;

    /**
     * Range of the contiguous coordinate of a parameter with a disjoint flat
     * prior that lies within the parameter's limits: support outside them is
     * never accepted, so steps are scaled to the part inside. */
    std::pair<double, double> GetContiguousProposalRange(unsigned parameter) const;

    /**
     * Generate a new point using the Metropolis algorithm for all chains.
     * For manual stepping after MCMCInitialize(), it first sets up what the proposal
     * kind in use lacks: MCMCInitialize() sets scale factors for one kind only, and
     * SetProposeMultivariate() or SetPrecision() may switch the kind afterwards. Joint
     * proposals then start from the prior covariance, as at the start of a prerun, with
     * the default multiplier 2.38^2 / (free parameters) after a switch; factorized moves
     * after a switch start from widths derived from the priors, and drop the joint
     * covariance and transform, so that switching back starts the joint proposal over.
     * A proposal started over has no adaptation history: its update counts, including
     * those of a loaded proposal, are reset (GetPreRunStatus() still reports the updates
     * the warmup made). After a completed prerun, steps use the
     * trained joint proposal, if joint proposals are selected.
     * @return Whether proposed point was accepted (true) or previous point was kept (false). */
    bool GetNewPointMetropolis();

    /* Begin MPI MOD */
    /**
     * Generate a new point using the Metropolis algorithm for one chain.
     * @param chain chain index
     * @return Whether proposed point was accepted (true) or previous point was kept (false). */
    bool GetChosenNewPointMetropolis();

    /**
     * Generate a new point using the Metropolis algorithm for one chain, varying only one parameter's value.
     * @param chain Chain index
     * @param parameter Index of single parameter to update.
     * @return Whether proposed point was accepted (true) or previous point was kept (false). */
    bool GetChosenNewPointMetropolis(unsigned parameter);

    /**
     * Accept or rejects a point for a chain and updates efficiency.
     * @param chain chain index
     * @param parameter index of parameter to update efficiency for
     * @return Whether proposed point was accepted (true) or previous point was kept (false). */
    bool AcceptOrRejectPoint(unsigned parameter);
    /* End MPI MOD */
    
    /**
     * Fill marginalized distributions from a chain state*/
    void InChainFillHistograms(const ChainState& cs);

    /**
     * Fill marginalized distributions from all chain states*/
    void InChainFillHistograms();

    /**
     * Write a chain state to the tree */
    void InChainFillTree(const ChainState& cs, unsigned chain_number);

    /**
     * Write all chain states to the tree */
    void InChainFillTree();

    /**
     * Needs to be overloaded in the derived class.
     * @param parameters Parameter set to evaluate at.
     * @return natural logarithm of the function to map with MCMC */
    virtual double LogEval(const std::vector<double>& parameters) = 0;
    
    /* Begin MPI MOD */
    /**
     * Needs to be overloaded in the derived class.
     * @param parameters Parameter set to evaluate at.
     * @return natural logarithm of the APrioriProbability. */
    virtual double LogAPrioriProbability(const std::vector<double>& parameters) = 0;
    /* End MPI MOD */

    /**
     * Runs Metropolis algorithm.
     * @return Success of action. */
    bool Metropolis();

    /**
     * Runs a pre run for the Metropolis algorithm.
     * @return Success of action. */
    bool MetropolisPreRun();

    /**
     * Calculate R value of set of batches of samples---represented by
     * their means and variances, all batches containing the same
     * number of samples---according to Brooks & Gelman, "General
     * Methods for Monitoring Convergence of Iterative Simulations," (1988)
     * @param means Vector of means of sample batches.
     * @param variances Vector of variances of samples batches.
     * @param n Number of samples in each batch.
     * @param correctForSamplingVariability Flag to control correcting R value for initial sampling variability.
     * @return R value for set of batches of samples. */
    static double RValue(const std::vector<double>& means, const std::vector<double>& variances, unsigned n, bool correctForSamplingVariability = true);

    /**
     * Resets all containers used in MCMC and initializes starting points. */
    void MCMCInitialize();

    /**
     * User hook called from MCMCInitialize().
     *
     * MCMCUserInitialize() is called after all settings for the
     * upcoming MCMC run are fixed but before the initial point is
     * chosen and before any call to user methods such as
     * LogLikelihood() or LogAPrioriProbability() are
     * issued. MCMCUserInitialize() is useful for example to allocate
     * separate copies of objects within the user model, one per
     * chain, for thread safety.
     *
     * @note Any error inside MCMCUserInitialize() should be signaled via an exception. */
    virtual void MCMCUserInitialize()
    {}

    /**
     * Reset the MCMC variables. */
    virtual void ResetResults();

    /**
     * Interface allowing to execute arbitrary code for each iteration
     * of the MCMC while running the chains after applying the lag but
     * before filling histograms or the output tree.
     *
     * With Remarginalize(), there is no lag, and MCMCUserIterationInterface()
     * is called on every iteration before filling histograms.
     *
     * In both instances of use, CalculateObservables() has already been called.
     *
     * This function is not necessarily called for each call to the likelihood.
     * Its frequency is affected by the lag; and for the factorized proposal function,
     * it is called only after _all_ parameters have been updated.
     *
     * This method needs to be overloaded by the user to do anything.
     *
     * @note For uncertainty propagation, it is much more convenient BCObservable and CalculateObservables() */
    virtual void MCMCUserIterationInterface()
    {}

    /**
     * Interface allowing to execute arbitrary code for each new point
     * of the MCMC whether it is accepted or not. This method needs to be overloaded in the derived
     * class
     *
     * @note This method is called for every call to the likelihood.
     *
     * @param point point that was generated and checked
     * @param ichain index of the chain
     * @param accepted flag whether or not the point was accepted for the chain */
    virtual void MCMCCurrentPointInterface(const std::vector<double>& point, int ichain, bool accepted)
    {
        (void)point;
        (void)ichain;
        (void)accepted;
    }

    /**
     * Load parameters and observables from tree.
     * @param partree Tree holding parameter information.
     * @param loadObservables Flag for whether to also load observables. */
    void LoadParametersFromTree(TTree* partree, bool loadObservables = true);

    /**
     * Load MCMC parameters from parameter tree: nchains, proposal function type, scales
     * @param partree Tree holding parameter information. */
    void LoadMCMCParameters(TTree& partree);

    /**
     * Check parameter tree against model.
     * @param partree Tree of parameters to check against model.
     * @param checkObservables Flag for whether to check observables.
     * @return Whether tree's parameters match those of model. */
    virtual bool ParameterTreeMatchesModel(TTree* partree, bool checkObservables = true);

    /**
     * Load previous MCMC run.
     * @param filename Pathname of file containing model trees.
     * @param mcmcTreeName Name of tree inside file containing MCMC, empty string (default) loads [modelname]_mcmc.
     * @param parameterTreeName Name of tree inside file containing parameter list, empty string (default) loads [modelname]_parameters.
     * @param loadObservables Flag for whether to load observables from parameter list and MCMC trees. */
    void LoadMCMC(const std::string& filename, std::string mcmcTreeName = "", std::string parameterTreeName = "", bool loadObservables = true);

    /**
     * Load previous MCMC run.
     * @param mcmcTree Tree containing MCMC samples.
     * @param parTree Tree containing definition of parameters.
     * @param loadObservables Flag for whether to load observables. */
    void LoadMCMC(TTree* mcmcTree, TTree* parTree, bool loadObservables = true);

    /**
     * Check tree structure for MCMC tree.
     * @param tree MCMC Tree to check validity of.
     * @param checkObservables Flag for whether to check observables.
     * @return Validity of tree. */
    bool ValidMCMCTree(TTree* tree, bool checkObservables = true) const;

    /**
     * Check tree structure for parameter tree.
     * @param tree Parameter tree to check validity of.
     * @return Validty of tree. */
    bool ValidParameterTree(TTree* tree) const;

    /**
     * Close the root output file. */
    void CloseOutputFile();

    /**
     * Marginalize from TTree.
     * @param autorange Flag for automatically choosing variable ranges to. */
    virtual void Remarginalize(bool autorange = true);

    /**
     * Continue the marginalization already stored in another file. */
    void PrepareToContinueMarginalization(const std::string& filename, const std::string& mcmcTreeName = "", const std::string& parameterTreeName = "", bool loadObservables = true, bool autorange = true);

    /**
     * Update multivariate proposal function covariances.
     * @param a update control factor. */
    virtual bool UpdateMultivariateProposalFunctionCovariances(double a);

    /**
     * Update multivariate proposal function covariances. */
    virtual bool UpdateMultivariateProposalFunctionCovariances();

    /**
     * Calculate Cholesky decompositions needed for multivariate proposal function. */
    void CalculateCholeskyDecompositions();

    /**
     * Keep track of which chain is currently computed (within a thread).
     *
     * @warning Call this method only if you know what you are doing!
     */
    void UpdateChainIndex(int chain);

    /** @} */
    /* Begin MPI MOD */
    int procnum;
    /* End MPI MOD */

private:

    /**
     * Keep thread local variables private. */
    std::vector<ThreadLocalStorage> fMCMCThreadLocalStorage;

    /**
     * Ensure that there are as many storages as chains */
    void SyncThreadStorage();

    /**
     * Map thread ids to chains. Use vector instead of a map to avoid race
     * conditions (#258) and because it's more efficient. */
    typedef std::vector<unsigned> ChainIndex_t;
    ChainIndex_t fChainIndex;

    /**
     * Delete marginal histograms */
    void DeleteMarginals();

    /**
     * Clone marginal histograms from another BCEngineMCMC */
    void CloneMarginals(const BCEngineMCMC&);

protected:

    /**
     * Set whether to fill 2D histogram y vs x: positive indices for
     * parameters; negative for observables, starting at -1 and going
     * more negative---observable index = -(index+1).
     * @param x Index of variable for horizontal axis.
     * @param y Index of variable for vertical axis.
     * @param flag Whether to fill 2D histogram. */
    void SetFillHistogram(int x, int y, bool flag);

    /**
     * Print model summary to log. */
    virtual void PrintModelSummary() const;

    /**
     * Print best fit to log. */
    virtual void PrintBestFitSummary() const;

    /**
     * Get string summarizing best fit for single variable.
     * @param i Index of variable to summarize. */
    virtual std::string GetBestFitSummary(unsigned i) const;

    /**
     * Print marginalization to log. */
    virtual void PrintMarginalizationSummary() const;

    /**
     * Update Paramater TTree with scales and efficiencies. */
    void UpdateParameterTree();

    /**
     * return appropriate update interval
     * @param N total number of iterations to be accomplished.
     * @return Appropriate interval to output after. */
    unsigned  UpdateFrequency(unsigned N) const;

    /**
     * Name of the engine. */
    std::string fName;

    /**
     * Safe name of the engine for use in naming ROOT objects. */
    std::string fSafeName;

    /**
     * Parameter settings */
    BCParameterSet fParameters;

    /**
     * User-calculated Observables Set */
    BCObservableSet fObservables;

    /**
     * Number of Markov chains ran in parallel */
    unsigned fMCMCNChains;

    /**
     * The lag for the Markov Chain */
    unsigned fMCMCNLag;

    /**
     * The current iteration number. If not called within the running
     * of the algorithm, return -1. */
    int fMCMCCurrentIteration;

    /**
     * Number of iterations between scale adjustments and convergence
     * checks in pre-run. */
    unsigned fMCMCNIterationsPreRunCheck;

    /**
     * Number of iterations with individual parameter adjustment before starting the
     * multivariate proposal function. */
    unsigned fMCMCNIterationsPreRunFactorized;

    /**
     * Number of iterations between clearing of convergence stats in pre-run.*/
    unsigned fMCMCPreRunCheckClear;

    /**
     * Number of iterations needed for all chains to convergence
     * simultaneously */
    int fMCMCNIterationsConvergenceGlobal;

    /**
     * Maximum number of iterations for a Markov chain prerun */
    unsigned fMCMCNIterationsPreRunMax;

    /**
     * Number of iterations for a Markov chain run */
    unsigned fMCMCNIterationsRun;

    /**
     * Minimum number of iterations for the pre-run */
    unsigned fMCMCNIterationsPreRunMin;

    /**
     * Flag to write Markov chains to file */
    bool fMCMCFlagWriteChainToFile;

    /**
     * Flag to write pre run to file */
    bool fMCMCFlagWritePreRunToFile;

    /**
     * Output file for for writing MCMC Tree. */
    TFile* fMCMCOutputFile;

    /**
     * Output filename for for writing MCMC Tree. */
    std::string fMCMCOutputFilename;

    /**
     * Output file open option for for writing MCMC Tree. */
    std::string fMCMCOutputFileOption;

    /**
     * Lower limit for scale factors */
    double fMCMCScaleFactorLowerLimit;

    /**
     * Upper limit for scale factors */
    double fMCMCScaleFactorUpperLimit;

    /**
     * Scale factors for proposal functions.
     * First index is for the chain,
     * second index is for the parameters (if not using Multivariate proposal function). */
    std::vector<std::vector<double> > fMCMCProposalFunctionScaleFactor;
    /** Whether the scale factors hold joint-proposal multipliers (a covariance multiplier
     * in each chain's first entry) rather than factorized step widths (one relative width
     * per parameter). Set where the scale factors are initialized, and from the first
     * joint sweep on. Their length alone cannot tell: the factorized-first pre-run keeps
     * per-parameter vectors for its joint phase, and a single parameter gives length 1. */
    bool fMCMCProposalScaleFactorsJoint = false;

    /**
     * User-provided initial values of the scale factors of the factorized proposal function. */
    std::vector<double> fMCMCInitialScaleFactors;

    /**
     * Covariance matrices used in multivariate proposal functions. */
    std::vector<TMatrixDSym> fMultivariateProposalFunctionCovariance;

    /**
     * Cholesky decompositions for multivariate proposal function.
     * Index is over chain. */
    std::vector<TMatrixD> fMultivariateProposalFunctionCholeskyDecomposition;

    /**
     * Number of multivariate-proposal-function covariance updates performed. */
    unsigned fMultivariateCovarianceUpdates;

    /**
     * weighting parameter for multivariate-proposal-function covariance update. */
    double fMultivariateCovarianceUpdateLambda;

    /**
     * multivariate-proposal-function cholesky-decomposition nudge. */
    double fMultivariateEpsilon;

    /**
     * factor to multiply or divide scale factors by in adjusting multivariate-proposal-function scales. */
    double fMultivariateScaleMultiplier;

    /**
     * The intial position of each Markov chain. The length of the
     * vectors is equal to fMCMCNChains * fMCMCNParameters. First, the
     * values of the first Markov chain are saved, then those of the
     * second and so on */
    std::vector<std::vector<double> > fMCMCInitialPosition;

    /**
     * The minimum required efficiency for MCMC */
    double fMCMCEfficiencyMin;

    /**
     * The maximum allowed efficiency for MCMC */
    double fMCMCEfficiencyMax;

    /**
     * Variable which defines the initial position.
     * See enum MCMCInitialPosition for possible values. */
    BCEngineMCMC::InitialPositionScheme fInitialPositionScheme;

    /**
     * Maximum number of attempts to make to set the initial position. */
    unsigned fInitialPositionAttemptLimit;

    /**
     * Flag for using multivariate proposal function. */
    bool fMCMCProposeMultivariate;

    /**
     * Degree of freedom of Student's t proposal. If <= 0, use Gaussian proposal.
     */
    double fMCMCProposalFunctionDof;

    /**
     * The phase of the run. */
    BCEngineMCMC::Phase fMCMCPhase;

    /**
     * The current states of each Markov chain. */
    std::vector<ChainState> fMCMCStates;

    /**
     * Statistics for each Markov chain. */
    std::vector<BCEngineMCMC::Statistics> fMCMCStatistics;

    /**
     * Statistics across all Markov chains. */
    BCEngineMCMC::Statistics fMCMCStatistics_AllChains;

    /**
     * Per-chain parameter statistics in the proposal coordinates (contiguous
     * coordinates for disjoint flat priors, t for SetProposalTransform), used to learn
     * multivariate proposal covariances. Kept only when HasProposalCoordinates(); they follow every
     * reset of fMCMCStatistics through UpdateChainStatistics. */
    std::vector<BCEngineMCMC::Statistics> fMCMCProposalStatistics;

    /**
     * Proposal transforms by parameter name (SetProposalTransform), and as resolved to
     * parameter indices at the last MCMC initialization (empty: none). */
    std::map<std::string, ProposalTransform> fProposalTransformNames;
    std::vector<ProposalTransform> fProposalTransforms;

    /**
     * Update fMCMCStatistics[chain] and, when needed, fMCMCProposalStatistics[chain]
     * with the current state of the chain. */
    void UpdateChainStatistics(unsigned chain);

    /**
     * Covariance of the chain's samples in the proposal coordinates. */
    const std::vector<std::vector<double> >& GetProposalCoordinateCovariance(unsigned chain) const;

    /**
     * flag for correcting R value for initial sampling variability. */
    bool fCorrectRValueForSamplingVariability;

    /**
     * The R-value criterion for convergence of parameters */
    double fMCMCRValueParametersCriterion;

    /** The R-values for each parameter */
    std::vector<double> fMCMCRValueParameters;

    /**
     * Random number generator */
    TRandom3 fRandom;

    /**
     * Vector of 1D marginalized distributions */
    std::vector<TH1*> fH1Marginalized;

    /**
     * Vector of 2D marginalized distributions. */
    std::vector<std::vector<TH2*> > fH2Marginalized;

    /**
     * Vector of pairs of indices for which 2D histograms should be
     * stored. a negative index indicates an observable, with
     * observable zero as -1, observable one as -2, etc. */
    std::vector<std::pair<int, int> > fRequestedH2;

    /**
     * The tree containing the Markov chains.*/
    TTree* fMCMCTree;

    /**
     * flag for whether MCMC Tree successfully loaded.*/
    bool fMCMCTreeLoaded;

    /**
     * flag for whether to reuse MCMC Tree's observables. */
    bool fMCMCTreeReuseObservables;

    /**
     * MC state object for storing into tree */
    ChainState fMCMCTree_State;

    /**
     * Chain number for storing into tree */
    unsigned int fMCMCTree_Chain;

    /**
     * The tree containing the parameter information.*/
    TTree* fParameterTree;

    /**
     * Vector of local modes. */
    std::vector<double> fLocalModes;

    /**
     * A BCH1D (with no histogram) for storing BCH1D drawing options. */
    BCH1D fBCH1DdrawingOptions;

    /**
     * A BCH2D (with no histogram) for storing BCH2D drawing options. */
    BCH2D fBCH2DdrawingOptions;

    /**
     * flag for rescaling of histograms after pre-run. */
    bool fRescaleHistogramRangesAfterPreRun;

    /**
     * factor for enlarging range of histograms when rescaling. */
    double fHistogramRescalePadding;

    /** Storage for plot objects with proper clean-up */
    mutable BCAux::BCTrash<TObject> fObjectTrash;

    struct ParallelTemperingState {
        std::vector<double> temperatures;
        unsigned swap_interval;
        unsigned exchange_round;
        std::vector<unsigned long long> attempts, accepts;
        std::vector<unsigned long long> ladder_attempts, ladder_accepts;
        std::vector<unsigned> replica_ids, journey_stage;
        std::vector<unsigned long long> round_trips, journey_start, trip_sweeps, min_trip_sweeps, max_trip_sweeps;
        unsigned tree_replica;

        ParallelTemperingState() : swap_interval(10), exchange_round(0), tree_replica(0) {}
    };
    ParallelTemperingState fPT;
    struct PTTemperatureTuning {
        bool enabled = false;
        unsigned initial_sweeps = 1000, rounds = 4, next_sweep = 0, batch_sweeps = 0;
        double damping = 0.5;
        std::string output;
        std::vector<double> rejection_sum;
        std::vector<unsigned long long> observations;
    } fPTTuning;
    void ValidatePTTemperatureAdaptation(const std::vector<double>& temperatures) const;
    void InitializePTTemperatureAdaptation();
    void RecordPTTemperatureRejections();
    bool UpdatePTTemperatures();
    void WritePTTemperatureUpdate(const std::vector<double>& old, const std::vector<double>& rejections,
                                   double damping, bool initial = false) const;
    void WritePTTemperatureConfiguration() const;
    struct PTReseeding {
        bool enabled = false;
        double threshold = 10.;
        unsigned min_swap_attempts = 20;
        std::string output;
        // Per-ladder exchange counters at the last examination of each pair.
        std::vector<unsigned long long> base_attempts, base_accepts;
    } fPTReseed;
    struct ChainReseeding {
        bool enabled = false;
        double threshold = 2.;
        unsigned patience = 3, max_per_chain = 1;
        int last_check = 0;
        std::vector<unsigned> stuck_checks, reseeds;
        std::vector<double> last_log_likelihood;
    } fChainReseed;
    struct IntervalJumpPhase {
        std::string name;
        unsigned long long sweeps = 0;
        std::vector<IntervalJumpCounts> counts; // [temperature slot * NParameters + parameter]
    };
    struct IntervalJumping {
        bool enabled = false;
        double probability = 0.1;
        unsigned max_block = 1;
        IntervalJumpMap map = kIntervalJumpMirror;
        std::string output, path; // path: resolved at initialization
        std::vector<unsigned> parameters; // eligible free parameters
        // Per eligible parameter: the prior intervals overlapping its limits, sorted.
        std::vector<std::vector<std::pair<double, double> > > intervals;
        std::vector<IntervalJumpPhase> phases; // current phase last
        bool active = false;
    } fIntervalJumps;
    /** Eligible parameters and their target intervals; throws for unsupported layouts. */
    void FindIntervalJumpParameters(std::vector<unsigned>& parameters,
                                    std::vector<std::vector<std::pair<double, double> > >& intervals) const;
    void InitializeIntervalJumps();
    void BeginIntervalJumpPhase(const std::string& phase);
    void EndIntervalJumpPhase();
    /** One interval-jump step for every replica (called once per sweep). */
    void ProposeIntervalJumps();
    void ProposeIntervalJumpsInPhase(IntervalJumpPhase& phase);
    /** Evaluate the thread-local proposals of the `pending` chains with the MPI protocol
     * of AcceptOrRejectPoint (`code`: evaluation code per chain) and accept each with the
     * Metropolis ratio of its tempered target plus log_jacobian[c] (all 0 if empty). For
     * every chain, in the order of `pending`: done(c, finite, accepted, log ratio; nan
     * unless finite), then the PT diagnostics of an accepted jump and
     * MCMCCurrentPointInterface(). */
    void EvaluateJumpProposals(const std::vector<unsigned>& pending, const std::vector<double>& code,
                               const std::vector<double>& log_jacobian,
                               const std::function<void(unsigned, bool, bool, double)>& done);
    struct ModeJumpPhase {
        std::string name;
        unsigned long long sweeps = 0;
        std::vector<ModeJumpCounts> counts;         // [(slot * K + from) * K + to]
        std::vector<ModeOccupancyCounts> occupancy; // [slot * (K + 2) + mode]; K: no dart, K + 1: several
    };
    struct ModeJumping {
        bool enabled = false;
        double probability = 0.1, radius = 0.;
        std::vector<std::string> names;   // library parameters
        std::vector<ModeJump> modes;
        std::vector<ModeJumpIntervals> intervals; // empty, or per parameter (empty: no gaps)
        ModeJumpRegions regions = kModeJumpExclusive;
        std::vector<double> log_det;      // per mode: log |det L_k|
        std::vector<unsigned> parameters; // indices of `names` in this engine
        std::string output, occupancy_output; // set by SetModeJumpOutput()
        bool output_set = false;
        std::string path, occupancy_path;     // resolved at initialization
        std::vector<ModeJumpPhase> phases;    // current phase last
        bool active = false;
    } fModeJumps;
    /** Check a library; throws std::invalid_argument. Returns log |det L_k| per mode. */
    static std::vector<double> CheckModeJumpLibrary(const std::vector<std::string>& parameters,
                                                    const std::vector<ModeJump>& modes, double radius,
                                                    const std::vector<ModeJumpIntervals>& intervals);
    /** Indices of the library parameters in this engine; throws std::invalid_argument for
     * unknown or fixed parameters, and for intervals unlike those of the parameter's
     * BCDisjointFlatPrior. */
    std::vector<unsigned> FindModeJumpParameters(const std::vector<std::string>& names,
                                                 const std::vector<ModeJumpIntervals>& intervals) const;
    /** Library coordinates y of the library parameters of x; false if one lies in a gap. */
    bool ModeJumpCoordinates(const std::vector<double>& x, std::vector<double>& y) const;
    void InitializeModeJumps();
    void BeginModeJumpPhase(const std::string& phase);
    void EndModeJumpPhase();
    /** One mode-jump step for every replica (called once per sweep). */
    void ProposeModeJumps();
    void ProposeModeJumpsInPhase(ModeJumpPhase& phase);
    struct GapFillPhase {
        std::string name;
        unsigned long long sweeps = 0;
        std::vector<GapFillCounts> counts; // per temperature index
    };
    struct GapFilling {
        std::vector<double> weights;      // per temperature index; empty: disabled
        std::vector<std::string> names;   // requested parameters; empty: every eligible one
        std::vector<unsigned> parameters; // filled free parameters
        // Per filled parameter: the prior intervals overlapping its limits, sorted.
        std::vector<std::vector<std::pair<double, double> > > intervals;
        std::string output, path; // path: resolved at initialization
        std::vector<GapFillPhase> phases; // current phase last
        bool active = false;
    } fGapFill;
    /** Parameters filled for the requested names (empty: every eligible one) and their
     * intervals; throws std::invalid_argument for unknown or unsupported names. */
    void FindGapFillParameters(const std::vector<std::string>& names, std::vector<unsigned>& parameters,
                               std::vector<std::vector<std::pair<double, double> > >& intervals) const;
    void InitializeGapFill();
    void BeginGapFillPhase(const std::string& phase);
    void EndGapFillPhase();
    /** Count the replicas with coordinates inside gaps (called once per sweep). */
    void RecordGapFillSweep();
    /** log(weight) of the chain's temperature index; -inf for weight 0. */
    double GapFillLogWeight(unsigned chain) const;
    /** MPI evaluation code of point x for chain: 1 (LogEval), kGapFillEvaluation
     * (likelihood alone) or 0 (no evaluation, rejected: inside a gap at weight 0, or
     * zero prior for another reason). Selects the chain (UpdateChainIndex) before it
     * calls the prior, so that a prior using GetCurrentChain() sees its own replica. */
    double GapFillEvaluationCode(unsigned chain, const std::vector<double>& x);
    /** Prior, likelihood and posterior of x for chain from the value returned for `code`.
     * Selects the chain before it calls the prior, as GapFillEvaluationCode(). */
    void GapFillSplit(unsigned chain, const std::vector<double>& x, double code, double value,
                      double& prior, double& likelihood, double& probability);
    /** Change of the log prior of state x moved from chain `from` to chain `to`. */
    double GapFillPriorShift(const std::vector<double>& x, unsigned from, unsigned to) const;
    /** Log Metropolis ratio for exchanging the states of slots a and b (adjacent
     * temperature indices, same ladder): the tempered likelihood difference plus the
     * gap-filling prior shifts, returned in shift_a (state of a moved to b) and shift_b.
     * Shared by the exchanges and the temperature-adaptation estimate, so that both
     * use the same ratio. */
    double PTSwapLogRatio(unsigned a, unsigned b, double& shift_a, double& shift_b) const;
    /** Evaluate the chain's thread-local point at MCMC initialization. */
    void EvaluateInitialPoint(unsigned chain);
    /** Loaded starting positions: move coordinates inside a gap that this run does
     * not fill at that slot to the nearest edge of an adjacent interval. */
    void FoldLoadedGapPositions(std::vector<std::vector<double> >& positions) const;
    void InitializePreRunReseeding();
    unsigned ReseedStuckReplicas();
    unsigned ReseedStuckChains();
    void CopyReplicaState(unsigned source, unsigned target);
    void WriteReseedEvent(const char* kind, unsigned target, unsigned source, double before, double gap,
                          double limit, unsigned long long attempts, unsigned long long accepts,
                          unsigned stuck_checks, bool cascade) const;
    void ExchangeReplicas();
    void UpdateReplicaJourneys();
    /** Phase boundaries keep replica identities (keep_replica_ids=true) so traces
     * and trees follow the same configurations; only counters and journeys restart. */
    void ResetReplicaExchangeStatistics(bool keep_replica_ids = false);

    struct PTDiagnosticSlot {
        unsigned long long attempts[2], accepted[2], invalid[2], nonfinite[2];
        std::vector<unsigned> regions;
        std::vector<unsigned long long> occupancy, local_changes, swap_changes;
        PTDiagnosticSlot() { ClearMoves(); }
        void ClearMoves() {
            for (unsigned i = 0; i < 2; ++i) attempts[i] = accepted[i] = invalid[i] = nonfinite[i] = 0;
        }
    };
    struct PTDiagnosticState {
        std::string prefix, phase;
        unsigned checkpoint_sweeps, trace_sweeps;
        bool initialized, active;
        unsigned long long sweep, window_start, block;
        unsigned nregions, ntransitions;
        std::vector<PTDiagnosticPartition> partitions;
        std::vector<unsigned> region_offsets, transition_offsets, scratch, departure_regions;
        std::vector<PTDiagnosticSlot> slots;
        std::vector<unsigned long long> swap_attempts, swap_accepts, trip_regions;
        PTDiagnosticState() : checkpoint_sweeps(1000), trace_sweeps(100), initialized(false), active(false),
            sweep(0), window_start(0), block(0), nregions(0), ntransitions(0) {}
    };
    PTDiagnosticState fPTDiagnostics;
    void BeginPTDiagnostics(const std::string& phase);
    void EndPTDiagnostics();
    void FinishPTDiagnosticsSweep();
    void RecordPTDiagnosticLocalMove(unsigned slot, bool multivariate, bool valid, bool finite, bool accepted);
    void RecordPTDiagnosticSwap(unsigned a, unsigned b, bool accepted);
    void RecordPTDiagnosticRoundTrip(unsigned replica, unsigned cold_slot);
    void RecordPTDiagnosticReseed(unsigned source, unsigned target);
    /** Region labels after an accepted interval jump (counted as a local change). */
    void RecordPTDiagnosticJump(unsigned slot);
    void ClassifyPTDiagnosticState(const std::vector<double>& parameters, std::vector<unsigned>& labels) const;
    void FlushPTDiagnostics(bool complete);
    void WritePTDiagnosticTrace();

    struct WarmupControl {
        PreRunPolicy policy = kPreRunLegacy;
        unsigned settling_sweeps = 1000;
        ScaleAdaptation scale_adaptation = kScaleLegacy;
        double scale_target = 0.25, scale_gain = 2., scale_decay = 0.6;
        bool fixed_kernel = false;
        std::string output;
        PreRunStatus status;
    } fWarmup;
    // Joint proposals, if selected, except during a prerun's factorized phase. Once the
    // prerun's adaptation is complete the sweep counter no longer tells: settling and
    // manual steps after MetropolisPreRun() count from zero again.
    bool UseMultivariateProposal() const {
        return fMCMCProposeMultivariate && (fMCMCPhase == kMainRun || fWarmup.fixed_kernel ||
            fWarmup.status.adaptation_complete || fMCMCCurrentIteration >= int(fMCMCNIterationsPreRunFactorized));
    }
    void ResetPreRunStatus();
    struct ScaleUpdateResult { bool all_efficient = true, adjustable = false, changed = false; };
    ScaleUpdateResult UpdateSmoothProposalScales(bool joint);
    void RecordPreRunEfficiencies(bool settling, bool joint);
    void RunFixedProposalWarmup(unsigned sweeps);
    void UpdatePreRunStatusOutput() const;

    struct ProposalCacheSettings {
        std::string input, output;
        unsigned warmup;
        bool loaded;
        bool optimized_ladder;
        bool resume_adaptation = false;
        bool resume_rvalue_history = false;
        unsigned long long prior_factorized_updates = 0, prior_joint_updates = 0;
        ProposalCacheSettings() : warmup(1000), loaded(false), optimized_ladder(false) {}
    };
    /** Smooth-scale updates of the proposal in use, made in this run. With the loaded
     * proposal's prior counts they set the gain of further updates, and they are saved with
     * the proposal. The warmup status counts every update of the run instead: the two
     * differ once a manual switch of proposal kind starts a proposal over. */
    struct ProposalScaleUpdates {
        unsigned long long factorized = 0, joint = 0;
    } fProposalScaleUpdates;
    ProposalCacheSettings fProposalCache;
    void InitializeFromProposalFunction();
    void InitializeProposalCovariances();
    /** Scale factors as at MCMC initialization: one covariance multiplier per chain for
     * joint proposals, else one relative step width per parameter. With use_initial false
     * the initial scale factors (SetInitialScaleFactors()) are ignored, for a switch of
     * proposal kind after initialization: they were applied to the other kind. */
    void InitializeProposalScaleFactors(bool joint, bool use_initial = true);
    /** Forget the adaptation of a proposal being replaced: covariance and smooth-scale
     * update counts, also those inherited from a loaded proposal. The warmup status keeps
     * its counts, a report of the updates made. */
    void ResetProposalAdaptationHistory();
    /** Before a sweep: set up what the proposal kind used now lacks (manual stepping, or
     * a switch of kind after initialization); throws if the chain count changed. */
    void PrepareProposalFunction();

    struct RValueHistory {
        unsigned long long samples = 0;
        bool correct_for_sampling_variability = false;
        // One row per cold chain. m2 is the sum of squared deviations from mean.
        std::vector<std::vector<double>> mean, m2;
    };
    RValueHistory fRValueHistory;     ///< Last diagnostic, preserved through production.
    RValueHistory fRValueHistoryBase; ///< Prior draws in the current diagnostic window.
    void ReportPreviousRValues();
    void UpdateRValueHistory();
    void ClearRValueHistory();
    static double CalculateRValue(const std::vector<double>& means, const std::vector<double>& variances,
                                  unsigned long long n, bool correctForSamplingVariability);


};

// ---------------------------------------------------------

#endif
