#ifndef CLUSTERING_CONSTANTS_H
#define CLUSTERING_CONSTANTS_H

// ---------------------------------------------------------------------------
// clustering_constants.h
//   Central repository for all compile-time constants, enums, and small
//   utility functions shared across the analysis.  Everything lives inside
//   the MyUtl namespace so that name collisions with ROOT globals are
//   avoided.  Sections:
//     1. Debug flag
//     2. Plot colour palette
//     3. Event / track selection cuts
//     4. Histogram axis ranges and fold values
//     5. Score struct + SCORE_REGISTRY
//     6. FitParamFields enum + string converter
//     7. folded() helper
// ---------------------------------------------------------------------------

#include "clustering_includes.h"

namespace MyUtl {

  // ---------------------------------------------------------------------------
  // 1. Debug flag
  //   Set to true to enable verbose per-event stdout logging throughout the
  //   analysis.  Compiled out entirely when false (no runtime cost).
  // ---------------------------------------------------------------------------
  const bool DEBUG = false  ;
  // ---------------------------------------------------------------------------
  // 2. Plot colour palette
  //   Eleven colours drawn from ROOT's P10 and P6 palettes.  COLORS is the
  //   ordered vector used when cycling through scores or histogram slices.
  // ---------------------------------------------------------------------------
  const Color_t C01 = kP10Blue  ;
  const Color_t C02 = kP10Red   ;
  const Color_t C03 = kP10Yellow;
  const Color_t C04 = kP10Violet;
  const Color_t C05 = kP10Cyan  ;
  const Color_t C06 = kP10Brown ;
  const Color_t C07 = kP10Orange;
  const Color_t C08 = kP10Green ;
  const Color_t C09 = kP10Ash   ;
  const Color_t C10 = kP10Gray  ;
  const Color_t C11 = kP6Blue   ;
  const std::vector<Color_t> COLORS = {C01, C02, C03, C04, C05, C06,
                                       C07, C08, C09, C10, C11};  

  // ---------------------------------------------------------------------------
  // 3. Event / track selection cuts
  //   All kinematic and association thresholds used by the event selection
  //   and track clustering pipeline.  Changing a cut here propagates
  //   automatically to every function that references these constants.
  // ---------------------------------------------------------------------------
  const int    MIN_JETS           = 2;     // min n jets
  const int    MIN_PASSPT_JETS    = 2;     // min n jets >30 GeV
  const int    MIN_PASSETA_JETS   = 1;     // min n forward jets >30GeV
  const int    MIN_CLUSTER_TRACKS = 0;     // min tracks required to select a cluster
  const int    MIN_NHS_TRACK      = 2;     // testing only
  const int    MAX_NHS_TRACK      = 6;     // testing only
  // The VBS candidate pair (BranchPointerWrapper::calcLeadingVbsPair, since
  // 2026-11-17): the two highest-pT jets with pT > MIN_JET_PT, not lepton-
  // overlap-removed and |eta| < MAX_ABS_ETA_JET, required in opposite
  // hemispheres -- no fallback to another pair when the leading two are on one
  // side. Before that date it was the largest-m_jj opposite-hemisphere pair of
  // pT-passing jets at any |eta|, and EVERY number in the VBS_JET_D_ETA /
  // VBS_JET_MJJ comments below (and on VBS_FWD_ETA_MAX) was measured with that
  // old pair. They are kept as the history behind the defaults, not as
  // statements about the current pair.
  //
  // VBS candidate-pair |Deta| requirement. RUNTIME-SETTABLE (inline, not const)
  // via --vbs-deta=<x>; see resolveSelection() in sample_config.h.
  //
  // Why it is a knob and not a constant: this is a VBS *topology* requirement, and
  // Z+jets has no VBS topology. Applied to Z+jets it removes 87% of everything
  // surviving the lepton selection (520,126 -> 67,184 out of 3M), and it keeps the
  // events that happen to present two >30 GeV reco jets in opposite hemispheres at
  // |Deta| >= 3 with NO truth-HS matching -- which at this pileup level
  // preferentially selects events where that pair involves a PILEUP jet, since a
  // genuine Z+jets event rarely supplies one. That is precisely the pathology the
  // timing study is trying to measure, so it has to be possible to run with and
  // without the cut rather than assume it is neutral.
  //
  // DEFAULT IS NOW 0 (no requirement), changed 2026-08-26. The cut was never
  // shown to help: vbs_mjj_diag measured it purity-NEUTRAL on VBF (57.1% ->
  // 57.2%) and purity-NEGATIVE on Z+jets (2.69% -> 2.51%) and dijet (40.1% ->
  // 35.0%), i.e. on two samples out of three it actively admits more
  // pileup-legged candidate pairs than it removes. m_jj does the same job
  // better everywhere (see VBS_JET_MJJ below), so the topology requirement is
  // now carried by mass alone.
  //
  // 0 disables the |Deta| test only. passJetPtCut still requires the jet-pT
  // and forward-jet counts, so this is "still a forward-jet event, not forced
  // into a VBS topology" -- not "no topology selection at all".
  const  double VBS_JET_D_ETA_DEFAULT = 0.0;
  inline double VBS_JET_D_ETA         = VBS_JET_D_ETA_DEFAULT;
  // VBS candidate-pair m_jj requirement. RUNTIME-SETTABLE (inline, not const)
  // via --vbs-mjj=<x>; see resolveSelection() in sample_config.h.
  //
  // Measured against |Deta| by vbs_mjj_diag
  // (util/vbs_mjj_diag.cxx) measured both variables against the same
  // candidate-pair truth-HS-match denominator on all three samples. Findings
  // that motivated making this the default topology requirement in place of
  // |Deta|:
  //   - |Deta| >= 3 (the current default) is purity-neutral on VBF (57.1% ->
  //     57.2%) but purity-NEGATIVE on Z+jets (2.69% -> 2.51%) and dijet
  //     (40.1% -> 35.0%) -- it preferentially admits pileup-legged pairs on
  //     both, the pathology documented on VBS_JET_D_ETA above.
  //   - m_jj is at-least-as-good at matched HS efficiency everywhere (VBF
  //     +1.2pp, dijet +8.7pp) but does NOT fix Z+jets (+0.2pp vs the 2.69%
  //     no-cut baseline) -- there is essentially no genuine forward VBS
  //     topology in Z+jets for either kinematic variable to select for
  //     (1,872 genuine pairs out of 2M events processed).
  //   - Neither variable is monotonic in purity: m_jj peaks around 600-800
  //     GeV in VBF/dijet and degrades above ~2 TeV (a far-forward pileup jet
  //     manufactures a large mass); |Deta| degrades past ~4-5 similarly.
  // In short: swapping in m_jj is a real but sample-dependent improvement,
  // not a fix for the underlying issue that neither reco-jet kinematic
  // variable enforces the candidate pair actually being hard-scatter -- it is
  // the better of two imperfect proxies, which is why it is the default and
  // why it stays tunable. See
  // isJetTruthHS (clustering_structs.h) for the one thing that does, at
  // truth level.
  //
  // DEFAULT IS NOW 200 GeV, changed 2026-08-26 -- m_jj replaces |Deta| as the
  // topology requirement, for the reasons tabulated above.
  //
  // 200 is a deliberately CONSERVATIVE baseline, not the purity optimum: the
  // same diagnostic puts the peak nearer 600-800 GeV on VBF/dijet. It is set
  // low so the baseline costs little efficiency, and left tunable via
  // --vbs-mjj= so a study that wants the purer working point can ask for it
  // without a rebuild. Anything above ~2 TeV degrades again (a far-forward
  // pileup jet manufactures a large mass).
  const  double VBS_JET_MJJ_DEFAULT = 200.0;
  inline double VBS_JET_MJJ          = VBS_JET_MJJ_DEFAULT;
  // Bind the extended track-quality and vertex-fit branches (Track_recoVtx_idx,
  // Track_chi2, the pixel/SCT hit counts, ...). OFF by default and set true only
  // by util/export_training_data: those branches are not needed by the
  // clustering or RpT analyses, and binding a branch a sample does not carry
  // makes TTreeReader fail at read time. Keeping it opt-in means a sample
  // missing them breaks only the exporter, not every executable.
  inline bool EXTENDED_BRANCHES = false;

  // Branch names present in the sample being read. Populated once by the
  // caller (see export_training_data) from the first file of the chain;
  // EMPTY means "assume everything is present", so nothing that does not
  // populate it changes behaviour.
  //
  // This is not defensive programming for its own sake: the productions differ.
  // The local VBF ntuple carries 241 branches, the grid samples 183-195, and
  // Track_btagIp_* is absent from EVERY grid sample. Binding it unconditionally
  // fails at read time, which would have taken out all 152 export jobs.
  inline std::set<std::string> AVAILABLE_BRANCHES;
  inline bool hasBranch(const char* n) {
    return AVAILABLE_BRANCHES.empty() || AVAILABLE_BRANCHES.count(n) > 0;
  }

  const double MIN_JET_PT         = 30.0;  // self explanatory
  const double MAX_VTX_DZ         = 2.0;   // max error for reco HS vertex z
  const double MIN_HGTD_ETA       = 2.38;  // HGTD Min eta
  const double MAX_HGTD_ETA       = 4.0;   // HGTD Max eta
  const double MIN_ABS_ETA_JET    = 2.38;  // "forward" jet min eta
  const double MAX_ABS_ETA_JET    = 4.00;  // "forward" jet max eta (HGTD acceptance)

  // VBS_FWD_ETA_MAX -- "forward" for TOPOLOGY, deliberately unbounded.
  //
  // MAX_ABS_ETA_JET above is HGTD ACCEPTANCE: it answers "can timing act on
  // this jet". VBS region membership was using the same number to answer a
  // different question -- "is this a forward tagging jet" -- and the two are
  // not the same question. The pair picker of the time (calcBestVbsPair,
  // replaced 2026-11-17) maximised m_jj, and m_jj ~ cosh(dEta), so the
  // winning pair systematically held the most forward jet in the event;
  // capping "forward" at 4.00 made every such pair land in neither zone and
  // fall through to "Other".
  //
  // Since 2026-11-17 the pair (calcLeadingVbsPair) only takes jets with
  // |eta| < MAX_ABS_ETA_JET, so no pair leg sits past 4.00 and this window
  // classifies the PAIR exactly as MAX_ABS_ETA_JET would. It is kept so that
  // "forward" stays a topology statement wherever it is applied, and so the
  // measurement below, made with the old pair, keeps its context.
  //
  // Measured (vbs_region_diag, m_jj >= 500, |dEta| >= 2.5, old pair): on Z+jets the
  // status quo put 92.51% of pairs in Other and only 5.85% in R1+R2, with the
  // chosen pair's more-forward leg sitting at a median |eta| of 4.17 -- i.e.
  // just outside. Unbounding forward moves that to 11.32% (R1 2.39 -> 5.94,
  // R2 3.46 -> 5.38). VBF 9.35 -> 22.01, dijet 15.30 -> 29.96.
  //
  // THE COST under the old pair, stated plainly: a leg past |eta| 4.00 is
  // outside HGTD, so region membership became a statement about EVENT
  // TOPOLOGY, not a promise that timing can act on both legs. With the
  // leading-jet pair both legs are inside 4.00 again, so for the pair the two
  // readings coincide once more.
  //
  // rpt_v5_hist deliberately does NOT use this -- it passes its own
  // JET_ETA_MIN/JET_ETA_MAX because it fills an R_pT histogram FOR each leg,
  // and an untimeable leg would enter the timed scenarios as its ITk-only
  // value and dilute the R1 rejection. See the note at its classifyVbsRegion
  // call.
  const double VBS_FWD_ETA_MAX    = 1e9;   // "forward" jet max eta, TOPOLOGY
  const double MIN_ABS_ETA_TRACK  = 2.38;  // "forward" track min eta 
  const double MAX_ABS_ETA_TRACK  = 4.00;  // "forward" track max eta
  const double MIN_TRACK_PT       = 1.0;   // clustered track_pt > 1.0 GeV
  const double MAX_TRACK_PT       = 30.0;  // clustered track_pt < 30.0 GeV
  const double MIN_TRACK_PT_COUNT = 1.0;   // track_pt > 1.0 GeV for histgramming
  const double PASS_SIGMA         = 60.0;  // Pass threshold for efficiency (ps)
  // The spread of a collision's time around the bunch crossing (t = 0), the same
  // for the hard scatter and every pileup vertex (local VBF truth: t_HS RMS 175.4,
  // t_PU RMS 175.0, both centred on 0). Collisions are independent, so a pileup
  // vertex sits sqrt(2) x 175 = 247.5 ps from t_HS (measured 247.6). Idealised
  // pileup times are therefore drawn as Gaus(0, PILEUP_SMEAR), not around t_HS,
  // which put ~40% too much pileup within 60 ps of the hard scatter (vt-asv).
  const double PILEUP_SMEAR       = 175.0; // ps, collision-time spread about t = 0

  const double MAX_TRK_VTX_SIG    = 3.0;   // Pileup removal sigma
  const double MAX_NSIGMA         = 3.0;   // how close a track can be to PV
  const double DIST_CUT_CONE      = 3.0;   // Distance cut for cone clustering
  const double DIST_CUT_SIMUL     = 3.0;   // Distance cut for simul. clustering
  const double DIST_CUT_ITER      = 3.0;   // Distance cut for iterative clustering
  const double DIST_CUT_T_REFINED = 2.0;   // Re-clustering distance cut for JET_T_REFINED (WAVES_RECLUST)
  const double WAVES_DR_FLOOR    = 0.05;  // Minimum ΔR for WAVeS 1/ΔR weight (prevents divergence)
  const double LEPTON_JET_DR      = 0.5;   // ΔR(lepton, jet) overlap-removal cone (Z+jets only)
  const double LEPTON_MIN_PT       = 20.0;  // GeV — min pT for a selected lepton (Z+jets only)
  // Lepton–jet overlap removal switch. Runtime (not compile-time) so it can be
  // driven from the resolved --sample: set true only for Z+jets in each main()
  // right after resolveSample() (mirrors SAMPLE_NAME/OUTPUT_DIR). When true,
  // BranchPointerWrapper binds Track_leptonID and every jet loop skips reco jets
  // within LEPTON_JET_DR of a flagged lepton track; when false (vbf/dijet/local)
  // the branch is never bound and the removal is a no-op, so behaviour is
  // bit-for-bit unchanged on those samples.
  inline bool  OVERLAP_REMOVAL   = false;
  // Overlap-removal behavior when a Z+jets event has a lepton–jet overlap:
  //   REMOVE_JETS — drop only the overlapping reco jet(s), keep the event.
  //   SKIP_EVENT  — veto the whole event if any lepton–jet overlap exists.
  // Runtime so both can be produced without a recompile. Only consulted when
  // OVERLAP_REMOVAL is true (i.e. Z+jets); a no-op on vbf/dijet/local.
  enum class OverlapMode { REMOVE_JETS, SKIP_EVENT };
  inline OverlapMode OVERLAP_MODE = OverlapMode::REMOVE_JETS;
  const int    CONE_ITER_K        = 3;     // Top cone clusters to refine; used only by util/scratch/cone_iter_k_sweep.cxx
  const double TRUTH_PULL_CUT     = 3.0;   // |pull| < cut keeps track as truth-matched
  // z0 significance uses the track's RAW z0 covariance: |z0 - z_vtx| / sqrt(var_z0).
  // Until 2026-11-16 var_z0 was inflated by Z0_VAR_INFLATION = 1.15^2 (a 2026-06-15
  // z0-pull diagnostic, width ~1.15 in every eta bin), so every quoted "N sigma" before
  // then is 1.15 N sigma of the raw covariance (the t0 input's 2.5 -> 2.875, the HS-track
  // count's 3 -> 3.45). Removed by the user as a non-standard convention that outside
  // readers cannot reproduce. Impact on local VBF: WAVeS core fraction unchanged
  // (92.71 -> 92.72%), TRKPTZ +0.20 points, forward-HS-track count 9.16 -> 8.99 on average.

  // ── Alternative track-to-vertex association: the R_pT parameterization ────
  // getNewDzpara is an empirical parameterization of the observed |z0 - z_vtx|
  // spread (mm) -- a 6th-order polynomial in |eta| with pT-binned coefficients --
  // ported verbatim from the reference R_pT study (util/myJet_ana_fr.C) via
  // util/rpt_v5_hist.cxx, where it already governs FORWARD track-to-jet-vertex
  // association.
  //
  // Using it here is domain-safe in a way it is NOT in rpt_v5's central region:
  // getAssociatedTracks cuts on MIN_HGTD_ETA < |eta| < MAX_HGTD_ETA before
  // anything else, so the clustering only ever sees forward tracks -- exactly
  // the range this fit was derived in. (Centrally it returns sigma_z0 = 31 um at
  // eta = 0, several times tighter than ITk truly delivers; that is why rpt_v5
  // uses a plain z0-significance cut there instead.)
  //
  // It also removes an inconsistency: today the tracks that BUILD t0 and the
  // tracks that COUNT toward R_pT are associated by two different rules.
  //
  // Measured on local VBF forward tracks (pT/eta/quality-selected): the
  // parameterization keeps ~9% fewer tracks than significance < 2.5 (194k vs
  // 214k) for a HS purity of 27.8% vs 25.4%, at a HS recall of 74.9% vs 75.6% --
  // i.e. it sheds pileup at nearly constant hard-scatter efficiency.
  //
  // The pT bins are half-open on the low side and the <=1.5 bin catches
  // everything below, matching the original's if-chain exactly (no else-if, so a
  // value landing on a boundary takes the LAST matching branch). Preserved
  // deliberately rather than "cleaned up" -- changing it would silently shift
  // which coefficients boundary-pT tracks get.
  inline double getNewDzpara(double eta, double pt) {
    eta = std::abs(eta);
    double p[7] = {0, 0, 0, 0, 0, 0, 0};
    auto set = [&p](const double (&src)[7]) { std::copy(src, src + 7, p); };

    if (pt <= 1.5) {
      static const double c[7] = { 0.0314036, 0.790955, -2.65987, 3.62073, -2.18228, 0.614866, -0.0634521 };
      set(c);
    }
    if (pt > 1.5 && pt <= 2.5) {
      static const double c[7] = { 0.0229273, 0.540101, -1.80727, 2.45187, -1.47382, 0.414345, -0.0426769 };
      set(c);
    }
    if (pt > 2.5 && pt <= 5.0) {
      static const double c[7] = { 0.0163773, 0.345112, -1.14474, 1.54382, -0.923523, 0.258617, -0.0265446 };
      set(c);
    }
    if (pt > 5.0 && pt <= 10.0) {
      static const double c[7] = { 0.010919, 0.179329, -0.581971, 0.773186, -0.45679, 0.126608, -0.012875 };
      set(c);
    }
    if (pt > 10.0) {
      static const double c[7] = { 0.00835945, 0.0957783, -0.299255, 0.38722, -0.22351, 0.0607521, -0.00606524 };
      set(c);
    }

    double d = p[0];
    double e = 1.0;
    for (int k = 1; k < 7; ++k) { e *= eta; d += p[k] * e; }
    return std::abs(d);
  }

  // Multiple of getNewDzpara a track's |z0 - z_vtx| must stay within. 1.4 is the
  // reference study's working point, and the value rpt_v5_hist's DZ0_PARA_SCALE
  // already runs at -- kept identical so the two associations agree exactly.
  const double DZ0_PARA_SCALE_CLUSTER = 1.4;

  // Selects which rule passTrackVertexAssociation applies. false (default) is
  // the z0-significance cut this analysis has always used; true switches to the
  // parameterization above, in which case the caller's significanceCut argument
  // is ignored (DZ0_PARA_SCALE_CLUSTER takes its place) -- so the 3.0-then-
  // MAX_NSIGMA two-step in processEventData collapses to a single selection.
  //
  // Runtime rather than compile-time, mirroring OVERLAP_REMOVAL above: set once
  // in main() from --dzpara before any worker thread starts, read-only
  // afterwards, so it is safe under TTreeProcessorMT. Default false means every
  // executable that does not parse the flag is bit-for-bit unchanged.
  inline bool USE_DZ_PARA = false;

  // ── AssocRule: one track-to-vertex association rule, made explicit ────────
  // USE_DZ_PARA / MAX_NSIGMA above are process-wide globals: a run picks one
  // rule and every event uses it. That is fine for production, but it makes
  // comparing rules a matter of re-running the whole event loop once per rule
  // -- 52 GB of local VBF ntuple per pass -- and the passes then disagree on
  // which EVENTS they saw as well as which tracks, so a difference cannot be
  // attributed to the association alone.
  //
  // AssocRule carries the same two pieces of information (which rule, what
  // cut) as an explicit value instead, so several rules can be evaluated
  // side by side against the SAME event in a single loop. See
  // util/assoc_study_hist.cxx, the only current consumer.
  //
  // The globals stay the default everywhere: the AssocRule overloads of
  // passTrackVertexAssociation / getAssociatedTracks and the optional
  // `assoc` argument to processEventData are all additive, so any executable
  // that does not pass one is bit-for-bit unchanged.
  struct AssocRule {
    enum class Kind {
      SIGNIFICANCE,  // |z0 - z_vtx| / sqrt(var_z0) < cut (raw covariance since 2026-11-16)
      DZ_PARA        // |z0 - z_vtx| / getNewDzpara(eta, pT)           < cut
    };
    Kind        kind = Kind::SIGNIFICANCE;
    double      cut  = MAX_NSIGMA;
    std::string tag;    // filename-safe, e.g. "signif25" / "dzpara14"
    std::string label;  // human/TLatex label, e.g. "z_{0} signif. < 2.5"

    // Union with ghost association: when true the rule accepts a track if it
    // passes the z-test above OR is ghost-associated to a qualifying forward
    // jet. The premise is that a track can carry hard-scatter information the
    // z-cut misses -- so widen the list rather than tighten it.
    //
    // Unlike `kind`/`cut` this is a property of the SET, not of a single
    // track: deciding it needs the event's jets, so it is applied by
    // getAssociatedTracks (which builds the ghost set once per event) and NOT
    // by passTrackVertexAssociation, which stays a pure per-track z-test.
    // Anything reproducing a rule's track list must therefore go through
    // getAssociatedTracks rather than calling the per-track function in a loop.
    bool        orGhost = false;
  };

  // Counting-scan association, held FIXED across every AssocRule under study.
  // processEventData already separates the two uses of the track list (see its
  // step B): the counting scan feeds EventCounts -- n forward tracks, n HS, n
  // PU, PU fraction -- which become the x-AXES of every efficiency/resolution
  // plot, while the clustering list is what t0 is actually built from. Letting
  // the association move the x-axis as well as the algorithm would mean the
  // "n_hs_tracks = 3" bin holds a different set of events for every rule, and
  // no per-bin difference could be attributed to the association. Pinning the
  // counting scan here keeps the binning common so the comparison is paired.
  const double COUNTING_NSIGMA = 3.0;
  // ITERATIVE_SPLIT tunables (inline so diagnostics can sweep them).
  inline double T_PULL_SPLIT_THRESHOLD = 1.5;  // split clusters whose t-pull RMS exceeds this
  inline double DIST_CUT_SPLIT         = 2.0;  // tighter cut used when re-clustering after split
  // Per-track timing resolution used for Ideal Resolution/Efficiency scenarios.
  // Flat per-track value (independent of hit count), representing a hypothetically
  // better detector.  Contrast with real HGTD: ~30 ps/hit → 30/√nHits ≈ 15–21 ps/track.
  const double IDEAL_TRACK_RES   = 1.0;  // ps, flat per-track

  // The TDR's track-time cleaning (--clean-times on clustering_hist; the Global
  // Performance talk's t0s, util/tdr_common.h): a track's time is kept only if
  // its last ITk hit is on the last layer (Track_hitInLastLayer) and, at
  // 3.5 < |eta| < 3.9, it has >= 2 HGTD hits. Runtime flag, set in main()
  // before any worker starts; it binds Track_hitInLastLayer, which the skims
  // drop, so a cleaned run reads the RAW ntuples (--ntuple-dir=).
  inline bool CLEAN_TIMES = false;
  inline bool tdrTimeSurvivesCleaning(bool hitInLastLayer, double eta, int hgtdHits) {
    if (!hitInLastLayer) return false;
    const double ae = std::abs(eta);
    return !(ae > 3.5 && ae < 3.9 && hgtdHits < 2);
  }

  // ---------------------------------------------------------------------------
  // Failure-mode fixes (2026-11-11): truth-informed repairs of ONE step of the
  // WAVeS t0 each, on the same events (no denominator gate), so a row's gain
  // over WAVES is what fixing that failure mode is worth. Bits combine; the
  // cumulative chain adds them in the order of python/gp_failure_ladder.py's
  // ladder. Implemented in src/failure_fixes.h.
  //   RETIME    the full-cluster time instead of the in-jet one when the in-jet
  //             subset is the less pure of the two (HS pT fraction)
  //   MISTIMED  drop the HS tracks >= TRUTH_PULL_CUT sigma from t_HS (a
  //             misassigned HGTD hit), re-cluster, re-choose
  //   SELECT    choose the hard scatter's cluster when a selector could
  //             realistically find it (user, 2026-11-11): >= 1 HS track and
  //             >= FIX_SELECT_MIN_PT_SHARE of the pT of all the tracks the
  //             clustering saw; of those, the most HS pT
  //   Every choice is by provenance, never by the time (see failure_fixes.h).
  //   MISCL     time the chosen cluster from its HS tracks only
  //   TEFF      give every untimed (or cleaned) HS track in HGTD a time,
  //             Gaus(t_HS, FIX_TEFF_RES), re-cluster, re-choose
  //   RESOL     every timed HS track at Gaus(t_HS, IDEAL_TRACK_RES)
  // Only HS truth is used (the HS vertex time, the track's HS link), so every
  // fix is valid on the grid samples, whose pileup tracks carry no truth link.
  // ---------------------------------------------------------------------------
  namespace Fix {
    constexpr int RETIME = 1, MISTIMED = 2, SELECT = 4, MISCL = 8, TEFF = 16, RESOL = 32;
  }
  const double FIX_TEFF_RES = 30.0;  // ps: the time an untimed HS track is given (the reference's flat scenario)
  // SELECT's "significant share" of the clustered pT (runtime: clustering_hist --fix-select-share=X)
  inline double FIX_SELECT_MIN_PT_SHARE = 0.2;

  // ---------------------------------------------------------------------------
  // 3b. Clustering method selector
  //   Passed as a single parameter to clusterTracksInTime, replacing the old
  //   bool useCone flag.  Four modes are supported:
  //     SIMULTANEOUS    — globally-closest-pair agglomerative merge
  //     CONE            — seed-and-cone, absorbs all in-cone candidates at once
  //     ITERATIVE       — nearest-neighbour iterative, centroid updated per step
  //     ITERATIVE_SPLIT — ITERATIVE then split clusters with high t-pull RMS
  // ---------------------------------------------------------------------------
  enum class ClusteringMethod {
    SIMULTANEOUS, // doSimultaneousClustering — agglomerative minimum-distance
    CONE,         // doConeClustering — seed-and-cone simultaneous absorption
    ITERATIVE,    // doIterativeClustering — nearest-neighbour, centroid-updating
    ITERATIVE_SPLIT, // ITERATIVE + post-process: split clusters with high t-pull RMS
  };

  // ---------------------------------------------------------------------------
  // 3c. Track pre-filter selector
  //   Used by CollSpec to describe which subset of forward tracks a dedicated
  //   collection is built from.  The actual filtering functions are called at
  //   runtime inside processEventData via a switch on this enum.
  //     ALL      — full forward track list (no pre-filtering)
  //     JET      — tracks falling inside a forward jet cone (FILTJET)
  //     HS_ONLY  — truth-HS-linked tracks only (TEST_HS)
  // ---------------------------------------------------------------------------
  enum class TrackFilterType { ALL, JET, HS_ONLY };

  // ---------------------------------------------------------------------------
  // 3c-bis. TimeSource
  //   Which subset of the SELECTED cluster's tracks its reported time is
  //   computed from. Orthogonal to everything else on Score: it changes only
  //   what time a chosen cluster reports, never which cluster is chosen, so a
  //   pair of scores differing solely in this field isolates the re-timing.
  //
  //     FULL     the full cluster (values[0]) -- the precision-weighted mean
  //              over every timed constituent. The historical default.
  //     IN_JET   only tracks within dR < 0.4 of a qualifying forward jet.
  //              Previously hard-coded into calculateTime for the WAVES family;
  //              measured worth +0.82 on local VBF for ANY selector, and
  //              -1.4 on Z+jets for any selector (see
  //              results/injet_decomposition.md), so it is a knob and not a
  //              property of one score.
  //     OUT_JET  the complement -- only tracks NOT within dR < 0.4 of one.
  //              Exists to answer where the usable timing actually lives: in
  //              Z+jets the forward jets are usually PILEUP, so the in-jet
  //              subset is the one that should be AVOIDED there.
  //
  //   All three fall back to the full-cluster time when the subset is empty,
  //   matching the pre-existing WAVES behaviour.
  // ---------------------------------------------------------------------------
  // NB: the first enumerator is FULL, not RAW. <sys/ioctl_compat.h> on macOS
  // defines RAW as a macro (0x00000020), and while the cmake build never pulls
  // that header in, ROOT/cling does when python/runHGTD_Clustering.cxx is
  // compiled -- so naming it RAW compiles fine here and silently breaks
  // event_display.py with "expected identifier". Do not rename it back.
  enum class TimeSource { FULL, IN_JET, OUT_JET };

  // ---------------------------------------------------------------------------
  // 3d. VBS topology region
  //   The two topologies where forward timing is the deciding information.
  //   Classified from the VBS candidate pair (the leading-jet pair,
  //   calcLeadingVbsPair) by
  //   BranchPointerWrapper::classifyVbsRegion (clustering_structs.h); lives
  //   here rather than nested in that class so Score can carry one as a
  //   denominator gate (see regionGate below).
  //     R1  both candidate legs forward, one truth-HS + one truth-PU --
  //         timing must say WHICH forward jet is the hard scatter.
  //     R2  forward truth-PU leg + central truth-HS leg -- can timing reject
  //         the forward fake?
  //   Shared with rpt_v5's per-jet RpT regions so "R1" cannot come to mean two
  //   different event sets in the two analyses.
  // ---------------------------------------------------------------------------
  enum class VbsRegion { NONE, R1, R2 };

  // ---------------------------------------------------------------------------
  // 4. Histogram axis ranges and fold values
  //   xMin/xMax define the full histogram axis.  FOLD_* values mark the
  //   point at which overflow is collapsed into the last visible bin so that
  //   sparse high-multiplicity tails don't dominate the plots.
  // ---------------------------------------------------------------------------
  // ── Event-level regions (classifyEventRegion, clustering_structs.h) ───────
  // Supersedes the pair-level VbsRegion above for the R_pT study and the m_jj
  // composition plot. Two things differ:
  //
  //   1. Scope. VbsRegion classifies the VBS CANDIDATE PAIR -- the
  //      leading-jet pair (calcLeadingVbsPair; the single highest-m_jj
  //      opposite-hemisphere pair before 2026-11-17). EventRegion classifies the
  //      EVENT, over every jet in it, so an event is not mislabelled because
  //      the pair search happened to pick two jets that misrepresent it.
  //
  //   Both use the paper's dR-cone HS/PU labels (isJetPaperHS/isJetPaperPU) --
  //   the same definition the R_pT histogram fill uses, so region membership
  //   and the signal/background split inside a region cannot disagree. Those
  //   labels are NOT complements, so a jet can be neither and contribute to
  //   no count; events still partition exactly, jets need not.
  //
  //   isJetTruthHS was tried here and rejected -- see the longer note on
  //   classifyEventRegion in clustering_structs.h for the measured reason.
  //
  //   R1        >=1 forward HS and >=1 forward PU jet. Both are timeable, so
  //             timing has to say WHICH forward jet is the hard-scatter one.
  //   R2        no forward HS, >=1 forward PU, >=1 CENTRAL HS. Only the fake
  //             is timeable; timing's job is to reject it.
  //   CAN_HELP  everything else where timing still has real work:
  //               - >=1 forward HS with NO forward PU: the genuine tag is
  //                 timeable and timing confirms it. Covers the pileup being
  //                 central, beyond |eta| MAX, or absent entirely -- one
  //                 condition, since all three differ only in where the
  //                 non-competing pileup sits.
  //               - >=1 forward PU and NO hard-scatter jet anywhere in the
  //                 event: nothing genuine to protect, but the fake is
  //                 timeable, so timing can reject the event's forward
  //                 activity outright.
  //   MAY_NOT   no forward jet at all (nothing HGTD can measure), or forward
  //             PU whose only hard-scatter counterpart sits beyond |eta| MAX
  //             -- rare, and counted separately in the diagnostics so it stays
  //             visible rather than silently folded in.
  enum class EventRegion { R1, R2, CAN_HELP, NO_T0, MAY_NOT };

  // NO_T0 is new, and it exists because CAN_HELP was making a claim the event
  // could not support. Its "forward fake with no hard-scatter jet anywhere"
  // branch is 59.79% of selected Z+jets, and in those events the ONLY forward
  // tracks belong to the pileup jet -- so a forward t0 built from them IS that
  // pileup vertex's time, and the gate then judges the fake against a t0 the
  // fake itself determined. Splitting on whether any forward hard-scatter TRACK
  // exists separates "there is a fake and something real to time it against"
  // from "there is a fake and nothing else", which the jet-level test cannot
  // see: a jet needs 30 GeV, a track needs MIN_TRACK_PT.

  const double DIFF_MIN = -1000.0, DIFF_MAX = 1000.0;
  const double DIFF_WIDTH = 5.0;

  const double PULL_MIN = -50.0, PULL_MAX = 50.0;
  const double PULL_WIDTH = 0.25;   // 400 bins booked; display range clipped to ±10 at plot time

  const double PURITY_MIN = 0, PURITY_MAX = 1;
  const double PURITY_WIDTH = 0.05;

  const double FJET_MIN = -0.5, FJET_MAX = 31.5, FOLD_FJET = 5;
  const double FJET_WIDTH = 1.0;

  const double TRACK_MIN = 2.5, TRACK_MAX = 100.5, FOLD_TRACK = 50;
  const double TRACK_WIDTH = 2.0;

  const double PU_TRACK_MIN = 2.5, PU_TRACK_MAX = 100.5, FOLD_HS_TRACK = 20;  
  const double PU_TRACK_WIDTH = 1.0;

  // From 0 (2026-11-11; was 2.5): events with 0-2 forward HS tracks with a
  // time are where the t0 fails, and at 2.5 they fell in the underflow, which
  // no plot draws. Changes this axis's binning, so a hist file written before
  // it fails HistReader's binning check (loudly) in a newer plot stage.
  const double HS_TRACK_MIN = -0.5, HS_TRACK_MAX = 100.5, FOLD_PU_TRACK = 20;
  const double HS_TRACK_WIDTH = 1.0;

  const double PU_FRAC_WIDTH = 0.1;
  const double PU_FRAC_MIN = 0, PU_FRAC_MAX = 1.0 + PU_FRAC_WIDTH, FOLD_PU_FRAC = 1.0;

  // Avg nHGTD hits per track in the selected cluster (range 1–4; no folding needed)
  const double NHIT_MIN = 0.75, NHIT_MAX = 4.25;
  const double NHIT_WIDTH = 0.5;

  // Cluster-level PU fraction by track count; mirrors event PU_FRAC_* for direct comparison
  const double CLUS_PU_FRAC_WIDTH = 0.1;
  const double CLUS_PU_FRAC_MIN = 0.0, CLUS_PU_FRAC_MAX = 1.0 + CLUS_PU_FRAC_WIDTH, FOLD_CLUS_PU_FRAC = 1.0;

  // σ_t factor used as the third multiplicative term in cluster quality.
  // Linear roll-off: factor=1 below FLOOR, factor=0 above CEIL, linear between.
  // Floor=5 ps represents a well-determined multi-track multi-hit cluster;
  // Ceil=20 ps marks the boundary where the cluster's own time estimate is unreliable.
  const double CLUS_SIGMA_T_FACTOR_FLOOR = 5.0;
  const double CLUS_SIGMA_T_FACTOR_CEIL  = 20.0;

  const double Z_MIN = -200, Z_MAX = 200, FOLD_Z = 100;
  const double Z_WIDTH = 10.0;

  const double EFF_YMIN = 0.7, EFF_YMAX = 1.08;
  const double PUR_YMIN = 0.5, PUR_YMAX = 1.0;
  const double RES_YMIN = 0.0, RES_YMAX = 40.0;
  const double BKG_RES_YMIN = 90.0, BKG_RES_YMAX = 500.0;

  // ---------------------------------------------------------------------------
  // 5. Score struct
  //   Single source of truth for every cluster-selection algorithm.
  //   Each named instance carries display metadata, behavioural flags, and —
  //   for scores with a dedicated cluster collection — the full clustering
  //   spec so that processEventData can drive everything from SCORE_REGISTRY
  //   without a separate CollSpec table.
  //
  //   Display / behaviour fields:
  //     id               — stable integer identity (map key, COLORS index)
  //     longName         — ROOT-LaTeX label for plot titles
  //     shortName        — compact identifier for histogram names / tables
  //     usesOwnCollection— true: skipped by the all-scores chooseCluster
  //                        overload; collection built in section E (when
  //                        distCut ≥ 0) or directly in selectClusters
  //                        (HGTD, HGTD_SORT, CONE_BDT where distCut = -1).
  //     requiresPurity   — true: fills gated on cluster/event purity (TEST_MISAS, WAVES_MISCL, WAVES_MISAS)
  //     threshold        — score gate for passEfficiency; -1 = no gate
  //
  //   Collection spec fields (only used when usesOwnCollection && distCut≥0):
  //     distCut  — Mahalanobis distance cut for clusterTracksInTime
  //     method   — clustering algorithm (CONE or ITERATIVE)
  //     useZ0    — true: 2D (z₀,t) metric; false: 1D time-only metric
  //     filter   — track pre-filter applied before clustering
  //
  //   Adding a new dedicated-collection score: one declare + one define
  //   in this file.  No other file needs touching.
  // ---------------------------------------------------------------------------
  struct Score {
    int id;
    std::string longName;
    const char* shortName;
    bool             usesOwnCollection = false;
    bool             requiresPurity    = false;
    float            threshold         = -1.f;
    // Collection spec — meaningful only when usesOwnCollection && distCut >= 0
    double           distCut           = -1.0;
    ClusteringMethod method            = ClusteringMethod::ITERATIVE;
    bool             useZ0             = false;
    TrackFilterType  filter            = TrackFilterType::ALL;
    // Denominator gate on VBS topology region (VBF_R1 / VBF_R2). NONE = no
    // region requirement. Orthogonal to requiresPurity: both defer the
    // denominator fill to the gated block in processEventData's step H, they
    // just test different things.
    VbsRegion        regionGate        = VbsRegion::NONE;
    // Which track subset the SELECTED cluster's time is computed from.
    // Changes the reported time only, never the ranking -- see TimeSource.
    TimeSource       timeSource        = TimeSource::FULL;
    // Minimum tracks the IN_JET / OUT_JET subset must contain before its time is
    // used; below this calculateTime falls back to the full-cluster time. 0
    // reproduces the historical behaviour (fall back only on a completely empty
    // subset), which is what the WAVES family keeps.
    //
    // This is what makes a jet-subset time SAMPLE-INDEPENDENT. Applying the
    // in-jet time unconditionally is +0.82 on VBF and -1.43 on Z+jets, so it is
    // only usable per-sample -- and Z+jets is the background to VBF H->inv, so a
    // per-sample configuration would give signal and background different
    // algorithms and manufacture separation. A per-EVENT threshold is a single
    // fixed function of reco quantities: at 3 it fires on 70% of VBF events and
    // 9% of Z+jets ones purely because Z+jets clusters rarely hold 3 in-jet
    // tracks, giving +0.50 on VBF and +0.02 on Z+jets with ONE threshold.
    int              minSubsetTracks   = 0;
    // Failure-mode fixes applied to this row (MyUtl::Fix bits; 0 = none). A
    // fix row is its own collection (usesOwnCollection, no distCut): its
    // cluster and time come from applyFixes (src/failure_fixes.h).
    int              fixes             = 0;

    Score() = default;
    Score(int id_, std::string ln, const char* sn,
          bool own=false, bool pur=false, float thr=-1.f,
          double dc=-1.0, ClusteringMethod m=ClusteringMethod::ITERATIVE,
          bool z0=false, TrackFilterType f=TrackFilterType::ALL,
          VbsRegion rg=VbsRegion::NONE,
          TimeSource ts=TimeSource::FULL, int mst=0)
      : id(id_), longName(std::move(ln)), shortName(sn),
        usesOwnCollection(own), requiresPurity(pur), threshold(thr),
        distCut(dc), method(m), useZ0(z0), filter(f), regionGate(rg),
        timeSource(ts), minSubsetTracks(mst) {}

    bool operator<(const Score& o)  const { return id < o.id; }
    bool operator==(const Score& o) const { return id == o.id; }
    bool operator!=(const Score& o) const { return id != o.id; }
    const char* toString()      const { return longName.c_str(); }
    const char* toStringShort() const { return shortName; }
    bool hasThreshold()         const { return threshold >= 0.f; }
    // True when this score restricts its denominator at fill time (step H)
    // rather than counting every selected event.
    bool gatesDenominator()     const { return requiresPurity || regionGate != VbsRegion::NONE; }
    // True when this score's collection is built via SCORE_REGISTRY in section E
    bool buildsCollection()     const { return usesOwnCollection && distCut >= 0.0; }

    static const Score HGTD;
    static const Score TRKPT;
    static const Score TRKPTZ;
    static const Score PASS;
    static const Score CONE;
    static const Score FILTJET;
    static const Score HGTD_SORT;
    static const Score CONE_BDT;
    static const Score TEST_MISAS;
    static const Score TEST_HS;
    static const Score WAVES;
    static const Score JET_T_REFINED;
    static const Score WAVES_MISCL;
    static const Score WAVES_MISAS;
    static const Score VBF_R1;
    static const Score VBF_R2;
    static const Score TRKPTZ_PV;
    static const Score TRKPTZ_PU;
    static const Score TRKPTZ_PUW;
    static const Score TRKPTZ_TZ;
    static const Score TRKPTZ_TZ_IJ;
    static const Score TRKPTZ_TZ_OJ;
    static const Score TRKPTZ_TZ_GIJ;
    static const Score WAVES_GIJ;
    static const Score TRKPTZ_TZJ;
    static const Score TRKPTZ_TZQ;
    // failure-mode fixes on WAVeS: each alone, then cumulative (src/failure_fixes.h)
    static const Score WFIX_RETIME, WFIX_MISTIMED, WFIX_SELECT, WFIX_MISCL, WFIX_TEFF;
    static const Score WFIX_C3, WFIX_C4, WFIX_C5, WFIX_C6;
    static const Score WSEL_OK, WSEL_OK_MISCL;
    static const Score WLOO_ALL, WLOO_MISTIMED, WLOO_SELECT, WLOO_MISCL, WLOO_TEFF;
  };

  inline const std::string STR_TRKPTZ = "#Sigma p_{T}e^{-|#Delta z|}";

  // Columns: id  longName  shortName  own    pur    thr     distCut           method                        useZ0  filter
  //          ──  ────────  ─────────  ─────  ─────  ──────  ────────────────  ──────────────────────────    ─────  ──────────────────────
  // Scores without a dedicated collection (distCut omitted → -1, ignored)
  inline const Score Score::HGTD       = {
    0, "HGTD Algorithm", "HGTD",
    true , false, -1.0f
  };
  inline const Score Score::TRKPT      = {
    1, "#Sigma p_{T}", "TRKPT",
    false, false, -1.0f
  };
  inline const Score Score::TRKPTZ     = {  
    2, STR_TRKPTZ + " [Baseline Algorithm]", "TRKPTZ",
    false, false, -1.0f
  };
  inline const Score Score::PASS       = {
    3, "Pass Cluster", "PASS",
    false, false, -1.0f
  };
  inline const Score Score::CONE_BDT   = {
    8, "Cone (BDT)", "CONE_BDT",
    true , false,  0.3f
  };
  inline const Score Score::HGTD_SORT  = {
    10, "HGTD BDT (pT-sorted)", "HGTD_SORT",
    true , false,  0.3f
  };

  inline const Score Score::TEST_MISAS = { 13, STR_TRKPTZ + " [Events with Perfect Timing]"  , "TRKPTZ Perf. Time",    false, true, -1.f };
  // WAVES: WAVeS-style selection score — Σ pT·pT_jet/max(ΔR,floor) × exp(−1.5|Δz|).
  // Picks the highest-scoring main-collection cluster and reports its in-jet time
  // (TimeSource::IN_JET: the tracks within ΔR < 0.4 of a qualifying forward jet,
  // Cluster::calculateTime) and the matching in-jet purity (Cluster::calculatePurity).
  inline const Score Score::WAVES  = { 18, "WAVeS Score", "WAVES", false, false, -1.f, -1.0, ClusteringMethod::ITERATIVE, false, TrackFilterType::ALL, VbsRegion::NONE, TimeSource::IN_JET };
  // JET_T_REFINED: clusters only jet-proximate tracks at DIST_CUT_T_REFINED (2σ iterative)
  inline const Score Score::JET_T_REFINED = { 19, "WAVeS 2#sigma t Re-clustering",  "WAVES_RECLUST", true,  false, -1.f,
                                              DIST_CUT_T_REFINED, ClusteringMethod::ITERATIVE,
                                              false, TrackFilterType::JET };
  // WAVeS oracle variants: selection by the WAVeS score, denominator gates applied
  // at fill time — cluster purity (MISCL-style) / HS timing purity (like TEST_MISAS)
  inline const Score Score::WAVES_MISCL  = { 20, "WAVeS [Events with Pure Clusters]", "WAVES Pure Clust.", false, true, -1.f, -1.0, ClusteringMethod::ITERATIVE, false, TrackFilterType::ALL, VbsRegion::NONE, TimeSource::IN_JET };
  inline const Score Score::WAVES_MISAS  = { 21, "WAVeS [Events with Perfect Timing]", "WAVES Perf. Time", false, true, -1.f, -1.0, ClusteringMethod::ITERATIVE, false, TrackFilterType::ALL, VbsRegion::NONE, TimeSource::IN_JET };
  // VBS topology regions. Same construction as the WAVES_MISAS oracle -- WAVeS
  // selection and WAVeS in-jet-refined time, denominator restricted at fill
  // time -- except the gate is the event's VBS region rather than its timing
  // purity. Reading them against the plain WAVES row isolates what the topology
  // does to WAVeS performance, with the algorithm held fixed.
  //
  // WAVeS is the base (rather than the TRKPTZ baseline) to match WAVES_MISAS
  // and because WAVeS is the algorithm under study; swapping the base is a
  // one-line change in Cluster::updateScores (which copies the WAVES score into
  // these two) plus their TimeSource below (calculateTime dispatches on
  // Score::timeSource: IN_JET here, FULL for a TRKPTZ base).
  inline const Score Score::VBF_R1 = { 22, "WAVeS [VBF R1: both tags fwd]"    , "VBF_R1", false, false, -1.f,
                                       -1.0, ClusteringMethod::ITERATIVE, false,
                                       TrackFilterType::ALL, VbsRegion::R1, TimeSource::IN_JET };
  inline const Score Score::VBF_R2 = { 23, "WAVeS [VBF R2: fwd PU + cen. HS]" , "VBF_R2", false, false, -1.f,
                                       -1.0, ClusteringMethod::ITERATIVE, false,
                                       TrackFilterType::ALL, VbsRegion::R2, TimeSource::IN_JET };

  // TRKPTZ_PV / TRKPTZ_PU: TRKPTZ with the pT sum restricted by the per-track
  // vertex-proximity flag (BranchPointerWrapper::closerToPuThanPv), i.e.
  //   score = exp(−1.5|Δz_cluster|) · Σ_i { pT_i if <flag matches>, else 0 }
  // Same main collection and same Δz term as TRKPTZ — ONLY the pT sum changes,
  // so the pair isolates what the flag is worth to the selector.
  //
  // The two differ solely in orientation, and both are built because the flag's
  // sense is easy to invert by accident: closer_to_pu_than_pv == 1 marks a track
  // nearer a PILEUP vertex, so _PV (keep flag == 0) is the physically motivated
  // reading and _PU (keep flag == 1) is its control. If the flag carries real
  // information the two must land on opposite sides of the TRKPTZ baseline;
  // if both track the baseline, the Δz factor is doing all the work.
  inline const Score Score::TRKPTZ_PV = { 24, STR_TRKPTZ + " [PV-side tracks]", "TRKPTZ_PV", false, false, -1.f };
  inline const Score Score::TRKPTZ_PU = { 25, STR_TRKPTZ + " [PU-side tracks]", "TRKPTZ_PU", false, false, -1.f };

  // TRKPTZ_PUW: the veto above, softened into a down-weight —
  //   score = exp(−1.5|Δz|) · ( Σ_PV-side pT  +  PU_SIDE_PT_WEIGHT · Σ_PU-side pT )
  // so weight 1 reproduces TRKPTZ exactly and weight 0 reproduces TRKPTZ_PV.
  //
  // The hard veto is far too aggressive to use directly: the flag fires on 88.0%
  // of pileup tracks but ALSO on 46.8% of genuine hard-scatter tracks (local VBF),
  // which zeroes 56% of clusters outright and costs 1.2–1.3 points of core
  // fraction. Down-weighting keeps the flag's real discrimination while leaving
  // the hard-scatter pT sum intact enough to still rank clusters.
  //
  // 0.4 is the flat optimum of a w ∈ [0,1] scan on the local VBF sample
  // (90.45% at w = 1 → 90.76% at w = 0.4 → 89.22% at w = 0); the curve is smooth
  // and single-peaked, and anything in 0.2–0.6 is within 0.03 of the peak. It has
  // NOT been re-scanned on zjets/dijet/ttbar — do that before trusting it there.
  inline constexpr double PU_SIDE_PT_WEIGHT = 0.4;
  inline const Score Score::TRKPTZ_PUW = { 26, STR_TRKPTZ + " [PU-side down-weighted]", "TRKPTZ_PUW", false, false, -1.f };

  // TRKPTZ_TZ: TRKPTZ with each track's pT additionally weighted by that
  // track's OWN distance to the primary vertex --
  //   score = exp(-1.5|dz_cluster|) * SUM_t pT_t * exp(-TRACK_DZ_WEIGHT * |z0_t - z_PV|)
  // The cluster-level term is KEPT, not replaced: the two are complementary,
  // and dropping it is worth ~0.1-0.2 less on both samples scanned.
  //
  // 0.7 is the joint optimum of an a-scan run separately on local VBF and on
  // Z+jets, which peak at the SAME value from very different baselines
  // (VBF 90.45 -> 91.14, +0.68; Z+jets 62.12 -> 63.89, +1.76). Two independent
  // topologies agreeing on the exponent is the main reason to believe this is
  // a real effect rather than a per-sample fit. The curve is broad -- anything
  // in 0.4-1.2 is within 0.1 of the peak on both.
  //
  // Raw |dz| in mm, NOT the z0 significance: the significance forms were
  // scanned too and are consistently worse (best +1.21 vs +1.76 on Z+jets),
  // which is the same conclusion the z-association study reached about
  // sqrt(var_z0) mis-modelling the true z0 spread. 1/dz forms are worse still
  // -- they diverge, over-rewarding a track that happens to sit on the vertex.
  // Minimum in-jet tracks before the in-jet time is trusted. 3 is the smallest
  // value that is >= the raw baseline on BOTH VBF and Z+jets simultaneously
  // (VBF +0.50, Z+jets +0.02); 2 is worth +0.80 on VBF but -0.08 on Z+jets.
  inline constexpr int MIN_INJET_TRACKS_FOR_TIME = 3;
  // Weight of the BOUNDED jet-association term, score *= (1 + JET_FRAC_WEIGHT *
  // frac_pT_in_forward_jet). 0 disables it and reproduces TRKPTZ_TZ exactly.
  //
  // Why bounded rather than WAVeS's form. On the events TRKPTZ_TZ loses, its own
  // inputs carry nothing -- cluster |dz| separates the wrong pick from the true
  // cluster at AUC 0.502 and sumpt at 0.466, i.e. no better than chance -- while
  // every jet-association variable separates at 0.86-0.90 against a 0.978 truth
  // ceiling. So jet association IS the missing information. But WAVeS already
  // uses it and loses 1.40 on Z+jets, because it MULTIPLIES by jet pT
  // (pT_trk^2 pT_jet^2 / dR), letting one high-pT pileup jet dominate the score.
  // A fraction lives in [0,1], so a jet can at most scale a cluster by
  // (1 + alpha) and can never run away with it.
  //
  // VERDICT: NOT RECOMMENDED as a default, and the default below is 0.
  //
  // The AUC ranking above was computed on the 543 events TRKPTZ_TZ loses -- a
  // SELECTED subpopulation -- and a population-wide check does not support it:
  //
  //                       frac_pt_in_fwdjet AUC     switch ratio at alpha=1
  //     over all clusters   (vs base 0.974)         (better:worse)
  //     VBF                  0.882                   2.20  (+0.32 net)
  //     Z+jets               0.612                   0.97  (-0.01 net)
  //
  // On VBF it is real but it is the WEAKEST of the variables available -- the
  // existing score itself separates at 0.974 -- so the +0.32 is residual
  // correlation, not new discriminating power. On Z+jets it is noise: it flips
  // 1.3% of picks and gets them right 49.2% of the time. Its "safe on every
  // sample" scan result was safe only because it does nothing there.
  //
  // Since Z+jets is the background to VBF H->inv, a signal-only +0.32 bought with
  // an extra term is not a good trade. Left implemented and tunable so the
  // measurement is reproducible, but off.
// Exponent of the cluster momentum-precision term, score *= (1/sigma_qP)^b
  // with sigma_qP = 1/sqrt(SUM_t 1/var_qOverP_t) -- the inverse-variance-
  // combined q/P uncertainty of the cluster. 1/sigma_qP^2 is "amount of
  // well-measured momentum", rising with both track count and per-track
  // momentum quality, which is why it narrowly beats plain n_tracks^g or
  // sumpt^g controls (worst-sample +0.21 vs +0.14 / +0.18 at the controls'
  // best working points).
  //
  // Unlike the jet-fraction term above, this one PASSED the population
  // consistency battery: the four-sample scan (novbs, ~2.0M events) is
  // positive on every sample at both 0.4 and 0.8 --
  //     beta   vbf    zjets  dijet  ttbar   worst
  //     0.40  +0.19  +0.26  +0.20  +0.19   +0.19
  //     0.80  +0.26  +0.24  +0.25  +0.21   +0.21
  // -- with one global value and no per-sample configuration. 0.8 is the
  // flat optimum; the curve turns over by 1.6 (zjets -0.03).
  // SUPERSEDED by D0_PRECISION_WEIGHT below before ever reaching a grid run:
  // the three precision siblings (z0/d0/qP; all 1/sqrt(SUM 1/var) over the
  // same tracks, mutually correlated 0.86-0.95) were scanned head-to-head and
  // d0 is the best single packaging on every sample --
  //     alone on TZ+guard, worst-sample delta at each one's optimum:
  //         d0 +0.30 (beta 1.2-1.6 plateau)  >  qP +0.22 (0.8)  >  z0 +0.09
  //     d0@1.6 vs qP@0.8: vbf +0.04, zjets +0.15, dijet +0.05, ttbar +0.09
  //     stacking z0 or qP ON TOP of d0 adds nothing (-0.04 / -0.09) -- they
  //     are one signal, carried once.
  inline constexpr double QP_PRECISION_WEIGHT = 0.8;   // unused; kept for the record
  // Exponent of the d0-precision term, score *= (SUM_t 1/var_d0)^{b/2}.
  // 1.2 is the centre of the 1.2-1.6 plateau (worst-sample +0.29/+0.30, all
  // four samples positive); the curve turns over by 3.2.
  inline constexpr double D0_PRECISION_WEIGHT = 1.2;   // 1-D optimum; superseded by the joint tune below

  // Joint (alpha, beta, gamma) tune of the TZP score,
  //   S = [SUM_t pT e^{-alpha |z0_t - z_PV|}] * e^{-beta |z_C - z_PV|} * (1/sigma_d0)^gamma.
  // alpha and gamma were previously tuned 1-D with the others fixed, and beta
  // (the cluster-level 1.5) had NEVER been tuned -- it is inherited from
  // original TRKPTZ. Jointly the terms rebalance: a stronger per-track z-term
  // makes the steep cluster-level term partly redundant (1.5 -> 0.6) and needs
  // less precision weight (1.2 -> 0.45). 5x5x5 grid + edge extensions, all four
  // novbs samples, maximin objective; the chosen point is interior on every
  // axis and sits on a plateau (beta flat 0.45-0.75, gamma flat 0.3-0.6, alpha
  // peaked at 1.0):
  //     vs (0.7, 1.5, 1.2):  vbf +0.16  zjets +0.38  dijet +0.15  ttbar +0.15
  // Per-sample optima buy at most +0.41 (zjets), so the one-global-point
  // constraint costs little. These constants are TZP-ONLY: TRACK_DZ_WEIGHT and
  // the 1.5 stay untouched for TRKPTZ and the historical ladder rows.
  inline constexpr double TZP_TRACK_DZ_WEIGHT   = 1.0;
  inline constexpr double TZP_CLUSTER_DZ_WEIGHT = 0.6;
  inline constexpr double TZP_D0_PRECISION      = 0.45;
  inline constexpr double JET_FRAC_WEIGHT = 0.0;
  inline constexpr double TRACK_DZ_WEIGHT = 0.7;
  inline const Score Score::TRKPTZ_TZ = { 27, STR_TRKPTZ + " [per-track #Deltaz]", "TRKPTZ_TZ", false, false, -1.f };
  // Same SELECTION as TRKPTZ_TZ (updateScores copies its value verbatim, so the
  // argmax is bit-identical), differing only in which subset of the chosen
  // cluster's tracks the reported time is built from. Reading the three rows
  // together answers "where does the usable timing live?" with the selector
  // held fixed -- which is not answerable from the WAVES row, since that varies
  // selection and timing at once.
  inline const Score Score::TRKPTZ_TZ_IJ = { 28, STR_TRKPTZ + " [per-track #Deltaz, in-jet t]", "TRKPTZ_TZ_IJ",
                                             false, false, -1.f, -1.0, ClusteringMethod::ITERATIVE,
                                             false, TrackFilterType::ALL, VbsRegion::NONE, TimeSource::IN_JET };
  inline const Score Score::TRKPTZ_TZ_OJ = { 29, STR_TRKPTZ + " [per-track #Deltaz, out-jet t]", "TRKPTZ_TZ_OJ",
                                             false, false, -1.f, -1.0, ClusteringMethod::ITERATIVE,
                                             false, TrackFilterType::ALL, VbsRegion::NONE, TimeSource::OUT_JET };
  // The sample-independent version: in-jet time only when the subset is big
  // enough to be worth trusting, full-cluster time otherwise. Same selection as
  // TRKPTZ_TZ, so the difference from it is the guarded re-timing alone.
  inline const Score Score::TRKPTZ_TZ_GIJ = { 30, STR_TRKPTZ + " [per-track #Deltaz, guarded in-jet t]",
                                              "TRKPTZ_TZ_GIJ", false, false, -1.f, -1.0,
                                              ClusteringMethod::ITERATIVE, false, TrackFilterType::ALL,
                                              VbsRegion::NONE, TimeSource::IN_JET,
                                              MIN_INJET_TRACKS_FOR_TIME };
  // NB: the long name deliberately says 'qP', not 'q/P'. Histogram names
  // embed the long name as the TFile key, and TFile::Get (and uproot)
  // treat '/' in a key path as a DIRECTORY separator -- the write succeeds
  // and every readback then fails with 'key not found'.
  // TRKPTZ_TZ x (1/sigma_d0)^1.2 with the guarded in-jet time: the full
  // sample-independent candidate. See QP_PRECISION_WEIGHT above for the
  // four-sample validation.
  inline const Score Score::TRKPTZ_TZQ = { 33, STR_TRKPTZ + " [per-track #Deltaz + d0 precision]",
                                           "TRKPTZ_TZP", false, false, -1.f, -1.0,
                                           ClusteringMethod::ITERATIVE, false,
                                           TrackFilterType::ALL, VbsRegion::NONE,
                                           TimeSource::IN_JET, MIN_INJET_TRACKS_FOR_TIME };
  // WAVeS SELECTION with the guarded in-jet time. Deployed WAVeS (id 18) applies
  // its in-jet re-timing unconditionally, and that re-timing is +0.82 on VBF but
  // -1.43 on Z+jets for ANY selector -- so WAVeS inherits that Z+jets deficit.
  // This row is the same selection with the same guard as TRKPTZ_TZ_GIJ, which
  // isolates what guarding costs WAVeS on VBF against what it recovers elsewhere.
  inline const Score Score::WAVES_GIJ = { 31, "WAVeS Score [guarded in-jet t]", "WAVES_GIJ",
                                          false, false, -1.f, -1.0, ClusteringMethod::ITERATIVE,
                                          false, TrackFilterType::ALL, VbsRegion::NONE,
                                          TimeSource::IN_JET, MIN_INJET_TRACKS_FOR_TIME };
  // TRKPTZ_TZ + the bounded jet term + the guarded in-jet time. The full
  // sample-independent candidate: pT, z AND jet association, none of which can
  // individually run away with the score.
  inline const Score Score::TRKPTZ_TZJ = { 32, STR_TRKPTZ + " [per-track #Deltaz + jet frac]",
                                           "TRKPTZ_TZJ", false, false, -1.f, -1.0,
                                           ClusteringMethod::ITERATIVE, false,
                                           TrackFilterType::ALL, VbsRegion::NONE,
                                           TimeSource::IN_JET, MIN_INJET_TRACKS_FOR_TIME };

  // Failure-mode fixes on WAVeS (MyUtl::Fix). Own collection without a distCut:
  // selectClusters skips them, processEventData fills them from applyFixes. The
  // reported time is the one applyFixes stores, hence TimeSource::FULL.
  inline Score makeFixScore(int id, const char* longName, const char* shortName, int fixes) {
    Score s{id, longName, shortName, true, false, -1.f};
    s.fixes = fixes;
    return s;
  }
  inline const Score Score::WFIX_RETIME   = makeFixScore(40, "WAVeS + fix [re-timing]",        "WFIX_RETIME",   Fix::RETIME);
  inline const Score Score::WFIX_MISTIMED = makeFixScore(41, "WAVeS + fix [misassigned HS times]", "WFIX_MISTIMED", Fix::MISTIMED);
  inline const Score Score::WFIX_SELECT   = makeFixScore(42, "WAVeS + fix [selection]",        "WFIX_SELECT",   Fix::SELECT);
  inline const Score Score::WFIX_MISCL    = makeFixScore(43, "WAVeS + fix [misclustering]",    "WFIX_MISCL",    Fix::MISCL);
  inline const Score Score::WFIX_TEFF     = makeFixScore(44, "WAVeS + fix [HS track efficiency]", "WFIX_TEFF",  Fix::TEFF);
  // Cumulative, in the user's order (2026-11-11): WAVeS -> misassigned HS
  // times (WFIX_MISTIMED) -> selection -> misclustering -> HS track efficiency
  // (-> HS time resolution). Re-timing is not in the chain, only alone.
  inline const Score Score::WFIX_C3 = makeFixScore(46, "WAVeS fixed [HS times + selection]", "WFIX_C3",
                                                   Fix::MISTIMED | Fix::SELECT);
  inline const Score Score::WFIX_C4 = makeFixScore(47, "WAVeS fixed [... + misclustering]", "WFIX_C4",
                                                   Fix::MISTIMED | Fix::SELECT | Fix::MISCL);
  inline const Score Score::WFIX_C5 = makeFixScore(48, "WAVeS fixed [... + HS track efficiency]", "WFIX_C5",
                                                   Fix::MISTIMED | Fix::SELECT | Fix::MISCL | Fix::TEFF);
  inline const Score Score::WFIX_C6 = makeFixScore(49, "WAVeS fixed [... + HS time resolution]", "WFIX_C6",
                                                   Fix::MISTIMED | Fix::SELECT | Fix::MISCL | Fix::TEFF | Fix::RESOL);

  // Conditional on the selection being right (user, 2026-11-12: "P(Good Time |
  // Selection was right)"): the denominator is the events where WAVeS chose the
  // hard scatter's cluster -- the selection fix's own identification
  // (src/failure_fixes.h: >= 1 HS track, >= FIX_SELECT_MIN_PT_SHARE of the
  // clustered pT, the most HS pT), with NO purity requirement, so misclustered
  // HS clusters stay in. WSEL_OK: WAVeS's own time there; WSEL_OK_MISCL: the same
  // events, timed from the cluster's HS tracks alone. Their gap is misclustering
  // given a right selection. (WAVES_MISCL's "pure clusters" gate instead
  // conditions on purity > 0.75, which excludes the misclustered events.)
  inline const Score Score::WSEL_OK = { 59, "WAVeS [Events where it chose the HS cluster]", "WSEL_OK",
                                        true, true, -1.f, -1.0, ClusteringMethod::ITERATIVE, false,
                                        TrackFilterType::ALL, VbsRegion::NONE, TimeSource::IN_JET };
  inline Score makeGatedFix(int id, const char* ln, const char* sn, int fixes) {
    Score s{id, ln, sn, true, true, -1.f};
    s.fixes = fixes;
    return s;
  }
  inline const Score Score::WSEL_OK_MISCL = makeGatedFix(60, "WAVeS [Events where it chose the HS cluster, misclustering fixed]",
                                                         "WSEL_OK_MISCL", Fix::MISCL);

  // P(good time | everything fixed but x) (user, 2026-11-12): all four repairs
  // (misassigned HS times, selection, misclustering, HS track efficiency) on
  // every event except x. The gap to WLOO_ALL is what x alone costs once the
  // rest is perfect -- the complement of the "each fix alone" rows.
  constexpr int FIX_ALL4 = Fix::MISTIMED | Fix::SELECT | Fix::MISCL | Fix::TEFF;
  inline const Score Score::WLOO_ALL      = makeFixScore(61, "WAVeS, all four fixed", "WLOO_ALL", FIX_ALL4);
  inline const Score Score::WLOO_MISTIMED = makeFixScore(62, "WAVeS, all fixed but misassigned HS times", "WLOO_MISTIMED", FIX_ALL4 & ~Fix::MISTIMED);
  inline const Score Score::WLOO_SELECT   = makeFixScore(63, "WAVeS, all fixed but selection", "WLOO_SELECT", FIX_ALL4 & ~Fix::SELECT);
  inline const Score Score::WLOO_MISCL    = makeFixScore(64, "WAVeS, all fixed but misclustering", "WLOO_MISCL", FIX_ALL4 & ~Fix::MISCL);
  inline const Score Score::WLOO_TEFF     = makeFixScore(65, "WAVeS, all fixed but HS track efficiency", "WLOO_TEFF", FIX_ALL4 & ~Fix::TEFF);

  // Scores with a dedicated collection (distCut ≥ 0 → buildsCollection() = true)
  inline const Score Score::CONE       = {  7, "Cone"                       , "CONE",     true , false, -1.f, DIST_CUT_CONE, ClusteringMethod::CONE };
  inline const Score Score::FILTJET    = {  9, "Filter Tracks in Jets"      , "FILTJET",  true , false, -1.f, DIST_CUT_CONE, ClusteringMethod::CONE, false, TrackFilterType::JET };
  inline const Score Score::TEST_HS    = { 14, STR_TRKPTZ + " (HS only)"   , "TEST_HS",  true , false, -1.f,  DIST_CUT_CONE, ClusteringMethod::CONE, false, TrackFilterType::HS_ONLY };

  inline const std::vector<Score> SCORE_REGISTRY = {
    Score::HGTD    , Score::TRKPT     , Score::TRKPTZ, Score::PASS,
    Score::CONE    , Score::FILTJET   , Score::HGTD_SORT,
    Score::CONE_BDT, Score::TEST_MISAS, Score::TEST_HS,
    Score::WAVES,    Score::JET_T_REFINED, Score::WAVES_MISCL, Score::WAVES_MISAS,
    Score::VBF_R1,   Score::VBF_R2,
    Score::TRKPTZ_PV, Score::TRKPTZ_PU, Score::TRKPTZ_PUW, Score::TRKPTZ_TZ,
    Score::TRKPTZ_TZ_IJ, Score::TRKPTZ_TZ_OJ, Score::TRKPTZ_TZ_GIJ, Score::WAVES_GIJ, Score::TRKPTZ_TZJ, Score::TRKPTZ_TZQ,
    Score::WFIX_RETIME, Score::WFIX_MISTIMED, Score::WFIX_SELECT, Score::WFIX_MISCL, Score::WFIX_TEFF,
    Score::WFIX_C3, Score::WFIX_C4, Score::WFIX_C5, Score::WFIX_C6, Score::WSEL_OK, Score::WSEL_OK_MISCL,
    Score::WLOO_ALL, Score::WLOO_MISTIMED, Score::WLOO_SELECT, Score::WLOO_MISCL, Score::WLOO_TEFF,
  };

  // ---------------------------------------------------------------------------
  // 6. FitParamFields enum + string converter
  //   Indexes the individual parameters extracted from a double-Gaussian fit:
  //   MEAN, core SIGMA, background BSIGMA, amplitudes CORE / BKG, and their
  //   RATIO.  Used by FitParams::fromEnum() to select which distribution to
  //   draw or fill.
  // ---------------------------------------------------------------------------
  enum FitParamFields {
    MEAN = 0, SIGMA = 1, CORE = 2, BKG = 3, RATIO = 4, BSIGMA = 5, RMS = 6
  };
  const std::vector<FitParamFields> FITPARAM_VEC = {
      FitParamFields::SIGMA, FitParamFields::BSIGMA, FitParamFields::CORE,
      FitParamFields::BKG,   //FitParamFields::RATIO,  FitParamFields::MEAN,
      FitParamFields::RMS
  };  

  auto toString(
    FitParamFields key
  ) -> const char* {
    switch (key) {
    case FitParamFields::SIGMA:  return "SIGMA";
    case FitParamFields::BSIGMA: return "BSIGMA";
    case FitParamFields::CORE:   return "CORE";
    case FitParamFields::BKG:    return "BKG";
    case FitParamFields::RATIO:  return "RATIO";
    case FitParamFields::MEAN:   return "MEAN";
    default:                     return "INVALID";
    }
  }

  // ---------------------------------------------------------------------------
  // 7. folded() helper
  //   Clamps raw to fold when raw >= fold, collapsing overflow into the last
  //   visible histogram bin.  Used when filling efficiency/resolution plots
  //   to avoid sparse tails at high multiplicity.
  // ---------------------------------------------------------------------------
  template <typename T>
  auto folded(T raw, T fold) -> T {
    return (raw >= fold) ? fold : raw;
  }
}
#endif // CLUSTERING_CONSTANTS_H
