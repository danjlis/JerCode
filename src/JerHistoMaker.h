#ifndef JERHISTOMAKER_H
#define JERHISTOMAKER_H

#include <fun4all/SubsysReco.h>

#include <calotrigger/TriggerAnalyzer.h>
#include <phparameter/PHParameters.h>

#include <TMath.h>

#include <string>
#include <vector>

class PHCompositeNode;
class TowerInfoContainer;
class RawTowerGeomContainer;
class JetContainer;
class TriggerAnalyzer;
class TFile;
class TH1D;
class TF1;
class TH2D;
class TProfile;

// Fills the same in-situ dijet-balance histograms that makeJER.C's data loop
// used to fill from a skimmed TTree, but does it directly from the DST inside
// Fun4All. This lets a job run over the full (unskimmed) statistics --
// including jets well below the ~16 GeV floor of the old skim -- without ever
// materializing a per-jet TTree, since only these fixed-size histograms are
// written out per job. Histogram files from many jobs are simply hadd'd
// together afterwards; see analyzeDijetHist.C for the fitting/plotting step
// that turns the merged histograms into JER(pT).
//
// Runs on both real data and simulation (SetIsSim), reusing the same
// reco-level histogram set in both cases (no "_data"/"_sim" suffix -- run the
// module once per dataset and keep the outputs in separate files/directories).
// In sim mode:
//  - the min-bias flag is the MBD north&south coincidence (there's no
//    hardware min-bias trigger to read back), see computeMbdHit()
//  - the jet-trigger flag comes from the L1 jet-trigger emulator
//    (calotrigger/TriggerAnalyzer, same as DijetTreeMaker's isSim branch)
//    instead of a GL1 scaled bit
//  - truth jets (AntiKt_Truth_r0X) are also processed and filled into a
//    parallel "_truth" histogram set, using the same event-level trig/mbtrig
//    decision (evaluated against the truth-level <pt>) so the truth spectrum
//    reflects the same trigger acceptance as the reco spectrum
//  - each job should be given the per-pthat-sample cross-section/nevents
//    weight via SetEventWeight(), the same role `scale_factor[isample]`
//    played in makeJER.C -- histograms from different pthat samples are then
//    directly hadd-able
class JerHistoMaker : public SubsysReco
{
 public:
  JerHistoMaker(const std::string &name = "JerHistoMaker",
                 const std::string &outfilename = "dijethist.root");

  ~JerHistoMaker() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // ---- configuration -------------------------------------------------
  void SetConeSize(int r) { m_cone_size = r; }
  void CalibrateJets(bool use) { m_calibrate_jets = use; }

  // run in simulation mode: MBD-hit min-bias flag, trigger-emulator jet flag,
  // and truth-jet histograms (see class comment above)
  void SetIsSim(bool sim) { m_is_sim = sim; }

  // per-event weight (e.g. cross-section / N_generated for this pthat
  // sample); defaults to 1 for data. Applied to every histogram Fill().
  void SetEventWeight(double w) { m_event_weight = w; }

  // jets below this pT are not even considered (isolation / 3rd-jet bookkeeping)
  void SetJetPtCut(float pt) { m_pt_cut = pt; }
  // leading/subleading dijet requirement (check_dijet_reco/_truth in makeJER.C)
  void SetLeadingPtCut(float pt) { m_leading_pt_cut = pt; }
  void SetSubleadingPtCut(float pt) { m_subleading_pt_cut = pt; }
  // pT threshold for a jet to count against isolation of the dijet pair
  void SetIsolationPtCut(float pt) { m_iso_pt_cut = pt; }
  void SetIsolationDR(float dr) { m_iso_dr = dr; }
  // |eta| cut on leading/subleading jets (both jet_eta and jet_eta_det for
  // reco, jet_eta only for truth); if left negative (default) it is derived
  // as 1.1 - 0.1*conesize, same as makeJER.C
  void SetEtaCut(float eta) { m_eta_cut = eta; }
  void SetDphiCut(float dphi) { m_dphi_cut = dphi; }
  void SetVertexCut(float z) { m_vertex_cut = z; }

  // minimum truth-jet pT to be considered at all (makeJER.C's `truth_cut`)
  void SetTruthPtCut(float pt) { m_truth_pt_cut = pt; }

  // sim-mode pT-hat stitching cut: reject the whole event (both reco and
  // truth fills) unless the leading truth jet pT falls in [min, max). This
  // is makeJER.C's `boundary_r4` cut -- when combining several pT-hat-binned
  // generator samples, each job's sample should only contribute the slice of
  // its leading-truth-jet-pT spectrum assigned to it, otherwise the overlap
  // between adjacent samples gets double-counted once you hadd them
  // together. Defaults to no cut (min=-1, max=huge). Ignored when !isSim.
  void SetLeadTruthPtRange(float min, float max)
  {
    m_lead_truth_pt_min = min;
    m_lead_truth_pt_max = max;
  }

  // pT threshold used for the "reco_cut" requirement on the inclusive
  // (non-3rd-jet-vetoed) trigger/probe pair, matches makeJER.C's `reco_cut`
  void SetInclusiveRecoPtCut(float pt) { m_reco_cut = pt; }

  // pT bin edges for the <pt> = (pt_trig+pt_probe)/2 axis of every 2D/profile
  // histogram below. Extend this down to ~7-8 GeV to gain the lower-pT reach
  // that motivated moving this analysis out of the tree-skim workflow.
  void SetPtBinEdges(const std::vector<double> &edges) { m_pt_bin_edges = edges; }

  // 3rd-jet pT veto thresholds (systematic variations); makeJER.C default is
  // {10, 9, 8, 7, 6, 5, 4, 3}
  void SetThirdJetCuts(const std::vector<double> &cuts) { m_third_jet_cuts = cuts; }

  // EM-fraction bin edges (reco-level only; used to split the resolution by
  // calo composition)
  void SetEmBinEdges(const std::vector<double> &edges) { m_em_bin_edges = edges; }

  // ---- data-mode trigger config ---------------------------------------
  // GL1 scaled trigger bits used to select real-data events (defaults match
  // makeJER.C: bit 17 = jet trigger, bit 12 = min-bias)
  void SetJetTriggerBit(int bit) { m_jet_trigger_bit = bit; }
  void SetMinBiasTriggerBit(int bit) { m_minbias_trigger_bit = bit; }
  void SetGl1PacketId(int id) { m_gl1_packet_id = id; }

  // ---- sim-mode trigger config ------------------------------------------
  // trigger ID passed to TriggerAnalyzer::didTriggerFire() for the emulated
  // jet trigger (DijetTreeMaker's m_jet_emu_triggernames = {20,21,22,23};
  // 20 is the lowest-threshold jet trigger, the closest analog of data's
  // hardware "jet 10 GeV" bit)
  void SetJetTriggerEmulatorId(int id) { m_jet_trigger_emulator_id = id; }

  // <pt> boundary below which only min-bias-flagged events are kept, and
  // above which only jet-trigger-flagged events are kept (makeJER.C: 12, 23)
  void SetMinBiasPtFloor(float pt) { m_mb_pt_floor = pt; }
  void SetFirstTriggerPt(float pt) { m_first_trigger_pt = pt; }

  // Apply the per-run timing-quality gate (fabs(lead)<6 && fabs(lead-delta)<3)
  // read from the "TimingCutParams" PHParameters/CDB payload. Data-mode only;
  // ignored when SetIsSim(true). If the payload isn't found on the node
  // tree, the cut is skipped (with one warning).
  void RequireTimingCut(bool req) { m_require_timing_cut = req; }

  // ---- truth-matching / JES response (sim only) -----------------------
  // max dR for a reco-truth jet pair to be considered a match (greedy,
  // closest-pairs-first, one-to-one). <0 (default) derives 0.1*conesize.
  void SetJesMatchDR(float dr) { m_jes_match_dr = dr; }
  // EM-fraction bin edges for the sliced response matrices below; default
  // is 0 to 1 in steps of 0.05 (20 bins).
  void SetJesEmBinEdges(const std::vector<double> &edges) { m_jes_em_bin_edges = edges; }

  void setSelfJES(std::string path)
  {
    m_jes_path = path;
    m_selfjes = true;
  }
 private:
  struct RecoJet
  {
    float pt = 0;
    float eta = 0;
    float eta_det = 0;
    float phi = 0;
    float emcal = 0;
    float e = 0;
  };
  struct TruthJet
  {
    float pt = 0;
    float eta = 0;
    float phi = 0;
  };

  bool passesEventTimingCut(PHCompositeNode *topNode);
  bool computeMbdHit(PHCompositeNode *topNode);
  std::vector<RecoJet> collectJets(PHCompositeNode *topNode);
  std::vector<TruthJet> collectTruthJets(PHCompositeNode *topNode);
  bool isIsolatedReco(std::size_t idx, const std::vector<RecoJet> &jets) const;
  bool isIsolatedTruth(std::size_t idx, const std::vector<TruthJet> &jets) const;
  bool checkDijetReco(const std::vector<RecoJet> &jets) const;
  bool checkDijetTruth(const std::vector<TruthJet> &jets) const;
  static double getDPHI(double phi1, double phi2);
  static double getDR(double eta1, double phi1, double eta2, double phi2);
  void fillTruthMatching(const std::vector<RecoJet> &jets, const std::vector<TruthJet> &tjets);
  
  double GetZCorrectedPt(double calibpt, double zvtx);
  double GetCalibratedPt(double recopt, double emfrac);

  std::string m_jes_path;
  bool m_selfjes{false};
  TH2D *m_h_jes_calibration{nullptr};
  TF1 *m_f_z_dependence{nullptr};
  
  std::string m_outfilename;
  TFile *m_outfile{nullptr};

  int m_cone_size{4};
  bool m_calibrate_jets{true};
  bool m_is_sim{false};
  double m_event_weight{1.0};

  float m_pt_cut{5};
  float m_leading_pt_cut{7};
  float m_subleading_pt_cut{3};
  float m_iso_pt_cut{5};
  float m_iso_dr{0.8};
  float m_eta_cut{-1};  // <0 => derive as 1.1 - 0.1*conesize
  float m_dphi_cut{3. * TMath::Pi() / 4.};
  float m_vertex_cut{60};
  float m_reco_cut{5};
  float m_truth_pt_cut{5};
  float m_lead_truth_pt_min{-1};
  float m_lead_truth_pt_max{1e9};

  int m_jet_trigger_bit{17};
  int m_minbias_trigger_bit{12};
  int m_gl1_packet_id{14001};
  int m_jet_trigger_emulator_id{20};

  float m_mb_pt_floor{12};
  float m_first_trigger_pt{23};

  bool m_require_timing_cut{true};
  bool m_warned_no_timing_cdb{false};

  std::vector<double> m_pt_bin_edges{16, 18, 20, 23, 26, 29, 33, 38, 60};
  std::vector<double> m_third_jet_cuts{10, 9, 8, 7, 6, 5, 4, 3};
  std::vector<double> m_em_bin_edges{-0.2, 0.5, 1.2};
  float m_jes_match_dr{-1};  // <0 => derive as 0.1*conesize
  // 0 to 1 in steps of 0.05 (21 edges => 20 bins); last edge nudged past 1
  // so a reco jet with EM fraction of exactly 1.0 still falls in the last bin
  std::vector<double> m_jes_em_bin_edges{0,    0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50,
                                          0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.0001};

  PHParameters m_cutParams{"TimingCutParams"};
  TriggerAnalyzer *m_triggeranalyzer{nullptr};

  // ---- histograms ----------------------------------------------------
  TH1D *h_cutflow{nullptr};

  // bookkeeping so analyzeDijetHist.C can recover the exact cut values used
  // here, rather than guessing them from an array index.
  TH1D *h_third_jet_cuts{nullptr};  // bin i content = m_third_jet_cuts[i]
  TH1D *h_em_bin_edges{nullptr};    // bin i content = m_em_bin_edges[i]

  // -- reco-level (filled for both data and sim runs) --
  TProfile *hp_avgpt{nullptr};
  TH2D *h_trigger_ptv_pta{nullptr};
  TProfile *hp_trigger_ptv_pta{nullptr};
  TH2D *h_trigger_ptp_pta{nullptr};
  TProfile *hp_trigger_ptp_pta{nullptr};
  TProfile *hp_cosdphi_pta{nullptr};

  std::vector<TProfile *> hp_avgpt_3jet;
  std::vector<TH2D *> h_trigger_ptv_pta_3jet;
  std::vector<TProfile *> hp_trigger_ptv_pta_3jet;
  std::vector<TH2D *> h_trigger_ptp_pta_3jet;
  std::vector<TProfile *> hp_trigger_ptp_pta_3jet;
  std::vector<TProfile *> hp_cosdphi_pta_3jet;
  std::vector<TH2D *> h2_aj_avgpt_3jet;
  std::vector<TProfile *> hp_aj_avgpt_3jet;

  std::vector<TH2D *> h_trigger_ptem_pta_3jet;
  std::vector<TH2D *> h_lead_ptem_pta_3jet;
  std::vector<TH2D *> h_sublead_ptem_pta_3jet;
  std::vector<TProfile *> hp_trigger_ptem_pta_3jet;
  std::vector<TProfile *> hp_lead_ptem_pta_3jet;
  std::vector<TProfile *> hp_sublead_ptem_pta_3jet;

  std::vector<TProfile *> hp_em_avgpt;
  std::vector<TH2D *> h_em_trigger_ptv_pta;
  std::vector<TProfile *> hp_em_trigger_ptv_pta;
  std::vector<TH2D *> h_em_trigger_ptp_pta;
  std::vector<TProfile *> hp_em_trigger_ptp_pta;
  std::vector<TProfile *> hp_em_cosdphi_pta;

  // -- truth-level (filled only when m_is_sim) --
  // leading-truth-jet-pT spectrum of events surviving SetLeadTruthPtRange();
  // hadd across pT-hat samples and this should come out as one continuous,
  // non-double-counted spectrum with no spikes/gaps at the sample boundaries
  TH1D *h_lead_truth_pt{nullptr};
  TProfile *hp_avgpt_truth{nullptr};
  TH2D *h_trigger_ptv_pta_truth{nullptr};
  TProfile *hp_trigger_ptv_pta_truth{nullptr};
  TH2D *h_trigger_ptp_pta_truth{nullptr};
  TProfile *hp_trigger_ptp_pta_truth{nullptr};
  TProfile *hp_cosdphi_pta_truth{nullptr};

  std::vector<TProfile *> hp_avgpt_truth_3jet;
  std::vector<TH2D *> h_trigger_ptv_pta_truth_3jet;
  std::vector<TProfile *> hp_trigger_ptv_pta_truth_3jet;
  std::vector<TH2D *> h_trigger_ptp_pta_truth_3jet;
  std::vector<TProfile *> hp_trigger_ptp_pta_truth_3jet;
  std::vector<TProfile *> hp_cosdphi_pta_truth_3jet;
  std::vector<TH2D *> h2_aj_avgpt_truth_3jet;
  std::vector<TProfile *> hp_aj_avgpt_truth_3jet;

   // -- truth-matching / JES response (sim only): reco/truth pT vs truth pT
  // and vs reco pT, inclusive and sliced by the reco jet's EM fraction --
  TH2D *h2_response_vs_truth_pt{nullptr};
  TH2D *h2_response_vs_reco_pt{nullptr};
  std::vector<TH2D *> h2_response_vs_truth_pt_em;
  std::vector<TH2D *> h2_response_vs_reco_pt_em;
  
  // node pointers refreshed every event
  TowerInfoContainer *m_hcalin_towers{nullptr};
  TowerInfoContainer *m_hcalout_towers{nullptr};
  TowerInfoContainer *m_emcal_towers{nullptr};
  RawTowerGeomContainer *m_tower_geomEM{nullptr};
  RawTowerGeomContainer *m_tower_geomIH{nullptr};
  RawTowerGeomContainer *m_tower_geomOH{nullptr};
  float m_vertex_z{0};

  long m_nevent{0};
};

#endif
