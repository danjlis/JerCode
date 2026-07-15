#include "JerHistoMaker.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHNode.h>
#include <phool/getClass.h>

#include <pdbcalbase/PdbParameterMap.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <ffarawobjects/Gl1Packet.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/RawTowerDefs.h>

#include <mbd/MbdPmtContainer.h>
#include <mbd/MbdPmtHit.h>

#include <TFile.h>
#include <TF1.h>
#include <TH1.h>
#include <TH2.h>
#include <TProfile.h>
#include <TRandom3.h>
#include <TMath.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace
{
TRandom3 s_rng(0);
}

//____________________________________________________________________________..
JerHistoMaker::JerHistoMaker(const std::string &name, const std::string &outfilename)
  : SubsysReco(name)
  , m_outfilename(outfilename)
{
}

//____________________________________________________________________________..
int JerHistoMaker::Init(PHCompositeNode * /*topNode*/)
{
  if (m_eta_cut < 0)
  {
    m_eta_cut = 1.1 - 0.1 * m_cone_size;
  }

  if (m_is_sim)
  {
    m_triggeranalyzer = new TriggerAnalyzer();
    m_triggeranalyzer->UseEmulator(true);
  }


  // self jes calibration
  if (m_selfjes)
    {
      TFile *finjes = new TFile(m_jes_path.c_str(),"r");
      TH2D *h = (TH2D*) finjes->Get("h2d_jes_calib_r04");
      m_h_jes_calibration = (TH2D*) h->Clone("m_h_jes_calibration");
      m_h_jes_calibration->SetDirectory(0);
      TF1 *f1 = (TF1*) finjes->Get("f_zdependence");
      m_f_z_dependence = (TF1*) f1->Clone("m_f_z_calibration");
      finjes->Close();
    }
  
  m_outfile = new TFile(m_outfilename.c_str(), "RECREATE");

  const int npt = static_cast<int>(m_pt_bin_edges.size()) - 1;
  const int nem = static_cast<int>(m_em_bin_edges.size()) - 1;
  const int n3j = static_cast<int>(m_third_jet_cuts.size());

  h_cutflow = new TH1D("h_cutflow", ";cut;events", 8, -0.5, 7.5);
  h_cutflow->GetXaxis()->SetBinLabel(1, "total");
  h_cutflow->GetXaxis()->SetBinLabel(2, "vertex");
  h_cutflow->GetXaxis()->SetBinLabel(3, "trigger flags");
  h_cutflow->GetXaxis()->SetBinLabel(4, "timing");
  h_cutflow->GetXaxis()->SetBinLabel(5, ">=2 reco jets");
  h_cutflow->GetXaxis()->SetBinLabel(6, "reco dijet cuts");
  h_cutflow->GetXaxis()->SetBinLabel(7, "reco filled");
  h_cutflow->GetXaxis()->SetBinLabel(8, "truth filled");

  h_third_jet_cuts = new TH1D("h_third_jet_cuts", ";3rd-jet-veto index;pT threshold [GeV]", n3j, -0.5, n3j - 0.5);
  for (int i = 0; i < n3j; i++) h_third_jet_cuts->SetBinContent(i + 1, m_third_jet_cuts[i]);

  h_em_bin_edges = new TH1D("h_em_bin_edges", ";EM-fraction bin edge index;edge value", nem + 1, -0.5, nem + 0.5);
  for (int i = 0; i <= nem; i++) h_em_bin_edges->SetBinContent(i + 1, m_em_bin_edges[i]);

  // -- reco-level --
  hp_avgpt = new TProfile("hp_avgpt", ";#LT#it{p}_{T}#GT [GeV];Counts", npt, m_pt_bin_edges.data());
  h_trigger_ptv_pta = new TH2D("h_trigger_ptv_pta", ";pta;ptv", npt, m_pt_bin_edges.data(), 80, -40, 40);
  hp_trigger_ptv_pta = new TProfile("hp_trigger_ptv_pta", ";pta;ptv", npt, m_pt_bin_edges.data());
  h_trigger_ptp_pta = new TH2D("h_trigger_ptp_pta", ";pta;ptp", npt, m_pt_bin_edges.data(), 80, -40, 40);
  hp_trigger_ptp_pta = new TProfile("hp_trigger_ptp_pta", ";pta;ptp", npt, m_pt_bin_edges.data());
  hp_cosdphi_pta = new TProfile("hp_cosdphi_pta", ";pta;|cos(#Delta#phi)|", npt, m_pt_bin_edges.data(), "s");

  hp_avgpt_3jet.resize(n3j);
  h_trigger_ptv_pta_3jet.resize(n3j);
  hp_trigger_ptv_pta_3jet.resize(n3j);
  h_trigger_ptp_pta_3jet.resize(n3j);
  hp_trigger_ptp_pta_3jet.resize(n3j);
  hp_cosdphi_pta_3jet.resize(n3j);
  h2_aj_avgpt_3jet.resize(n3j);
  hp_aj_avgpt_3jet.resize(n3j);
  h_trigger_ptem_pta_3jet.resize(n3j);
  h_lead_ptem_pta_3jet.resize(n3j);
  h_sublead_ptem_pta_3jet.resize(n3j);
  hp_trigger_ptem_pta_3jet.resize(n3j);
  hp_lead_ptem_pta_3jet.resize(n3j);
  hp_sublead_ptem_pta_3jet.resize(n3j);

  for (int i = 0; i < n3j; i++)
  {
    hp_avgpt_3jet[i] = new TProfile(Form("hp_avgpt_3jet%d", i), ";#LT#it{p}_{T}#GT [GeV];Counts", npt, m_pt_bin_edges.data());
    h_trigger_ptv_pta_3jet[i] = new TH2D(Form("h_trigger_ptv_pta_3jet%d", i), ";pta;ptv", npt, m_pt_bin_edges.data(), 80, -40, 40);
    hp_trigger_ptv_pta_3jet[i] = new TProfile(Form("hp_trigger_ptv_pta_3jet%d", i), ";pta;ptv", npt, m_pt_bin_edges.data());
    h_trigger_ptp_pta_3jet[i] = new TH2D(Form("h_trigger_ptp_pta_3jet%d", i), ";pta;ptp", npt, m_pt_bin_edges.data(), 80, -40, 40);
    hp_trigger_ptp_pta_3jet[i] = new TProfile(Form("hp_trigger_ptp_pta_3jet%d", i), ";pta;ptp", npt, m_pt_bin_edges.data());
    hp_cosdphi_pta_3jet[i] = new TProfile(Form("hp_cosdphi_pta_3jet%d", i), ";pta;|cos(#Delta#phi)|", npt, m_pt_bin_edges.data(), "s");

    h2_aj_avgpt_3jet[i] = new TH2D(Form("h2_aj_avgpt_3jet%d", i), ";avg pt; A_{J}", npt, m_pt_bin_edges.data(), 100, -1, 1);
    hp_aj_avgpt_3jet[i] = new TProfile(Form("hp_aj_avgpt_3jet%d", i), ";avg pt; A_{J}", npt, m_pt_bin_edges.data(), "s");

    h_trigger_ptem_pta_3jet[i] = new TH2D(Form("h_trigger_ptem_pta_3jet%d", i), ";pta;em", npt, m_pt_bin_edges.data(), 14, -0.2, 1.2);
    h_lead_ptem_pta_3jet[i] = new TH2D(Form("h_lead_ptem_pta_3jet%d", i), ";pta;em", npt, m_pt_bin_edges.data(), 14, -0.2, 1.2);
    h_sublead_ptem_pta_3jet[i] = new TH2D(Form("h_sublead_ptem_pta_3jet%d", i), ";pta;em", npt, m_pt_bin_edges.data(), 14, -0.2, 1.2);
    hp_trigger_ptem_pta_3jet[i] = new TProfile(Form("hp_trigger_ptem_pta_3jet%d", i), ";pta;em", npt, m_pt_bin_edges.data());
    hp_lead_ptem_pta_3jet[i] = new TProfile(Form("hp_lead_ptem_pta_3jet%d", i), ";pta;em", npt, m_pt_bin_edges.data());
    hp_sublead_ptem_pta_3jet[i] = new TProfile(Form("hp_sublead_ptem_pta_3jet%d", i), ";pta;em", npt, m_pt_bin_edges.data());
  }

  hp_em_avgpt.resize(nem);
  h_em_trigger_ptv_pta.resize(nem);
  hp_em_trigger_ptv_pta.resize(nem);
  h_em_trigger_ptp_pta.resize(nem);
  hp_em_trigger_ptp_pta.resize(nem);
  hp_em_cosdphi_pta.resize(nem);

  for (int i = 0; i < nem; i++)
  {
    hp_em_avgpt[i] = new TProfile(Form("hp_em_avgpt_%d", i), ";#LT#it{p}_{T}#GT [GeV];Counts", npt, m_pt_bin_edges.data());
    h_em_trigger_ptv_pta[i] = new TH2D(Form("h_em_trigger_ptv_pta_%d", i), ";pta;ptv", npt, m_pt_bin_edges.data(), 80, -40, 40);
    hp_em_trigger_ptv_pta[i] = new TProfile(Form("hp_em_trigger_ptv_pta_%d", i), ";pta;ptv", npt, m_pt_bin_edges.data());
    h_em_trigger_ptp_pta[i] = new TH2D(Form("h_em_trigger_ptp_pta_%d", i), ";pta;ptp", npt, m_pt_bin_edges.data(), 80, -40, 40);
    hp_em_trigger_ptp_pta[i] = new TProfile(Form("hp_em_trigger_ptp_pta_%d", i), ";pta;ptp", npt, m_pt_bin_edges.data());
    hp_em_cosdphi_pta[i] = new TProfile(Form("hp_em_cosdphi_pta_%d", i), ";pta;|cos(#Delta#phi)|", npt, m_pt_bin_edges.data(), "s");
  }

  // -- truth-level (sim only, but harmless/empty if left in a data file) --
  if (m_is_sim)
  {
    h_lead_truth_pt = new TH1D("h_lead_truth_pt", ";Leading truth jet #it{p}_{T} [GeV];weighted counts", 200, 0, 200);
    hp_avgpt_truth = new TProfile("hp_avgpt_truth", ";#LT#it{p}_{T}#GT [GeV];Counts", npt, m_pt_bin_edges.data());
    h_trigger_ptv_pta_truth = new TH2D("h_trigger_ptv_pta_truth", ";pta;ptv", npt, m_pt_bin_edges.data(), 80, -40, 40);
    hp_trigger_ptv_pta_truth = new TProfile("hp_trigger_ptv_pta_truth", ";pta;ptv", npt, m_pt_bin_edges.data());
    h_trigger_ptp_pta_truth = new TH2D("h_trigger_ptp_pta_truth", ";pta;ptp", npt, m_pt_bin_edges.data(), 80, -40, 40);
    hp_trigger_ptp_pta_truth = new TProfile("hp_trigger_ptp_pta_truth", ";pta;ptp", npt, m_pt_bin_edges.data());
    hp_cosdphi_pta_truth = new TProfile("hp_cosdphi_pta_truth", ";pta;|cos(#Delta#phi)|", npt, m_pt_bin_edges.data(), "s");

    hp_avgpt_truth_3jet.resize(n3j);
    h_trigger_ptv_pta_truth_3jet.resize(n3j);
    hp_trigger_ptv_pta_truth_3jet.resize(n3j);
    h_trigger_ptp_pta_truth_3jet.resize(n3j);
    hp_trigger_ptp_pta_truth_3jet.resize(n3j);
    hp_cosdphi_pta_truth_3jet.resize(n3j);
    h2_aj_avgpt_truth_3jet.resize(n3j);
    hp_aj_avgpt_truth_3jet.resize(n3j);

    for (int i = 0; i < n3j; i++)
    {
      hp_avgpt_truth_3jet[i] = new TProfile(Form("hp_avgpt_truth_3jet%d", i), ";#LT#it{p}_{T}#GT [GeV];Counts", npt, m_pt_bin_edges.data());
      h_trigger_ptv_pta_truth_3jet[i] = new TH2D(Form("h_trigger_ptv_pta_truth_3jet%d", i), ";pta;ptv", npt, m_pt_bin_edges.data(), 80, -40, 40);
      hp_trigger_ptv_pta_truth_3jet[i] = new TProfile(Form("hp_trigger_ptv_pta_truth_3jet%d", i), ";pta;ptv", npt, m_pt_bin_edges.data());
      h_trigger_ptp_pta_truth_3jet[i] = new TH2D(Form("h_trigger_ptp_pta_truth_3jet%d", i), ";pta;ptp", npt, m_pt_bin_edges.data(), 80, -40, 40);
      hp_trigger_ptp_pta_truth_3jet[i] = new TProfile(Form("hp_trigger_ptp_pta_truth_3jet%d", i), ";pta;ptp", npt, m_pt_bin_edges.data());
      hp_cosdphi_pta_truth_3jet[i] = new TProfile(Form("hp_cosdphi_pta_truth_3jet%d", i), ";pta;|cos(#Delta#phi)|", npt, m_pt_bin_edges.data(), "s");

      h2_aj_avgpt_truth_3jet[i] = new TH2D(Form("h2_aj_avgpt_truth_3jet%d", i), ";avg pt; A_{J}", npt, m_pt_bin_edges.data(), 100, -1, 1);
      hp_aj_avgpt_truth_3jet[i] = new TProfile(Form("hp_aj_avgpt_truth_3jet%d", i), ";avg pt; A_{J}", npt, m_pt_bin_edges.data(), "s");
    }


    // -- truth-matching / JES response --
    h2_response_vs_truth_pt = new TH2D("h2_response_vs_truth_pt", ";Truth #it{p}_{T} [GeV];#it{p}_{T}^{reco}/#it{p}_{T}^{truth}",
                                        100, 0, 100, 100, 0, 2);
    h2_response_vs_reco_pt = new TH2D("h2_response_vs_reco_pt", ";Reco #it{p}_{T} [GeV];#it{p}_{T}^{reco}/#it{p}_{T}^{truth}",
                                       100, 0, 100, 100, 0, 2);

    const int njesem = static_cast<int>(m_jes_em_bin_edges.size()) - 1;
    h2_response_vs_truth_pt_em.resize(njesem);
    h2_response_vs_reco_pt_em.resize(njesem);
    for (int i = 0; i < njesem; i++)
    {
      h2_response_vs_truth_pt_em[i] = new TH2D(Form("h2_response_vs_truth_pt_em%d", i),
                                                ";Truth #it{p}_{T} [GeV];#it{p}_{T}^{reco}/#it{p}_{T}^{truth}",
                                                100, 0, 100, 100, 0, 2);
      h2_response_vs_reco_pt_em[i] = new TH2D(Form("h2_response_vs_reco_pt_em%d", i),
                                               ";Reco #it{p}_{T} [GeV];#it{p}_{T}^{reco}/#it{p}_{T}^{truth}",
                                               100, 0, 100, 100, 0, 2);
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
double JerHistoMaker::getDPHI(double phi1, double phi2)
{
  double dphi = phi1 - phi2;
  if (dphi > TMath::Pi()) dphi -= 2 * TMath::Pi();
  if (dphi < -TMath::Pi()) dphi += 2 * TMath::Pi();
  return dphi;
}

double JerHistoMaker::getDR(double eta1, double phi1, double eta2, double phi2)
{
  double dphi = fabs(phi1 - phi2);
  if (dphi > TMath::Pi()) dphi = 2 * TMath::Pi() - dphi;
  return sqrt((eta1 - eta2) * (eta1 - eta2) + dphi * dphi);
}

bool JerHistoMaker::isIsolatedReco(std::size_t idx, const std::vector<RecoJet> &jets) const
{
  for (std::size_t k = 0; k < jets.size(); k++)
  {
    if (k == idx) continue;
    if (jets[k].pt < m_iso_pt_cut) continue;
    if (getDR(jets[k].eta, jets[k].phi, jets[idx].eta, jets[idx].phi) < m_iso_dr) return false;
  }
  return true;
}

bool JerHistoMaker::isIsolatedTruth(std::size_t idx, const std::vector<TruthJet> &jets) const
{
  for (std::size_t k = 0; k < jets.size(); k++)
  {
    if (k == idx) continue;
    if (jets[k].pt < m_iso_pt_cut) continue;
    if (getDR(jets[k].eta, jets[k].phi, jets[idx].eta, jets[idx].phi) < m_iso_dr) return false;
  }
  return true;
}

bool JerHistoMaker::checkDijetReco(const std::vector<RecoJet> &jets) const
{
  if (jets.size() < 2) return false;

  const RecoJet &lead = jets.at(0);
  const RecoJet &sub = jets.at(1);

  if (fabs(lead.eta) > m_eta_cut || fabs(sub.eta) > m_eta_cut) return false;
  if (fabs(lead.eta_det) > m_eta_cut || fabs(sub.eta_det) > m_eta_cut) return false;

  if (!isIsolatedReco(0, jets)) return false;
  if (!isIsolatedReco(1, jets)) return false;

  double dphi = fabs(getDPHI(lead.phi, sub.phi));
  if (!(lead.pt >= m_leading_pt_cut && sub.pt >= m_subleading_pt_cut && dphi >= m_dphi_cut)) return false;

  return true;
}

bool JerHistoMaker::checkDijetTruth(const std::vector<TruthJet> &jets) const
{
  if (jets.size() < 2) return false;

  const TruthJet &lead = jets.at(0);
  const TruthJet &sub = jets.at(1);

  if (fabs(lead.eta) > m_eta_cut || fabs(sub.eta) > m_eta_cut) return false;

  if (!isIsolatedTruth(0, jets)) return false;
  if (!isIsolatedTruth(1, jets)) return false;

  double dphi = fabs(getDPHI(lead.phi, sub.phi));
  if (!(lead.pt >= m_leading_pt_cut && sub.pt >= m_subleading_pt_cut && dphi >= m_dphi_cut)) return false;

  return true;
}

//____________________________________________________________________________..
bool JerHistoMaker::passesEventTimingCut(PHCompositeNode *topNode)
{
  if (m_is_sim || !m_require_timing_cut) return true;

  PHNodeIterator itNode(topNode);
  PHCompositeNode *parNode = dynamic_cast<PHCompositeNode *>(itNode.findFirst("PHCompositeNode", "PAR"));
  PdbParameterMap *flagNode = findNode::getClass<PdbParameterMap>(parNode, "TimingCutParams");

  if (!flagNode)
  {
    if (!m_warned_no_timing_cdb)
    {
      std::cout << "JerHistoMaker::passesEventTimingCut - no TimingCutParams payload found on the PAR "
                   "node; every event will fail the timing cut. Load it before registering this module, "
                   "or call RequireTimingCut(false) to disable this gate."
                << std::endl;
      m_warned_no_timing_cdb = true;
    }
    return false;
  }

  m_cutParams.FillFrom(flagNode);
  double lead = m_cutParams.get_double_param("corrMaxJett");
  double delta = m_cutParams.get_double_param("corrSubJett");

  return (fabs(lead) < 6 && fabs(lead - delta) < 3);
}

//____________________________________________________________________________..
bool JerHistoMaker::computeMbdHit(PHCompositeNode *topNode)
{
  MbdPmtContainer *pmts_mbd = findNode::getClass<MbdPmtContainer>(topNode, "MbdPmtContainer");
  if (!pmts_mbd) return false;

  bool hit_north = false;
  bool hit_south = false;
  for (int i = 0; i < 128; i++)
  {
    MbdPmtHit *tmp_pmt = pmts_mbd->get_pmt(i);
    if (!tmp_pmt) continue;
    float charge = tmp_pmt->get_q();
    float time = tmp_pmt->get_time();
    if (fabs(time) < 25. && charge > 0.4)
    {
      if (i < 64) hit_south = true;
      else hit_north = true;
    }
  }
  return hit_south && hit_north;
}

//____________________________________________________________________________..
std::vector<JerHistoMaker::RecoJet> JerHistoMaker::collectJets(PHCompositeNode *topNode)
{
  std::vector<RecoJet> jets;

  std::string recoJetName = Form("AntiKt_TowerInfo_r%02d", m_cone_size);
  std::string calibJetName = Form("AntiKt_TowerInfo_r%02d_calib", m_cone_size);

  JetContainer *reco_jets = findNode::getClass<JetContainer>(topNode, recoJetName);
  JetContainer *calib_jets = (m_calibrate_jets && !m_selfjes) ? findNode::getClass<JetContainer>(topNode, calibJetName) : nullptr;

  if (!reco_jets)
  {
    std::cout << "JerHistoMaker: no " << recoJetName << " node, skipping event" << std::endl;
    return jets;
  }
  if (m_calibrate_jets && !m_selfjes && !calib_jets)
  {
    std::cout << "JerHistoMaker: no " << calibJetName << " node, skipping event" << std::endl;
    return jets;
  }

  m_hcalin_towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
  m_hcalout_towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT");
  m_emcal_towers = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC_RETOWER");

  const RawTowerDefs::keytype tkey = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::CEMC, 0, 0);
  // const RawTowerDefs::keytype tikey = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALIN, 0, 0);
  // const RawTowerDefs::keytype tokey = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALOUT, 0, 0);
  const double emcal_r = m_tower_geomEM->get_tower_geometry(tkey)->get_center_radius();
  // const double hcalin_r = m_tower_geomIH->get_tower_geometry(tikey)->get_center_radius();
  // const double hcalout_r = m_tower_geomOH->get_tower_geometry(tokey)->get_center_radius();

  int ijet = 0;
  for (auto jet : *reco_jets)
  {
    float calibpt = 0;
    if (m_calibrate_jets && !m_selfjes)
    {
      Jet *jet_calib = calib_jets->get_jet(ijet);
      if (jet_calib) calibpt = jet_calib->get_pt();
    }
    ijet++;

    float pt = (m_calibrate_jets && !m_selfjes ? calibpt : jet->get_pt());
    if (!m_selfjes && pt < m_pt_cut) continue;

    const float jet_eta = jet->get_eta();
    const float jet_phi = jet->get_phi();

    const double z0 = sinh(jet_eta) * emcal_r;
    const double z = z0 + m_vertex_z;
    const double det_eta = asinh(z / emcal_r);

    //float jet_total_eT = 0;
    float jet_total_e = 0;
    float eTFrac_emcal = 0;
    float eTFrac_ihcal = 0;
    float eTFrac_ohcal = 0;

    for (const auto &comp : jet->get_comp_vec())
    {
      const unsigned int channel = comp.second;
      TowerInfo *tower = nullptr;
      //float tower_eta = 0;
      //float tower_eT = 0;
      float tower_e = 0;

      if (comp.first == 26 || comp.first == 30)
      {  // IHCal
        if (!m_hcalin_towers) continue;
        tower = m_hcalin_towers->get_tower_at_channel(channel);
        if (!tower || !tower->get_isGood()) continue;
        // unsigned int calokey = m_hcalin_towers->encode_key(channel);
        // int ieta = m_hcalin_towers->getTowerEtaBin(calokey);
        // int iphi = m_hcalin_towers->getTowerPhiBin(calokey);
        // const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALIN, ieta, iphi);
        // const float old_tower_eta = m_tower_geomIH->get_tower_geometry(key)->get_eta();
        // const float tower_z = hcalin_r * sinh(old_tower_eta);
        // tower_eta = asinh((tower_z - m_vertex_z) / hcalin_r);
        tower_e = tower->get_energy();
        //tower_eT = tower_e / std::cosh(tower_eta);
        eTFrac_ihcal += tower_e;
      }
      else if (comp.first == 27 || comp.first == 31)
      {  // OHCal
        if (!m_hcalout_towers) continue;
        tower = m_hcalout_towers->get_tower_at_channel(channel);
        if (!tower || !tower->get_isGood()) continue;
        // unsigned int calokey = m_hcalout_towers->encode_key(channel);
        // int ieta = m_hcalout_towers->getTowerEtaBin(calokey);
        // int iphi = m_hcalout_towers->getTowerPhiBin(calokey);
        // const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALOUT, ieta, iphi);
        // const float old_tower_eta = m_tower_geomOH->get_tower_geometry(key)->get_eta();
        // const float tower_z = hcalout_r * sinh(old_tower_eta);
        // tower_eta = asinh((tower_z - m_vertex_z) / hcalout_r);
        tower_e = tower->get_energy();
        //tower_eT = tower_e / std::cosh(tower_eta);
        eTFrac_ohcal += tower_e;
      }
      else if (comp.first == 28 || comp.first == 29)
      {  // EMCal (retower)
        if (!m_emcal_towers) continue;
        tower = m_emcal_towers->get_tower_at_channel(channel);
        if (!tower || !tower->get_isGood()) continue;
        // unsigned int calokey = m_emcal_towers->encode_key(channel);
        // int ieta = m_emcal_towers->getTowerEtaBin(calokey);
        // int iphi = m_emcal_towers->getTowerPhiBin(calokey);
        // // retowered EMCal lives on the IHCal eta/phi grid, same as DijetTreeMaker
        // const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALIN, ieta, iphi);
        // const float old_tower_eta = m_tower_geomIH->get_tower_geometry(key)->get_eta();
        // const float tower_z = emcal_r * sinh(old_tower_eta);
        // tower_eta = asinh((tower_z - m_vertex_z) / emcal_r);
        tower_e = tower->get_energy();
        //tower_eT = tower_e / std::cosh(tower_eta);
        eTFrac_emcal += tower_e;
      }
      else
      {
        continue;
      }

      jet_total_e += tower_e;
      //jet_total_eT += tower_eT;
    }

    if (jet_total_e < 0) continue;

    eTFrac_emcal /= jet_total_e;
    eTFrac_ihcal /= jet_total_e;
    eTFrac_ohcal /= jet_total_e;
    // if (pt > 5)
    //   {
    // 	std::cout << "ijet :" << ijet << " " << pt << std::endl;
    // 	std::cout << m_vertex_z <<  " / " << eTFrac_emcal << std::endl;
    //   }
    if (m_calibrate_jets && m_selfjes)
      {
	double calibpt = GetCalibratedPt(pt, eTFrac_emcal);
	//double zcalibpt = GetZCorrectedPt(calibpt, m_vertex_z);
	pt = calibpt;
	if (pt < m_pt_cut) continue;
      }

    RecoJet rj;
    rj.pt = pt;
    rj.eta = jet_eta;
    rj.eta_det = det_eta;
    rj.phi = jet_phi;
    rj.emcal = eTFrac_emcal;
    rj.e = jet_total_e;
    jets.push_back(rj);
  }

  std::sort(jets.begin(), jets.end(), [](const RecoJet &a, const RecoJet &b) { return a.pt > b.pt; });

  return jets;
}

//____________________________________________________________________________..
std::vector<JerHistoMaker::TruthJet> JerHistoMaker::collectTruthJets(PHCompositeNode *topNode)
{
  std::vector<TruthJet> jets;

  std::string truthJetName = Form("AntiKt_Truth_r%02d", m_cone_size);
  JetContainer *truth_jets = findNode::getClass<JetContainer>(topNode, truthJetName);
  if (!truth_jets) return jets;

  for (auto jet : *truth_jets)
  {
    if (jet->get_pt() < m_truth_pt_cut) continue;
    TruthJet tj;
    tj.pt = jet->get_pt();
    tj.eta = jet->get_eta();
    tj.phi = jet->get_phi();
    jets.push_back(tj);
  }

  std::sort(jets.begin(), jets.end(), [](const TruthJet &a, const TruthJet &b) { return a.pt > b.pt; });

  return jets;
}

void JerHistoMaker::fillTruthMatching(const std::vector<RecoJet> &jets, const std::vector<TruthJet> &tjets)
{
  if (jets.empty() || tjets.empty()) return;

  const float matchDR = (m_jes_match_dr > 0) ? m_jes_match_dr : 0.75 * 0.1 * m_cone_size;

  struct Candidate
  {
    std::size_t ri;
    std::size_t ti;
    float dR;
  };
  std::vector<Candidate> candidates;
  for (std::size_t ri = 0; ri < jets.size(); ri++)
  {
    for (std::size_t ti = 0; ti < tjets.size(); ti++)
    {
      const float dR = getDR(jets[ri].eta, jets[ri].phi, tjets[ti].eta, tjets[ti].phi);
      if (dR < matchDR) candidates.push_back({ri, ti, dR});
    }
  }
  std::sort(candidates.begin(), candidates.end(), [](const Candidate &a, const Candidate &b) { return a.dR < b.dR; });

  std::vector<bool> recoUsed(jets.size(), false);
  std::vector<bool> truthUsed(tjets.size(), false);

  for (const auto &c : candidates)
  {
    if (recoUsed[c.ri] || truthUsed[c.ti]) continue;
    recoUsed[c.ri] = true;
    truthUsed[c.ti] = true;

    const float truthPt = tjets[c.ti].pt;
    const float recoPt = jets[c.ri].pt;
    const float response = recoPt / truthPt;
    const float emfrac = jets[c.ri].emcal;

    h2_response_vs_truth_pt->Fill(truthPt, response, m_event_weight);
    h2_response_vs_reco_pt->Fill(recoPt, response, m_event_weight);

    for (std::size_t iem = 0; iem + 1 < m_jes_em_bin_edges.size(); iem++)
    {
      if (emfrac >= m_jes_em_bin_edges[iem] && emfrac < m_jes_em_bin_edges[iem + 1])
      {
        h2_response_vs_truth_pt_em[iem]->Fill(truthPt, response, m_event_weight);
        h2_response_vs_reco_pt_em[iem]->Fill(recoPt, response, m_event_weight);
        break;
      }
    }
  }
}
//____________________________________________________________________________..
int JerHistoMaker::process_event(PHCompositeNode *topNode)
{
  m_nevent++;
  h_cutflow->Fill(0.0);

  GlobalVertexMap *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  m_vertex_z = -999;
  if (vertexmap)
  {
    std::vector<GlobalVertex::VTXTYPE> vtxtypes{GlobalVertex::VTXTYPE::MBD};
    std::vector<GlobalVertex *> vertices = vertexmap->get_gvtxs_with_type(vtxtypes);
    if (!vertices.empty() && vertices.at(0))
    {
      m_vertex_z = vertices.at(0)->get_z();
    }
  }
  if (std::isnan(m_vertex_z)) m_vertex_z = -999;
  if (fabs(m_vertex_z) > m_vertex_cut) return Fun4AllReturnCodes::EVENT_OK;
  h_cutflow->Fill(1);

  // --- min-bias / jet-trigger flags: hardware GL1 bits for data, MBD
  //     coincidence + L1 trigger emulator for sim ---
  bool trig = false;
  bool mbtrig = false;
  if (!m_is_sim)
  {
    Gl1Packet *gl1p = findNode::getClass<Gl1Packet>(topNode, m_gl1_packet_id);
    if (!gl1p)
    {
      std::cout << "JerHistoMaker: no GL1 packet, skipping event" << std::endl;
      return Fun4AllReturnCodes::EVENT_OK;
    }
    const ULong64_t gl1_scaled = gl1p->getScaledVector();
    trig = (((gl1_scaled >> m_jet_trigger_bit) & 0x1) == 0x1);
    mbtrig = (((gl1_scaled >> m_minbias_trigger_bit) & 0x1) == 0x1);
  }
  else
  {
    mbtrig = computeMbdHit(topNode);
    if (m_triggeranalyzer)
    {
      m_triggeranalyzer->decodeTriggers(topNode);
      trig = m_triggeranalyzer->didTriggerFire(m_jet_trigger_emulator_id);
    }
  }
  if (!trig && !mbtrig) return Fun4AllReturnCodes::EVENT_OK;
  h_cutflow->Fill(2);

  m_tower_geomEM = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  m_tower_geomIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  m_tower_geomOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!m_tower_geomEM || !m_tower_geomIH || !m_tower_geomOH)
  {
    std::cout << "JerHistoMaker: missing tower geometry node, skipping event" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }

  if (!passesEventTimingCut(topNode)) return Fun4AllReturnCodes::EVENT_OK;
  h_cutflow->Fill(3);

  // --- sim-mode pT-hat stitching cut: reject the whole event (reco and
  //     truth alike) unless the leading truth jet pT is in the slice of the
  //     generator spectrum this job's sample was assigned (SetLeadTruthPtRange).
  //     Collected once here and reused below for the truth-level dijet so a
  //     sim event only pays for truth-jet collection once. ---
  std::vector<TruthJet> tjets;
  if (m_is_sim)
  {
    tjets = collectTruthJets(topNode);
    const float leadTruthPt = tjets.empty() ? -1 : tjets.front().pt;
    if (leadTruthPt < m_lead_truth_pt_min || leadTruthPt >= m_lead_truth_pt_max)
    {
      return Fun4AllReturnCodes::EVENT_OK;
    }
    h_lead_truth_pt->Fill(leadTruthPt, m_event_weight);
  }

  // ===================== reco-level dijet =====================
  std::vector<RecoJet> jets = collectJets(topNode);
  if (jets.size() >= 2)
  {
    h_cutflow->Fill(4);

    if (checkDijetReco(jets))
    {
      h_cutflow->Fill(5);

      const RecoJet &j0 = jets.at(0);
      const RecoJet &j1 = jets.at(1);

      const float pt1 = j0.pt;
      const float pt2 = j1.pt;
      const float em1 = j0.emcal;
      const float em2 = j1.emcal;

      const float dphi = fabs(getDPHI(j0.phi, j1.phi));

      float trigger_jet = pt1;
      float probe_jet = pt2;

      float third_jet = 0;
      if (jets.size() >= 3) third_jet = jets.at(2).pt;

      if (s_rng.Uniform() > 0.5) std::swap(trigger_jet, probe_jet);

      float ptv = trigger_jet * cos(dphi / 2) + probe_jet * cos(dphi / 2);
      float ptp = trigger_jet * sin(dphi / 2) - probe_jet * sin(dphi / 2);
      const float ptem = (em1 * pt1 + em2 * pt2) / (pt1 + pt2);
      const float pta = (trigger_jet + probe_jet) / 2.;
      const float aj = (trigger_jet - probe_jet) / (trigger_jet + probe_jet);

      bool mb_fill = true;
      bool trig_fill = true;
      if (mbtrig && (pta < m_mb_pt_floor || pta >= m_first_trigger_pt)) mb_fill = false;
      if (trig && (pta < m_first_trigger_pt)) trig_fill = false;

      if (trig_fill || mb_fill)
      {
        if (s_rng.Uniform() > 0.5) ptv = -1 * ptv;

        h_cutflow->Fill(6);

        hp_avgpt->Fill(pta, pta, m_event_weight);
        h_trigger_ptv_pta->Fill(pta, ptv, m_event_weight);
        hp_trigger_ptv_pta->Fill(pta, ptv, m_event_weight);
        h_trigger_ptp_pta->Fill(pta, ptp, m_event_weight);
        hp_trigger_ptp_pta->Fill(pta, ptp, m_event_weight);
        hp_cosdphi_pta->Fill(pta, fabs(cos(dphi)), m_event_weight);

        if (trigger_jet >= m_reco_cut && probe_jet >= m_reco_cut && dphi >= m_dphi_cut)
        {
          for (std::size_t i3 = 0; i3 < m_third_jet_cuts.size(); i3++)
          {
            if (third_jet >= m_third_jet_cuts[i3]) continue;

            h2_aj_avgpt_3jet[i3]->Fill(pta, aj, m_event_weight);
            hp_aj_avgpt_3jet[i3]->Fill(pta, aj, m_event_weight);
            hp_avgpt_3jet[i3]->Fill(pta, pta, m_event_weight);

            h_trigger_ptv_pta_3jet[i3]->Fill(pta, ptv, m_event_weight);
            hp_trigger_ptv_pta_3jet[i3]->Fill(pta, ptv, m_event_weight);

            h_trigger_ptem_pta_3jet[i3]->Fill(pta, ptem, m_event_weight);
            h_lead_ptem_pta_3jet[i3]->Fill(pta, em1, m_event_weight);
            h_sublead_ptem_pta_3jet[i3]->Fill(pta, em2, m_event_weight);
            hp_trigger_ptem_pta_3jet[i3]->Fill(pta, ptem, m_event_weight);
            hp_lead_ptem_pta_3jet[i3]->Fill(pta, em1, m_event_weight);
            hp_sublead_ptem_pta_3jet[i3]->Fill(pta, em2, m_event_weight);

            h_trigger_ptp_pta_3jet[i3]->Fill(pta, ptp, m_event_weight);
            hp_trigger_ptp_pta_3jet[i3]->Fill(pta, ptp, m_event_weight);
            hp_cosdphi_pta_3jet[i3]->Fill(pta, fabs(cos(dphi)), m_event_weight);
          }
        }

        const float ema = (em1 * pt1 + em2 * pt2) / (pt1 + pt2);
        for (std::size_t iem = 0; iem + 1 < m_em_bin_edges.size(); iem++)
        {
          if (ema >= m_em_bin_edges[iem] && ema < m_em_bin_edges[iem + 1])
          {
            hp_em_avgpt[iem]->Fill(pta, pta, m_event_weight);
            h_em_trigger_ptv_pta[iem]->Fill(pta, ptv, m_event_weight);
            hp_em_trigger_ptv_pta[iem]->Fill(pta, ptv, m_event_weight);
            h_em_trigger_ptp_pta[iem]->Fill(pta, ptp, m_event_weight);
            hp_em_trigger_ptp_pta[iem]->Fill(pta, ptp, m_event_weight);
            hp_em_cosdphi_pta[iem]->Fill(pta, fabs(cos(dphi)), m_event_weight);
            break;
          }
        }
      }
    }
  }
  // ===================== truth matching / JES response (sim only) =========
  // uses every reco/truth jet in the event, independent of the dijet
  // selection above -- this is a single-jet response study, not a dijet one
  if (m_is_sim)
  {
    fillTruthMatching(jets, tjets);
  }

  // ===================== truth-level dijet (sim only) =====================
  if (m_is_sim)
  {
    // tjets was already collected above for the pT-hat stitching cut
    if (checkDijetTruth(tjets))
    {
      const TruthJet &t0 = tjets.at(0);
      const TruthJet &t1 = tjets.at(1);

      const float dphi_t = fabs(getDPHI(t0.phi, t1.phi));

      float trigger_jet_t = t0.pt;
      float probe_jet_t = t1.pt;

      float third_jet_t = 0;
      if (tjets.size() >= 3) third_jet_t = tjets.at(2).pt;

      if (s_rng.Uniform() > 0.5) std::swap(trigger_jet_t, probe_jet_t);

      float ptv_t = trigger_jet_t * cos(dphi_t / 2) + probe_jet_t * cos(dphi_t / 2);
      float ptp_t = trigger_jet_t * sin(dphi_t / 2) - probe_jet_t * sin(dphi_t / 2);
      const float pta_t = (trigger_jet_t + probe_jet_t) / 2.;
      const float aj_t = (trigger_jet_t - probe_jet_t) / (trigger_jet_t + probe_jet_t);

      // gate the truth fill with the same trigger acceptance window used for
      // reco, but evaluated at the truth-level <pt> -- the actual hardware
      // (or emulated) trigger decision (trig/mbtrig) is unchanged, only the
      // <pt> window test is redone against pta_t
      bool mb_fill_t = true;
      bool trig_fill_t = true;
      if (mbtrig && (pta_t < m_mb_pt_floor || pta_t >= m_first_trigger_pt)) mb_fill_t = false;
      if (trig && (pta_t < m_first_trigger_pt)) trig_fill_t = false;

      if (trig_fill_t || mb_fill_t)
      {
        if (s_rng.Uniform() > 0.5) ptv_t = -1 * ptv_t;

        h_cutflow->Fill(7);

        hp_avgpt_truth->Fill(pta_t, pta_t, m_event_weight);
        h_trigger_ptv_pta_truth->Fill(pta_t, ptv_t, m_event_weight);
        hp_trigger_ptv_pta_truth->Fill(pta_t, ptv_t, m_event_weight);
        h_trigger_ptp_pta_truth->Fill(pta_t, ptp_t, m_event_weight);
        hp_trigger_ptp_pta_truth->Fill(pta_t, ptp_t, m_event_weight);
        hp_cosdphi_pta_truth->Fill(pta_t, fabs(cos(dphi_t)), m_event_weight);

        if (trigger_jet_t >= m_reco_cut && probe_jet_t >= m_reco_cut && dphi_t >= m_dphi_cut)
        {
          for (std::size_t i3 = 0; i3 < m_third_jet_cuts.size(); i3++)
          {
            if (third_jet_t >= m_third_jet_cuts[i3]) continue;

            h2_aj_avgpt_truth_3jet[i3]->Fill(pta_t, aj_t, m_event_weight);
            hp_aj_avgpt_truth_3jet[i3]->Fill(pta_t, aj_t, m_event_weight);
            hp_avgpt_truth_3jet[i3]->Fill(pta_t, pta_t, m_event_weight);

            h_trigger_ptv_pta_truth_3jet[i3]->Fill(pta_t, ptv_t, m_event_weight);
            hp_trigger_ptv_pta_truth_3jet[i3]->Fill(pta_t, ptv_t, m_event_weight);
            h_trigger_ptp_pta_truth_3jet[i3]->Fill(pta_t, ptp_t, m_event_weight);
            hp_trigger_ptp_pta_truth_3jet[i3]->Fill(pta_t, ptp_t, m_event_weight);
            hp_cosdphi_pta_truth_3jet[i3]->Fill(pta_t, fabs(cos(dphi_t)), m_event_weight);
          }
        }
      }
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

double JerHistoMaker::GetCalibratedPt(double recopt, double emfrac) {
  TAxis *xa = m_h_jes_calibration->GetXaxis();
  TAxis *ya = m_h_jes_calibration->GetYaxis();

  double x_lo = xa->GetBinCenter(1);
  double x_hi = xa->GetBinCenter(xa->GetNbins());
  double y_lo = ya->GetBinCenter(1);
  double y_hi = ya->GetBinCenter(ya->GetNbins());

  if (recopt < x_lo) recopt = x_lo;
  if (recopt > x_hi) recopt = x_hi;
  if (emfrac < y_lo) emfrac = y_lo;
  if (emfrac > y_hi) emfrac = y_hi;
  double pp = m_h_jes_calibration->Interpolate(recopt, emfrac);
  // if (recopt > 5)
  //   {
  //     std::cout << recopt << " --> " << pp << std::endl;
  //   }  
  return pp;
}

double JerHistoMaker::GetZCorrectedPt(double calibpt, double zvtx) {

  double calibpt_zcorrect = calibpt * m_f_z_dependence->Eval(zvtx);
  if (calibpt > 6)
    {
      std::cout << calibpt << " --> " << calibpt_zcorrect << std::endl;
    }
  return calibpt_zcorrect;
}
//____________________________________________________________________________..
int JerHistoMaker::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "JerHistoMaker::End - processed " << m_nevent << " events" << std::endl;
  m_outfile->cd();
  m_outfile->Write();
  m_outfile->Close();
  return Fun4AllReturnCodes::EVENT_OK;
}
