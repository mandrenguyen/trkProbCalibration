#include <TCanvas.h>
#include <TChain.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TPad.h>
#include <TLine.h>
#include <TMath.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace jpcompare {
constexpr int kMaxJets = 1024;
constexpr int kMaxTracks = 20000;

struct Cat {
  double pmin, pmax, etamin, etamax;
  int nhmin, nhmax, npixmin, npixmax;
  double chimin, chimax;
  int firstPix;
  const char* label;
};

std::vector<Cat> cats() {
  return {
    {0.1,999.,0.,4.5,1,50,1,99,0.,5.,-1,"cat0 no first pixel"},
    {0.1,999.,0.,4.5,1,50,1,3,0.,5.,1,"cat1 1-3 pixel hits"},
    {0.1,3.,0.,1.,1,50,4,99,0.,5.,1,"cat2 |eta|<1, p<3"},
    {3.,6.,0.,1.,1,50,4,99,0.,5.,1,"cat3 |eta|<1, 3<p<6"},
    {6.,999.,0.,1.,1,50,4,99,0.,5.,1,"cat4 |eta|<1, p>6"},
    {0.1,6.,1.,2.,1,50,4,99,0.,5.,1,"cat5 1<|eta|<2, p<6"},
    {6.,12.,1.,2.,1,50,4,99,0.,5.,1,"cat6 1<|eta|<2, 6<p<12"},
    {12.,999.,1.,2.,1,50,4,99,0.,5.,1,"cat7 1<|eta|<2, p>12"},
    {0.1,18.,2.,4.5,1,50,4,99,0.,5.,1,"cat8 |eta|>2, p<18"},
    {18.,999.,2.,4.5,1,50,4,99,0.,5.,1,"cat9 |eta|>2, p>18"}
  };
}

double dphi(double a, double b) {
  double d = a - b;
  while (d > TMath::Pi()) d -= 2. * TMath::Pi();
  while (d <= -TMath::Pi()) d += 2. * TMath::Pi();
  return d;
}

double dr(double e1, double p1, double e2, double p2) {
  const double de = e1 - e2;
  const double dp = dphi(p1, p2);
  return std::sqrt(de * de + dp * dp);
}

bool passTrk(int nh, int npix, float dxy, float pt, float len, float chi2,
             float dz, float dist, float trkEta, float trkPhi, float jetEta, float jetPhi) {
  return nh >= 8 && std::fabs(dxy) < 0.2 && npix >= 2 && pt > 1.0 &&
         len < 5.0 && chi2 < 5.0 && std::fabs(dist) < 0.07 &&
         std::fabs(dz) < 17.0 && dr(trkEta, trkPhi, jetEta, jetPhi) < 0.3;
}

int findCat(const std::vector<Cat>& cs, float eta, int nh, int npix, int firstPix, float p, float chi2) {
  const double ae = std::fabs(eta);
  for (unsigned i = 0; i < cs.size(); ++i) {
    const auto& c = cs[i];
    if (!(ae >= c.etamin && ae < c.etamax)) continue;
    if (!(p >= c.pmin && p < c.pmax)) continue;
    if (!(nh >= c.nhmin && nh <= c.nhmax)) continue;
    if (!(npix >= c.npixmin && npix <= c.npixmax)) continue;
    if (!(chi2 >= c.chimin && chi2 <= c.chimax)) continue;
    if (c.firstPix == 1 && firstPix != 1) continue;
    if (c.firstPix == -1 && firstPix != 0) continue;
    return static_cast<int>(i);
  }
  return -1;
}

template <class T>
void setBranch(TTree& t, const char* name, T* ptr, bool required = true) {
  if (!t.GetBranch(name)) {
    if (required) throw std::runtime_error(std::string("missing branch ") + name);
    return;
  }
  t.SetBranchStatus(name, 1);
  t.SetBranchAddress(name, ptr);
}

std::vector<std::string> expandInputs(const char* spec) {
  std::vector<std::string> out;
  std::string s(spec ? spec : "");
  if (s.empty()) return out;
  if (s[0] == '@') s = s.substr(1);
  const bool isList = s.size() >= 4 && (s.substr(s.size() - 4) == ".txt" || s.substr(s.size() - 5) == ".list");
  if (isList) {
    std::ifstream in(s);
    if (!in) throw std::runtime_error("cannot open input list " + s);
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      out.push_back(line);
    }
  } else {
    out.push_back(s);
  }
  return out;
}

struct SampleHists {
  std::string name;
  std::unique_ptr<TH1D> trkProbSigned;
  std::unique_ptr<TH1D> trkProbNegAbs;
  std::unique_ptr<TH1D> trkProbPos;
  std::unique_ptr<TH1D> discrJP;
  std::vector<std::unique_ptr<TH1D>> discrJPFlavor;
  std::vector<std::unique_ptr<TH1D>> catNegAbs;
  long long events = 0;
  double weightedEvents = 0.;
};

std::unique_ptr<TH1D> makeHist(const std::string& n, const std::string& title, int nb, double lo, double hi) {
  auto h = std::make_unique<TH1D>(n.c_str(), title.c_str(), nb, lo, hi);
  h->Sumw2();
  h->SetDirectory(nullptr);
  return h;
}

SampleHists makeSample(const char* sampleName) {
  SampleHists s;
  s.name = sampleName;
  std::string base(sampleName);
  std::replace(base.begin(), base.end(), ' ', '_');
  s.trkProbSigned = makeHist("h_" + base + "_trkProbSigned", ";signed 3D track probability;tracks", 100, -1., 1.);
  s.trkProbNegAbs = makeHist("h_" + base + "_trkProbNegAbs", ";|3D track probability| for negative-IP tracks;tracks", 50, 0., 1.);
  s.trkProbPos = makeHist("h_" + base + "_trkProbPos", ";3D track probability for positive-IP tracks;tracks", 50, 0., 1.);
  s.discrJP = makeHist("h_" + base + "_discrJP", ";JetProbability discriminator;jets", 100, 0., 3.);
  const char* flavorNames[] = {"b", "c", "light"};
  for (const auto* flavor : flavorNames) {
    s.discrJPFlavor.push_back(makeHist("h_" + base + "_discrJP_" + flavor, ";JetProbability discriminator;jets", 100, 0., 3.));
  }
  const auto cs = cats();
  for (unsigned i = 0; i < cs.size(); ++i) {
    s.catNegAbs.push_back(makeHist("h_" + base + Form("_cat%u_negAbs", i), ";|3D track probability|;tracks", 50, 0., 1.));
  }
  return s;
}

void fillSample(SampleHists& s, const char* inputSpec, bool useWeight, double minJetPt, Long64_t maxEvents) {
  TChain jt("ak4PFJetAnalyzer/t");
  TChain hi("hiEvtAnalyzer/HiTree");
  const auto inputs = expandInputs(inputSpec);
  if (inputs.empty()) throw std::runtime_error("empty input list");
  for (const auto& input : inputs) {
    jt.Add(input.c_str());
    hi.Add(input.c_str());
  }
  if (jt.GetEntries() <= 0) throw std::runtime_error(std::string("no ak4PFJetAnalyzer/t entries for ") + inputSpec);

  jt.SetBranchStatus("*", 0);
  hi.SetBranchStatus("*", 0);

  int nref = 0, ntrk = 0;
  float jtpt[kMaxJets] = {0}, jteta[kMaxJets] = {0}, jtphi[kMaxJets] = {0}, discr_pfJP[kMaxJets] = {0};
  int jtNbHad[kMaxJets] = {0}, jtNcHad[kMaxJets] = {0};
  int trkJetId[kMaxTracks] = {0}, trkNHits[kMaxTracks] = {0}, trkNPixHits[kMaxTracks] = {0}, trkFirstPixHit[kMaxTracks] = {0};
  float trkPt[kMaxTracks] = {0}, trkEta[kMaxTracks] = {0}, trkPhi[kMaxTracks] = {0}, trkP[kMaxTracks] = {0};
  float trkDxy[kMaxTracks] = {0}, trkChi2[kMaxTracks] = {0}, trkDecayLength[kMaxTracks] = {0};
  float trkIp3d[kMaxTracks] = {0}, trkIpProb3d[kMaxTracks] = {0}, trkDistToAxis[kMaxTracks] = {0}, trkDz[kMaxTracks] = {0};
  float weight = 1.0;

  setBranch(jt, "nref", &nref);
  setBranch(jt, "jtpt", jtpt);
  setBranch(jt, "jteta", jteta);
  setBranch(jt, "jtphi", jtphi);
  setBranch(jt, "discr_pfJP", discr_pfJP);
  const bool haveJetFlavor = jt.GetBranch("jtNbHad") && jt.GetBranch("jtNcHad");
  if (haveJetFlavor) {
    setBranch(jt, "jtNbHad", jtNbHad);
    setBranch(jt, "jtNcHad", jtNcHad);
  }
  setBranch(jt, "ntrk", &ntrk);
  setBranch(jt, "trkJetId", trkJetId);
  setBranch(jt, "trkPt", trkPt);
  setBranch(jt, "trkEta", trkEta);
  setBranch(jt, "trkPhi", trkPhi);
  setBranch(jt, "trkP", trkP);
  setBranch(jt, "trkDxy", trkDxy);
  setBranch(jt, "trkChi2", trkChi2);
  setBranch(jt, "trkNHits", trkNHits);
  setBranch(jt, "trkNPixHits", trkNPixHits);
  setBranch(jt, "trkFirstPixHit", trkFirstPixHit);
  setBranch(jt, "trkDecayLength", trkDecayLength);
  setBranch(jt, "trkIp3d", trkIp3d);
  setBranch(jt, "trkIpProb3d", trkIpProb3d);
  setBranch(jt, "trkDistToAxis", trkDistToAxis);
  setBranch(jt, "trkDz", trkDz);

  const bool haveWeight = useWeight && hi.GetBranch("weight");
  if (haveWeight) {
    hi.SetBranchStatus("weight", 1);
    hi.SetBranchAddress("weight", &weight);
  }
  if (useWeight && !haveWeight) std::cerr << "Warning: requested weights, but HiTree/weight is missing; using unit weights\n";

  const auto cs = cats();
  const Long64_t entries = maxEvents > 0 ? std::min(maxEvents, jt.GetEntries()) : jt.GetEntries();
  for (Long64_t e = 0; e < entries; ++e) {
    if (e % 10000 == 0) std::cout << s.name << " event " << e << " / " << entries << std::endl;
    jt.GetEntry(e);
    weight = 1.0;
    if (haveWeight) hi.GetEntry(e);
    const double w = haveWeight ? weight : 1.0;
    if (nref > kMaxJets || ntrk > kMaxTracks) throw std::runtime_error("array bound exceeded");
    ++s.events;
    s.weightedEvents += w;

    std::vector<char> selectedJet(nref, 0);
    for (int j = 0; j < nref; ++j) {
      if (std::fabs(jteta[j]) >= 2.5 || jtpt[j] < minJetPt) continue;
      selectedJet[j] = 1;
      if (std::isfinite(discr_pfJP[j])) {
        s.discrJP->Fill(discr_pfJP[j], w);
        if (haveJetFlavor) {
          const int flavorIndex = (jtNbHad[j] > 0) ? 0 : ((jtNcHad[j] > 0) ? 1 : 2);
          s.discrJPFlavor[flavorIndex]->Fill(discr_pfJP[j], w);
        }
      }
    }

    for (int it = 0; it < ntrk; ++it) {
      const int j = trkJetId[it];
      if (j < 0 || j >= nref || !selectedJet[j]) continue;
      if (!passTrk(trkNHits[it], trkNPixHits[it], trkDxy[it], trkPt[it], trkDecayLength[it], trkChi2[it], trkDz[it], trkDistToAxis[it], trkEta[it], trkPhi[it], jteta[j], jtphi[j])) continue;
      const double p = trkIpProb3d[it];
      if (!std::isfinite(p) || p < -1.0001 || p > 1.0001) continue;
      s.trkProbSigned->Fill(p, w);
      if (trkIp3d[it] < 0) {
        s.trkProbNegAbs->Fill(std::fabs(p), w);
        const int c = findCat(cs, trkEta[it], trkNHits[it], trkNPixHits[it], trkFirstPixHit[it], trkP[it], trkChi2[it]);
        if (c >= 0) s.catNegAbs[c]->Fill(std::fabs(p), w);
      } else if (trkIp3d[it] > 0) {
        s.trkProbPos->Fill(std::fabs(p), w);
      }
    }
  }
}

void normalizeShape(TH1D* h) {
  const double integral = h->Integral(0, h->GetNbinsX() + 1);
  if (integral > 0.) h->Scale(1. / integral);
}

void drawOverlay(TH1D* before, TH1D* after, const char* title, const char* outBase, bool logy = false) {
  auto b = std::unique_ptr<TH1D>(static_cast<TH1D*>(before->Clone(Form("%s_before_shape", before->GetName()))));
  auto a = std::unique_ptr<TH1D>(static_cast<TH1D*>(after->Clone(Form("%s_after_shape", after->GetName()))));
  b->SetDirectory(nullptr);
  a->SetDirectory(nullptr);
  normalizeShape(b.get());
  normalizeShape(a.get());
  b->SetLineColor(kBlack);
  b->SetMarkerColor(kBlack);
  b->SetMarkerStyle(20);
  b->SetMarkerSize(0.75);
  a->SetLineColor(kRed + 1);
  a->SetMarkerColor(kRed + 1);
  a->SetMarkerStyle(24);
  a->SetMarkerSize(0.75);
  const double ymax = 1.35 * std::max(b->GetMaximum(), a->GetMaximum());
  b->SetMaximum(logy ? std::max(1e-1, ymax * 20.) : ymax);
  if (logy) b->SetMinimum(1e-7);
  b->GetYaxis()->SetTitle("normalized entries");

  TCanvas c("c", "c", 900, 750);
  c.SetTickx();
  c.SetTicky();
  if (logy) c.SetLogy();
  b->Draw("E1");
  a->Draw("E1 same");
  TLegend leg(0.58, 0.74, 0.88, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(b.get(), "before JP recalib", "lep");
  leg.AddEntry(a.get(), "after JP recalib", "lep");
  leg.Draw();
  TLatex lat;
  lat.SetNDC();
  lat.SetTextFont(42);
  lat.SetTextSize(0.042);
  lat.DrawLatex(0.14, 0.92, title);
  c.Print(Form("%s.png", outBase));
  c.Print(Form("%s.pdf", outBase));
}


void drawOverlayWithRatio(TH1D* before, TH1D* after, const char* title, const char* outBase, bool logy = false) {
  auto b = std::unique_ptr<TH1D>(static_cast<TH1D*>(before->Clone(Form("%s_before_ratio_shape", before->GetName()))));
  auto a = std::unique_ptr<TH1D>(static_cast<TH1D*>(after->Clone(Form("%s_after_ratio_shape", after->GetName()))));
  b->SetDirectory(nullptr);
  a->SetDirectory(nullptr);
  normalizeShape(b.get());
  normalizeShape(a.get());
  b->SetLineColor(kBlack);
  b->SetMarkerColor(kBlack);
  b->SetMarkerStyle(20);
  b->SetMarkerSize(0.75);
  a->SetLineColor(kRed + 1);
  a->SetMarkerColor(kRed + 1);
  a->SetMarkerStyle(24);
  a->SetMarkerSize(0.75);

  auto ratio = std::unique_ptr<TH1D>(static_cast<TH1D*>(a->Clone(Form("%s_after_over_before", after->GetName()))));
  ratio->SetDirectory(nullptr);
  ratio->Divide(a.get(), b.get(), 1.0, 1.0);
  ratio->SetLineColor(kBlue + 1);
  ratio->SetMarkerColor(kBlue + 1);
  ratio->SetMarkerStyle(20);
  ratio->SetMarkerSize(0.65);
  ratio->GetYaxis()->SetTitle("after / before");
  ratio->GetYaxis()->SetNdivisions(505);
  ratio->GetYaxis()->SetTitleSize(0.10);
  ratio->GetYaxis()->SetTitleOffset(0.42);
  ratio->GetYaxis()->SetLabelSize(0.08);
  ratio->GetXaxis()->SetTitleSize(0.10);
  ratio->GetXaxis()->SetLabelSize(0.08);
  ratio->SetMinimum(0.45);
  ratio->SetMaximum(1.55);

  TCanvas c("cRatio", "cRatio", 900, 850);
  TPad top("top", "top", 0., 0.30, 1., 1.);
  TPad bot("bot", "bot", 0., 0., 1., 0.30);
  top.SetBottomMargin(0.02);
  bot.SetTopMargin(0.03);
  bot.SetBottomMargin(0.32);
  top.SetTickx();
  top.SetTicky();
  bot.SetTickx();
  bot.SetTicky();
  top.Draw();
  bot.Draw();

  top.cd();
  if (logy) top.SetLogy();
  const double ymax = 1.35 * std::max(b->GetMaximum(), a->GetMaximum());
  b->SetMaximum(logy ? std::max(1e-1, ymax * 20.) : ymax);
  if (logy) b->SetMinimum(1e-7);
  b->GetYaxis()->SetTitle("normalized entries");
  b->GetXaxis()->SetLabelSize(0.0);
  b->Draw("E1");
  a->Draw("E1 same");
  TLegend leg(0.58, 0.73, 0.88, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(b.get(), "before JP recalib", "lep");
  leg.AddEntry(a.get(), "after JP recalib", "lep");
  leg.Draw();
  TLatex lat;
  lat.SetNDC();
  lat.SetTextFont(42);
  lat.SetTextSize(0.045);
  lat.DrawLatex(0.14, 0.92, title);

  bot.cd();
  ratio->Draw("E1");
  TLine one(ratio->GetXaxis()->GetXmin(), 1.0, ratio->GetXaxis()->GetXmax(), 1.0);
  one.SetLineStyle(2);
  one.SetLineColor(kGray + 2);
  one.Draw("same");
  c.Print(Form("%s.png", outBase));
  c.Print(Form("%s.pdf", outBase));
}

void drawCategoryPanels(const SampleHists& before, const SampleHists& after, const char* outBase) {
  const auto cs = cats();
  TCanvas c("cCats", "cCats", 1400, 1000);
  c.Divide(5, 2, 0.001, 0.001);
  for (unsigned i = 0; i < cs.size(); ++i) {
    c.cd(i + 1);
    gPad->SetTickx();
    gPad->SetTicky();
    auto b = std::unique_ptr<TH1D>(static_cast<TH1D*>(before.catNegAbs[i]->Clone(Form("cat%u_before_shape", i))));
    auto a = std::unique_ptr<TH1D>(static_cast<TH1D*>(after.catNegAbs[i]->Clone(Form("cat%u_after_shape", i))));
    b->SetDirectory(nullptr);
    a->SetDirectory(nullptr);
    normalizeShape(b.get());
    normalizeShape(a.get());
    b->SetLineColor(kBlack);
    b->SetMarkerColor(kBlack);
    b->SetMarkerStyle(20);
    b->SetMarkerSize(0.45);
    a->SetLineColor(kRed + 1);
    a->SetMarkerColor(kRed + 1);
    a->SetMarkerStyle(24);
    a->SetMarkerSize(0.45);
    b->SetMaximum(1.45 * std::max(b->GetMaximum(), a->GetMaximum()));
    b->GetYaxis()->SetTitle("norm.");
    b->GetYaxis()->SetTitleSize(0.045);
    b->GetYaxis()->SetLabelSize(0.04);
    b->GetXaxis()->SetTitleSize(0.045);
    b->GetXaxis()->SetLabelSize(0.04);
    b->Draw("E1");
    a->Draw("E1 same");
    TLatex lat;
    lat.SetNDC();
    lat.SetTextFont(42);
    lat.SetTextSize(0.047);
    lat.DrawLatex(0.17, 0.86, Form("cat%u", i));
  }
  c.cd(1);
  TLegend leg(0.38, 0.72, 0.90, 0.90);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  leg.AddEntry(before.catNegAbs[0].get(), "before", "lep");
  leg.AddEntry(after.catNegAbs[0].get(), "after", "lep");
  leg.Draw();
  c.Print(Form("%s.png", outBase));
  c.Print(Form("%s.pdf", outBase));
}

void saveRoot(const SampleHists& before, const SampleHists& after, const char* outFile) {
  TFile f(outFile, "RECREATE");
  before.trkProbSigned->Write();
  before.trkProbNegAbs->Write();
  before.trkProbPos->Write();
  before.discrJP->Write();
  after.trkProbSigned->Write();
  after.trkProbNegAbs->Write();
  after.trkProbPos->Write();
  after.discrJP->Write();
  for (auto& h : before.discrJPFlavor) h->Write();
  for (auto& h : after.discrJPFlavor) h->Write();
  for (auto& h : before.catNegAbs) h->Write();
  for (auto& h : after.catNegAbs) h->Write();
  f.Close();
}
} // namespace jpcompare

void compareJPRecalibration(const char* beforeInput,
                            const char* afterInput,
                            const char* outDir = "jpRecalibrationPlots",
                            bool useWeight = true,
                            double minJetPt = 10.0,
                            Long64_t maxEvents = -1,
                            bool drawFlavor = true) {
  using namespace jpcompare;
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  TGaxis::SetMaxDigits(3);
  gSystem->mkdir(outDir, true);

  auto before = makeSample("before");
  auto after = makeSample("after");
  fillSample(before, beforeInput, useWeight, minJetPt, maxEvents);
  fillSample(after, afterInput, useWeight, minJetPt, maxEvents);

  std::cout << "before events: " << before.events << " weighted=" << before.weightedEvents << std::endl;
  std::cout << "after events:  " << after.events << " weighted=" << after.weightedEvents << std::endl;

  saveRoot(before, after, Form("%s/comparison_hists.root", outDir));
  drawOverlay(before.trkProbSigned.get(), after.trkProbSigned.get(), "Signed 3D track probability", Form("%s/trkProb3d_signed_before_after", outDir));
  drawOverlay(before.trkProbNegAbs.get(), after.trkProbNegAbs.get(), "Negative-IP 3D track probability", Form("%s/trkProb3d_negative_abs_before_after", outDir));
  drawOverlay(before.trkProbPos.get(), after.trkProbPos.get(), "Positive-IP 3D track probability", Form("%s/trkProb3d_positive_before_after", outDir));
  drawOverlayWithRatio(before.discrJP.get(), after.discrJP.get(), "JetProbability discriminator", Form("%s/discr_pfJP_before_after", outDir), true);
  if (drawFlavor) {
    const char* flavorNames[] = {"b", "c", "light"};
    const char* flavorTitles[] = {"JetProbability discriminator, b jets", "JetProbability discriminator, c jets", "JetProbability discriminator, light jets"};
    for (int i = 0; i < 3; ++i) {
      if (before.discrJPFlavor[i]->Integral() > 0. && after.discrJPFlavor[i]->Integral() > 0.) {
        drawOverlayWithRatio(before.discrJPFlavor[i].get(), after.discrJPFlavor[i].get(), flavorTitles[i], Form("%s/discr_pfJP_%s_before_after", outDir, flavorNames[i]), true);
      }
    }
  }
  drawCategoryPanels(before, after, Form("%s/trkProb3d_negative_abs_categories", outDir));
}

void compareJPRecalibrationPythia8(bool useWeight = true, Long64_t maxEvents = -1) {
  compareJPRecalibration(
    "/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/jpCalibration/parallel_Pythia8_jpCalib_final/input_chunks.txt",
    "/data_CMS/cms/mnguyen/bJetAggRun3/PPRef2024/QCD/Pythia8_recalJP_chunks_20260617/chunk_outputs_Pythia8_recalJP_20260617.txt",
    "/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/jpCalibration/plots_Pythia8_jpCalib_vs_recalJP_20260617",
    useWeight,
    10.0,
    maxEvents);
}
