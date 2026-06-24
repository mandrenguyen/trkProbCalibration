#include <algorithm>
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TGaxis.h>
#include <TH1.h>
#include <TH2.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TLatex.h>

namespace {

const char *categoryLabel(int i) {
  static const char *labels[10] = {
      "cat0: no first-pixel req.",
      "cat1: 1-3 pixel hits",
      "cat2: |#eta|<1, p<3",
      "cat3: |#eta|<1, 3<p<6",
      "cat4: |#eta|<1, p>6",
      "cat5: 1<|#eta|<2, p<6",
      "cat6: 1<|#eta|<2, 6<p<12",
      "cat7: 1<|#eta|<2, p>12",
      "cat8: |#eta|>2, p<18",
      "cat9: |#eta|>2, p>18"};
  return labels[i];
}

int colorForCat(int i) {
  static const int colors[10] = {kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1,
                                 kOrange + 7, kCyan + 2, kViolet + 7, kSpring + 5, kGray + 2};
  return colors[i];
}

void setHistStyle(TH1 *h, int i) {
  h->SetLineColor(colorForCat(i));
  h->SetMarkerColor(colorForCat(i));
  h->SetLineWidth(2);
  h->SetStats(false);
}

void drawLabel(const char *tag) {
  TLatex tex;
  tex.SetNDC();
  tex.SetTextSize(0.035);
  tex.DrawLatex(0.15, 0.93, tag);
}

TH1D *makeTailProbability(const TH1 *src, const char *name) {
  auto *tail = (TH1D *)src->Clone(name);
  tail->Reset("ICES");
  const double total = src->Integral(1, src->GetNbinsX());
  if (total <= 0.) return tail;
  double running = 0.;
  for (int b = src->GetNbinsX(); b >= 1; --b) {
    running += src->GetBinContent(b);
    tail->SetBinContent(b, running / total);
  }
  tail->GetYaxis()->SetTitle("tail integral / total");
  return tail;
}

}  // namespace

void drawJPHistos(const char *input = "jpCalibHists_Pythia8_jpCalib_chunk0000.root",
                  const char *outdir = "plots_jpCalib_chunk0000",
                  const char *tag = "Pythia8 JP calibration chunk 0000") {
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);
  gStyle->SetTitleBorderSize(0);
  gStyle->SetPalette(kBird);
  TGaxis::SetMaxDigits(3);
  gSystem->mkdir(outdir, true);

  TFile f(input);
  if (f.IsZombie()) {
    std::cerr << "Could not open " << input << std::endl;
    return;
  }

  std::vector<TH1 *> hists;
  std::vector<TH1 *> normHists;
  std::vector<TH1D *> tailHists;
  hists.reserve(10);
  normHists.reserve(10);
  tailHists.reserve(10);

  for (int i = 0; i < 10; ++i) {
    auto *h = dynamic_cast<TH1 *>(f.Get(Form("histoCat%d", i)));
    if (!h) {
      std::cerr << "Missing histoCat" << i << std::endl;
      return;
    }
    h->SetTitle("");
    hists.push_back(h);

    auto *hn = (TH1 *)h->Clone(Form("histoCat%d_norm", i));
    hn->SetDirectory(nullptr);
    if (hn->Integral() > 0.) hn->Scale(1. / hn->Integral());
    hn->GetYaxis()->SetTitle("normalized weighted entries");
    setHistStyle(hn, i);
    normHists.push_back(hn);

    auto *tail = makeTailProbability(h, Form("histoCat%d_tail", i));
    tail->SetDirectory(nullptr);
    setHistStyle(tail, i);
    tailHists.push_back(tail);
  }

  const TString base = TString(outdir) + "/jpCalibHistos";
  TCanvas c("c", "JP calibration histograms", 1200, 850);
  c.Print(base + ".pdf[");

  auto *cut = dynamic_cast<TH1 *>(f.Get("hCutflow"));
  if (cut) {
    c.Clear();
    c.SetLogy(true);
    c.SetBottomMargin(0.26);
    cut->SetTitle("");
    cut->SetStats(false);
    cut->SetFillColor(kAzure - 9);
    cut->SetLineColor(kAzure + 2);
    cut->SetLineWidth(2);
    cut->GetYaxis()->SetTitle("weighted count");
    cut->LabelsOption("v", "X");
    cut->GetXaxis()->SetLabelSize(0.032);
    cut->Draw("hist");
    drawLabel(tag);
    c.Print(base + ".pdf");
    c.Print(TString(outdir) + "/cutflow.png");
  }

  auto *catCounts = dynamic_cast<TH1 *>(f.Get("hCategoryCounts"));
  if (catCounts) {
    c.Clear();
    c.SetLogy(false);
    c.SetBottomMargin(0.12);
    catCounts->SetTitle("");
    catCounts->SetStats(false);
    catCounts->SetFillColor(kTeal - 7);
    catCounts->SetLineColor(kTeal + 3);
    catCounts->SetLineWidth(2);
    catCounts->GetYaxis()->SetTitle("weighted entries");
    for (int i = 1; i <= catCounts->GetNbinsX(); ++i) catCounts->GetXaxis()->SetBinLabel(i, Form("cat%d", i - 1));
    catCounts->Draw("hist text0");
    drawLabel(tag);
    c.Print(base + ".pdf");
    c.Print(TString(outdir) + "/category_integrals.png");
  }

  c.Clear();
  c.SetLogy(true);
  c.SetBottomMargin(0.12);
  TLegend leg(0.55, 0.48, 0.88, 0.88);
  leg.SetBorderSize(0);
  leg.SetFillStyle(0);
  double maxNorm = 0.;
  for (auto *h : normHists) maxNorm = std::max(maxNorm, h->GetMaximum());
  for (int i = 0; i < 10; ++i) {
    normHists[i]->GetXaxis()->SetRangeUser(0., 12.);
    normHists[i]->GetXaxis()->SetTitle("-IP_{3D} significance, negative IP tracks");
    normHists[i]->GetYaxis()->SetRangeUser(std::max(1.e-9, maxNorm * 1.e-6), maxNorm * 4.);
    normHists[i]->Draw(i == 0 ? "hist" : "hist same");
    leg.AddEntry(normHists[i], categoryLabel(i), "l");
  }
  leg.Draw();
  drawLabel(tag);
  c.Print(base + ".pdf");
  c.Print(TString(outdir) + "/ip3dSig_categories_normalized.png");

  c.Clear();
  c.SetLogy(true);
  c.SetBottomMargin(0.12);
  TLegend legTail(0.55, 0.48, 0.88, 0.88);
  legTail.SetBorderSize(0);
  legTail.SetFillStyle(0);
  for (int i = 0; i < 10; ++i) {
    tailHists[i]->GetXaxis()->SetRangeUser(0., 12.);
    tailHists[i]->GetXaxis()->SetTitle("-IP_{3D} significance, negative IP tracks");
    tailHists[i]->GetYaxis()->SetRangeUser(1.e-6, 1.2);
    tailHists[i]->Draw(i == 0 ? "hist" : "hist same");
    legTail.AddEntry(tailHists[i], Form("cat%d", i), "l");
  }
  legTail.Draw();
  drawLabel(tag);
  c.Print(base + ".pdf");
  c.Print(TString(outdir) + "/tail_probability_categories.png");

  c.Clear();
  c.Divide(5, 2, 0.001, 0.001);
  for (int i = 0; i < 10; ++i) {
    c.cd(i + 1)->SetLogy(true);
    auto *h = hists[i];
    h->SetStats(false);
    h->SetLineColor(colorForCat(i));
    h->SetLineWidth(2);
    h->GetXaxis()->SetRangeUser(0., 12.);
    h->GetXaxis()->SetTitle("-IP_{3D} sig.");
    h->GetYaxis()->SetTitle("weighted entries");
    h->Draw("hist");
    TLatex t;
    t.SetNDC();
    t.SetTextSize(0.06);
    t.DrawLatex(0.18, 0.84, Form("cat%d", i));
  }
  c.cd(0);
  drawLabel(tag);
  c.Print(base + ".pdf");
  c.Print(TString(outdir) + "/ip3dSig_categories_panels.png");

  auto *catVsSig = dynamic_cast<TH2 *>(f.Get("hCategoryVsIpSig"));
  if (catVsSig) {
    c.Clear();
    c.SetLogy(false);
    c.SetLogz(true);
    catVsSig->SetTitle("");
    catVsSig->SetStats(false);
    catVsSig->GetXaxis()->SetRangeUser(0., 12.);
    catVsSig->GetXaxis()->SetTitle("-IP_{3D} significance, negative IP tracks");
    catVsSig->GetYaxis()->SetTitle("category");
    catVsSig->Draw("colz");
    drawLabel(tag);
    c.Print(base + ".pdf");
    c.Print(TString(outdir) + "/category_vs_ip3dSig.png");
  }

  c.Print(base + ".pdf]");
  std::cout << "Wrote plots to " << outdir << std::endl;
}
