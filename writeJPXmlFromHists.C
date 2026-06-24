#include <TFile.h>
#include <TH1.h>
#include <TString.h>

#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
struct Cat {
  double pmin, pmax, etamin, etamax;
  int nhmin, nhmax, npixmin, npixmax;
  double chimin, chimax;
  int firstPix;
  const char *hist;
};

std::vector<Cat> categories()
{
  return {
      {0.1, 999., 0., 4.5, 1, 50, 1, 99, 0., 5., -1, "histoCat0"},
      {0.1, 999., 0., 4.5, 1, 50, 1, 3, 0., 5., 1, "histoCat1"},
      {0.1, 3., 0., 1., 1, 50, 4, 99, 0., 5., 1, "histoCat2"},
      {3., 6., 0., 1., 1, 50, 4, 99, 0., 5., 1, "histoCat3"},
      {6., 999., 0., 1., 1, 50, 4, 99, 0., 5., 1, "histoCat4"},
      {0.1, 6., 1., 2., 1, 50, 4, 99, 0., 5., 1, "histoCat5"},
      {6., 12., 1., 2., 1, 50, 4, 99, 0., 5., 1, "histoCat6"},
      {12., 999., 1., 2., 1, 50, 4, 99, 0., 5., 1, "histoCat7"},
      {0.1, 18., 2., 4.5, 1, 50, 4, 99, 0., 5., 1, "histoCat8"},
      {18., 999., 2., 4.5, 1, 50, 4, 99, 0., 5., 1, "histoCat9"},
  };
}

void writeXmlHeader(std::ofstream &out, int nCategories)
{
  out << "<Object class=\"TrackProbabilityCalibration\">\n";
  out << "  <Class name=\"TrackProbabilityCalibration\" version=\"1\">\n";
  out << "    <Member name=\"data\">\n";
  out << "      <Item name=\"Version\" v=\"6\"/>\n";
  out << "      <Item name=\"Int_t\" v=\"" << nCategories << "\"/>\n";
}

void writeXmlFooter(std::ofstream &out)
{
  out << "\t </Member>\n";
  out << "  </Class>\n";
  out << "</Object>\n";
}

void writeCategory(std::ofstream &out, const Cat &cat, const TH1 *hist)
{
  out << "       <Object class=\"TrackProbabilityCalibration__Entry\">\n";
  out << "        <Class name=\"TrackProbabilityCalibration__Entry\" version=\"1\">\n";
  out << "  \t<Member name=\"category\">\n";
  out << "  \t  <Class name=\"TrackProbabilityCategoryData\" version=\"1\"> \n";
  out << "  \t       <Member name=\"pMin\" v=\"" << cat.pmin << "\"/>\n";
  out << "  \t       <Member name=\"pMax\" v=\"" << cat.pmax << "\"/>\n";
  out << "  \t       <Member name=\"etaMin\" v=\"" << cat.etamin << "\"/>\n";
  out << "  \t       <Member name=\"etaMax\" v=\"" << cat.etamax << "\"/>\n";
  out << "  \t       <Member name=\"nHitsMin\" v=\"" << cat.nhmin << "\"/>\n";
  out << "  \t       <Member name=\"nHitsMax\" v=\"" << cat.nhmax << "\"/>\n";
  out << "  \t       <Member name=\"nPixelHitsMin\" v=\"" << cat.npixmin << "\"/>\n";
  out << "  \t       <Member name=\"nPixelHitsMax\" v=\"" << cat.npixmax << "\"/>\n";
  out << "  \t       <Member name=\"chiMin\" v=\"" << cat.chimin << "\"/>\n";
  out << "  \t       <Member name=\"chiMax\" v=\"" << cat.chimax << "\"/>\n";
  out << "  \t       <Member name=\"withFirstPixel\" v=\"" << cat.firstPix << "\"/>\n";
  out << "  \t       <Member name=\"trackQuality\" v=\"1000\"/>\n";
  out << "  \t       </Class>\n";
  out << "  \t      </Member>\n";
  out << "  \t      <Member name=\"histogram\">\n";
  out << "  \t       <Class name=\"PhysicsTools__Calibration__Histogram_float_float_\" version=\"1\">\n";
  out << "  \t\t <Member name=\"binULimits\">\n";
  out << "  \t\t  <Item name=\"Version\" v=\"6\"/>\n";
  out << "  \t\t  <Item name=\"Int_t\" v=\"0\"/>\n";
  out << "  \t\t </Member>\n";
  out << "  \t\t <Member name=\"binValues\">\n";
  out << "  \t\t  <Item name=\"Version\" v=\"6\"/>\n";
  out << "  \t\t  <Item name=\"Int_t\" v=\"" << hist->GetNbinsX() << "\"/>\n";
  out << "  \t\t  <Item name=\"Array\">  \n";
  out << std::fixed << std::setprecision(6);
  for (int bin = 1; bin <= hist->GetNbinsX(); ++bin) {
    out << "                      <Item name=\"Float_t\" v=\"" << hist->GetBinContent(bin)
        << "\"/>\n";
  }
  out << "\t\t    </Item> \n";
  out << "\t\t   </Member> \n";
  out << "\t\t   <Member name=\"limits\"> \n";
  out << "\t\t     <Class name=\"PhysicsTools__Calibration__Range_float_\" version=\"1\"> \n";
  out << "\t\t       <Member name=\"min\" v=\"" << hist->GetXaxis()->GetXmin() << "\"/> \n";
  out << "\t\t       <Member name=\"max\" v=\"" << hist->GetXaxis()->GetXmax() << "\"/> \n";
  out << "\t\t     </Class> \n";
  out << "\t\t   </Member> \n";
  out << "\t\t </Class> \n";
  out << "\t       </Member> \n";
  out << "\t     </Class> \n";
  out << "\t   </Object> \n";
}
} // namespace

void writeJPXmlFromHists(const char *inputRoot = "jpCalibHists.root",
                         const char *outputXml = "Calib3D.xml")
{
  TFile input(inputRoot, "READ");
  if (input.IsZombie()) {
    throw std::runtime_error(TString::Format("Could not open %s", inputRoot).Data());
  }

  auto cats = categories();
  std::ofstream out(outputXml);
  if (!out) {
    throw std::runtime_error(TString::Format("Could not create %s", outputXml).Data());
  }

  writeXmlHeader(out, cats.size());
  double totalIntegral = 0.;
  for (const auto &cat : cats) {
    const TH1 *hist = dynamic_cast<const TH1 *>(input.Get(cat.hist));
    if (!hist) {
      throw std::runtime_error(TString::Format("Missing histogram %s in %s", cat.hist, inputRoot).Data());
    }
    totalIntegral += hist->Integral();
    writeCategory(out, cat, hist);
  }
  writeXmlFooter(out);
  out.close();

  std::cout << "Wrote " << outputXml << " from " << inputRoot << "\n";
  std::cout << "Categories: " << cats.size() << ", total weighted integral: " << totalIntegral << "\n";
}

