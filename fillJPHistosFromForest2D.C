#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TMath.h>
#include <TNamed.h>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr int kMaxJets = 1024;
constexpr int kMaxTracks = 20000;
struct Cat { double pmin,pmax,etamin,etamax; int nhmin,nhmax,npixmin,npixmax; double chimin,chimax; int firstPix; const char* name; TH1D* h; };
std::vector<Cat> cats(){ return {
  {0.1,999.,0.,4.5,1,50,1,99,0.,5.,-1,"histoCat0",0},
  {0.1,999.,0.,4.5,1,50,1,3,0.,5.,1,"histoCat1",0},
  {0.1,3.,0.,1.,1,50,4,99,0.,5.,1,"histoCat2",0},
  {3.,6.,0.,1.,1,50,4,99,0.,5.,1,"histoCat3",0},
  {6.,999.,0.,1.,1,50,4,99,0.,5.,1,"histoCat4",0},
  {0.1,6.,1.,2.,1,50,4,99,0.,5.,1,"histoCat5",0},
  {6.,12.,1.,2.,1,50,4,99,0.,5.,1,"histoCat6",0},
  {12.,999.,1.,2.,1,50,4,99,0.,5.,1,"histoCat7",0},
  {0.1,18.,2.,4.5,1,50,4,99,0.,5.,1,"histoCat8",0},
  {18.,999.,2.,4.5,1,50,4,99,0.,5.,1,"histoCat9",0}
}; }
double dphi(double a,double b){ double d=a-b; while(d>TMath::Pi()) d-=2*TMath::Pi(); while(d<=-TMath::Pi()) d+=2*TMath::Pi(); return d; }
double dr(double e1,double p1,double e2,double p2){ double de=e1-e2, dp=dphi(p1,p2); return std::sqrt(de*de+dp*dp); }
bool passTrk(int nh,int np,float dxy,float pt,float len,float chi2,float dz,float dist,float te,float tp,float je,float jp){
  return nh>=8 && std::fabs(dxy)<0.2 && np>=2 && pt>1.0 && len<5.0 && chi2<5.0 && std::fabs(dist)<0.07 && std::fabs(dz)<17.0 && dr(te,tp,je,jp)<0.3;
}
int findCat(const std::vector<Cat>& cs,float eta,int nh,int np,int fp,float p,float chi2){
  double ae=std::fabs(eta);
  for(unsigned i=0;i<cs.size();++i){ const Cat& c=cs[i];
    if(!(ae>=c.etamin && ae<c.etamax)) continue;
    if(!(p>=c.pmin && p<c.pmax)) continue;
    if(!(nh>=c.nhmin && nh<=c.nhmax)) continue;
    if(!(np>=c.npixmin && np<=c.npixmax)) continue;
    if(!(chi2>=c.chimin && chi2<=c.chimax)) continue;
    if(c.firstPix==1 && fp!=1) continue;
    if(c.firstPix==-1 && fp!=0) continue;
    return i;
  }
  return -1;
}
template <class T> void setBranch(TTree& t,const char* n,T* p){ if(!t.GetBranch(n)) throw std::runtime_error(std::string("missing branch ")+n); t.SetBranchStatus(n,1); t.SetBranchAddress(n,p); }
}

void fillJPHistosFromForest2D(const char* input="/home/llr/cms/mnguyen/prod/forest/bJetAgg2024PPRef/CMSSW_14_1_9_patch2/src/HeavyIonsAnalysis/Configuration/test/HiForestMiniAOD.root", const char* output="jpCalibHists.root", bool isMC=true, double minJetPt=10.0){
  TChain jt("ak4PFJetAnalyzer/t"); TChain hi("hiEvtAnalyzer/HiTree");
  if(jt.Add(input)==0) throw std::runtime_error("no ak4PFJetAnalyzer/t input");
  hi.Add(input);
  jt.SetBranchStatus("*",0); hi.SetBranchStatus("*",0);
  int nref=0,ntrk=0; float jtpt[kMaxJets]={0},jteta[kMaxJets]={0},jtphi[kMaxJets]={0};
  int trkJetId[kMaxTracks]={0},trkNHits[kMaxTracks]={0},trkNPixHits[kMaxTracks]={0},trkFirstPixHit[kMaxTracks]={0};
  float trkPt[kMaxTracks]={0},trkEta[kMaxTracks]={0},trkPhi[kMaxTracks]={0},trkP[kMaxTracks]={0},trkDxy[kMaxTracks]={0},trkChi2[kMaxTracks]={0},trkDecayLength[kMaxTracks]={0},trkIp2d[kMaxTracks]={0},trkIp2dSig[kMaxTracks]={0},trkDistToAxis[kMaxTracks]={0},trkDz[kMaxTracks]={0};
  float weight=1.0;
  setBranch(jt,"nref",&nref); setBranch(jt,"jtpt",jtpt); setBranch(jt,"jteta",jteta); setBranch(jt,"jtphi",jtphi); setBranch(jt,"ntrk",&ntrk); setBranch(jt,"trkJetId",trkJetId);
  setBranch(jt,"trkPt",trkPt); setBranch(jt,"trkEta",trkEta); setBranch(jt,"trkPhi",trkPhi); setBranch(jt,"trkP",trkP); setBranch(jt,"trkDxy",trkDxy); setBranch(jt,"trkChi2",trkChi2);
  setBranch(jt,"trkNHits",trkNHits); setBranch(jt,"trkNPixHits",trkNPixHits); setBranch(jt,"trkFirstPixHit",trkFirstPixHit); setBranch(jt,"trkDecayLength",trkDecayLength);
  setBranch(jt,"trkIp2d",trkIp2d); setBranch(jt,"trkIp2dSig",trkIp2dSig); setBranch(jt,"trkDistToAxis",trkDistToAxis); setBranch(jt,"trkDz",trkDz);
  bool useWeight=isMC && hi.GetBranch("weight"); if(useWeight){ hi.SetBranchStatus("weight",1); hi.SetBranchAddress("weight",&weight); }
  auto cs=cats(); for(auto& c:cs){ c.h=new TH1D(c.name,c.name,10000,0,50); c.h->Sumw2(); }
  TH1D cut("hCutflow","hCutflow",8,0,8); cut.Sumw2(); const char* labs[]={"events","selectedJets","tracksInSelectedJets","passTrackSel","negativeIp2d","finiteIpSig","ipSigInRange","categorized"}; for(int i=0;i<8;++i) cut.GetXaxis()->SetBinLabel(i+1,labs[i]);
  TH1D catCounts("hCategoryCounts","hCategoryCounts",10,0,10); catCounts.Sumw2(); for(int i=0;i<10;++i) catCounts.GetXaxis()->SetBinLabel(i+1,cs[i].name);
  TH1D evtWeight("hEventWeight","hEventWeight",200,0,20); evtWeight.Sumw2(); TH2D catVsSig("hCategoryVsIpSig","hCategoryVsIpSig",10,0,10,200,0,50); catVsSig.Sumw2();
  Long64_t n=jt.GetEntries();
  for(Long64_t e=0;e<n;++e){ jt.GetEntry(e); weight=1.0; if(useWeight) hi.GetEntry(e); double w=useWeight?weight:1.0; if(e%10000==0) std::cout<<"event "<<e<<" / "<<n<<std::endl; if(nref>kMaxJets || ntrk>kMaxTracks) throw std::runtime_error("array bound exceeded"); cut.Fill(0.5,w); evtWeight.Fill(w);
    std::vector<char> sel(nref,0); for(int j=0;j<nref;++j){ if(std::fabs(jteta[j])<2.5 && jtpt[j]>=minJetPt){ sel[j]=1; cut.Fill(1.5,w); } }
    for(int it=0;it<ntrk;++it){ int j=trkJetId[it]; if(j<0 || j>=nref || !sel[j]) continue; cut.Fill(2.5,w); if(!passTrk(trkNHits[it],trkNPixHits[it],trkDxy[it],trkPt[it],trkDecayLength[it],trkChi2[it],trkDz[it],trkDistToAxis[it],trkEta[it],trkPhi[it],jteta[j],jtphi[j])) continue; cut.Fill(3.5,w); if(trkIp2d[it]>=0) continue; cut.Fill(4.5,w); if(!std::isfinite(trkIp2dSig[it])) continue; cut.Fill(5.5,w); double sig=-trkIp2dSig[it]; if(!(sig>=0 && sig<50)) continue; cut.Fill(6.5,w); int c=findCat(cs,trkEta[it],trkNHits[it],trkNPixHits[it],trkFirstPixHit[it],trkP[it],trkChi2[it]); if(c<0) continue; cs[c].h->Fill(sig,w); catCounts.Fill(c+0.5,w); catVsSig.Fill(c+0.5,sig,w); cut.Fill(7.5,w); }
  }
  TFile out(output,"RECREATE"); for(auto& c:cs) c.h->Write(); cut.Write(); catCounts.Write(); evtWeight.Write(); catVsSig.Write(); TNamed in("input",input); in.Write(); TNamed sel("selection","Daniel-style JP calibration histograms from forest ntuple, using negative trkIp2d and filling -trkIp2dSig with HiTree weight for MC"); sel.Write(); out.Close();
  std::cout<<"wrote "<<output<<" using "<<(useWeight?"HiTree weight":"unit weights")<<std::endl;
}
