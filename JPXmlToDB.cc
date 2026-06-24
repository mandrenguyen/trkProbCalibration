#include "CondCore/DBOutputService/interface/PoolDBOutputService.h"
#include "CondFormats/BTauObjects/interface/TrackProbabilityCalibration.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "TBufferXML.h"
#include "TClass.h"

#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>

class JPXmlToDB : public edm::one::EDAnalyzer<> {
public:
  explicit JPXmlToDB(edm::ParameterSet const& config)
      : calibFile2d_(config.getParameter<std::string>("calibFile2d")),
        calibFile3d_(config.getParameter<std::string>("calibFile3d")),
        write2d_(config.getParameter<bool>("write2D")),
        write3d_(config.getParameter<bool>("write3D")) {}

  void analyze(edm::Event const&, edm::EventSetup const&) override {}
  void endJob() override {
    edm::Service<cond::service::PoolDBOutputService> dbService;
    if (!dbService.isAvailable()) {
      throw cms::Exception("JPXmlToDB") << "PoolDBOutputService is not available.";
    }

    const auto since = dbService->beginOfTime();
    if (write3d_) {
      auto calib3d = readXml(calibFile3d_);
      std::cout << "Writing " << calib3d->data.size() << " categories to BTagTrackProbability3DRcd" << std::endl;
      dbService->createOneIOV(*calib3d, since, "BTagTrackProbability3DRcd");
    }
    if (write2d_) {
      auto calib2d = readXml(calibFile2d_);
      std::cout << "Writing " << calib2d->data.size() << " categories to BTagTrackProbability2DRcd" << std::endl;
      dbService->createOneIOV(*calib2d, since, "BTagTrackProbability2DRcd");
    }
  }

private:
  static std::unique_ptr<TrackProbabilityCalibration> readXml(std::string const& path) {
    std::ifstream xmlFile(path.c_str());
    if (!xmlFile.good()) {
      throw cms::Exception("JPXmlToDB") << "File \"" << path << "\" could not be opened for reading.";
    }

    std::ostringstream buffer;
    buffer << xmlFile.rdbuf();

    TClass* classType = nullptr;
    void* ptr = TBufferXML(TBuffer::kRead).ConvertFromXMLAny(buffer.str().c_str(), &classType, kTRUE, kFALSE);
    if (!ptr) {
      throw cms::Exception("JPXmlToDB") << "Unknown error parsing XML serialization from " << path;
    }

    if (!classType || std::strcmp(classType->GetName(), "TrackProbabilityCalibration") != 0) {
      const char* name = classType ? classType->GetName() : "<null>";
      if (classType) {
        classType->Destructor(ptr);
      }
      throw cms::Exception("JPXmlToDB") << "Serialized object in " << path
                                        << " has wrong C++ type: " << name;
    }

    return std::unique_ptr<TrackProbabilityCalibration>(static_cast<TrackProbabilityCalibration*>(ptr));
  }

  std::string calibFile2d_;
  std::string calibFile3d_;
  bool write2d_;
  bool write3d_;
};

DEFINE_FWK_MODULE(JPXmlToDB);
