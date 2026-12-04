// -*- C++ -*-
//
// Package:    Validation/MtdValidation
// Class:      BtlTestBeamAnalysis
//
/**\class BtlTestBeamAnalysis BtlTestBeamAnalysis.cc Validation/MtdValidation/plugins/BtlTestBeamAnalysis.cc

 Description: example analysis of the BTL test beam simulation (DUT and REF modules)

 Implementation:
     Reads the persistent BTL BaseRecHits (SortedCollection, AoS copy of the SoA ones), which contain the
     amplitude [ADC counts] and the time [ns] of the two SiPMs (plus and minus) of each bar.
     For each module (DUT and REF, identified by their rod number) one fixed bar is used (a central one by
     default), selected with the crystal field of the BTLDetId. Since the REF bars are perpendicular to the DUT
     ones, the REF bar also selects the beam position along the DUT bar.
     A bar has a hit if the amplitudes of both its SiPMs are above a threshold (sipmMinAmplitude).
     The event is selected with cuts similar to the ones used in the test beam analysis:
       1) selected bar with a BaseRecHit in both the DUT and the REF
       2) amplitude of both SiPMs of the selected bars above threshold
       3) small number of bars with a hit in each module (no showers)
     and a few example histograms are filled (amplitude spectra, time difference between the DUT and the REF bars).

     Next step: in the test beam analysis the amplitude threshold is not fixed, but set at 0.8 of the most
     probable value of a Landau fit to the MIP peak of the amplitude spectrum of each bar.
*/

#include <string>

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"

#include "DQMServices/Core/interface/DQMEDAnalyzer.h"
#include "DQMServices/Core/interface/DQMStore.h"

#include "DataFormats/Common/interface/ValidHandle.h"
#include "DataFormats/ForwardDetId/interface/BTLDetId.h"
#include "DataFormats/FTLRecHit/interface/MTDBaseRecHitCollections.h"

class BtlTestBeamAnalysis : public DQMEDAnalyzer {
public:
  explicit BtlTestBeamAnalysis(const edm::ParameterSet&);
  ~BtlTestBeamAnalysis() override;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

private:
  void bookHistograms(DQMStore::IBooker&, edm::Run const&, edm::EventSetup const&) override;

  void analyze(const edm::Event&, const edm::EventSetup&) override;

  // --- selected bar of a module, and number of bars with a hit
  struct ModuleHit {
    const btlrechit::BTLBaseRecHit* baseRecHit = nullptr;
    int nBars = 0;
  };

  // --- steps of the event selection, in the order in which they are applied
  enum CutFlow { kAll = 0, kBarInBoth, kBothSiPMs, kBarMultiplicity, kNCuts };

  // ------------ member data ------------

  const std::string folder_;
  const int dutRod_;
  const int refRod_;
  const int dutBar_;
  const int refBar_;
  const double sipmMinAmplitude_;  // [ADC counts]
  const int maxBarsPerModule_;

  edm::EDGetTokenT<BTLBaseRecHitCollection> btlBaseRecHitsToken_;

  // --- histograms declaration

  MonitorElement* meNevents_;
  MonitorElement* meCutFlow_;

  // before the selection
  MonitorElement* meHitAmpDUT_;
  MonitorElement* meHitAmpREF_;
  MonitorElement* meNBarsDUT_;
  MonitorElement* meNBarsREF_;
  MonitorElement* meBarOccupancyDUT_;
  MonitorElement* meBarOccupancyREF_;
  MonitorElement* meAmpPlusDUT_;
  MonitorElement* meAmpMinusDUT_;
  MonitorElement* meAmpAveDUT_;
  MonitorElement* meAmpPlusREF_;
  MonitorElement* meAmpMinusREF_;
  MonitorElement* meAmpAveREF_;

  // after the selection
  MonitorElement* meSelAmpAveDUT_;
  MonitorElement* meSelAmpAveREF_;
  MonitorElement* meTimeDiffLRDUT_;
  MonitorElement* meTimeDiffLRREF_;
  MonitorElement* meDeltaTAve_;
  MonitorElement* meDeltaTAveVsAmpDUT_;
  MonitorElement* meDeltaTAveVsTimeDiffLRDUT_;
};

// ------------ constructor and destructor --------------
BtlTestBeamAnalysis::BtlTestBeamAnalysis(const edm::ParameterSet& iConfig)
    : folder_(iConfig.getParameter<std::string>("folder")),
      dutRod_(iConfig.getParameter<int>("dutRod")),
      refRod_(iConfig.getParameter<int>("refRod")),
      dutBar_(iConfig.getParameter<int>("dutBar")),
      refBar_(iConfig.getParameter<int>("refBar")),
      sipmMinAmplitude_(iConfig.getParameter<double>("sipmMinAmplitude")),
      maxBarsPerModule_(iConfig.getParameter<int>("maxBarsPerModule")) {
  btlBaseRecHitsToken_ = consumes<BTLBaseRecHitCollection>(iConfig.getParameter<edm::InputTag>("baseRecHitsTag"));
}

BtlTestBeamAnalysis::~BtlTestBeamAnalysis() {}

// ------------ method called for each event  ------------
void BtlTestBeamAnalysis::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {
  auto btlBaseRecHitsHandle = makeValid(iEvent.getHandle(btlBaseRecHitsToken_));

  // --- This is to count the number of processed events
  meNevents_->Fill(0.5);
  meCutFlow_->Fill(kAll);

  // --- Loop over the BTL Base RECO hits: selected bar in the DUT and in the REF, and number of bars with a hit
  ModuleHit dut, ref;
  for (const auto& baseRecHit : *btlBaseRecHitsHandle) {
    BTLDetId detId(baseRecHit.detId());
    const float ampAve = 0.5 * (baseRecHit.ampPlus() + baseRecHit.ampMinus());  // [ADC counts]

    LogTrace("BtlTestBeamAnalysis") << "@BRH detid " << detId.rawId() << " rod " << detId.mtdRR() << " crystal "
                                    << detId.crystal() << " A " << baseRecHit.ampPlus() << " "
                                    << baseRecHit.ampMinus() << " T " << baseRecHit.time1Plus() << " "
                                    << baseRecHit.time1Minus();

    ModuleHit* module = nullptr;
    int selectedBar = -1;
    if (detId.mtdRR() == dutRod_) {
      module = &dut;
      selectedBar = dutBar_;
      meHitAmpDUT_->Fill(ampAve);
    } else if (detId.mtdRR() == refRod_) {
      module = &ref;
      selectedBar = refBar_;
      meHitAmpREF_->Fill(ampAve);
    } else {
      continue;
    }

    // --- keep the selected bar
    if (detId.crystal() == selectedBar)
      module->baseRecHit = &baseRecHit;

    // --- bars with a hit: both SiPMs above threshold
    if (baseRecHit.ampPlus() < sipmMinAmplitude_ || baseRecHit.ampMinus() < sipmMinAmplitude_)
      continue;

    module->nBars++;
    (module == &dut ? meBarOccupancyDUT_ : meBarOccupancyREF_)->Fill(detId.crystal());

  }  // baseRecHit loop

  meNBarsDUT_->Fill(dut.nBars);
  meNBarsREF_->Fill(ref.nBars);

  // --- 1) selected bar with a BaseRecHit in both the DUT and the REF
  if (dut.baseRecHit == nullptr || ref.baseRecHit == nullptr)
    return;
  meCutFlow_->Fill(kBarInBoth);

  const auto& dutHit = *dut.baseRecHit;
  const auto& refHit = *ref.baseRecHit;
  const float dutAmpAve = 0.5 * (dutHit.ampPlus() + dutHit.ampMinus());
  const float refAmpAve = 0.5 * (refHit.ampPlus() + refHit.ampMinus());

  // amplitude spectra of the selected bars [ADC counts], before the amplitude cut: MIP peak and saturation
  meAmpPlusDUT_->Fill(dutHit.ampPlus());
  meAmpMinusDUT_->Fill(dutHit.ampMinus());
  meAmpAveDUT_->Fill(dutAmpAve);
  meAmpPlusREF_->Fill(refHit.ampPlus());
  meAmpMinusREF_->Fill(refHit.ampMinus());
  meAmpAveREF_->Fill(refAmpAve);

  // --- 2) amplitude of both SiPMs of the selected bars above threshold
  if (dutHit.ampPlus() < sipmMinAmplitude_ || dutHit.ampMinus() < sipmMinAmplitude_ ||
      refHit.ampPlus() < sipmMinAmplitude_ || refHit.ampMinus() < sipmMinAmplitude_)
    return;
  meCutFlow_->Fill(kBothSiPMs);

  // --- 3) small number of bars with a hit in each module
  if (dut.nBars > maxBarsPerModule_ || ref.nBars > maxBarsPerModule_)
    return;
  meCutFlow_->Fill(kBarMultiplicity);

  // --- Selected events: times of the two SiPMs and their average
  const float dutTimeDiffLR = dutHit.time1Plus() - dutHit.time1Minus();
  const float refTimeDiffLR = refHit.time1Plus() - refHit.time1Minus();
  const float dutTimeAve = 0.5 * (dutHit.time1Plus() + dutHit.time1Minus());
  const float refTimeAve = 0.5 * (refHit.time1Plus() + refHit.time1Minus());
  const float deltaTAve = dutTimeAve - refTimeAve;

  LogDebug("BtlTestBeamAnalysis") << "Selected event: DUT A " << dutAmpAve << " tAve " << dutTimeAve << ", REF A "
                                  << refAmpAve << " tAve " << refTimeAve;

  meSelAmpAveDUT_->Fill(dutAmpAve);
  meSelAmpAveREF_->Fill(refAmpAve);
  meTimeDiffLRDUT_->Fill(dutTimeDiffLR);
  meTimeDiffLRREF_->Fill(refTimeDiffLR);
  meDeltaTAve_->Fill(deltaTAve);
  meDeltaTAveVsAmpDUT_->Fill(dutAmpAve, deltaTAve);
  meDeltaTAveVsTimeDiffLRDUT_->Fill(dutTimeDiffLR, deltaTAve);
}

// ------------ method for histogram booking ------------
void BtlTestBeamAnalysis::bookHistograms(DQMStore::IBooker& ibook,
                                         edm::Run const& run,
                                         edm::EventSetup const& iSetup) {
  ibook.setCurrentFolder(folder_);

  // --- histograms booking

  meNevents_ = ibook.book1D("BtlNevents", "Number of events", 1, 0., 1.);

  meCutFlow_ =
      ibook.book1D("BtlCutFlow", "Number of events after each selection step", kNCuts, -0.5, double(kNCuts) - 0.5);
  meCutFlow_->setBinLabel(kAll + 1, "all");
  meCutFlow_->setBinLabel(kBarInBoth + 1, "DUT and REF bar");
  meCutFlow_->setBinLabel(kBothSiPMs + 1, "both SiPMs");
  meCutFlow_->setBinLabel(kBarMultiplicity + 1, "N bars");

  // before the selection
  meHitAmpDUT_ = ibook.book1D(
      "BtlHitAmpDUT", "DUT BaseRecHits, average amplitude of the two SiPMs;A_{ave} [ADC]", 128, 0., 1024.);
  meHitAmpREF_ = ibook.book1D(
      "BtlHitAmpREF", "REF BaseRecHits, average amplitude of the two SiPMs;A_{ave} [ADC]", 128, 0., 1024.);
  meNBarsDUT_ = ibook.book1D("BtlNBarsDUT", "Number of DUT bars with a hit;N_{bars}", 17, -0.5, 16.5);
  meNBarsREF_ = ibook.book1D("BtlNBarsREF", "Number of REF bars with a hit;N_{bars}", 17, -0.5, 16.5);
  meBarOccupancyDUT_ = ibook.book1D("BtlBarOccupancyDUT", "DUT bars with a hit;bar", 16, -0.5, 15.5);
  meBarOccupancyREF_ = ibook.book1D("BtlBarOccupancyREF", "REF bars with a hit;bar", 16, -0.5, 15.5);
  meAmpPlusDUT_ = ibook.book1D("BtlAmpPlusDUT", "DUT bar, amplitude of the plus SiPM;A_{plus} [ADC]", 128, 0., 1024.);
  meAmpMinusDUT_ =
      ibook.book1D("BtlAmpMinusDUT", "DUT bar, amplitude of the minus SiPM;A_{minus} [ADC]", 128, 0., 1024.);
  meAmpAveDUT_ =
      ibook.book1D("BtlAmpAveDUT", "DUT bar, average amplitude of the two SiPMs;A_{ave} [ADC]", 128, 0., 1024.);
  meAmpPlusREF_ = ibook.book1D("BtlAmpPlusREF", "REF bar, amplitude of the plus SiPM;A_{plus} [ADC]", 128, 0., 1024.);
  meAmpMinusREF_ =
      ibook.book1D("BtlAmpMinusREF", "REF bar, amplitude of the minus SiPM;A_{minus} [ADC]", 128, 0., 1024.);
  meAmpAveREF_ =
      ibook.book1D("BtlAmpAveREF", "REF bar, average amplitude of the two SiPMs;A_{ave} [ADC]", 128, 0., 1024.);

  // after the selection
  meSelAmpAveDUT_ = ibook.book1D(
      "BtlSelAmpAveDUT", "DUT bar, average amplitude (selected events);A_{ave} [ADC]", 128, 0., 1024.);
  meSelAmpAveREF_ = ibook.book1D(
      "BtlSelAmpAveREF", "REF bar, average amplitude (selected events);A_{ave} [ADC]", 128, 0., 1024.);
  meTimeDiffLRDUT_ = ibook.book1D(
      "BtlTimeDiffLRDUT", "DUT bar, time difference of the two SiPMs;t_{plus}-t_{minus} [ns]", 100, -2., 2.);
  meTimeDiffLRREF_ = ibook.book1D(
      "BtlTimeDiffLRREF", "REF bar, time difference of the two SiPMs;t_{plus}-t_{minus} [ns]", 100, -2., 2.);
  meDeltaTAve_ = ibook.book1D("BtlDeltaTAve",
                              "Time difference DUT - REF (average of the two SiPMs);t_{ave}^{DUT}-t_{ave}^{REF} [ns]",
                              200,
                              -1.,
                              3.);
  meDeltaTAveVsAmpDUT_ =
      ibook.bookProfile("BtlDeltaTAveVsAmpDUT",
                        "Time difference DUT - REF vs DUT amplitude;A_{ave}^{DUT} [ADC];t_{ave}^{DUT}-t_{ave}^{REF} [ns]",
                        64,
                        0.,
                        1024.,
                        -1.,
                        3.,
                        "S");
  meDeltaTAveVsTimeDiffLRDUT_ = ibook.bookProfile(
      "BtlDeltaTAveVsTimeDiffLRDUT",
      "Time difference DUT - REF vs position along the DUT bar;t_{plus}-t_{minus} [ns];t_{ave}^{DUT}-t_{ave}^{REF} [ns]",
      40,
      -2.,
      2.,
      -1.,
      3.,
      "S");
}

// ------------ method fills 'descriptions' with the allowed parameters for the module  ------------
void BtlTestBeamAnalysis::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;

  desc.add<std::string>("folder", "MTD/BTL/TestBeam");
  desc.add<edm::InputTag>("baseRecHitsTag", edm::InputTag("btlBaseRecHitsAoS", "btlBaseRecHits"));
  desc.add<int>("dutRod", 0);                // rod (tray) number of the DUT module
  desc.add<int>("refRod", 1);                // rod (tray) number of the REF module
  desc.add<int>("dutBar", 8);                // DUT bar used in the analysis (crystal number in the BTLDetId, 0-15)
  desc.add<int>("refBar", 8);                // REF bar used in the analysis (crystal number in the BTLDetId, 0-15)
  desc.add<double>("sipmMinAmplitude", 20.);  // [ADC counts] threshold on the amplitude of each SiPM (0-1023)
  desc.add<int>("maxBarsPerModule", 3);      // maximum number of bars with a hit in each module

  descriptions.add("btlTestBeamAnalysis", desc);
}

DEFINE_FWK_MODULE(BtlTestBeamAnalysis);
