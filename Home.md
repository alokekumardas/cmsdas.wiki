Welcome to the cmsdas wiki!
// ttbar.cc is a program to genarate p-p collision events                                //
//resulting gg-ttbar and qqbar-ttbar to view assymetry                                   //
//it is written by Aloke Kumar Das                                                       //
//ROOT has been used for histogramming and four vector calculation.                      //
//somenote ---here the defination of charge assymatry I have used is suitablefor LHC...  //
// Stdlib header file for input and output.                                              //
///////////////////////////////////////////////////////////////////////////////////////////

#include <iostream>
#include <fstream>
#include <vector>
#include<cmath>

// Header file to access Pythia 8 program elements.
#include "Pythia8/Pythia.h"

// ROOT, for histogramming and fourvector.
#include "TH1.h"
#include "TH2.h"
#include "TLorentzVector.h"
#include "TRandom.h"
#include "TVirtualPad.h"
#include "TCanvas.h"
// ROOT, for interactive graphics.
#include "TVirtualPad.h"
#include "TApplication.h"

// ROOT, for saving file.
#include "TFile.h"

using namespace Pythia8;

int main(int argc, char* argv[]) {

//argc argv checking
cout<<"argc = "<<argc<<endl;
cout<<"argv = "<<argv[0]<<endl;
cout<<"&argc = "<<&argc<<endl;
cout<<"argv = "<<argv<<endl;

//data output
ofstream out;
out.open("ttbarrapidity.out");

  // Create the ROOT application environment.
  TApplication theApp("hist", &argc, argv);
  
  // Create Pythia instance and set it up to generate hard QCD processes
  // above pTHat = 20 GeV for pp collisions at 14 TeV.
  Pythia pythia;
  pythia.readString("HardQCD:all = off");
  //pythia.readString("PhaseSpace:pTHatMin = 20.");
  pythia.readString("Beams:eCM = 13000.");
  pythia.readString("Beams:idA = 2212");
  pythia.readString("Beams:idB = 2212");
  pythia.readString("Top:gg2ttbar = on");
  pythia.readString("Top:qqbar2ttbar =off");
  pythia.readString("HadronLevel:Hadronize = off");
  pythia.readString("PartonLevel:ISR =off");
  pythia.readString("PartonLevel:FSR = off");
  pythia.readString("PartonLevel:MPI = off");
  pythia.readString("Random:setSeed =on");
  pythia.readString("Random:Seed =123456789");
  pythia.init();

//variable declaration
float toprapidity,topbarrapidity,y_avg;
double pt_ttbar;
int N_ytplus=0; int N_ytminus=0; int dabsy; int N_dabsyplus=0; int N_dabsyminus=0; float AyC,A_tevatron;
TLorentzVector pt;
TLorentzVector ptbar;
TLorentzVector ptot;
//Vec4 pt,ptbar,ptot;

out<<"toprapidity"<<"\t"<<"topbarrapidity"<<"\t"<<"average rapidity"<<endl;
 
 // Create file on which histogram(s) can be saved.
  TFile* outFile = new TFile("hist.root", "RECREATE");

  // Book histogram.
  TH1F *assy1 = new TH1F("toprapidity","toprapidity", 100, -3.0, 3.0);
  assy1->SetXTitle("rapidity");
  assy1->SetYTitle("Counts");
  TH1F *assy2 = new TH1F("topbarrapidity","topbarrapidity", 100, -3.0, 3.0);
  assy2->SetLineColorAlpha(kRed, 0.35);
  TH2F *assy3 = new TH2F("assy3","Pt_ttbar vs avaerage rapidity", 100, -3.0, 3.0,1000,0,8);
  assy3->SetXTitle("Y=(yt+ytbar)/2");
  assy3->SetYTitle("Pt_ttbar");
  
 // Begin event loop. Generate event; skip if generation aborted.
 for (int iEvent = 0; iEvent < 100000; ++iEvent) {
    if (!pythia.next()) continue;
    
        // Find number of all final charged particles.
         int nCharged = 0;
         for (int i = 0; i < pythia.event.size(); ++i){
      		if(pythia.event[i].id()==6 && pythia.event[pythia.event[i].daughter1()].id()==24 && pythia.event[pythia.event[i].daughter2()].id()==5)
                 {
        	toprapidity = pythia.event[i].y();
        	assy1->Fill(toprapidity);
		pt.SetPtEtaPhiM(pythia.event[i].pT(),pythia.event[i].eta(),pythia.event[i].phi(),pythia.event[i].m());
                //cout<<"top pt = "<<pythia.event[i].pT()<<"        from lorentz vector =  "<<pt.Pt()<<endl;
           	if(toprapidity>0)
            		N_ytplus++;
           	if(toprapidity<0)
            		N_ytminus++;
          	}
      
		if(pythia.event[i].id()==-6 && pythia.event[pythia.event[i].daughter1()].id()==-24 && pythia.event[pythia.event[i].daughter2()].id()==-5)
        	{
        	topbarrapidity = pythia.event[i].y();
        	assy2->Fill(topbarrapidity);
		ptbar.SetPtEtaPhiM(pythia.event[i].pT(),pythia.event[i].eta(),pythia.event[i].phi(),pythia.event[i].m());
                //cout<<"topbar ptbar = "<<pythia.event[i].pT()<<"        from lorentz vector =  "<<ptbar.Pt()<<endl;
        	dabsy=abs(toprapidity)-abs(topbarrapidity);
          	if(dabsy>0)
           		N_dabsyplus++;
          	if(dabsy<0)
          	 	N_dabsyminus++;
                 }   
            }
   y_avg=(toprapidity+topbarrapidity)/2;
   ptot=pt+ptbar;
   pt_ttbar=ptot.Pt();
   assy3->Fill(y_avg,pt_ttbar);
   out<<toprapidity<<"\t"<<topbarrapidity<<"\t"<<y_avg<<endl;

  }

A_tevatron = 1.0*(N_ytplus - N_ytminus)/(N_ytplus + N_ytminus);
AyC =1.0* (N_dabsyplus - N_dabsyminus)/(N_dabsyplus + N_dabsyminus);
cout<<endl;
cout<<"Charge assymetry at LHC(p-p collision) = "<<AyC<<endl;
cout<<"cahrge assymetry using defination of tevatron = "<<A_tevatron<<endl;

  // Statistics on event generation.
  pythia.stat();
  
  //drawing histogram
  TCanvas can("top assymetry","top assymetry",50,50,600,900);
  can.Divide(1,2);
  can.cd(1);
  assy1->Draw("C");
  assy2->Draw("same C");
  gPad->BuildLegend(0.1,0.8,0.2,0.9);
  can.cd(2);
  assy3->Draw();
  std::cout << "\nDouble click on the histogram window to quit.\n";
  gPad->WaitPrimitive();

  // Save histogram on file and close file.
  assy1->Write();
  assy2->Write();
  assy3->Write();
  delete outFile;

  // Done.
  return 0;
}

