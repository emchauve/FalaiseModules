#ifndef __clang__
#include "datamodels/bi207-data.cc"
#endif

#include "TF1.h"
#include "TMath.h"

#include <fstream>

class bi207_976kev_fit
{

private:

  // peak intensity
  static constexpr double I[3] = {7.08, 1.84, 0.44};
  static constexpr double I_norm[3] = {1.0, 1.84/7.08, 0.44/7.08};

  // peak energies
  static constexpr double E[3] = {975.7, 1047.8, 1059.8};
  static constexpr double E_norm[3] = {1.0, 1047.8/975.7, 1059.8/975.5};

  static double fit_func (double *x, double *p)
  {
    // const double MEANS[3] = {975.7, 1047.8, 1059.8};

    const double & X      = x[0];

    const double & N0     = p[0];
    const double & MEAN0  = p[1];
    const double & SIGMA0 = p[2];

    return N0 * (I_norm[0] * TMath::Gaus(X, MEAN0, SIGMA0) +			\
		 I_norm[1] * TMath::Gaus(X, MEAN0*E_norm[1], SIGMA0*TMath::Sqrt(E_norm[1])) + \
		 I_norm[2] * TMath::Gaus(X, MEAN0*E_norm[2], SIGMA0*TMath::Sqrt(E_norm[2])));
  }

  bi207_976kev_fit(); // disabled

public:

  bi207_976kev_fit(const char *name, const double xmin, const double xmax)
  {
    fit = new TF1(name, bi207_976kev_fit::fit_func, xmin, xmax, 3);
    fit->SetParNames("N", "#mu", "#sigma");
    fit->SetLineColor(kRed+1);
    fit->SetLineWidth(2);
    fit->SetNpx(100);

    for (int p=0; p<3; p++) {
      peaks[p] = TF1(Form("%s_%d", name, p), "[0]*TMath::Gaus(x, [1], [2])", xmin, xmax);
      peaks[p].SetLineColor(kRed+1);
      peaks[p].SetLineWidth(1);
      peaks[p].SetNpx(100);
    }
  }


  ~bi207_976kev_fit()
  {
    delete fit;
  };


  double GetParameter(int parameter)
  {
    return fit->GetParameter(parameter);
  }


  void SetParameter(int parameter, double value)
  {
    fit->SetParameter(parameter, value);
  }


  void SetRange(double xmin, double xmax)
  {
    fit->SetRange(xmin, xmax);

    for (int p=0; p<3; p++)
      peaks[p].SetRange(xmin, xmax);
  }


  void Draw()
  {
    UpdateParameters();

    fit->Draw("lsame");

    for (int p=0; p<3; p++)
      peaks[p].Draw("lsame");
  }


  void UpdateParameters()
  {
    for (int p=0; p<3; p++) {
      peaks[p].SetParameter(0, fit->GetParameter(0) * I[p]/I[0]);
      peaks[p].SetParameter(1, fit->GetParameter(1) * E[p]/E[0]);
      peaks[p].SetParameter(2, fit->GetParameter(2) * std::sqrt(E[p]/E[0]));
    }
  }


  // private:
  TF1 *fit;
  TF1 peaks[3];

};


float bi207_976kev_mean[712];

void bi207_fit(const std::string root_filename, const std::string db_filaneme="")
{
  gStyle->SetOptFit(1);

  TFile bi207_file (root_filename.c_str(), "READ");
  TTree *bi207_tree = (TTree*)(bi207_file.Get("bi207_tree"));
  gROOT->cd();

  TH2F *bi207_histo_2d = new TH2F ("bi207_histo_2d", ";OM;Charge (nV.s);", 648, 0, 648, 300, 0, 15);
  bi207_tree->Project("bi207_histo_2d", "electrons.charge : electrons.om_num", "(std::pow(electrons.track.source_vtx_dy/50,2)+std::pow(electrons.track.source_vtx_dz/100,2))<1");

  // new TCanvas;
  // bi207_histo->Draw("e");

  memset(bi207_976kev_mean, 0, sizeof(bi207_976kev_mean));

  for (int om=0; om<648; om++) {

    if (((om % 13) == 0) || ((om % 13) == 12)) continue;

    TH1F *bi207_histo = (TH1F*)(bi207_histo_2d->ProjectionY("bi207_histo", 1+om, 1+om));

    if (bi207_histo->GetEntries() < 100) {
      delete bi207_histo;
      continue;
    }

    const double guess_mean = bi207_histo->GetBinCenter(bi207_histo->GetMaximumBin());
    const double guess_sigma = guess_mean * (10.0/235.482);

    bi207_976kev_fit *bi207_fit = new bi207_976kev_fit ("bi207_fit", 0, 10);
    bi207_fit->SetParameter(0, bi207_histo->GetMaximum());
    bi207_fit->SetParameter(1, guess_mean);
    bi207_fit->SetParameter(2, guess_sigma);

    for (int fit_it=0; fit_it<3; fit_it++) {
      const double fit_mean = bi207_fit->GetParameter(1);
      const double fit_sigma = bi207_fit->GetParameter(2);
      bi207_fit->SetRange(fit_mean-fit_sigma, fit_mean+3*fit_sigma);
      bi207_histo->Fit("bi207_fit", "0Q");
    }

    // bi207_fit->Draw();

    bi207_976kev_mean[om] = bi207_fit->GetParameter(1);

    delete bi207_fit;
    delete bi207_histo;
  }

  if (!db_filaneme.empty()) {
    std::ofstream db_file (db_filaneme);
    for (int om=0; om<712; om++) {
      if (bi207_976kev_mean[om] != 0)
	db_file << om << "\t" << bi207_976kev_mean[om] << std::endl;
    }
  }
}


void bi207_monitor()
{
  std::vector<std::string> bi207_constant_filenames;
  bi207_constant_filenames.push_back("database/bi207-mean-1048.txt");
  bi207_constant_filenames.push_back("database/bi207-mean-1055.txt");
  bi207_constant_filenames.push_back("database/bi207-mean-1059.txt");
  bi207_constant_filenames.push_back("database/bi207-mean-1063.txt");

  std::vector<std::vector<float>> bi207_constants;
  bi207_constants.assign(712, std::vector<float>());

  for (const std::string bi207_constant_filename : bi207_constant_filenames) {
    std::ifstream bi207_constant_file (bi207_constant_filename);
    int om; float constant;
    while (bi207_constant_file >> om >> constant)
      bi207_constants[om].push_back(constant);
  }

  TH2F *constant_deviation_histo = new TH2F ("constant_deviation_histo", "", 712, 0, 712, 200, -100, 100);

  for (size_t om=0; om<712; om++) {

    for (size_t i=0; i<bi207_constants[om].size(); i++) {
      for (size_t j=i+1; j<bi207_constants[om].size(); j++) {
	const float deviation = 100.0*(bi207_constants[om][j]-bi207_constants[om][i])/bi207_constants[om][i];
	constant_deviation_histo->Fill(om, deviation);
      }
    }

  }

  new TCanvas;
  constant_deviation_histo->Draw();
}


const double c_light = 299792458*1E-6; // in mm/ns
const double e_mass = 0.510999;

double tof_electron(const double length, const double energy)
{
  const double beta = std::sqrt(energy*(energy+2*e_mass))/(energy+e_mass);
  return length/(beta*c_light);
}

double tof_gamma(const double length)
{
  return length/c_light;
}


double om_t0[712];

void init_om_t0(const char *t0_filename)
{
  memset(om_t0, 0, sizeof(om_t0));

  std::ifstream t0_file (t0_filename);

  int om;

  while (t0_file >> om)
    t0_file >> om_t0[om];

}

void bi207_spectrum()
{
  init_om_t0("calo-t0-swmeas-manu-v4.txt");
  
  TFile bi207_file ("root/bi207-selection/bi207-selection-1048.root", "READ");
  TTree *bi207_tree = (TTree*)(bi207_file.Get("bi207_tree"));
  gROOT->cd();

  TH2F *bi207_electron_energy_histo = new TH2F ("bi207_electron_energy_histo", ";OM;Energy (MeV)", 648, 0, 648, 200, 0, 5);
  TH2F *bi207_electron_energy_cut_histo = new TH2F ("bi207_electron_energy_cut_histo", ";OM;Energy (MeV)", 648, 0, 648, 200, 0, 5);

  TH2F *bi207_gamma_electron_energy_histo = new TH2F ("bi207_gamma_electron_energy", ";Electron Energy (MeV);Gamma Energy (MeV)", 250, 0, 2.5, 250, 0, 2.5);

  TH1F *delat_electron_gamma_histo = new TH1F ("delat_electron_gamma_histo", ";#DeltaT electron - gamma (ns);", 1000, -100, 100);
  TH1F *delat_raw_electron_gamma_histo = new TH1F ("delat_raw_electron_gamma_histo", ";#DeltaT electron - gamma (ns);", 1000, -100, 100);

  TH2F *bi207_delta_tof_gamma_electron = new TH2F ("bi207_delta_tof_gamma_electron", ";OM gamma;#DeltaT exp - theo", 712, 0, 712, 1000, -50, 50);

  bi207_event_data *bi207_event = new bi207_event_data;
  bi207_tree->SetBranchAddress("bi207", &bi207_event);
  bi207_tree->SetBranchStatus("*", 0);
  bi207_tree->SetBranchStatus("run", 1);
  bi207_tree->SetBranchStatus("event", 1);
  bi207_tree->SetBranchStatus("electrons.om_num", 1);
  bi207_tree->SetBranchStatus("electrons.charge", 1);
  bi207_tree->SetBranchStatus("electrons.time", 1);
  bi207_tree->SetBranchStatus("electrons.raw_time", 1);
  bi207_tree->SetBranchStatus("electrons.track.flag", 1);
  bi207_tree->SetBranchStatus("electrons.track.source_vtx_dy", 1);
  bi207_tree->SetBranchStatus("electrons.track.source_vtx_dz", 1);
  bi207_tree->SetBranchStatus("electrons.track.length", 1);
  bi207_tree->SetBranchStatus("gammas.om_num", 1);
  bi207_tree->SetBranchStatus("gammas.charge", 1);
  bi207_tree->SetBranchStatus("gammas.time", 1);
  bi207_tree->SetBranchStatus("gammas.raw_time", 1);
  bi207_tree->SetBranchStatus("gammas.track.length", 1);

  const long long bi207_entries = bi207_tree->GetEntries();
  const long long modulo_entries = bi207_entries/100;

  for (long long entry=0; entry<bi207_entries; entry++) {

    if ((entry % modulo_entries) == 0) {
      printf("\r %3lld %% ", entry*100/bi207_entries);
      fflush(stdout);}

    bi207_tree->GetEntry(entry);

    for (const bi207_electron_data & bi207_electron : bi207_event->electrons) {

      if (bi207_976kev_mean[bi207_electron.om_num] == 0)
	continue;

      const double deltar2 = std::pow(bi207_electron.track.source_vtx_dy/50, 2) + std::pow(bi207_electron.track.source_vtx_dz/100, 2);
      if (deltar2 > 1) continue;

      const float bi207_electron_energy = bi207_electron.charge / bi207_976kev_mean[bi207_electron.om_num];

      if (bi207_electron.track.flag & 0x100) { // has neighbor OM hit
	bi207_electron_energy_cut_histo->Fill(bi207_electron.om_num, bi207_electron_energy);
	continue;
      }

      bi207_electron_energy_histo->Fill(bi207_electron.om_num, bi207_electron_energy);

       for (const bi207_gamma_data & bi207_gamma : bi207_event->gammas) {

	 if (bi207_976kev_mean[bi207_gamma.om_num] == 0)
	   continue;

	 const float bi207_gamma_energy = bi207_gamma.charge / bi207_976kev_mean[bi207_gamma.om_num];

	 delat_electron_gamma_histo->Fill(bi207_electron.time-bi207_gamma.time);
	 delat_raw_electron_gamma_histo->Fill(bi207_electron.raw_time-bi207_gamma.raw_time);

	 bi207_gamma_electron_energy_histo->Fill(bi207_electron_energy, bi207_gamma_energy);

	 // if (bi207_electron_energy == bi207_gamma_energy)
	 //   printf("%d_%d\n", bi207_event->run, bi207_event->event);

       }

       // selection of events = 1 MeV electron + 0.5 MeV gamma

       if ((bi207_electron_energy < 0.7) || (bi207_electron_energy > 1.3))
	 continue;

       for (const bi207_gamma_data & bi207_gamma : bi207_event->gammas) {

	 // if (bi207_976kev_mean[bi207_gamma.om_num] == 0)
	 //   continue;

	 // const float bi207_gamma_energy = bi207_gamma.charge / bi207_976kev_mean[bi207_gamma.om_num];

	 // if (bi207_gamma_energy > 0.8)
	 //   continue;

	 //

	 // const double deltat_exp = bi207_gamma.time - bi207_electron.time;
	 const double deltat_exp = (bi207_gamma.raw_time-om_t0[bi207_gamma.om_num]) - (bi207_electron.raw_time-om_t0[bi207_electron.om_num]);

	 const double bi207_electron_time_theo = tof_electron(bi207_electron.track.length, bi207_electron_energy);
	 const double bi207_gamma_time_theo = tof_gamma(bi207_gamma.track.length);
	 const double deltat_theo = bi207_gamma_time_theo - bi207_electron_time_theo;

	 bi207_delta_tof_gamma_electron->Fill(bi207_gamma.om_num, deltat_exp-deltat_theo);

       }

    }
  }

  printf("\n");

  // new TCanvas;
  // bi207_electron_energy_histo->Draw("colz");
}
