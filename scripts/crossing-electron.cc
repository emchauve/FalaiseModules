#include "TCanvas.h"
#include "TEllipse.h"
#include "TF1.h"
#include "TFile.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TTree.h"

#include <fstream>
#include <vector>

#ifndef __clang__
#include "../datamodels/ttd-residual-data.cc"
#endif

struct om_info_data {
  int type;
  int side;
  int wall;
  int column;
  int row;
  uint16_t track_flag;
  std::string label;
};

om_info_data om_info[712];

void init_om_database()
{
  for (int om_num=0; om_num<712; om_num++) {

    if (om_num < 520) {
      om_info[om_num].type    = 0;
      om_info[om_num].side    = om_num/260;
      om_info[om_num].wall    = -1;
      om_info[om_num].column  = (om_num-260*om_info[om_num].side)/13;
      om_info[om_num].row     = (om_num-260*om_info[om_num].side)%13;
      om_info[om_num].label   = Form("M:%d.%d.%d",om_info[om_num].side,om_info[om_num].column,om_info[om_num].row);
      om_info[om_num].track_flag = 0x20 + om_info[om_num].side;
      // vtx_sgn = (om_side == 0) ? -1 : +1;

    } else if (om_num < 648) {
      om_info[om_num].type   = 1;
      om_info[om_num].side   = (om_num-520)/64;
      om_info[om_num].wall   = (om_num-520-om_info[om_num].side*64)/32;
      om_info[om_num].column = (om_num-520-om_info[om_num].side*64-om_info[om_num].wall*32)/16;
      om_info[om_num].row    = (om_num-520-om_info[om_num].side*64-om_info[om_num].wall*32)%16;
      om_info[om_num].label  = Form("X:%d.%d.%d.%d",om_info[om_num].side,om_info[om_num].wall,om_info[om_num].column,om_info[om_num].row);
      om_info[om_num].track_flag = (om_info[om_num].wall ? 0x80 : 0x40) + om_info[om_num].side;
      // vtx_sgn = (om_wall == 0) ? +1 : -1;

    } else { // if (om_num < 712) {
      om_info[om_num].type = 2;
      om_info[om_num].side = (om_num-648)/32;
      om_info[om_num].wall = (om_num-648-om_info[om_num].side*32)/16;
      om_info[om_num].row  = (om_num-648-om_info[om_num].side*32)%16;
      om_info[om_num].column = -1;
      om_info[om_num].label = Form("G:%d.%d.%d",om_info[om_num].side,om_info[om_num].wall,om_info[om_num].row);
      om_info[om_num].track_flag = (om_info[om_num].wall ? 0x200 : 0x100) + om_info[om_num].side;
      // vtx_sgn = 0;
    }

    // printf("[%d] %s\n", om_num, om_info[om_num].label.c_str());

  } // for (om_num);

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


const float mw0_column_y[20] = {
  -2457.5, // extrapolated -259
  -2198.5, -1942.1, -1684.3, -1425.4, -1166.2, -906.7, -647.7, -390.3,-128.1,
  +126.9, +386.2, +646.1, +905.7, +1164.3, +1423.3, +1682.4, +1941.5, +2196.9,
  +2455.9  // extrapolated +259
};

const float mw0_row_z[13] = {
  -1550.9, // extrapolated -260
  -1290.9, // extrapolated -260
  -1030.9, -772.9, -512.3, -252.3, +16.8, +275.5, +536.4, +795.6, +1053.5,
  +1313.5, // extrapolated +260
  +1573.5  // extrapolated +260
};

const float mw1_column_y[20] = { 
  -2455.6, // extrapolated -259
  -2196.6, -1939.0, -1681.0, -1422.1, -1162.7, -903.4, -644.2, -384.7, -124.7,
  +131.8, +393.1, +651.0, +909.6, +1169.1, +1426.5, +1687.7, +1945.3, +2202.8,
  +2461.8  // extrapolated +259
};

const float mw1_row_z[13] = {
  -1550.9, // extrapolated -260
  -1290.9, // extrapolated -260
  -1033.3, -776.0, -515.9, -254.5, +8.2, +270.9, +532.2, +792.0, +1050.2,
  +1310.2, // extrapolated +260
  +1570.2  // extrapolated +260
};

const float xw_side0_column_x[2] = {-132.5, -335.5};
const float xw_side1_column_x[2] = {+132.5, +335.5};

const float xw_row_z[16] = {
  -1595.5, // extrapolated -212
  -1383.5, // extrapolated -212
  -1171.5, -960.5, -750.0, -535.5, -321.8, -106.4,
  +108.5, +323.3, +537.7, +749.2, +960.0, 1170.8,
  +1382.8, // extrapolated +212
  +1594.8  // extrapolated +212
};


void track_calo_association_mw0(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  // skip if track does not have hits in layer 7/8
  if (track_d.layer_max < 7) return;

  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if (om_d.om_num >= 260)
      continue; // MW0 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltay = (track_d.mw_vtx[0] - mw0_column_y[om_i_info.column]) / 259.0;
    const float normalized_vtx_deltaz = (track_d.mw_vtx[1] - mw0_row_z[om_i_info.row]) / 260.0;

    if ((std::fabs(normalized_vtx_deltay) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

}

void track_calo_association_mw1(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  // skip if track does not have hits in layer 7/8
  if (track_d.layer_max < 7) return;

  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if ((om_d.om_num < 260) || (om_d.om_num >= 520))
      continue; // MW1 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltay = (track_d.mw_vtx[0] - mw1_column_y[om_i_info.column]) / 259.0;
    const float normalized_vtx_deltaz = (track_d.mw_vtx[1] - mw1_row_z[om_i_info.row]) / 260.0;

    if ((std::fabs(normalized_vtx_deltay) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

}

void track_calo_association_xw0_side0(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  // skip if track does not have hits in row 0/1
  if (track_d.row_min > 1) return;

  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if ((om_d.om_num < 520) || (om_d.om_num >= 552))
      continue; // XW0 side 0 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltax = (track_d.xw0_vtx[0] - xw_side0_column_x[om_i_info.column]) / 203.0;
    const float normalized_vtx_deltaz = (track_d.xw0_vtx[1] - xw_row_z[om_i_info.row]) / 212.0;

    if ((std::fabs(normalized_vtx_deltax) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

}

void track_calo_association_xw1_side0(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  // skip if track does not have hits in row 111/112
  if (track_d.row_max < 111) return;

  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if ((om_d.om_num < 552) || (om_d.om_num >= 584))
      continue; // XW1 side 0 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltax = (track_d.xw1_vtx[0] - xw_side0_column_x[om_i_info.column]) / 203.0;
    const float normalized_vtx_deltaz = (track_d.xw1_vtx[1] - xw_row_z[om_i_info.row]) / 212.0;

    if ((std::fabs(normalized_vtx_deltax) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

}

void track_calo_association_xw0_side1(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  // skip if track does not have hits in row 0/1
  if (track_d.row_min > 1) return;

  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if ((om_d.om_num < 584) || (om_d.om_num >= 616))
      continue; // XW0 side 1 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltax = (track_d.xw0_vtx[0] - xw_side1_column_x[om_i_info.column]) / 203.0;
    const float normalized_vtx_deltaz = (track_d.xw0_vtx[1] - xw_row_z[om_i_info.row]) / 212.0;

    if ((std::fabs(normalized_vtx_deltax) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

}

void track_calo_association_xw1_side1(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  // skip if track does not have hits in row 111/112
  if (track_d.row_max < 111) return;

  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if ((om_d.om_num < 616) || (om_d.om_num >= 648))
      continue; // XW1 side 1 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltax = (track_d.xw1_vtx[0] - xw_side1_column_x[om_i_info.column]) / 203.0;
    const float normalized_vtx_deltaz = (track_d.xw1_vtx[1] - xw_row_z[om_i_info.row]) / 212.0;

    if ((std::fabs(normalized_vtx_deltax) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

}

float bi207_976kev_mean[712];

void load_bi207_976kev_mean(const char *db_filename)
{
  memset(bi207_976kev_mean, 0, sizeof(bi207_976kev_mean));

  std::ifstream db_file (db_filename);

  int om;

  while (db_file >> om)
    db_file >> bi207_976kev_mean[om];

}


double tof_electron(const double length, const double energy)
{
  const double c_light = 299792458*1E-6; // in mm/ns
  const double e_mass = 0.510999;

  const double beta = std::sqrt(energy*(energy+2*e_mass))/(energy+e_mass);
  return length/(beta*c_light);
}


TH1F deltat_neighbor_om ("deltat_neighbor_om", ";#DeltaT (ns);", 1000, 0, 200);
TH1F deltat_tracks_histo ("deltat_tracks_histo", ";#Deltat tracks (us)", 500, -50, 50);
TH1F deltay_tracks_histo ("deltay_tracks_histo", ";#Deltay (mm)", 500, -500, 500);
TH1F deltaz_tracks_histo ("deltaz_tracks_histo", ";#Deltaz (mm)", 500, -500, 500);
TH2F deltayz_tracks_histo ("deltayz_tracks_histo", ";#Deltay (mm);#Deltaz (mm)", 100, -1000, 1000, 100, -1000, 1000);

TH1F layer_min_histo ("layer_min_histo", ";layer min;", 9, 0, 9);
TH1F layer_max_histo ("layer_max_histo", ";layer max;", 9, 0, 9);
TH1F row_min_histo ("row_min_histo", ";row min;", 113, 0, 113);
TH1F row_max_histo ("row_max_histo", ";row max;", 113, 0, 113);

TH2F mw0_vertex_histo ("mw0_vertex_histo", "MW0 CROSSING ELECTRON VERTEX;Y (m); Z (m)", 600, -3, 3, 400, -2, 2);
TH2F mw1_vertex_histo ("mw1_vertex_histo", "MW1 CROSSING ELECTRON VERTEX;Y (m); Z (m)", 600, -3, 3, 400, -2, 2);
TH2F xw0_vertex_histo ("xw0_vertex_histo", "XW0 VERTEX;X (m); Y (m)", 300, -1.5, 1.5, 400, -2, 2);
TH2F xw1_vertex_histo ("xw1_vertex_histo", "XW1 VERTEX;X (m); Y (m)", 300, -1.5, 1.5, 400, -2, 2);

TH1F deltat_om_histo ("deltat_om_histo", ";#DeltaT (ns);", 500, -20, 20);
// TH2F om_vertex_histo ("om_vertex_histo", ";OM position Y (mm);OM position Z (mm)", 100, -1, 1, 100, -1, 1);

TH2F e2_e1_histo ("e2_e1_histo", ";Energy 1 (MeV);Energy 2 (MeV);", 150, 0, 3, 150, 0, 3);
TH1F esum_histo ("esum_histo", ";Energy 1+2 (MeV);", 500, 0, 5);

TH2F deltat_tof_histo ("deltat_tof_histo", ";#DeltaT internal (ns);#DeltaT external (ns)", 500, -5, 20, 400, -10, 10);
TH2F deltat_for_t0_histo ("deltat_for_t0_histo", ";OM num;#DeltaT external (ns)", 648, 0, 648, 1000, -50, 50);


typedef struct {
  uint32_t id_i;
  uint32_t id_j;
  uint32_t tcd_id_i;
  uint32_t tcd_id_j;
  float deltay;
  float deltaz;
  float deltayz2;
  int nb_combinaisons;
} best_track_pair;


void crossing_electron(const char *ttd_residual_filename)
{
  // gStyle->SetOptStat(1);

  init_om_database();
  // init_om_t0("calo-t0-manu-elvis.txt");
  init_om_t0("calo-t0-swmeas-manu-v3.txt");

  // deltat_neighbor_om.Reset();
  // deltat_tracks_histo.Reset();
  // deltay_tracks_histo.Reset();
  // deltaz_tracks_histo.Reset();
  // deltayz_tracks_histo.Reset();

  // mw0_vertex_histo.Reset();
  // mw1_vertex_histo.Reset();
  // deltat_om_histo.Reset();

  // TFile *ttd_residual_file = new TFile ("/home/chauveau/Software/Falaise/supernemo-dbd-develop/test/snemo_run-2683_ttd-cimrman_residual.root", "READ");
  TFile ttd_residual_file (ttd_residual_filename, "READ");
  if (!ttd_residual_file.IsOpen()) return;
  ttd_residual_file.Print();
  gROOT->cd();

  TTree *ttd_residual = (TTree*)(ttd_residual_file.Get("ttd_residual"));

  ttd_residual_data *ttd_data = new ttd_residual_data;
  ttd_residual->SetBranchAddress("ttd", &ttd_data);
  ttd_residual->SetBranchStatus("*", 0);
  ttd_residual->SetBranchStatus("run", 1);
  ttd_residual->SetBranchStatus("event", 1);
  ttd_residual->SetBranchStatus("calos.om_num", 1);
  ttd_residual->SetBranchStatus("calos.charge", 1);
  // ttd_residual->SetBranchStatus("calo.energy", 1);
  ttd_residual->SetBranchStatus("calos.time", 1);
  ttd_residual->SetBranchStatus("calos.raw_time", 1);
  ttd_residual->SetBranchStatus("tracks.tcd_id", 1);
  ttd_residual->SetBranchStatus("tracks.nb_cells", 1);
  ttd_residual->SetBranchStatus("tracks.flag", 1);
  ttd_residual->SetBranchStatus("tracks.layer_min", 1);
  ttd_residual->SetBranchStatus("tracks.layer_max", 1);
  ttd_residual->SetBranchStatus("tracks.row_min", 1);
  ttd_residual->SetBranchStatus("tracks.row_max", 1);
  ttd_residual->SetBranchStatus("tracks.src_vtx[2]", 1);
  ttd_residual->SetBranchStatus("tracks.mw_vtx[2]", 1);
  ttd_residual->SetBranchStatus("tracks.xw0_vtx[2]", 1);
  ttd_residual->SetBranchStatus("tracks.xw1_vtx[2]", 1);
  ttd_residual->SetBranchStatus("tracks.first_raw_time", 1);

  const long ttd_entries = ttd_residual->GetEntries();
  const long ttd_modulo_entries = ttd_entries/100;

  std::vector<best_track_pair> best_track_pairs;
  std::vector<bool> om_has_neighbor;
  best_track_pairs.reserve(64);
  om_has_neighbor.reserve(712);

  int nb_crossing_electrons = 0;

  // for (long entry=919; entry<924; entry++) {
  for (long entry=0; entry<ttd_entries; entry++) {

    if ((entry % ttd_modulo_entries) == 0) {
      printf("\r %3ld %% ", entry*100/ttd_entries);
      fflush(stdout);}

    ttd_residual->GetEntry(entry);

    best_track_pairs.clear();
    om_has_neighbor.clear();

    //////////////////////////////////
    // build om_has_neighbor vector //
    //////////////////////////////////

    for (size_t om_i=0; om_i<ttd_data->calos.size(); om_i++)
      om_has_neighbor.push_back(false);

    for (size_t om_i=0; om_i<ttd_data->calos.size(); om_i++) {

      const om_data & om_i_data = ttd_data->calos[om_i];
      om_info_data & om_i_info = om_info[om_i_data.om_num];

      for (size_t om_j=om_i+1; om_j<ttd_data->calos.size(); om_j++) {

	const om_data & om_j_data = ttd_data->calos[om_j];
	om_info_data & om_j_info = om_info[om_j_data.om_num];

	if (om_i == om_j) continue;
	if (om_i_info.type != om_j_info.type) continue;
	if (om_i_info.side != om_j_info.side) continue;
	if (om_i_info.wall != om_j_info.wall) continue;

	const int delta_column = std::abs(om_j_info.column-om_i_info.column);
	if (delta_column > 1) continue;

	const int delta_row = std::abs(om_j_info.row-om_i_info.row);
	if (delta_row > 1) continue;

	// if (delta_column == delta_row) { // neighbor at corner !
	//   printf("[%ld] %s <=> %s\n", entry, om_i_info.label.c_str(), om_j_info.label.c_str());
	//   // continue;
	// }

	const double deltat_om = std::fabs(om_j_data.raw_time - om_i_data.raw_time);
	deltat_neighbor_om.Fill(deltat_om*1E9);
	if (deltat_om > 20E-9) continue; // was 25E-9

	// printf("[%ld] %s <=> %s\n", entry, om_i_info.label.c_str(), om_j_info.label.c_str());
	om_has_neighbor[om_i] = om_has_neighbor[om_j] = true;

      } // for (om_j)

    } // for (om_i)

    ////////////////////
    // track analysis //
    ////////////////////

    for (size_t i=0; i<ttd_data->tracks.size(); i++) {

      const track_data & track_i = ttd_data->tracks[i];

      // track with at least 5 cells
      if (track_i.nb_cells < 5) continue;

      // skip "delayed" tracks
      if (track_i.flag & 0x2) continue;

      // skip track without source vertex
      if ((track_i.flag & 0x010) == 0) continue;

      // skip track without MW/XW0/XW1 vertex
      if ((track_i.flag & (0x020|0x040|0x080)) == 0) continue;

      // skip track without hits in layer 0/1
      if (track_i.layer_min > 1) continue;

      for (size_t j=i+1; j<ttd_data->tracks.size(); j++) {

	const track_data & track_j = ttd_data->tracks[j];

	// track with at least 5 cells
	if (track_j.nb_cells < 5) continue;

	// skip "delayed" tracks
	if (track_j.flag & 0x2) continue;

	// skip track without source vertex
	if ((track_j.flag & 0x010) == 0) continue;

	// skip track without MW/XW0/XW1 vertex
	if ((track_j.flag & (0x020|0x040|0x080)) == 0) continue;

	// skip track without hits in layer 0/1
	if (track_j.layer_min > 1) continue;

	// skip if track_i and track_j are in same side
	if ((track_i.flag & 0x1) == (track_j.flag & 0x1))
	  continue;

	const double deltat_tracks = track_j.first_raw_time - track_i.first_raw_time;
	deltat_tracks_histo.Fill(deltat_tracks * 1E6);

	if (std::fabs(deltat_tracks) > 3E6)
	  continue;

	//

	int best_track_pair_index = -1;

	for (size_t p=0; p<best_track_pairs.size(); p++) {
	  const best_track_pair & track_pair = best_track_pairs[p];
	  if (track_i.tcd_id != track_pair.tcd_id_i) continue;
	  if (track_j.tcd_id != track_pair.tcd_id_j) continue;
	  best_track_pair_index = p;
	  break;
	}

	const double deltay = track_j.src_vtx[0]-track_i.src_vtx[0];
	const double deltaz = track_j.src_vtx[1]-track_i.src_vtx[1];
	const double deltayz2 = deltay*deltay + deltaz*deltaz;

	if (best_track_pair_index >= 0) {
	  best_track_pair & track_pair = best_track_pairs[best_track_pair_index];
	  if (deltayz2 < track_pair.deltayz2) {
	    track_pair.id_i = i;
	    track_pair.id_j = j;
	    track_pair.tcd_id_i = track_i.tcd_id;
	    track_pair.tcd_id_j = track_j.tcd_id;
	    track_pair.deltay = deltay;
	    track_pair.deltaz = deltaz;
	    track_pair.deltayz2 = deltayz2;
	  }
	  track_pair.nb_combinaisons++;
	} else {
	  best_track_pairs.push_back(best_track_pair());
	  best_track_pair & track_pair = best_track_pairs.back();
	  track_pair.id_i = i;
	  track_pair.id_j = j;
	  track_pair.tcd_id_i = track_i.tcd_id;
	  track_pair.tcd_id_j = track_j.tcd_id;
	  track_pair.deltay = deltay;
	  track_pair.deltaz = deltaz;
	  track_pair.deltayz2 = deltayz2;
	  track_pair.nb_combinaisons = 1;
	}

      } // for (track_j)

    } // for (track_i)

    for (const best_track_pair & track_pair : best_track_pairs) {

      // // if (best_track_pairs.size() > 1)
      // printf("[%ld] %d-%d (%d)\n", entry, track_pair.id_i, track_pair.id_j, track_pair.nb_combinaisons);
      deltayz_tracks_histo.Fill(track_pair.deltay, track_pair.deltaz);

      if (track_pair.deltayz2 < 150*150) {

	const track_data & track_i = ttd_data->tracks[track_pair.id_i];
	const track_data & track_j = ttd_data->tracks[track_pair.id_j];

	std::vector<int> associated_calo_index_i;
	std::vector<int> associated_calo_index_j;

	if ((track_i.flag & 0x1) == 0) { // i-MW0 or i-XW  +  j-MW1

	  track_calo_association_mw0(track_i, ttd_data->calos, associated_calo_index_i);
	  track_calo_association_xw0_side0(track_i, ttd_data->calos, associated_calo_index_i);
	  track_calo_association_xw1_side0(track_i, ttd_data->calos, associated_calo_index_i);

	  track_calo_association_mw1(track_j, ttd_data->calos, associated_calo_index_j);
	  track_calo_association_xw0_side1(track_j, ttd_data->calos, associated_calo_index_j);
	  track_calo_association_xw1_side1(track_j, ttd_data->calos, associated_calo_index_j);

	} else {

	  printf("[%ld] track_i is on FR side \n", entry);

	  track_calo_association_mw1(track_i, ttd_data->calos, associated_calo_index_i);
	  track_calo_association_xw0_side1(track_i, ttd_data->calos, associated_calo_index_i);
	  track_calo_association_xw1_side1(track_i, ttd_data->calos, associated_calo_index_i);

	  track_calo_association_mw0(track_j, ttd_data->calos, associated_calo_index_j);
	  track_calo_association_xw0_side0(track_j, ttd_data->calos, associated_calo_index_j);
	  track_calo_association_xw1_side0(track_j, ttd_data->calos, associated_calo_index_j);

	}

	if (associated_calo_index_i.size() == 0) continue;
	if (associated_calo_index_i.size() > 1) continue;
	if (om_has_neighbor[associated_calo_index_i.front()]) continue;

	if (associated_calo_index_j.size() == 0) continue;
	if (associated_calo_index_j.size() > 1) continue;
	if (om_has_neighbor[associated_calo_index_j.front()]) continue;

	// look for extra tracks intime

	bool has_extra_track = false;

	for (size_t k=0; k<ttd_data->tracks.size(); k++) {

	  if (k == track_pair.id_i) continue;
	  if (k == track_pair.id_j) continue;

	  const track_data & track_k = ttd_data->tracks[k];
	  if (track_k.tcd_id == track_i.tcd_id) continue;
	  if (track_k.tcd_id == track_j.tcd_id) continue;

	  const double track_ij_raw_time = (track_j.first_raw_time + track_i.first_raw_time) / 2;

	  if (std::fabs(track_k.first_raw_time - track_ij_raw_time) > 2E6) {
	    printf("[%ld] extra track (random)\n", entry);
	    continue;
	  }

	  has_extra_track = true;

	  break;
	}

	if (has_extra_track)
	  continue;

	//

	const om_data & om_i_data = ttd_data->calos[associated_calo_index_i.front()];
	const om_data & om_j_data = ttd_data->calos[associated_calo_index_j.front()];
	// const bool has_xw = (om_i_data.om_num >= 520) || (om_j_data.om_num >= 520);

	deltay_tracks_histo.Fill(track_pair.deltay);
	deltaz_tracks_histo.Fill(track_pair.deltaz);

	// const double deltat_om = om_j_data.time - om_i_data.time;
	const float deltat_om = (om_j_data.raw_time*1E9-om_t0[om_j_data.om_num]) - (om_i_data.raw_time*1E9-om_t0[om_i_data.om_num]);
	deltat_om_histo.Fill(deltat_om);

	// if ((std::fabs(deltat_om) > 10) && (std::fabs(deltat_om) < 100)) {
	//   printf("\n[%ld] deltat = %.1f ns\n", entry, deltat_om);
	// }

	size_t om1_index = 0, om2_index = 0;
	size_t track1_index = 0, track2_index = 0;


	if (deltat_om > 0) { // om_i_data.time < om_j_data.time) {

	  om1_index = associated_calo_index_i.front();
	  om2_index = associated_calo_index_j.front();

	  track1_index = track_pair.id_i;
	  track2_index = track_pair.id_j;

	  if ((track_i.flag & 0x1) == 0) {
	    if (om_i_data.om_num < 260)
	      mw0_vertex_histo.Fill(track_i.mw_vtx[0]/1E3, track_i.mw_vtx[1]/1E3);
	    else if (om_i_data.om_num < 520)
	      printf("*** this should not happen\n");
	    else if (om_i_data.om_num < 552)
	      xw0_vertex_histo.Fill(track_i.xw0_vtx[0]/1E3, track_i.xw0_vtx[1]/1E3);
	    else if (om_i_data.om_num < 584)
	      xw1_vertex_histo.Fill(track_i.xw1_vtx[0]/1E3, track_i.xw1_vtx[1]/1E3);
	    else
	      printf("*** this should not happen\n");
	    // om_vertex_histo.Fill((track_i.mw_vtx[0]-mw0_column_y[om_i_info.column])/256, (track_i.mw_vtx[1]-mw0_row_z[om_i_info.row])/256);
	  } else {
	    if (om_i_data.om_num < 260)
	      printf("*** this should not happen\n");
	    else if (om_i_data.om_num < 520)
	      mw1_vertex_histo.Fill(track_i.mw_vtx[0]/1E3, track_i.mw_vtx[1]/1E3);
	    else if (om_i_data.om_num < 584)
	      printf("*** this should not happen\n");
	    else if (om_i_data.om_num < 616)
	      xw0_vertex_histo.Fill(track_i.xw0_vtx[0]/1E3, track_i.xw0_vtx[1]/1E3);
	    else if (om_i_data.om_num < 648)
	      xw1_vertex_histo.Fill(track_i.xw1_vtx[0]/1E3, track_i.xw1_vtx[1]/1E3);
	    else
	      printf("*** this should not happen\n");
	    // om_vertex_histo.Fill((track_i.mw_vtx[0]-mw1_column_y[om_i_info.column])/256, (track_i.mw_vtx[1]-mw1_row_z[om_i_info.row])/256);
	  }

	  // printf("[%ld] %d => %d\n", entry, track_pair.id_i, track_pair.id_j);

	} else {

	  om1_index = associated_calo_index_j.front();
	  om2_index = associated_calo_index_i.front();

	  track1_index = track_pair.id_j;
	  track2_index = track_pair.id_i;

	  if ((track_j.flag & 0x1) == 0) {
	    if (om_j_data.om_num < 260)
	      mw0_vertex_histo.Fill(track_j.mw_vtx[0]/1E3, track_j.mw_vtx[1]/1E3);
	    else if (om_j_data.om_num < 520)
	      printf("*** this should not happen\n");
	    else if (om_j_data.om_num < 552)
	      xw0_vertex_histo.Fill(track_j.xw0_vtx[0]/1E3, track_j.xw0_vtx[1]/1E3);
	    else if (om_j_data.om_num < 584)
	      xw1_vertex_histo.Fill(track_j.xw1_vtx[0]/1E3, track_j.xw1_vtx[1]/1E3);
	    else
	      printf("*** this should not happen\n");
	    // om_vertex_histo.Fill((track_j.mw_vtx[0]-mw0_column_y[om_j_info.column])/256, (track_j.mw_vtx[1]-mw0_row_z[om_j_info.row])/256);
	  } else {
	    if (om_j_data.om_num < 260)
	      printf("*** this should not happen\n");
	    else if (om_j_data.om_num < 520)
	      mw1_vertex_histo.Fill(track_j.mw_vtx[0]/1E3, track_j.mw_vtx[1]/1E3);
	    else if (om_j_data.om_num < 584)
	      printf("*** this should not happen\n");
	    else if (om_j_data.om_num < 616)
	      xw0_vertex_histo.Fill(track_j.xw0_vtx[0]/1E3, track_j.xw0_vtx[1]/1E3);
	    else if (om_j_data.om_num < 648)
	      xw1_vertex_histo.Fill(track_j.xw1_vtx[0]/1E3, track_j.xw1_vtx[1]/1E3);
	    else
	      printf("*** this should not happen\n");
	    // om_vertex_histo.Fill((track_j.mw_vtx[0]-mw1_column_y[om_j_info.column])/256, (track_j.mw_vtx[1]-mw1_row_z[om_j_info.row])/256);
	  }

	  // printf("[%ld] %d <= %d\n", entry, track_pair.id_i, track_pair.id_j);

	}

	// if (track_pair.deltayz2 > 150*150)
	//   printf("[%ld] %d-%d\n", entry, track_pair.id_i, track_pair.id_j);
	// deltayz_tracks_histo.Fill(track_pair.deltay, track_pair.deltaz);
	nb_crossing_electrons++;

	layer_min_histo.Fill(track_i.layer_min); layer_min_histo.Fill(track_j.layer_min);
	layer_max_histo.Fill(track_i.layer_max); layer_max_histo.Fill(track_j.layer_max);

	row_min_histo.Fill(track_i.row_min); row_min_histo.Fill(track_j.row_min);
	row_max_histo.Fill(track_i.row_max); row_max_histo.Fill(track_j.row_max);

	// if (((track_i.flag & 0x20) != 0) && (track_i.layer_max < 7)) {printf("[%ld]\n", entry); continue;}
	// if (((track_j.flag & 0x20) != 0) && (track_j.layer_max < 7)) {printf("[%ld]\n", entry); continue;}

	const om_data & om1_data = ttd_data->calos[om1_index];
	const om_data & om2_data = ttd_data->calos[om2_index];

	const om_info_data & om1_info = om_info[om1_data.om_num];
	const om_info_data & om2_info = om_info[om2_data.om_num];

	if (bi207_976kev_mean[om1_data.om_num] == 0) continue;
	if (bi207_976kev_mean[om2_data.om_num] == 0) continue;

	const float energy1 = om1_data.charge / bi207_976kev_mean[om1_data.om_num];
	const float energy2 = om2_data.charge / bi207_976kev_mean[om2_data.om_num];
	// if ((energy1 < 1) && (energy2 < 1)) continue;

	// if ((energy1 + energy2) > 5)
	//   printf("\n[%ld] e1 + e2 = %.1f MeV (%d, %d)\n", entry, energy1 + energy2, om1_data.om_num, om2_data.om_num);

	// if ((om1_data.om_num % 13) == 0)  printf("[%ld] from row 0\n", entry);
	// if ((om1_data.om_num % 13) == 12) printf("[%ld] from row 12\n", entry);
	// if ((om2_data.om_num % 13) == 0)  printf("[%ld] to row 0\n", entry);
	// if ((om2_data.om_num % 13) == 12) printf("[%ld] to row 12\n", entry);

	e2_e1_histo.Fill(energy1, energy2);
	esum_histo.Fill(energy1+energy2);

	const track_data & track1_data = ttd_data->tracks[track1_index];
	const track_data & track2_data = ttd_data->tracks[track2_index];

	float length1 = 0, length2 = 0;

	if (om1_info.type == 0) {
	  length1 += std::pow(435.0-0.0, 2);
	  length1 += std::pow(track1_data.mw_vtx[0]-track1_data.src_vtx[0],2);
	  length1 += std::pow(track1_data.mw_vtx[1]-track1_data.src_vtx[1],2);
	  length1 = std::sqrt(length1);
	} else if (om1_info.wall == 0) {
	  length1 += std::pow(track1_data.xw0_vtx[0]-0.0, 2);
	  length1 += std::pow(-2505.5-track1_data.src_vtx[0],2);
	  length1 += std::pow(track1_data.xw0_vtx[1]-track1_data.src_vtx[1],2);
	  length1 = std::sqrt(length1);
	} else if (om1_info.wall == 1) {
	  length1 += std::pow(track1_data.xw1_vtx[0]-0.0, 2);
	  length1 += std::pow(+2505.5-track1_data.src_vtx[0],2);
	  length1 += std::pow(track1_data.xw1_vtx[1]-track1_data.src_vtx[1],2);
	  length1 = std::sqrt(length1);
	}

	if (om2_info.type == 0) {
	  length2 += std::pow(435.0-0.0, 2);
	  length2 += std::pow(track2_data.mw_vtx[0]-track2_data.src_vtx[0],2);
	  length2 += std::pow(track2_data.mw_vtx[1]-track2_data.src_vtx[1],2);
	  length2 = std::sqrt(length2);
	} else if (om2_info.wall == 0) {
	  length2 += std::pow(track2_data.xw0_vtx[0]-0.0, 2);
	  length2 += std::pow(-2505.5-track2_data.src_vtx[0],2);
	  length2 += std::pow(track2_data.xw0_vtx[1]-track2_data.src_vtx[1],2);
	  length2 = std::sqrt(length2);
	} else if (om2_info.wall == 1) {
	  length2 += std::pow(track2_data.xw1_vtx[0]-0.0, 2);
	  length2 += std::pow(+2505.5-track2_data.src_vtx[0],2);
	  length2 += std::pow(track2_data.xw1_vtx[1]-track2_data.src_vtx[1],2);
	  length2 = std::sqrt(length2);
	}

	// const float deltat_exp = om2_data.time - om1_data.time;
	const float deltat_exp = (om2_data.raw_time*1E9-om_t0[om2_data.om_num]) - (om1_data.raw_time*1E9-om_t0[om1_data.om_num]);

	const float deltat_theo_internal = tof_electron(length2, energy2) - tof_electron(length1, energy1);
	const float deltat_theo_external = tof_electron(length1+length2, energy2);
	deltat_tof_histo.Fill(deltat_exp-deltat_theo_internal, deltat_exp-deltat_theo_external);

	deltat_for_t0_histo.Fill(om1_data.om_num, deltat_exp-deltat_theo_external);
	deltat_for_t0_histo.Fill(om2_data.om_num, deltat_theo_external-deltat_exp);

	// const double deltat_theo_internal = tof_electron(length1+length2, energy2);

	// if (std::fabs(deltat_theo_external-deltat_exp) > 20) {
	//   if (om2_data.om_num > 520)
	//     printf("[%ld]  length1 = %.1f   length2 = %.1f\n", entry, length1, length2);
	// }

      }
    }

  } // for (entry)

  printf("\r%d crossing electrons \n", nb_crossing_electrons);

  // (new TCanvas)->SetLogy();
  // deltat_tracks_histo.Draw();

  // (new TCanvas)->SetLogy();
  // deltay_tracks_histo.Draw();

  // (new TCanvas)->SetLogy();
  // deltaz_tracks_histo.Draw();

  // (new TCanvas ("", "", 700, 700))->SetLogz();
  // deltayz_tracks_histo.Draw("colz");

  // TEllipse *deltayz_cut1 = new TEllipse(0, 0, 150, 150);
  // deltayz_cut1->SetFillStyle(0);
  // deltayz_cut1->SetLineColor(kWhite);
  // deltayz_cut1->SetLineWidth(3);
  // deltayz_cut1->Draw();

  // TEllipse *deltayz_cut2 = new TEllipse(0, 0, 150, 150);
  // deltayz_cut2->SetFillStyle(0);
  // deltayz_cut2->SetLineColor(kBlack);
  // deltayz_cut2->SetLineWidth(2);
  // deltayz_cut2->Draw();

  return;

  // TCanvas *mw0_vtx_canvas =
  new TCanvas("mw0_vtx_canvas", "MW0 VERTEX");
  mw0_vertex_histo.Draw("colz");

  // TCanvas *mw1_vtx_canvas =
  new TCanvas("mw1_vtx_canvas", "MW1 VERTEX");
  mw1_vertex_histo.Draw("colz");

  TCanvas *xw_vtx_canvas = new TCanvas("xw_vtx_canvas", "XW VERTEX");
  xw_vtx_canvas->Divide(2,1);

  xw_vtx_canvas->cd(1);
  xw0_vertex_histo.Draw("colz");

  xw_vtx_canvas->cd(2);
  xw1_vertex_histo.Draw("colz");
}


void run_march_2023()
{
  const char *data_path = "/sps/nemo/scratch/chauveau/production/root/production-v1/betabeta";
  int run_number;

  //

  load_bi207_976kev_mean("database/bi207-mean-1048.txt");

  // run_number = 1046;
  // for (int part_index=0; part_index<6; part_index++) {
  //   const std::string data_file (Form("%s/snemo_run-%d-%d_cd2ttd-residual.root", data_path, run_number, part_index));
  //   crossing_electron(data_file.c_str());
  // }

  run_number = 1051;
  for (int part_index=0; part_index<6; part_index++) {
    const std::string data_file (Form("%s/snemo_run-%d-%d_cd2ttd-residual.root", data_path, run_number, part_index));
    crossing_electron(data_file.c_str());
  }

  run_number = 1054;
  for (int part_index=0; part_index<6; part_index++) {
    const std::string data_file (Form("%s/snemo_run-%d-%d_cd2ttd-residual.root", data_path, run_number, part_index));
    crossing_electron(data_file.c_str());
  }

  //

  load_bi207_976kev_mean("database/bi207-mean-1055.txt");

  run_number = 1058;
  for (int part_index=0; part_index<6; part_index++) {
    const std::string data_file (Form("%s/snemo_run-%d-%d_cd2ttd-residual.root", data_path, run_number, part_index));
    crossing_electron(data_file.c_str());
  }

  //

  load_bi207_976kev_mean("database/bi207-mean-1059.txt");

  run_number = 1062;
  for (int part_index=0; part_index<6; part_index++) {
    const std::string data_file (Form("%s/snemo_run-%d-%d_cd2ttd-residual.root", data_path, run_number, part_index));
    crossing_electron(data_file.c_str());
  }

  //

  float mw_om_entries_sum = 0, mw_om_entries_stat = 0;
  float xw_om_entries_sum = 0, xw_om_entries_stat = 0;

  for (int om=0; om<520; om++) {
    float om_entries = deltat_for_t0_histo.Integral(1+om, 1+om, -1, -1);
    if (om_entries == 0) continue;
    mw_om_entries_sum += om_entries;
    mw_om_entries_stat++;
  }

  for (int om=520; om<648; om++) {
    float om_entries = deltat_for_t0_histo.Integral(1+om, 1+om, -1, -1);
    if (om_entries == 0) continue;
    xw_om_entries_sum += om_entries;
    xw_om_entries_stat++;
  }

  const float mw_om_entries_mean = mw_om_entries_sum/mw_om_entries_stat;
  const float mw_om_entries_threshold = mw_om_entries_mean/10;

  const float xw_om_entries_mean = xw_om_entries_sum/xw_om_entries_stat;
  const float xw_om_entries_threshold = xw_om_entries_mean/10;

  float t0_correction[648];
  memset(t0_correction, 0, sizeof(t0_correction));

  for (int om=0; om<648; om++) {

    TH1D *deltat_for_t0_om_histo = deltat_for_t0_histo.ProjectionY("deltat_for_t0_om_histo", 1+om, 1+om);

    if ((om < 520) && (deltat_for_t0_om_histo->GetEntries() < mw_om_entries_threshold)) {
      printf("+++ discarding low stat OM %d\n", om);
      continue;}

    if ((om >= 520) && (deltat_for_t0_om_histo->GetEntries() < xw_om_entries_threshold)) {
      printf("+++ discarding low stat OM %d\n", om);
      continue;}

    TF1 deltat_fit ("deltat_fit", "gaus", -25, 25);
    deltat_for_t0_om_histo->Fit("deltat_fit", "0QR");

    for (int iteration=0; iteration<3; iteration++) {
      deltat_fit.SetRange(deltat_fit.GetParameter(1)-3*deltat_fit.GetParameter(2), deltat_fit.GetParameter(1)+3*deltat_fit.GetParameter(2));
      deltat_for_t0_om_histo->Fit("deltat_fit", "0QR");
    }

    t0_correction[om] = deltat_fit.GetParameter(1);
    // printf("[%03d]   %+5.3f +- %5.3f   %+5.3f +- %5.3f\n", om,
    // 	   deltat_fit.GetParameter(1), deltat_fit.GetParError(1),
    // 	   deltat_for_t0_om_histo->GetMean(), deltat_for_t0_om_histo->GetMeanError());

    delete deltat_for_t0_om_histo;
  }

  {
    std::ofstream t0_correction_file ("t0-correction.txt");

    for (int om=0; om<648; om++)
      if (t0_correction[om] != 0)
	t0_correction_file << om << "\t" << t0_correction[om] << std::endl;

    t0_correction_file.close();
  }


}

void t0_correction(const char *input, const char *correction, const char *output)
{
  int om; float t0_value[712];
  memset(t0_value, 0, sizeof(t0_value));

  std::ifstream input_file (input);
  while (input_file >> om)
    input_file >> t0_value[om];

  std::ifstream correction_file (correction);
  while (correction_file >> om) {
    float correction_value;
    correction_file >> correction_value;
    t0_value[om] -= correction_value;
  }

  std::ofstream output_file (output);
  for (om=0; om<712; om++)
    output_file << om << "\t" << t0_value[om] << std::endl;

}

int main (int argc, char *argv[])
{
  if (argc < 2)
    return 0;

  gSystem->Load("/sps/nemo/scratch/chauveau/software/github-emchauve-falaise-modules/build-falaise-upgrade-udd2cd/libFalaiseModulesDictionnary.so");

  crossing_electron(argv[1]);
  
  return 0;
}
