gStyle->SetOptStat(1);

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


const float mw0_column_y[20] = {
  -2457.5, // extrapoled -259
  -2198.5, -1942.1, -1684.3, -1425.4, -1166.2, -906.7, -647.7, -390.3,-128.1,
  126.9, 386.2, 646.1, 905.7, 1164.3, 1423.3, 1682.4, 1941.5, 2196.9,
  2455.9 // extrapoled +259
};

const float mw0_row_z[13] = {
  -1550.9, // extrapoled -260
  -1290.9, // extrapoled -260
  -1030.9, -772.9, -512.3, -252.3, 16.8, 275.5, 536.4, 795.6, 1053.5,
  1313.5, // extrapoled +260
  1573.5 // extrapoled +260
};

const float mw1_column_y[20] = { 
  -2455.6, // extrapoled -259
  -2196.6, -1939.0, -1681.0, -1422.1, -1162.7, -903.4, -644.2, -384.7, -124.7,
  131.8, 393.1, 651.0, 909.6, 1169.1, 1426.5, 1687.7, 1945.3, 2202.8,
  2461.8 // extrapoled +259
};

const float mw1_row_z[13] = {
  -1550.9, // extrapoled -260
  -1290.9, // extrapoled -260
  -1033.3, -776.0, -515.9, -254.5, 8.2, 270.9, 532.2, 792.0, 1050.2,
  1310.2, // extrapoled +260
  1570.2 // extrapoled +260
};


void track_calo_association_mw0(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if (om_d.om_num >= 260)
      continue; // MW0 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;
    // deltat_track_mw_om_histo.Fill(deltat_trackfirst_om*1E6);

    // temporal condition
    if ((deltat_trackfirst_om < -0.01E-6) || (deltat_trackfirst_om > 2E-6))
      continue;

    const om_info_data & om_i_info = om_info[om_d.om_num];

    // spatial condition
    const float normalized_vtx_deltay = (track_d.mw_vtx[0] - mw0_column_y[om_i_info.column]) / 259.0;
    const float normalized_vtx_deltaz = (track_d.mw_vtx[1] - mw0_row_z[om_i_info.row]) / 260.0;
    // printf("normalized_delta_yz = (%.1f, %.1f)\n", normalized_vtx_deltay, normalized_vtx_deltaz);

    if ((std::fabs(normalized_vtx_deltay) < 1) && (std::fabs(normalized_vtx_deltaz) < 1))
      associated_calo_index.push_back(c);

  } // for (c)

  // printf("associated calo = %zd\n", associated_calo_index.size());

}

void track_calo_association_mw1(const track_data & track_d, const std::vector<om_data> & calos, std::vector<int> & associated_calo_index)
{
  for (size_t c=0; c<calos.size(); c++) {

    const om_data & om_d = calos[c];

    if ((om_d.om_num < 260) || (om_d.om_num >= 520))
      continue; // MW1 only

    const double deltat_trackfirst_om = track_d.first_raw_time - om_d.raw_time;
    // deltat_track_mw_om_histo.Fill(deltat_trackfirst_om*1E6);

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


TH1F deltat_neighbor_om ("deltat_neighbor_om", ";#DeltaT (ns);", 1000, 0, 200);
TH1F deltat_tracks_histo ("deltat_tracks_histo", ";#Deltat tracks (us)", 500, -50, 50);
TH1F deltay_tracks_histo ("deltay_tracks_histo", ";#Deltay (mm)", 500, -500, 500);
TH1F deltaz_tracks_histo ("deltaz_tracks_histo", ";#Deltaz (mm)", 500, -500, 500);
TH2F deltayz_tracks_histo ("deltayz_tracks_histo", ";#Deltay (mm);#Deltaz (mm)", 100, -1000, 1000, 100, -1000, 1000);

TH2F mw0_vertex_histo ("mw0_vertex_histo", "MW0 CROSSING ELECTRON VERTEX;Y (m); Z (m)", 60, -3, 3, 40, -2, 2);
TH2F mw1_vertex_histo ("mw1_vertex_histo", "MW1 CROSSING ELECTRON VERTEX;Y (m); Z (m)", 60, -3, 3, 40, -2, 2);
TH1F deltat_om_histo ("deltat_om_histo", ";#DeltaT (ns);", 500, -20, 20);
// TH2F om_vertex_histo ("om_vertex_histo", ";OM position Y (mm);OM position Z (mm)", 100, -1, 1, 100, -1, 1);

typedef struct {
  int id_i;
  int id_j;
  int tcd_id_i;
  int tcd_id_j;
  float deltay;
  float deltaz;
  float deltayz2;
  int nb_combinaisons;
} best_track_pair;

void crossing_electron()
{
  // gStyle->SetOptStat(1);
  init_om_database();

  deltat_neighbor_om.Reset();
  deltat_tracks_histo.Reset();
  deltay_tracks_histo.Reset();
  deltaz_tracks_histo.Reset();
  deltayz_tracks_histo.Reset();

  mw0_vertex_histo.Reset();
  mw1_vertex_histo.Reset();
  deltat_om_histo.Reset();

  TFile *ttd_residual_file = new TFile ("/home/chauveau/Software/Falaise/supernemo-dbd-develop/test/snemo_run-2683_ttd-cimrman_residual.root", "READ");
  // TFile *ttd_residual_file = new TFile ("snemo_run-2683_ttd3-trackfit_residual.root", "READ");
  TTree *ttd_residual = (TTree*)(ttd_residual_file->Get("ttd_residual"));

  ttd_residual_data *ttd_data = new ttd_residual_data;
  ttd_residual->SetBranchAddress("ttd", &ttd_data);

  const long ttd_entries = ttd_residual->GetEntries();
  const long ttd_modulo_entries = ttd_entries/100 - 1;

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
	if (deltat_om > 25E-9) continue;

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

      // // skip track of single row width (left/right ambiguity cases)
      // if (track_i.row_min == track_i.row_max) continue;

      // // skip track of single layer width (left/right ambiguity cases)
      // if (track_i.layer_min == track_i.layer_max) continue;

      // skip track without source vertex
      if ((track_i.flag & 0x030) != 0x30) continue;

      // skip track without hits in layer 0/1
      if (track_i.layer_min > 1) continue;

      // skip track without hits in layer 7/8
      if (track_i.layer_max < 7) continue;

      for (size_t j=i+1; j<ttd_data->tracks.size(); j++) {

	const track_data & track_j = ttd_data->tracks[j];

	// track with at least 5 cells
	if (track_j.nb_cells < 5) continue;

	// skip "delayed" tracks
	if (track_j.flag & 0x2) continue;

	// // skip track of single row width (left/right ambiguity cases)
	// if (track_j.row_min == track_j.row_max) continue;

	// // skip track of single layer width (left/right ambiguity cases)
	// if (track_j.layer_min == track_j.layer_max) continue;

	// skip track without source + MW vertex
	if ((track_j.flag & 0x030) != 0x30) continue;

	// skip track without hits in layer 0/1
	if (track_j.layer_min > 1) continue;

	// skip track without hits in layer 7/8
	if (track_j.layer_max < 7) continue;

	// skip if track_i and track_j are in same side
	if ((track_i.flag & 0x1) == (track_j.flag & 0x1))
	  continue;

	const double deltat_tracks = track_j.first_raw_time - track_i.first_raw_time;
	deltat_tracks_histo.Fill(deltat_tracks * 1E6);

	if (std::fabs(deltat_tracks) > 2E6)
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

	if ((track_i.flag & 0x1) == 0) { // i-MW0 + j-MW1
	  track_calo_association_mw0(track_i, ttd_data->calos, associated_calo_index_i);
	  track_calo_association_mw1(track_j, ttd_data->calos, associated_calo_index_j);
	} else {
	  track_calo_association_mw1(track_i, ttd_data->calos, associated_calo_index_i);
	  track_calo_association_mw0(track_j, ttd_data->calos, associated_calo_index_j);
	}

	if (associated_calo_index_i.size() == 0) continue;
	if (om_has_neighbor[associated_calo_index_i.front()]) continue;
	if (associated_calo_index_i.size() > 1) continue;

	if (associated_calo_index_j.size() == 0) continue;
	if (om_has_neighbor[associated_calo_index_j.front()]) continue;
	if (associated_calo_index_j.size() > 1) continue;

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

	deltay_tracks_histo.Fill(track_pair.deltay);
	deltaz_tracks_histo.Fill(track_pair.deltaz);

	const om_data & om_i_data = ttd_data->calos[associated_calo_index_i.front()];
	const om_data & om_j_data = ttd_data->calos[associated_calo_index_j.front()];

	const om_info_data & om_i_info = om_info[om_i_data.om_num];
	const om_info_data & om_j_info = om_info[om_j_data.om_num];

	const double deltat_om = om_j_data.time - om_i_data.time;
	deltat_om_histo.Fill(deltat_om);

	if (om_i_data.time < om_j_data.time) {
	  if ((track_i.flag & 0x1) == 0) {
	    mw0_vertex_histo.Fill(-track_i.mw_vtx[0]/1E3, track_i.mw_vtx[1]/1E3);
	    // om_vertex_histo.Fill((track_i.mw_vtx[0]-mw0_column_y[om_i_info.column])/256, (track_i.mw_vtx[1]-mw0_row_z[om_i_info.row])/256);
	  } else {
	    mw1_vertex_histo.Fill(track_i.mw_vtx[0]/1E3, track_i.mw_vtx[1]/1E3);
	    // om_vertex_histo.Fill((track_i.mw_vtx[0]-mw1_column_y[om_i_info.column])/256, (track_i.mw_vtx[1]-mw1_row_z[om_i_info.row])/256);
	  }
	  // printf("[%ld] %d => %d\n", entry, track_pair.id_i, track_pair.id_j);
	} else {
	  if ((track_j.flag & 0x1) == 0) {
	    mw0_vertex_histo.Fill(-track_j.mw_vtx[0]/1E3, track_j.mw_vtx[1]/1E3);
	    // om_vertex_histo.Fill((track_j.mw_vtx[0]-mw0_column_y[om_i_info.column])/256, (track_j.mw_vtx[1]-mw0_row_z[om_i_info.row])/256);
	  } else {
	    mw1_vertex_histo.Fill(track_j.mw_vtx[0]/1E3, track_j.mw_vtx[1]/1E3);
	    // om_vertex_histo.Fill((track_j.mw_vtx[0]-mw1_column_y[om_i_info.column])/256, (track_j.mw_vtx[1]-mw1_row_z[om_i_info.row])/256);
	  }
	  // printf("[%ld] %d <= %d\n", entry, track_pair.id_i, track_pair.id_j);
	}

	// if (track_pair.deltayz2 > 150*150)
	//   printf("[%ld] %d-%d\n", entry, track_pair.id_i, track_pair.id_j);
	// deltayz_tracks_histo.Fill(track_pair.deltay, track_pair.deltaz);
	nb_crossing_electrons++;
      }
    }

  } // for (entry)

  printf("\n%d crossing electrons \n", nb_crossing_electrons);

  // (new TCanvas)->SetLogy();
  // deltat_tracks_histo.Draw();

  (new TCanvas)->SetLogy();
  deltay_tracks_histo.Draw();

  (new TCanvas)->SetLogy();
  deltaz_tracks_histo.Draw();

  (new TCanvas ("", "", 700, 700))->SetLogz();
  deltayz_tracks_histo.Draw("colz");

  TEllipse *deltayz_cut1 = new TEllipse(0, 0, 150, 150);
  deltayz_cut1->SetFillStyle(0);
  deltayz_cut1->SetLineColor(kWhite);
  deltayz_cut1->SetLineWidth(3);
  deltayz_cut1->Draw();

  TEllipse *deltayz_cut2 = new TEllipse(0, 0, 150, 150);
  deltayz_cut2->SetFillStyle(0);
  deltayz_cut2->SetLineColor(kBlack);
  deltayz_cut2->SetLineWidth(2);
  deltayz_cut2->Draw();

  TCanvas *mw0_vtx_canvas = new TCanvas("mw0_vtx_canvas", "MW0 VERTEX");
  mw0_vertex_histo.Draw("colz");

  TCanvas *mw1_vtx_canvas = new TCanvas("mw1_vtx_canvas", "MW1 VERTEX");
  mw1_vertex_histo.Draw("colz");
}
