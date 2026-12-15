#include "datamodels/bi207-data.cc"

#include <bayeux/dpp/chain_module.h>
#include <bayeux/datatools/service_manager.h>

#include <falaise/snemo/datamodels/event_header.h>
#include <falaise/snemo/datamodels/geomid_utils.h>
#include <falaise/snemo/datamodels/calibrated_data.h>
#include <falaise/snemo/datamodels/calibrated_calorimeter_hit.h>
#include <falaise/snemo/datamodels/geomid_utils.h>
#include <falaise/snemo/datamodels/line_trajectory_pattern.h>
#include <falaise/snemo/datamodels/particle_track_data.h>
#include <falaise/snemo/datamodels/particle_track.h>
#include <falaise/snemo/datamodels/polyline_trajectory_pattern.h>
#include <falaise/snemo/datamodels/precalibrated_calorimeter_hit.h>
#include <falaise/snemo/datamodels/precalibrated_data.h>
#include <falaise/snemo/datamodels/tracker_cluster.h>
#include <falaise/snemo/datamodels/tracker_trajectory.h>
#include <falaise/snemo/datamodels/vertex_utils.h>

#include <falaise/property_set.h>

#include <cstdio>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TTree.h"
#include "TROOT.h"

////////////////////////////////////////////////////////////////

class bi207_selection_module : public dpp::chain_module
{
public:
  bi207_selection_module();
  ~bi207_selection_module();

  void initialize_source_position(std::string);

  void initialize(const datatools::properties &,
		  datatools::service_manager &,
		  dpp::module_handle_dict_type &);
  
  dpp::chain_module::process_status process(datatools::things &);

  void finalize();

  void calorimeter_hits_neighbor_flagging();

  int  find_closest_bi207_source(float, float);
  bool find_bi207_electron_with_tcd_id(int, size_t & , size_t &);
  bool find_bi207_event_with_source_id(int, size_t &);
  void fill_bi207_electron_data(bi207_electron_data &, const snemo::datamodel::ParticleHdl &, const int &);

private:
  static const int _nb_bi207_sources_ = 42;
  float _bi207_position_y_[_nb_bi207_sources_];
  float _bi207_position_z_[_nb_bi207_sources_];

  float _bi207_position_dy_;
  float _bi207_position_dz_;

  // Module configuration
  std::string _ptd_label_;
  std::string _output_filename_;

  // ROOT output
  TFile *_output_file_;
  TTree *_output_tree_;

  bi207_event_data _bi207_event_;
  std::vector<bi207_event_data> _bi207_events_;

  // Processing variables
  datatools::event_id _current_event_id_;
  std::vector<int> _nb_calo_neighbor_side_hits_;
  std::vector<int> _nb_calo_neighbor_corner_hits_;

  const snemo::datamodel::precalibrated_data  *pCD;
  const snemo::datamodel::calibrated_data     *CD;
  const snemo::datamodel::particle_track_data *PTD;

  DPP_MODULE_REGISTRATION_INTERFACE(bi207_selection_module);
};

DPP_MODULE_REGISTRATION_IMPLEMENT(bi207_selection_module, "bi207_selection_module");

////////////////////////////////////////////////////////////////

bi207_selection_module::bi207_selection_module() : dpp::chain_module()
{
  
}

bi207_selection_module::~bi207_selection_module()
{
  this->finalize();
}

void bi207_selection_module::initialize_source_position(std::string database_path)
{
  if (!database_path.empty())
    datatools::fetch_path_with_env(database_path);

  std::ifstream database_file (database_path.c_str());
  int database_entries = 0;

  if (database_file.is_open()) {

    std::string database_line;

    while (std::getline(database_file, database_line)) {

      // skip comment-like line
      if (database_line[0] == '#')
	continue;

      std::stringstream database_stream (database_line);

      int source_id;
      database_stream >> source_id;

      if ((source_id < 0) || (source_id >= 42)) {
	DT_LOG_WARNING(get_logging_priority(), "source_id out of range (" << source_id << ")");
	continue;
      }

      database_stream >> _bi207_position_y_[source_id];
      database_stream >> _bi207_position_z_[source_id];

      database_entries++;
    }

    if (database_entries != _nb_bi207_sources_) {
      DT_LOG_WARNING(get_logging_priority(), "unexpected number of entries in database (" << database_entries << ")");
    }

  } else {

    DT_LOG_WARNING(get_logging_priority(), "using default bi207 source positions");

    // put default value (from MC)
    const float source_column_y[6] = {-2087.5, -1252.5, -417.5, 417.5, 1252.5, 2087.5};
    const float source_row_z[7] = {-1317.5, -882.5, -442.5, 2.5, 447.5, 882.5, 1317.5};

    for (int source_id=0; source_id<_nb_bi207_sources_; source_id++) {

      const int source_column = source_id / 7;
      const int source_row = source_id % 7;

      _bi207_position_y_[source_id] = source_column_y[source_column];
      _bi207_position_z_[source_id] = source_row_z[source_row];
    }

  }

  for (int source_id=0; source_id<_nb_bi207_sources_; source_id++) {
    _bi207_position_y_[source_id] *= CLHEP::mm;
    _bi207_position_z_[source_id] *= CLHEP::mm;
  }

}

void bi207_selection_module::initialize(const datatools::properties & config,
					datatools::service_manager & ,
					dpp::module_handle_dict_type & )
{
  this->base_module::_common_initialize(config);

  const falaise::property_set fps {config};

  _ptd_label_ = fps.get<std::string>("PTD_label", "PTD");

  std::string bi207_position_database = fps.get<std::string>("bi207_position_database", "");
  bi207_selection_module::initialize_source_position(bi207_position_database);

  _bi207_position_dy_ = fps.get<falaise::length_t>("bi207_position_dy", {150.0, "mm"})();
  _bi207_position_dz_ = fps.get<falaise::length_t>("bi207_position_dz", {100.0, "mm"})();

  _output_filename_ = fps.get<std::string>("output_filename", "bi207.root");
  datatools::fetch_path_with_env(_output_filename_);

  // prepare ROOT output file/tree
  _output_file_ = new TFile(_output_filename_.c_str(), "RECREATE");
  _output_tree_ = new TTree("bi207_tree", "");
  _output_tree_->Branch("bi207", &_bi207_event_);
  gROOT->cd();

  this->_set_initialized(true);
}

dpp::chain_module::process_status bi207_selection_module::process(datatools::things &event)
{
  if (!event.has("PTD")) {
    DT_LOG_ERROR(get_logging_priority(), _current_event_id_ << " has no PTD bank");
    return dpp::base_module::PROCESS_ERROR;
  }

  //

  const snemo::datamodel::event_header & EH = event.get<snemo::datamodel::event_header>("EH");
  _current_event_id_ = EH.get_id();

  DT_LOG_DEBUG(get_logging_priority(), _current_event_id_);

  _bi207_events_.clear();

  // prepare 
  // std::vector<>;
  // cluster_id, bi207_electron

  pCD = &(event.get<snemo::datamodel::precalibrated_data>("pCD"));
  CD  = &(event.get<snemo::datamodel::calibrated_data>("CD"));
  PTD = &(event.get<snemo::datamodel::particle_track_data>("PTD"));

  // iterate over CD bank for calo hit neighbor flagging
  this->calorimeter_hits_neighbor_flagging();

  // iterate over PTD bank

  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD->particles()) {

    // // keep only line pattern trajectory
    // const snemo::datamodel::tracker_trajectory & particle_trajectory = particle->get_trajectory();
    // if (particle_trajectory.get_pattern().get_pattern_id() != snemo::datamodel::line_trajectory_pattern::pattern_id())
    //   continue;

    // search/retrieve source + calorimeter vertex
    bool has_source_vertex = false;
    bool has_calo_vertex = false;
    bool has_mw_calo_vertex = false;
    bool has_xw_calo_vertex = false;
    float source_vtx[3];

    datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> mw_calo_hit;
    datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> xw_calo_hit;

    // search for source vertex
    for (const datatools::handle<snemo::datamodel::vertex> & vertex : particle->get_vertices()) {

      if (vertex->is_on_reference_source_plane()) {
	const geomtools::vector_3d & vertex_position = vertex->get_spot().get_position();
	for (int xyz=0; xyz<3; xyz++)
	  source_vtx[xyz] = vertex_position[xyz];
	// if (has_source_vertex)
	//   DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " multiple vertex on source");
	has_source_vertex = true;
      }

      else if (vertex->is_on_main_calorimeter()) {
	// if (has_mw_calo_vertex)
	//   DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " multiple vertex on MW");
	has_calo_vertex = has_mw_calo_vertex = true;
      }

      else if (vertex->is_on_x_calorimeter()) {
	// if (has_xw_calo_vertex)
	//   DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " multiple vertex on XW");
	has_calo_vertex = has_xw_calo_vertex = true;
      }

    } // for (vertex)

    // skip track without calo vertex
    if (!has_calo_vertex)
      continue;

    // skip MW-XW track
    if (has_mw_calo_vertex && has_xw_calo_vertex)
      continue;

    // keep track with only 1 associated calo hit
    if (particle->get_associated_calorimeter_hits().size() != 1)
      continue;

    // skip track without source vertex
    if (!has_source_vertex)
      continue;

    const int tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();

    // look for existing bi207_electron with identical cluster id tcd_id
    size_t bi207_event_index = 0, bi207_electron_index = 0;
    bool bi207_electron_found = this->find_bi207_electron_with_tcd_id(tcd_id, bi207_event_index, bi207_electron_index);

    if (bi207_electron_found) {

      // if another electron was found with same cluster id: compare their vertex
      // from source foil and keep the one with the closest vertex to a bi207 source

      bi207_event_data & existing_event = _bi207_events_[bi207_event_index];
      bi207_electron_data & existing_electron = existing_event.electrons[bi207_electron_index];

      const int source_id = bi207_selection_module::find_closest_bi207_source(source_vtx[1], source_vtx[2]);

      const float source_vtx_dy = source_vtx[1] - _bi207_position_y_[source_id];
      const float source_vtx_dz = source_vtx[2] - _bi207_position_z_[source_id];
      const double deltar_source = std::sqrt(std::pow(source_vtx_dy,2) + std::pow(source_vtx_dz,2));

      const double bi207_electron_deltar_source = std::sqrt(std::pow(existing_electron.track.source_vtx_dy,2)
							    + std::pow(existing_electron.track.source_vtx_dz,2));

      if (deltar_source < bi207_electron_deltar_source) {

	if (source_id != existing_event.source_id) {
	  // this case is hapenning for track with left/right ambiguity giving a vertex
	  // ~ half way between two columns of bi207 sources ! the source parameters will
	  // be therefore updated (even if these events are not really bi207 decays..)
	  existing_event.source_id = source_id;
	  existing_event.source_column = source_id / 7;
	  existing_event.source_row = source_id % 7;
	}

	// override existing electron data
	this->fill_bi207_electron_data(existing_electron, particle, source_id);
      }

      // flag electron track as multiple ttd solution
      existing_electron.track.flag |= (1 << 2);

    } else { // no bi207_electron found with same cluster id

      // look for existing bi207_electron with vertex from same bi207 source
      const int source_id = bi207_selection_module::find_closest_bi207_source(source_vtx[1], source_vtx[2]);
      bi207_electron_found = this->find_bi207_event_with_source_id(source_id, bi207_event_index);

      if (bi207_electron_found) {

	bi207_event_data & existing_event = _bi207_events_[bi207_event_index];

	// create a new bi207_electron instance
	existing_event.electrons.push_back(bi207_electron_data());
	bi207_electron_data & new_bi207_electron = existing_event.electrons.back();
	this->fill_bi207_electron_data(new_bi207_electron, particle, source_id);

      } else {

	// create a new bi207_event instance
	_bi207_events_.push_back(bi207_event_data());
	bi207_event_data & new_bi207_event = _bi207_events_.back();
	new_bi207_event.run = EH.get_id().get_run_number();
	new_bi207_event.event = EH.get_id().get_event_number();
	new_bi207_event.source_id = source_id;
	new_bi207_event.source_column = source_id / 7;
	new_bi207_event.source_row = source_id % 7;

	// create a new bi207_electron instance
	new_bi207_event.electrons.push_back(bi207_electron_data());
	bi207_electron_data & new_bi207_electron = new_bi207_event.electrons.back();
	this->fill_bi207_electron_data(new_bi207_electron, particle, source_id);

      }

    }

  } // for (particle)

  // fill output tree
  for (const bi207_event_data & bi207_event : _bi207_events_) {
    _bi207_event_ = bi207_event;
    _output_tree_->Fill();
  }

  return dpp::base_module::PROCESS_SUCCESS;
}

void bi207_selection_module::finalize()
{
  _output_file_->cd();
  _output_tree_->Write("", TObject::kOverwrite);
  _output_file_->Close();

  this->_set_initialized(false);
}


void bi207_selection_module::calorimeter_hits_neighbor_flagging()
{
  const auto cd_calo_hits = CD->calorimeter_hits();

  _nb_calo_neighbor_side_hits_.clear();
  _nb_calo_neighbor_corner_hits_.clear();

  for (const datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> & cd_calo_hit_i : cd_calo_hits) {

    int nb_calo_neighbor_side_hits = 0;
    int nb_calo_neighbor_corner_hits = 0;

    const geomtools::geom_id & calo_geomid_i = cd_calo_hit_i->get_geom_id();

    int calo_type_i = -1;
    int calo_side_i = -1;
    int calo_wall_i = -1;
    int calo_column_i = -1;
    int calo_row_i = -1;

    const int calo_om_i = snemo::datamodel::om_num(calo_geomid_i);

    if (snemo::datamodel::is_main_wall_om(calo_geomid_i)) {
      calo_type_i = 0;
      calo_side_i = calo_geomid_i.get(1);
      calo_column_i = calo_geomid_i.get(2);
      calo_row_i = calo_geomid_i.get(3);

    } else if (snemo::datamodel::is_xwall_om(calo_geomid_i)) {
      calo_type_i = 1;
      calo_side_i = calo_geomid_i.get(1);
      calo_wall_i = calo_geomid_i.get(2);
      calo_column_i = calo_geomid_i.get(3);
      calo_row_i = calo_geomid_i.get(4);

    } else if (snemo::datamodel::is_gveto_om(calo_geomid_i)) {
      calo_type_i = 2;
      calo_side_i = calo_geomid_i.get(1);
      calo_wall_i = calo_geomid_i.get(2);
      calo_row_i = calo_geomid_i.get(3);

    } else {
      DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " unknown OM (this should not happen)");
      continue;
    }


    for (const datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> & cd_calo_hit_j : cd_calo_hits) {

      const geomtools::geom_id &calo_geomid_j = cd_calo_hit_j->get_geom_id();

      int calo_type_j = -1;
      int calo_side_j = -1;
      int calo_wall_j = -1;
      int calo_column_j = -1;
      int calo_row_j = -1;

      const int calo_om_j = snemo::datamodel::om_num(calo_geomid_j);

      if (calo_om_i == calo_om_j)
	continue;

      if (snemo::datamodel::is_main_wall_om(calo_geomid_j)) {
	calo_type_j = 0;
	calo_side_j = calo_geomid_j.get(1);
	calo_column_j = calo_geomid_j.get(2);
	calo_row_j = calo_geomid_j.get(3);

      } else if (snemo::datamodel::is_xwall_om(calo_geomid_j)) {
	calo_type_j = 1;
	calo_side_j = calo_geomid_j.get(1);
	calo_wall_j = calo_geomid_j.get(2);
	calo_column_j = calo_geomid_j.get(3);
	calo_row_j = calo_geomid_j.get(4);

      } else if (snemo::datamodel::is_gveto_om(calo_geomid_j)) {
	calo_type_j = 2;
	calo_side_j = calo_geomid_j.get(1);
	calo_wall_j = calo_geomid_j.get(2);
	calo_row_j = calo_geomid_j.get(3);

      } else {
	DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " unknown OM (this should not happen)");
	continue;
      }

      if (calo_type_i != calo_type_j) continue;
      if (calo_side_i != calo_side_j) continue;
      if (calo_wall_i != calo_wall_j) continue;

      const int calo_delta_column = std::abs(calo_column_j - calo_column_i);
      if (calo_delta_column > 1) continue;

      const int calo_delta_row = std::abs(calo_row_j - calo_row_i);
      if (calo_delta_row > 1) continue;

      if ((calo_delta_column == 0) || (calo_delta_row == 0))
	nb_calo_neighbor_side_hits++; else nb_calo_neighbor_corner_hits++;

    } // for (cd_calo_hit_j)

    _nb_calo_neighbor_side_hits_.push_back(nb_calo_neighbor_side_hits);
    _nb_calo_neighbor_corner_hits_.push_back(nb_calo_neighbor_corner_hits);

  } // for (cd_calo_hit_i)

}

int bi207_selection_module::find_closest_bi207_source(float vertex_y, float vertex_z)
{
  int closest_source_index = -1;

  float source_deltar2_min = std::numeric_limits<float>::max();

  for (int source_index=0; source_index<_nb_bi207_sources_; source_index++) {

    const float & source_y = _bi207_position_y_[source_index];
    const float & source_z = _bi207_position_z_[source_index];

    const float source_deltar2 = std::pow(vertex_y-source_y,2) + std::pow(vertex_z-source_z,2);

    if (source_deltar2 < source_deltar2_min) {
      source_deltar2_min = source_deltar2;
      closest_source_index = source_index;
    }

  }

  return closest_source_index;
}


bool bi207_selection_module::find_bi207_electron_with_tcd_id(int tcd_id, size_t & bi207_index, size_t & electron_index)
{
  const size_t nb_bi207 = _bi207_events_.size();

  for (bi207_index=0; bi207_index<nb_bi207; bi207_index++) {
    
      const bi207_event_data & bi207 = _bi207_events_[bi207_index];
      const size_t nb_electrons = bi207.electrons.size();

      for (electron_index=0; electron_index<nb_electrons; electron_index++) {

	const bi207_electron_data & electron = bi207.electrons[electron_index];

	if (electron.track.tcd_id == tcd_id)
	  return true;
      }

  }

  return false;
}


bool bi207_selection_module::find_bi207_event_with_source_id(int source_id, size_t & bi207_index)
{
  const size_t nb_bi207 = _bi207_events_.size();

  for (bi207_index=0; bi207_index<nb_bi207; bi207_index++) {
    
      const bi207_event_data & bi207 = _bi207_events_[bi207_index];

      if (bi207.source_id == source_id)
	return true;

  }

  return false;
}

void bi207_selection_module::fill_bi207_electron_data(bi207_electron_data & bi207_electron,
						      const snemo::datamodel::ParticleHdl & particle,
						      const int & source_id)
{
  const auto & cd_calo_hit = particle->get_associated_calorimeter_hits().front();

  const int pcd_calo_index = cd_calo_hit->get_auxiliaries().fetch_integer("pCD.parent");
  const auto & pcd_calo_hit = pCD->calorimeter_hits()[pcd_calo_index];

  const int bi207_electron_side = particle->get_trajectory().get_cluster().hits().front()->get_side();

  bi207_electron.om_num = snemo::datamodel::om_num(cd_calo_hit->get_geom_id());

  bi207_electron.amplitude = -pcd_calo_hit->get_amplitude()/(1E-3*CLHEP::volt);
  bi207_electron.charge = -pcd_calo_hit->get_charge()/(1E-9*CLHEP::volt*CLHEP::second);
  bi207_electron.energy = cd_calo_hit->get_energy()/CLHEP::MeV;
  bi207_electron.time = cd_calo_hit->get_time()/CLHEP::nanosecond;
  bi207_electron.raw_time = pcd_calo_hit->get_time()/CLHEP::second;

  bi207_electron.track.cd_id = cd_calo_hit->get_hit_id();
  bi207_electron.track.tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();
  bi207_electron.track.ttd_id = particle->get_trajectory().get_id();
  bi207_electron.track.ptd_id = particle->get_track_id();

  bi207_electron.track.flag = 0;

  // flag electron track side
  if (bi207_electron_side > 0)
    bi207_electron.track.flag |= (1 << 0);

  // flag electron track as delayed
  if (particle->get_trajectory().get_cluster().is_delayed())
    bi207_electron.track.flag |= (1 << 1);

  bi207_electron.track.nb_cells = particle->get_trajectory().get_cluster().hits().size();
  bi207_electron.track.nb_cells_withz = 0;

  for (const auto & tracker_hit : particle->get_trajectory().get_cluster().hits()) {
    if (datatools::is_valid(tracker_hit->get_z()))
      bi207_electron.track.nb_cells_withz++;
  }

  const snemo::datamodel::base_trajectory_pattern & trajectory_pattern = particle->get_trajectory().get_pattern();
  const geomtools::vector_3d & first_point = trajectory_pattern.get_first();
  const geomtools::vector_3d & last_point = trajectory_pattern.get_last();

  if (std::fabs(first_point[0]) < std::fabs(last_point[0])) {
    for (int xyz=0; xyz<3; xyz++) {
      bi207_electron.track.first_vtx[xyz] = first_point[xyz];
      bi207_electron.track.last_vtx[xyz] = last_point[xyz];
    }
  } else {
    for (int xyz=0; xyz<3; xyz++) {
      bi207_electron.track.first_vtx[xyz] = last_point[xyz];
      bi207_electron.track.last_vtx[xyz] = first_point[xyz];
    }
  }

  geomtools::vector_3d source_vertex;
  geomtools::vector_3d calo_vertex;

  for (const datatools::handle<snemo::datamodel::vertex> & vertex : particle->get_vertices()) {

    if (vertex->is_on_reference_source_plane())
      source_vertex = vertex->get_spot().get_position();

    else if (vertex->is_on_main_calorimeter()) {
      calo_vertex = vertex->get_spot().get_position();
      bi207_electron.track.flag |= (1 << 5); // MW flag
    }

    else if (vertex->is_on_x_calorimeter()) {
      calo_vertex = vertex->get_spot().get_position();
      if (calo_vertex[1] < 0)
	bi207_electron.track.flag |= (1 << 6); // XW0 flag
      else
	bi207_electron.track.flag |= (1 << 7); // XW1 flag
    }

  } // for (vertex)

  for (int xyz=0; xyz<3; xyz++) {
    bi207_electron.track.source_vtx[xyz] = source_vertex[xyz];
    bi207_electron.track.calo_vtx[xyz] = calo_vertex[xyz];
  }

  // compute source distance residual
  bi207_electron.track.source_vtx_dy = bi207_electron.track.source_vtx[1] - _bi207_position_y_[source_id];
  bi207_electron.track.source_vtx_dz = bi207_electron.track.source_vtx[2] - _bi207_position_z_[source_id];

  float source_vtx_dr2 = 0;
  source_vtx_dr2 += std::pow(bi207_electron.track.source_vtx_dy/_bi207_position_dy_, 2);
  source_vtx_dr2 += std::pow(bi207_electron.track.source_vtx_dz/_bi207_position_dz_, 2);

  // flag electron track from bi207 source
  if (source_vtx_dr2 < 1)
    bi207_electron.track.flag |= (1 << 4);

  const geomtools::vector_3d & track_vector = calo_vertex - source_vertex;

  const std::string & pattern_id = trajectory_pattern.get_pattern_id();

  if (pattern_id == snemo::datamodel::line_trajectory_pattern::pattern_id()) {

    bi207_electron.track.length = track_vector.mag();

  } else if (pattern_id == snemo::datamodel::polyline_trajectory_pattern::pattern_id()) {

    const snemo::datamodel::polyline_trajectory_pattern & polyline_pattern =
      dynamic_cast<const snemo::datamodel::polyline_trajectory_pattern &> (trajectory_pattern);

    const auto & track_path = polyline_pattern.get_path();
    bi207_electron.track.length += track_path.get_length();

    if (std::fabs(first_point[0]) < std::fabs(last_point[0])) {
      // order of points following source -> calorimeter
      bi207_electron.track.length += (first_point - source_vertex).mag();
      bi207_electron.track.length += (last_point - calo_vertex).mag();
    } else {
      // order of points following calorimeter -> source
      bi207_electron.track.length += (last_point - source_vertex).mag();
      bi207_electron.track.length += (first_point - calo_vertex).mag();
    }

    // flag electron track with kink(s)
    bi207_electron.track.flag |= (1 << 3);
  }

  bi207_electron.track.theta = 90 - track_vector.theta()/CLHEP::degree;
  bi207_electron.track.phi = track_vector.phi()/CLHEP::degree;

  if (bi207_electron.track.phi < 0)
    bi207_electron.track.phi += 180;

  if (bi207_electron.track.phi > 90)
    bi207_electron.track.phi = 180 - bi207_electron.track.phi;
  else
    bi207_electron.track.phi = -bi207_electron.track.phi;

  bi207_electron.track.chi2ndf = particle->get_trajectory().get_fit_infos().get_chi2();
  bi207_electron.track.chi2ndf /= particle->get_trajectory().get_fit_infos().get_ndof();

  bi207_electron.track.cluster_time = particle->get_trajectory().get_cluster().get_cluster_time();

  // flag electron track with neighbor calo hit (side)
  if (_nb_calo_neighbor_side_hits_[bi207_electron.track.cd_id])
    bi207_electron.track.flag |= (1 << 8);

  // flag electron track with neighbor calo hit (corner)
  if (_nb_calo_neighbor_corner_hits_[bi207_electron.track.cd_id])
    bi207_electron.track.flag |= (1 << 9);

}
