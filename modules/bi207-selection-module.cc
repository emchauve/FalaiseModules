#include "datamodels/bi207-data.cc"

#include <bayeux/dpp/chain_module.h>
#include <bayeux/datatools/service_manager.h>

// #include <bayeux/geomtools/geometry_service.h>
// #include <bayeux/geomtools/manager.h>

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
#include <falaise/snemo/services/geometry.h>
#include <falaise/snemo/services/service_handle.h>

#include <falaise/property_set.h>

#include <cstdio>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "TFile.h"
#include "TH1F.h"
#include "TH2F.h"
#include "TTree.h"
#include "TROOT.h"

////////////////////////////////////////////////////////////////

class bi207_selection_module : public dpp::chain_module
{
public:
  bi207_selection_module();
  ~bi207_selection_module();

  void initialize_source_position(std::string);
  void initialize_om_position();

  void initialize(const datatools::properties &,
		  datatools::service_manager &,
		  dpp::module_handle_dict_type &);
  
  dpp::chain_module::process_status process(datatools::things &);

  void finalize();

  void calorimeter_hits_association_flagging();
  void calorimeter_hits_neighbor_flagging();

  int  find_closest_bi207_source(float, float);
  bool find_bi207_electron_with_tcd_id(int, size_t & , size_t &);
  bool find_bi207_event_with_source_id(int, size_t &);
  void fill_bi207_electron_data(bi207_electron_data &, const snemo::datamodel::ParticleHdl &, const int &);

  bool find_bi207_electron_intime(const double , size_t &, size_t &);
  void fill_bi207_gamma_data(bi207_gamma_data &, const snemo::datamodel::CalorimeterHitHdl &, const int &);

  double distance_between_particles(const snemo::datamodel::ParticleHdl &, const snemo::datamodel::ParticleHdl &);

private:
  static const int _nb_bi207_sources_ = 42;
  geomtools::vector_3d _bi207_position_[_nb_bi207_sources_];
  geomtools::vector_3d _om_position_[712];

  snemo::service_handle<snemo::geometry_svc> _geo_manager_;

  // Module configuration
  std::string _ptd_label_;
  float _bi207_position_dy_;
  float _bi207_position_dz_;
  double _deltat_neighbor_calo_max_;
  double _deltat_electron_electron_max_;
  double _deltat_cluster_electron_min_;
  double _deltat_cluster_electron_max_;
  double _deltat_gamma_electron_max_;
  bool _keep_only_bi207_candidates_;
  std::string _output_filename_;

  // ROOT output
  TFile *_output_file_;
  TTree *_output_tree_;
  TH1F  *_deltat_neighbor_calo_;
  TH1F  *_deltat_electron_electron_;
  TH2F  *_deltart_particle_electron_;
  TH2F  *_deltart_cluster_electron_;
  TH1F  *_deltat_gamma_electron_;

  bi207_event_data _bi207_event_;
  std::vector<bi207_event_data> _bi207_events_;

  // Processing variables
  datatools::event_id _current_event_id_;
  std::vector<int> _nb_calo_neighbor_side_hits_;
  std::vector<int> _nb_calo_neighbor_corner_hits_;
  std::vector<int> _nb_tracks_associated_to_calo_cd_id_;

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

      double bi207_position_x, bi207_position_y, bi207_position_z;
      database_stream >> bi207_position_x;
      database_stream >> bi207_position_y;
      database_stream >> bi207_position_z;

      _bi207_position_[source_id].set(bi207_position_x, bi207_position_y, bi207_position_z);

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

      _bi207_position_[source_id].set(0, source_column_y[source_column], source_row_z[source_row]);
    }

  }

  for (int source_id=0; source_id<_nb_bi207_sources_; source_id++)
    _bi207_position_[source_id] *= CLHEP::mm;

}

void bi207_selection_module::initialize_om_position()
{
  const geomtools::mapping & mapping = _geo_manager_->get_mapping();

  for (int om=0; om<712; om++) {

    const geomtools::geom_id om_geom_id = snemo::datamodel::om_gid(om);
    const geomtools::geom_info & om_geom_info = mapping.get_geom_info(om_geom_id);

    const geomtools::placement & om_placement = om_geom_info.get_world_placement();
    _om_position_[om] = om_placement.get_translation();

    // shift the position by half scintillator height

    // MW vertex = 435 from SD and 434 from PTD ?? (XW is 2505.5 for both..)

    if (om < 260)
      _om_position_[om][0] = (-435.0 - 194.0/2) * CLHEP::mm; // MW IT

    else if (om < 520)
      _om_position_[om][0] = (+435.0 + 194.0/2) * CLHEP::mm; // MW FR

    else if (snemo::datamodel::is_xwall_om(om_geom_id)) {
      if (om_geom_id.get(2) == 0)
	_om_position_[om][1] = (-2505.5 - 150.0/2) * CLHEP::mm; // XW wall 0
      else
	_om_position_[om][1] = (+2505.5 + 150.0/2) * CLHEP::mm; // XW wall 1
    }

    else {
      if (om_geom_id.get(2) == 0)
	_om_position_[om][2] = (-1550.0 - 150.0/2) * CLHEP::mm;  // GV wall 0
      else
	_om_position_[om][2] = (+1550.0 + 150.0/2) * CLHEP::mm;  // GV wall 1
    }

  } // for (om)

}

void bi207_selection_module::initialize(const datatools::properties & config,
					datatools::service_manager & service,
					dpp::module_handle_dict_type & )
{
  this->base_module::_common_initialize(config);

  _geo_manager_ = snemo::service_handle<snemo::geometry_svc>{service};

  const falaise::property_set fps {config};

  _ptd_label_ = fps.get<std::string>("PTD_label", "PTD");

  std::string bi207_position_database = fps.get<std::string>("bi207_position_database", "");
  this->initialize_source_position(bi207_position_database);

  this->initialize_om_position();

  _bi207_position_dy_ = fps.get<falaise::length_t>("bi207_position_dy", {150.0, "mm"})();
  _bi207_position_dz_ = fps.get<falaise::length_t>("bi207_position_dz", {100.0, "mm"})();

  _deltat_neighbor_calo_max_     = fps.get<falaise::time_t>("deltat_neighbor_calo_max", {25.0, "ns"})();
  _deltat_electron_electron_max_ = fps.get<falaise::time_t>("deltat_electron_electron_max", {25.0, "ns"})();
  _deltat_cluster_electron_min_  = fps.get<falaise::time_t>("deltat_cluster_electron_min", {-0.1, "us"})();
  _deltat_cluster_electron_max_  = fps.get<falaise::time_t>("deltat_cluster_electron_max", {4.0, "us"})();
  _deltat_gamma_electron_max_    = fps.get<falaise::time_t>("deltat_gamma_electron_max", {25.0, "ns"})();

  _keep_only_bi207_candidates_ = fps.get<bool>("keep_only_bi207_candidates", false);

  _output_filename_ = fps.get<std::string>("output_filename", "bi207.root");
  datatools::fetch_path_with_env(_output_filename_);

  // prepare ROOT output file/tree
  _output_file_ = new TFile(_output_filename_.c_str(), "RECREATE");

  _output_tree_ = new TTree("bi207_tree", "");
  _output_tree_->Branch("bi207", &_bi207_event_);

  _deltat_neighbor_calo_       = new TH1F ("deltat_neighbor_calo", ";#DeltaT (ns);", 1000, 0, 100);
  _deltat_electron_electron_   = new TH1F ("deltat_electron_electron", ";#DeltaT (ns);", 1000, 0, 100);
  _deltart_particle_electron_  = new TH2F ("deltart_particle_electron", ";#DeltaT (ns);#DeltaR (mm)", 500, 0, 100, 500, -0, 5000);
  _deltart_cluster_electron_   = new TH2F ("deltart_cluster_electron", ";#DeltaT (us);#DeltaR (mm)", 600, -10, 20, 500, -0, 5000);
  _deltat_gamma_electron_      = new TH1F ("deltat_gamma_electron", ";#DeltaT (ns);", 1000, -100, 100);

  gROOT->cd();

  this->_set_initialized(true);
}

dpp::chain_module::process_status bi207_selection_module::process(datatools::things &event)
{
  if (!event.has("PTD")) {
    DT_LOG_ERROR(get_logging_priority(), _current_event_id_ << " has no PTD bank");
    return dpp::base_module::PROCESS_ERROR;
  }

  const snemo::datamodel::event_header & EH = event.get<snemo::datamodel::event_header>("EH");
  _current_event_id_ = EH.get_id(); DT_LOG_DEBUG(get_logging_priority(), _current_event_id_);

  pCD = &(event.get<snemo::datamodel::precalibrated_data>("pCD"));
  CD  = &(event.get<snemo::datamodel::calibrated_data>("CD"));
  PTD = &(event.get<snemo::datamodel::particle_track_data>("PTD"));

  // calorimeter hit flagging (track association and neighboring)
  this->calorimeter_hits_association_flagging();
  this->calorimeter_hits_neighbor_flagging();

  // generate cluster time (just in case)
  snemo::datamodel::particle_track_data PTD2 = event.grab<snemo::datamodel::particle_track_data>("PTD");
  for (datatools::handle<snemo::datamodel::particle_track> & particle : PTD2.particles())
    particle->get_trajectory().get_cluster().get_cluster_time();

  _bi207_events_.clear();

  ////////////////////////////////////////////////////////////
  // Iterate over PTD particle to search for bi207_electron //
  ////////////////////////////////////////////////////////////

  auto p_it = std::max_element(PTD->particles().begin(), PTD->particles().end(), [](const auto & p1, const auto & p2) {
    return (p1->get_trajectory().get_cluster().get_cluster_id() < p2->get_trajectory().get_cluster().get_cluster_id());});

  int max_tcd_id = 1;
  if (p_it != PTD->particles().end())
    max_tcd_id += (*p_it)->get_trajectory().get_cluster().get_cluster_id();

  std::vector<bool> cluster_is_bi207_electron;
  cluster_is_bi207_electron.assign(max_tcd_id, false);

  std::vector<bool> particle_is_bi207_electron;
  particle_is_bi207_electron.assign(PTD->particles().size(), false);

  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD->particles()) {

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
	has_source_vertex = true;
      }

      else if (vertex->is_on_main_calorimeter()) {
	has_calo_vertex = has_mw_calo_vertex = true;
      }

      else if (vertex->is_on_x_calorimeter()) {
	has_calo_vertex = has_xw_calo_vertex = true;
      }

    } // for (vertex)


    // skip track associated calo hit != 1
    if (particle->get_associated_calorimeter_hits().size() != 1)
      continue;


    // skip track without source vertex
    if (!has_source_vertex)
      continue;


    // skip track without calo vertex
    if (!has_calo_vertex)
      continue;


    // skip MW-XW track
    if (has_mw_calo_vertex && has_xw_calo_vertex)
      continue;


    // skip if other track(s) are associated to same calo hit
    const auto & cd_calo_hit = particle->get_associated_calorimeter_hits().front();
    if (_nb_tracks_associated_to_calo_cd_id_[cd_calo_hit->get_hit_id()] > 1)
      continue;


    // find the bi207 source closest to the source vertex
    const int source_id = bi207_selection_module::find_closest_bi207_source(source_vtx[1], source_vtx[2]);

    // skip track with vertex far away from the bi207 source
    const float source_vtx_dy = source_vtx[1] - _bi207_position_[source_id].y();
    const float source_vtx_dz = source_vtx[2] - _bi207_position_[source_id].z();
    float source_vtx_normalized_dr2 = 0;
    source_vtx_normalized_dr2 += std::pow(source_vtx_dy/_bi207_position_dy_, 2);
    source_vtx_normalized_dr2 += std::pow(source_vtx_dz/_bi207_position_dz_, 2);
    if (source_vtx_normalized_dr2 > 1)
      continue;

    // At this stage, the particle being iterated is a bi207_electron candidate among 3 cases :
    // - it has the same cluster ID as one bi207_electron already found => left/right ambiguity fit [CASE 1]
    // - it is the first bi207_electron coming from this source => new bi207_event [CASE 3]
    // - it is an extra bi207_electrom from a source with other(s) bi207_electron already found
    // For the last case, two scenario are possible :
    // - the particle is intime with other bi207_electron => new bi207_electron for this bi207_event [CASE 2]
    // - the particle is NOT intime with other bi207_electron => new bi207_event (from same source!) [CASE 3]

    const int tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();
    const int ptd_id = particle->get_track_id();
    cluster_is_bi207_electron[tcd_id] = true;
    particle_is_bi207_electron[ptd_id] = true;

    // look for existing bi207_electron with identical cluster id (tcd_id)
    size_t bi207_event_index = 0, bi207_electron_index = 0;

    if (this->find_bi207_electron_with_tcd_id(tcd_id, bi207_event_index, bi207_electron_index)) {

      // [CASE 1] bi207_electron was found with same tcd_id (left/right track ambiguity)

      // compare their vertex and keep the track with closest vertex to the bi207 source
      bi207_event_data & existing_event = _bi207_events_[bi207_event_index];
      bi207_electron_data & existing_electron = existing_event.electrons[bi207_electron_index];

      const double existing_electron_deltar_source = std::sqrt(std::pow(existing_electron.track.source_vtx_dy,2)
							       + std::pow(existing_electron.track.source_vtx_dz,2));

      const double deltar_source = std::sqrt(std::pow(source_vtx_dy,2) + std::pow(source_vtx_dz,2));

      if (deltar_source < existing_electron_deltar_source) {
	// override existing electron data
	this->fill_bi207_electron_data(existing_electron, particle, source_id);
      }

      // flag electron track as multiple ttd solution
      existing_electron.track.flag |= (1 << 2);

    } else { // no bi207_electron found with same cluster id

      // look for possible bi207_event with vertex from same bi207 source
      bool bi207_event_found = this->find_bi207_event_with_source_id(source_id, bi207_event_index);

      if (bi207_event_found) {

	// check if the particle is intime with the bi207_event
	bi207_event_data & existing_event = _bi207_events_[bi207_event_index];
	bi207_electron_data & existing_electron = existing_event.electrons[0]; // we use the first bi207_electron

	const double deltat_electron_electron = std::fabs(cd_calo_hit->get_time() - existing_electron.time);
	_deltat_electron_electron_->Fill(deltat_electron_electron/CLHEP::ns);

	if (deltat_electron_electron > _deltat_electron_electron_max_) {
	  // DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " random electrons from same source !");
	  bi207_event_found = false;
	}

      }

      if (bi207_event_found) {

	// [CASE 2] intime bi207_electron was found (typical candidate of 2 EC decay)

	// append and fill a new bi207_electron instance
	bi207_event_data & existing_event = _bi207_events_[bi207_event_index];
	existing_event.electrons.push_back(bi207_electron_data());
	bi207_electron_data & new_bi207_electron = existing_event.electrons.back();
	this->fill_bi207_electron_data(new_bi207_electron, particle, source_id);

      } else {

	// [CASE 3] first electron from this source and for this time

	// create a new bi207_event instance
	_bi207_events_.push_back(bi207_event_data());
	bi207_event_data & new_bi207_event = _bi207_events_.back();
	new_bi207_event.run = EH.get_id().get_run_number();
	new_bi207_event.event = EH.get_id().get_event_number();
	new_bi207_event.source_id = source_id;
	new_bi207_event.source_column = source_id / 7;
	new_bi207_event.source_row = source_id % 7;

	// append and fill a new bi207_electron instance
	new_bi207_event.electrons.push_back(bi207_electron_data());
	bi207_electron_data & new_bi207_electron = new_bi207_event.electrons.back();
	this->fill_bi207_electron_data(new_bi207_electron, particle, source_id);

      }

    }

  } // for (particle)

  ///////////////////////////////////////////////////////////////////////
  // Iterate over bi207_electron and look for possible extra particles //
  ///////////////////////////////////////////////////////////////////////

  for (bi207_event_data & bi207_event : _bi207_events_) {

    for (const bi207_electron_data & bi207_electron : bi207_event.electrons) {

      if (bi207_event.source_id == 0xFF) {
	// DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " bi207_event was already rejected => stop iterating");
	continue; // switch to next bi207_event
      }

      // first PTD iteration on particle with associated calorimeter hit(s)
      for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD->particles()) {

	if (!particle->has_associated_calorimeter_hits())
	  continue;

	// const int ptd_id = particle->get_track_id();
	// if (particle_is_bi207_electron[ptd_id])
	//   continue;

	const int tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();
	if (cluster_is_bi207_electron[tcd_id])
	  continue;

	double deltat_particle_electron_min = std::numeric_limits<double>::max();

	for (const auto & calo_hit : particle->get_associated_calorimeter_hits()) {

	  const double deltat_particle_electron = calo_hit->get_time() - bi207_electron.time;

	  const auto & bi207_particle = PTD->particles()[bi207_electron.track.ptd_id];
	  const double deltar_particle_electron = this->distance_between_particles(bi207_particle, particle);
	  _deltart_particle_electron_->Fill(deltat_particle_electron/CLHEP::nanosecond, deltar_particle_electron/CLHEP::mm);

	  if (deltat_particle_electron < deltat_particle_electron_min)
	    deltat_particle_electron_min = deltat_particle_electron;

	} // for (calo_hit)

	if (std::fabs(deltat_particle_electron_min) < _deltat_electron_electron_max_) {
	  // const int bi207_electron_ptd_id = bi207_electron.track.ptd_id;
	  // DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " bi207_electron from PTD #" << bi207_electron_ptd_id
	  // 		 << " rejected by PTD #" << ptd_id << " (with associated calo hit)");
	  bi207_event.source_id = 0xFF; // invalidate the bi207_event
	  break; // stop iterating over PTD particles
	}

      } // for (particle)


      if (bi207_event.source_id == 0xFF)
	continue; // switch to next bi207_event


      // second PTD iteration on particle without associated calorimeter hit(s)
      for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD->particles()) {

	if (particle->has_associated_calorimeter_hits())
	  continue;

	const int ptd_id = particle->get_track_id();
	if (particle_is_bi207_electron[ptd_id])
	  continue;

	const int tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();
	if (cluster_is_bi207_electron[tcd_id])
	  continue;

	const double cluster_time = particle->get_trajectory().get_cluster().get_cluster_time();
	const double deltat_cluster_electron = cluster_time - bi207_electron.time;

	const auto & bi207_particle = PTD->particles()[bi207_electron.track.ptd_id];
	const double deltar_cluster_electron = this->distance_between_particles(bi207_particle, particle);

	_deltart_cluster_electron_->Fill(deltat_cluster_electron/CLHEP::microsecond, deltar_cluster_electron/CLHEP::mm);

	// DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " PTD #" << ptd_id << " with"
	// 	       << " deltaT = " << deltat_cluster_electron/CLHEP::microsecond << " us"
	// 	       << " deltaR = " << deltar_cluster_electron/CLHEP::m << " m");

	if ((deltat_cluster_electron > _deltat_cluster_electron_min_) &&
	    (deltat_cluster_electron < _deltat_cluster_electron_max_)) {

	  // const int bi207_electron_ptd_id = bi207_electron.track.ptd_id;
	  // DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " bi207_electron from PTD #" << bi207_electron_ptd_id
	  // 		 << " rejected by PTD #" << ptd_id << " (without associated calo hit)");

	  bi207_event.source_id = 0xFF; // invalidate the bi207_event
	  break;
	}

      } // for (particle)

    } // for (bi207_electron)
  } // for (bi207_event)

  /////////////////////////////////////////////////////////
  // Iterate over PTD particle to search for bi207_gamma //
  /////////////////////////////////////////////////////////

  if (_bi207_events_.size() > 0) {

    for (const datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> & calo_hit : PTD->isolatedCalorimeters()) {

      const double calo_hit_time = calo_hit->get_time();

      // look for existing bi207_electron intime with this calo hit
      size_t bi207_event_index = 0, bi207_electron_index = 0;
      bool bi207_electron_found = this->find_bi207_electron_intime(calo_hit_time, bi207_event_index, bi207_electron_index);

      if (!bi207_electron_found)
	continue;

      bi207_event_data & bi207_event = _bi207_events_[bi207_event_index];

      // append and fill a new bi207_gamma instance
      bi207_event.gammas.push_back(bi207_gamma_data());
      bi207_gamma_data & new_bi207_gamma = bi207_event.gammas.back();
      this->fill_bi207_gamma_data(new_bi207_gamma, calo_hit, bi207_event.source_id);

    }

  }

  // fill output tree
  for (auto bi207_event_it = _bi207_events_.begin(); bi207_event_it != _bi207_events_.end();) {

    // erase invalidated bi207_event
    if ((*bi207_event_it).source_id == 0xFF) {
      _bi207_events_.erase(bi207_event_it);
      continue;
    }

    // fill tree
    _bi207_event_ = (*bi207_event_it);
    _output_tree_->Fill();

    // increment iterator
    bi207_event_it++;
  }


  if (_keep_only_bi207_candidates_ && (_bi207_events_.size() == 0))
    return dpp::base_module::PROCESS_STOP;

  return dpp::base_module::PROCESS_SUCCESS;
}

////////////////////////////////////////////////////////////////

void bi207_selection_module::finalize()
{
  _output_file_->cd();

  _output_tree_->Write("", TObject::kOverwrite);

  _deltat_neighbor_calo_->Write("", TObject::kOverwrite);
  _deltat_electron_electron_->Write("", TObject::kOverwrite);
  _deltart_particle_electron_->Write("", TObject::kOverwrite);
  _deltart_cluster_electron_->Write("", TObject::kOverwrite);
  _deltat_gamma_electron_->Write("", TObject::kOverwrite);

  _output_file_->Close();

  this->_set_initialized(false);
}

void bi207_selection_module::calorimeter_hits_association_flagging()
{
  // adjust vector size and set association counter to 0
  const size_t nb_calo_hits = CD->calorimeter_hits().size();
  _nb_tracks_associated_to_calo_cd_id_.assign(nb_calo_hits, 0);

  // look for the cluster ID max in PTD bank
  size_t tcd_id_max = 0;
  for (const auto & particle : PTD->particles()) {
    const size_t tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();
    if (tcd_id > tcd_id_max) tcd_id_max = tcd_id;
  }

  // temporay storage of tcd-cd id association
  const size_t nb_tcd = 1+tcd_id_max;
  std::vector<bool> tmp_tcd_vector (nb_tcd, false);
  std::vector<std::vector<bool>> calo_tcd_association (nb_calo_hits, tmp_tcd_vector);

  for (const auto & particle : PTD->particles()) {

    const size_t tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();

    for (const auto & calo_hit : particle->get_associated_calorimeter_hits()) {

      const int calo_hit_id = calo_hit->get_hit_id();

      // number of track associated to this calo must be done in this way
      // to avoid multiple counting for track having left/right ambiguity
      if (calo_tcd_association[calo_hit_id][tcd_id] == false) {
	calo_tcd_association[calo_hit_id][tcd_id] = true;
	_nb_tracks_associated_to_calo_cd_id_[calo_hit_id]++;
      }

    }
  }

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

      // column neighboring
      const int calo_delta_column = std::abs(calo_column_j - calo_column_i);
      if (calo_delta_column > 1) continue;

      // row neighboring
      const int calo_delta_row = std::abs(calo_row_j - calo_row_i);
      if (calo_delta_row > 1) continue;

      // time neighboring
      const double deltat_neighbor_calo = std::fabs(cd_calo_hit_j->get_time() - cd_calo_hit_i->get_time());
      _deltat_neighbor_calo_->Fill(deltat_neighbor_calo/CLHEP::ns);
      if (deltat_neighbor_calo > _deltat_neighbor_calo_max_)
	continue;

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

    const float & source_y = _bi207_position_[source_index].y();
    const float & source_z = _bi207_position_[source_index].z();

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
  bi207_electron.raw_time = pcd_calo_hit->get_time()/CLHEP::nanosecond;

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

  bi207_electron.track.row_min = std::numeric_limits<uint8_t>::max();
  bi207_electron.track.row_max = std::numeric_limits<uint8_t>::min();
  bi207_electron.track.layer_min = std::numeric_limits<uint8_t>::max();
  bi207_electron.track.layer_max = std::numeric_limits<uint8_t>::min();
  bi207_electron.track.z_min = std::numeric_limits<float>::max();
  bi207_electron.track.z_max = std::numeric_limits<float>::lowest();

  for (const auto & tracker_hit : particle->get_trajectory().get_cluster().hits()) {

    if (tracker_hit->get_geom_id().get(3) < bi207_electron.track.row_min)
      bi207_electron.track.row_min = tracker_hit->get_geom_id().get(3);

    if (tracker_hit->get_geom_id().get(3) > bi207_electron.track.row_max)
      bi207_electron.track.row_max = tracker_hit->get_geom_id().get(3);

    if (tracker_hit->get_geom_id().get(2) < bi207_electron.track.layer_min)
      bi207_electron.track.layer_min = tracker_hit->get_geom_id().get(2);

    if (tracker_hit->get_geom_id().get(2) > bi207_electron.track.layer_max)
      bi207_electron.track.layer_max = tracker_hit->get_geom_id().get(2);

    const double & tracker_hit_z = tracker_hit->get_z();

    if (datatools::is_valid(tracker_hit_z)) {

      if (tracker_hit_z < bi207_electron.track.z_min)
	bi207_electron.track.z_min = tracker_hit_z;

      if (tracker_hit_z > bi207_electron.track.z_max)
	bi207_electron.track.z_max = tracker_hit_z;

      bi207_electron.track.nb_cells_withz++;
    }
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
  bi207_electron.track.source_vtx_dy = bi207_electron.track.source_vtx[1] - _bi207_position_[source_id].y();
  bi207_electron.track.source_vtx_dz = bi207_electron.track.source_vtx[2] - _bi207_position_[source_id].z();

  // float source_vtx_dr2 = 0;
  // source_vtx_dr2 += std::pow(bi207_electron.track.source_vtx_dy/_bi207_position_dy_, 2);
  // source_vtx_dr2 += std::pow(bi207_electron.track.source_vtx_dz/_bi207_position_dz_, 2);

  // // flag electron track from bi207 source
  // if (source_vtx_dr2 < 1)
  //   bi207_electron.track.flag |= (1 << 4);

  const geomtools::vector_3d & track_vector = calo_vertex - source_vertex;

  const std::string & pattern_id = trajectory_pattern.get_pattern_id();

  if (pattern_id == snemo::datamodel::line_trajectory_pattern::pattern_id()) {

    bi207_electron.track.length = track_vector.mag() / CLHEP::mm;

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

    bi207_electron.track.length /= CLHEP::mm;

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

bool bi207_selection_module::find_bi207_electron_intime(double gamma_time, size_t & best_bi207_index, size_t & best_electron_index)
{
  double deltat_gamma_electron_min = std::numeric_limits<double>::max();

  int nb_intime_matching = 0;

  const size_t nb_bi207 = _bi207_events_.size();

  for (size_t bi207_index=0; bi207_index<nb_bi207; bi207_index++) {

    const bi207_event_data & bi207_event = _bi207_events_[bi207_index];
    const size_t nb_electrons = bi207_event.electrons.size();

    bool intime_event_matching = false;

    for (size_t electron_index=0; electron_index<nb_electrons; electron_index++) {

      const double deltat_gamma_electron = bi207_event.electrons[electron_index].time - gamma_time;
      _deltat_gamma_electron_->Fill(deltat_gamma_electron/CLHEP::ns);

      if (std::fabs(deltat_gamma_electron) < _deltat_gamma_electron_max_)
	intime_event_matching = true;

      if (std::fabs(deltat_gamma_electron) < deltat_gamma_electron_min) {
	deltat_gamma_electron_min = std::fabs(deltat_gamma_electron);
	best_electron_index = electron_index;
	best_bi207_index = bi207_index;
      }

    } // for (electron_index)

    if (intime_event_matching)
      nb_intime_matching++;
  }

  // if (nb_intime_matching > 1) {
  //   DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " nb_intime_matching = " << nb_intime_matching);
  // }

  // DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " deltat_gamma_electron = " << deltat_gamma_electron_min/CLHEP::ns);

  return (nb_intime_matching > 0);
}

void bi207_selection_module::fill_bi207_gamma_data(bi207_gamma_data & bi207_gamma,
						   const snemo::datamodel::CalorimeterHitHdl & cd_calo_hit,
						   const int & source_id)
{
  const int pcd_calo_index = cd_calo_hit->get_auxiliaries().fetch_integer("pCD.parent");
  const auto & pcd_calo_hit = pCD->calorimeter_hits()[pcd_calo_index];

  bi207_gamma.om_num = snemo::datamodel::om_num(cd_calo_hit->get_geom_id());

  bi207_gamma.amplitude = -pcd_calo_hit->get_amplitude()/(1E-3*CLHEP::volt);
  bi207_gamma.charge = -pcd_calo_hit->get_charge()/(1E-9*CLHEP::volt*CLHEP::second);
  bi207_gamma.energy = cd_calo_hit->get_energy()/CLHEP::MeV;
  bi207_gamma.time = cd_calo_hit->get_time()/CLHEP::nanosecond;
  bi207_gamma.raw_time = pcd_calo_hit->get_time()/CLHEP::nanosecond;

  const geomtools::vector_3d track_vector = _om_position_[bi207_gamma.om_num] - _bi207_position_[source_id];
  bi207_gamma.track.length = track_vector.mag()/CLHEP::mm;

  bi207_gamma.track.theta = 90 - track_vector.theta()/CLHEP::degree;
  bi207_gamma.track.phi = track_vector.phi()/CLHEP::degree;

  if (bi207_gamma.track.phi < 0)
    bi207_gamma.track.phi += 180;

  if (bi207_gamma.track.phi > 90)
    bi207_gamma.track.phi = 180 - bi207_gamma.track.phi;
  else
    bi207_gamma.track.phi = -bi207_gamma.track.phi;
}

double bi207_selection_module::distance_between_particles(const snemo::datamodel::ParticleHdl & particle1,
							  const snemo::datamodel::ParticleHdl & particle2)
{
  double distance_min = std::numeric_limits<double>::max();

  const snemo::datamodel::base_trajectory_pattern & trajectory1 = particle1->get_trajectory().get_pattern();
  const std::array<geomtools::vector_3d,2> points1 = {trajectory1.get_first(), trajectory1.get_last()};

  const snemo::datamodel::base_trajectory_pattern & trajectory2 = particle2->get_trajectory().get_pattern();
  const std::array<geomtools::vector_3d,2> points2 = {trajectory2.get_first(), trajectory2.get_last()};

  for (const auto & point1 : points1) {
    for (const auto & point2 : points2) {
      const double distance = (point2-point1).mag();
      if (distance < distance_min)
	distance_min = distance;
    }
  }

  return distance_min;
}
