#include "datamodels/bi207-data.cc"

#include <bayeux/dpp/chain_module.h>
#include <bayeux/datatools/service_manager.h>

#include <falaise/snemo/datamodels/event_header.h>
#include <falaise/snemo/datamodels/geomid_utils.h>
#include <falaise/snemo/datamodels/calibrated_calorimeter_hit.h>
#include <falaise/snemo/datamodels/geomid_utils.h>
#include <falaise/snemo/datamodels/line_trajectory_pattern.h>
#include <falaise/snemo/datamodels/particle_track_data.h>
#include <falaise/snemo/datamodels/particle_track.h>
#include <falaise/snemo/datamodels/precalibrated_calorimeter_hit.h>
#include <falaise/snemo/datamodels/precalibrated_data.h>
#include <falaise/snemo/datamodels/tracker_cluster.h>
#include <falaise/snemo/datamodels/tracker_trajectory.h>
#include <falaise/snemo/datamodels/tracker_trajectory.h>
#include <falaise/snemo/datamodels/vertex_utils.h>

#include <falaise/property_set.h>

#include <cstdio>
#include <cmath>
#include <fstream>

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

  int  find_closest_bi207_source(float, float);
  bool find_bi207_electron_with_tcd_id(int, size_t & , size_t &);
  bool find_bi207_event_with_source_id(int, size_t &);

  void fill_bi207_electron_data(bi207_electron_data &, const snemo::datamodel::ParticleHdl &);

private:
  static const int _nb_bi207_sources_ = 42;
  float _bi207_source_position_y_[_nb_bi207_sources_];
  float _bi207_source_position_z_[_nb_bi207_sources_];

  // Module configuration
  std::string _ptd_label_;
  std::string _output_filename_;

  // ROOT output
  TFile *_output_file_;
  TTree *_output_tree_;
  bi207_data _bi207_data_;

  // Processing variables
  datatools::event_id _current_event_id_;
  const snemo::datamodel::precalibrated_data *pCD;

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

      database_stream >> _bi207_source_position_y_[source_id];
      database_stream >> _bi207_source_position_z_[source_id];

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

      _bi207_source_position_y_[source_id] = source_column_y[source_column];
      _bi207_source_position_z_[source_id] = source_row_z[source_row];
    }

  }

  for (int source_id=0; source_id<_nb_bi207_sources_; source_id++) {
    _bi207_source_position_y_[source_id] *= CLHEP::mm;
    _bi207_source_position_z_[source_id] *= CLHEP::mm;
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

  _output_filename_ = fps.get<std::string>("output_filename", "bi207.root");
  datatools::fetch_path_with_env(_output_filename_);

  // prepare ROOT output file/tree
  _output_file_ = new TFile(_output_filename_.c_str(), "RECREATE");
  _output_tree_ = new TTree("bi207_tree", "");
  _output_tree_->Branch("bi207", &_bi207_data_);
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

  _bi207_data_.run = EH.get_id().get_run_number();
  _bi207_data_.event = EH.get_id().get_event_number();
  _bi207_data_.bi207.clear();

  // prepare 
  // std::vector<>;
  // cluster_id, bi207_electron

  pCD = &(event.get<snemo::datamodel::precalibrated_data>("pCD"));

  // iterate over PTD bank

  const snemo::datamodel::particle_track_data & PTD = event.get<snemo::datamodel::particle_track_data>("PTD");

  for (const datatools::handle<snemo::datamodel::particle_track> & particle : PTD.particles()) {

    // keep only line pattern trajectory
    const snemo::datamodel::tracker_trajectory & particle_trajectory = particle->get_trajectory();
    if (particle_trajectory.get_pattern().get_pattern_id() != snemo::datamodel::line_trajectory_pattern::pattern_id())
      continue;

    // search/retrieve source + calorimeter vertex
    bool has_source_vertex = false;
    bool has_calo_vertex = false;
    bool has_mw_calo_vertex = false;
    bool has_xw_calo_vertex = false;

    float source_vtx[3];
    // float mw_calo_vtx[3];
    // float xw_calo_vtx[3];

    datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> mw_calo_hit;
    datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> xw_calo_hit;

    // search for source vertex
    for (const datatools::handle<snemo::datamodel::vertex> & vertex : particle->get_vertices()) {

      if (vertex->is_on_reference_source_plane()) {
	const geomtools::vector_3d & vertex_position = vertex->get_spot().get_position();
	for (int xyz=0; xyz<3; xyz++)
	  source_vtx[xyz] = vertex_position[xyz];
	if (has_source_vertex) std::cout << _current_event_id_ << " multiple vertex on source ?!?" << std::endl;
	has_source_vertex = true;
      }

      else if (vertex->is_on_main_calorimeter()) {
	// const geomtools::vector_3d & vertex_position = vertex->get_spot().get_position();
	// for (int xyz=0; xyz<3; xyz++)
	//   mw_calo_vtx[xyz] = vertex_position[xyz] / CLHEP::m;
	if (has_mw_calo_vertex) std::cout << _current_event_id_ << " multiple vertex on MW ?!?" << std::endl;
	has_calo_vertex = has_mw_calo_vertex = true;
      }

      else if (vertex->is_on_x_calorimeter()) {
	// const geomtools::vector_3d & vertex_position = vertex->get_spot().get_position();
	// for (int xyz=0; xyz<3; xyz++)
	//   xw_calo_vtx[xyz] = vertex_position[xyz] / CLHEP::m;
	if (has_xw_calo_vertex) std::cout << _current_event_id_ << " multiple vertex on XW ?!?" << std::endl;
	has_calo_vertex = has_xw_calo_vertex = true;
      }

    } // for (vertex)

    // // search for associated calorimeter vertex
    // for (const snemo::datamodel::calo_vertex_association_type & calo_vertex_association : particle->get_calo_vertex_associations()) {

    //   const datatools::handle<snemo::datamodel::vertex> vertex = calo_vertex_association.vertex;
    //   // const geomtools::vector_3d & vertex_position = vertex->get_spot().get_position();

    //   if (vertex->is_on_main_calorimeter()) {
    // 	// for (int xyz=0; xyz<3; xyz++)
    // 	//   mw_calo_vtx[xyz] = vertex_position[xyz] / CLHEP::m;
    // 	if (has_mw_calo_vertex) std::cout << _current_event_id_ << " multiple vertex on MW ?!?" << std::endl;
    // 	has_calo_vertex = has_mw_calo_vertex = true;
    // 	calo_hit = mw_calo_hit = calo_vertex_association.hit;
    //   }

    //   if (vertex->is_on_x_calorimeter()) {
    // 	// for (int xyz=0; xyz<3; xyz++)
    // 	//   xw_calo_vtx[xyz] = vertex_position[xyz] / CLHEP::m;
    // 	if (has_xw_calo_vertex) std::cout << _current_event_id_ << " multiple vertex on XW ?!?" << std::endl;
    // 	has_calo_vertex = has_xw_calo_vertex = true;
    // 	calo_hit = xw_calo_hit = calo_vertex_association.hit;
    //   }

    // } // for (calo_vertex_association)

    // skip track without calo vertex
    if (!has_calo_vertex)
      continue;

    // skip track without associated calo hit
    if (particle->get_associated_calorimeter_hits().size() == 0)
      continue;

    // 
    if (particle->get_associated_calorimeter_hits().size() > 1) {
      continue;
      // // skip MW-XW tracks
      // if (has_mw_calo_vertex && has_xw_calo_vertex) {
      // 	std::cout << _current_event_id_ << " MW-XW track" << std::endl;
      // 	continue;
      // } else {
      // 	std::cout << _current_event_id_ << " track with multiple associated calo hit" << std::endl;
      // 	continue;
      // }
    }

    // skip track without source vertex
    if (!has_source_vertex)
      continue;

    // flag source vertex


    // datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> calo_hit;
    const auto & calo_hit = particle->get_associated_calorimeter_hits().front();

    const int ptd_id = particle->get_hit_id();
    const int tcd_id = particle->get_trajectory().get_cluster().get_cluster_id();
    const int cd_id = calo_hit->get_hit_id();
    // const int pcd_id = calo_hit->get_hit_id();

    DT_LOG_DEBUG(get_logging_priority(), _current_event_id_ << " particle #" << ptd_id << " cluster #" << tcd_id << " calo #" << cd_id);

    // look for existing bi207_electron with identical cluster id
    size_t bi207_event_index = 0, bi207_electron_index = 0;
    bool bi207_electron_found = this->find_bi207_electron_with_tcd_id(tcd_id, bi207_event_index, bi207_electron_index);

    if (bi207_electron_found) {

      // if another electron was found with same cluster id: compare their vertex
      // from source foil and keep the one with the closest vertex to a bi207 source

      bi207_event_data & existing_event = _bi207_data_.bi207[bi207_event_index];
      bi207_electron_data & existing_electron = existing_event.electrons[bi207_electron_index];

      const int source_id = bi207_selection_module::find_closest_bi207_source(source_vtx[1], source_vtx[2]);

      if (source_id != existing_event.source_id) {
	DT_LOG_ERROR(get_logging_priority(), _current_event_id_
		     << "source_id != existing_event.source_id (this should not happend)")
      }

      const double deltar_source = std::sqrt(std::pow(source_vtx[0]-_bi207_source_position_y_[source_id],2)
					     + std::pow(source_vtx[0]-_bi207_source_position_y_[source_id],2));

      const double bi207_electron_deltar_source = std::sqrt(std::pow(existing_electron.track.delta_src_vtx[0],2)
							    + std::pow(existing_electron.track.delta_src_vtx[1],2));

      if (deltar_source < bi207_electron_deltar_source) {

	std::cout << _current_event_id_ << " better vertex" << std::endl;
	// std::cout << _current_event_id_ << " particle #" << ptd_id << " cluster #" << tcd_id << " calo #" << ptd_id << std::endl;

	// override existing electron data
	this->fill_bi207_electron_data(existing_electron, particle);

      } else {

	std::cout << _current_event_id_ << " not better vertex" << std::endl;

      }

    } else {

      // look for existing bi207_electron with similar source vertex (same bi207 source)

      const int source_id = bi207_selection_module::find_closest_bi207_source(source_vtx[1], source_vtx[2]);
      bi207_electron_found = this->find_bi207_event_with_source_id(source_id, bi207_event_index);

      if (bi207_electron_found) {

	bi207_event_data & existing_event = _bi207_data_.bi207[bi207_event_index];

	// create a new bi207_electron instance
	existing_event.electrons.push_back(bi207_electron_data());
	this->fill_bi207_electron_data(existing_event.electrons.back(), particle);

      } else {

	// std::cout << _current_event_id_ << " particle #" << ptd_id << " cluster #" << tcd_id << " calo #" << ptd_id << " => NEW ELECTRON FROM NEW SOURCE" << std::endl;

	// create a new bi207_event instance
	_bi207_data_.bi207.push_back(bi207_event_data());
	bi207_event_data & new_bi207_event = _bi207_data_.bi207.back();

	new_bi207_event.source_id = source_id;
	new_bi207_event.source_column = source_id / 7;
	new_bi207_event.source_row = source_id % 7;
	// new_bi207_event.flag = 0;

	// create a new bi207_electron instance
	new_bi207_event.electrons.push_back(bi207_electron_data());
	this->fill_bi207_electron_data(new_bi207_event.electrons.back(), particle);

      }

    }

  } // for (particle)


  // DT_LOG_NOTICE(get_logging_priority(), _current_event_id_ << " with " << _bi207_data_.bi207.size() << " bi207 decay(s)");

  // if (_bi207_data_.bi207.size() > 1)
  //   DT_LOG_WARNING(get_logging_priority(), _current_event_id_ << " with " << _bi207_data_.bi207.size() << " bi207 decay(s)");

  // fill output tree
  _output_tree_->Fill();

  return dpp::base_module::PROCESS_SUCCESS;
}

void bi207_selection_module::finalize()
{
  _output_file_->cd();
  _output_tree_->Write("", TObject::kOverwrite);
  _output_file_->Close();

  this->_set_initialized(false);
}


int bi207_selection_module::find_closest_bi207_source(float vertex_y, float vertex_z)
{
  int closest_source_index = -1;

  float source_deltar2_min = std::numeric_limits<float>::max();

  for (int source_index=0; source_index<_nb_bi207_sources_; source_index++) {

    const float & source_y = _bi207_source_position_y_[source_index];
    const float & source_z = _bi207_source_position_z_[source_index];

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
  const size_t nb_bi207 = _bi207_data_.bi207.size();

  for (bi207_index=0; bi207_index<nb_bi207; bi207_index++) {
    
      const bi207_event_data & bi207 = _bi207_data_.bi207[bi207_index];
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
  const size_t nb_bi207 = _bi207_data_.bi207.size();

  for (bi207_index=0; bi207_index<nb_bi207; bi207_index++) {
    
      const bi207_event_data & bi207 = _bi207_data_.bi207[bi207_index];

      if (bi207.source_id == source_id)
	return true;

  }

  return false;
}

void bi207_selection_module::fill_bi207_electron_data(bi207_electron_data & bi207_electron, const snemo::datamodel::ParticleHdl & particle)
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

  bi207_electron.track.flag = bi207_electron_side;

  if (particle->get_trajectory().get_cluster().is_delayed())
    bi207_electron.track.flag |= (1 << 1);

  bi207_electron.track.nb_cells = particle->get_trajectory().get_cluster().hits().size();
  bi207_electron.track.nb_cells_withz = 0;

  for (const auto & tracker_hit : particle->get_trajectory().get_cluster().hits()) {
    if (datatools::is_valid(tracker_hit->get_z()))
      bi207_electron.track.nb_cells_withz++;
  }

  geomtools::vector_3d source_vertex;
  geomtools::vector_3d calo_vertex;

  for (const datatools::handle<snemo::datamodel::vertex> & vertex : particle->get_vertices()) {

    if (vertex->is_on_reference_source_plane()) {
      source_vertex = vertex->get_spot().get_position();
      bi207_electron.track.src_vtx[0] = source_vertex[1];
      bi207_electron.track.src_vtx[1] = source_vertex[2];

    } else if (vertex->is_on_main_calorimeter()) {
      calo_vertex = vertex->get_spot().get_position();
      bi207_electron.track.calo_vtx[0] = calo_vertex[1];
      bi207_electron.track.calo_vtx[1] = calo_vertex[2];

    } else if (vertex->is_on_x_calorimeter()) {
      calo_vertex = vertex->get_spot().get_position();
      bi207_electron.track.calo_vtx[0] = calo_vertex[0];
      bi207_electron.track.calo_vtx[1] = calo_vertex[2];
    }

  } // for (vertex)


  const geomtools::vector_3d & track_vector = calo_vertex - source_vertex;
  bi207_electron.track.length = track_vector.mag();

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
}
