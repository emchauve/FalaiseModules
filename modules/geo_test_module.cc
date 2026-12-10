#include <datatools/service_manager.h>
#include <datatools/utils.h>

#include <geomtools/geometry_service.h>
#include <geomtools/manager.h>

#include <falaise/snemo/datamodels/calibrated_calorimeter_hit.h>
#include <falaise/snemo/datamodels/calibrated_data.h>
#include <falaise/snemo/services/geometry.h>
#include <falaise/snemo/services/service_handle.h>

#include <dpp/base_module.h>

class geo_test : public dpp::base_module
{
public:

  void reset() {};

  virtual void initialize(const datatools::properties& ps, datatools::service_manager& /*unused*/,
			  dpp::module_handle_dict_type& /*unused*/);

  dpp::base_module::process_status process(datatools::things&);

  
private:
  snemo::service_handle<snemo::geometry_svc> geoManager{};  //!< The geometry manager
  DPP_MODULE_REGISTRATION_INTERFACE(geo_test)
  
};


// Registration instantiation macro :
DPP_MODULE_REGISTRATION_IMPLEMENT(geo_test, "geo_test");

void geo_test::initialize(const datatools::properties& ps,
			  datatools::service_manager& sm,
			  dpp::module_handle_dict_type& /*unused*/) {

  this->base_module::_common_initialize(ps);

  geoManager = snemo::service_handle<snemo::geometry_svc>{sm};

  this->base_module::_set_initialized(true);

  return;
}


dpp::base_module::process_status geo_test::process(datatools::things& event)
{
  const snemo::datamodel::calibrated_data & CD = event.get<snemo::datamodel::calibrated_data>("CD");

  for (const datatools::handle<snemo::datamodel::calibrated_calorimeter_hit> & cd_calo_hit : CD.calorimeter_hits())
    {
      geomtools::geom_id cd_calo_geom_id = cd_calo_hit->get_geom_id();

      if (cd_calo_geom_id.get_type() == 1302)
	cd_calo_geom_id.set(4, 1);

      const geomtools::mapping   & mapping = geoManager->get_mapping();
      const geomtools::geom_info & a_block_ginfo  = mapping.get_geom_info(cd_calo_geom_id);
      const geomtools::placement & a_block_placement = a_block_ginfo.get_world_placement();
      geomtools::vector_3d a_block_translation = a_block_placement.get_translation();
      std::cout << cd_calo_geom_id << "\t" << a_block_translation << std::endl;
    }

  return dpp::base_module::PROCESS_SUCCESS;
}
