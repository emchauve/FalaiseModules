#include <bayeux/dpp/chain_module.h>

#include <falaise/property_set.h>

#include <cstdio>
#include <limits>

////////////////////////////////////////////////////////////////

class blank_module : public dpp::chain_module
{
public:
  blank_module();
  ~blank_module();

  void initialize(const datatools::properties &,
		  datatools::service_manager &,
		  dpp::module_handle_dict_type &);
  
  dpp::chain_module::process_status process(datatools::things &);

  void finalize();

private:

  DPP_MODULE_REGISTRATION_INTERFACE(blank_module);
};

DPP_MODULE_REGISTRATION_IMPLEMENT(blank_module, "blank_module");

////////////////////////////////////////////////////////////////

blank_module::blank_module() : dpp::chain_module() {}

blank_module::~blank_module()
{
  this->finalize();
}

void blank_module::initialize(const datatools::properties &,
			   datatools::service_manager &,
			   dpp::module_handle_dict_type &)
{
  this->_set_initialized(true);
}

dpp::chain_module::process_status blank_module::process(datatools::things &)
{
  return dpp::base_module::PROCESS_SUCCESS;
}

void blank_module::finalize()
{
  this->_set_initialized(false);
}
