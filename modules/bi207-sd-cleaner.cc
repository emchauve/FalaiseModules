#include <bayeux/dpp/chain_module.h>
#include <bayeux/mctools/simulated_data.h>
#include <bayeux/genbb_help/primary_event.h>

class bi207_sd_cleaner : public dpp::chain_module
{
public:
  bi207_sd_cleaner();
  ~bi207_sd_cleaner();

  void initialize(const datatools::properties &,
		  datatools::service_manager &,
		  dpp::module_handle_dict_type &);
  
  dpp::chain_module::process_status process(datatools::things &);

private:

  int _original_event_id_max_;
  bool _original_event_id_max_reached_;

  int _tracker_hit_threshold_;
  int _calorimeter_hit_threshold_;
  
  int _total_events_;
  int _selected_events_;

  DPP_MODULE_REGISTRATION_INTERFACE(bi207_sd_cleaner);  
};

DPP_MODULE_REGISTRATION_IMPLEMENT(bi207_sd_cleaner, "bi207_sd_cleaner")


bi207_sd_cleaner::bi207_sd_cleaner()
{
  // default threshold value
  _original_event_id_max_ = -1;
  _calorimeter_hit_threshold_ = 1;
  _tracker_hit_threshold_ = 1;

  _logging = datatools::logger::PRIO_WARNING;
}

bi207_sd_cleaner::~bi207_sd_cleaner()
{
  DT_LOG_WARNING(get_logging_priority(), "=> " << _selected_events_ << " / " << _total_events_ << " events selected");
}


void bi207_sd_cleaner::initialize(const datatools::properties & properties,
			    datatools::service_manager &, dpp::module_handle_dict_type &)
{
  if (properties.has_key("original_event_id_max"))
    _original_event_id_max_ = properties.fetch_integer("original_event_id_max");

  if (properties.has_key("calorimeter_hit_threshold"))
    _calorimeter_hit_threshold_ = properties.fetch_integer("calorimeter_hit_threshold");

  if (properties.has_key("tracker_hit_threshold"))
    _tracker_hit_threshold_ = properties.fetch_integer("tracker_hit_threshold");
    
  _total_events_ = _selected_events_ = 0;
  _original_event_id_max_reached_ = false;
}


dpp::chain_module::process_status bi207_sd_cleaner::process(datatools::things &event)
{
  ++_total_events_;

  if (_original_event_id_max_reached_)
    return dpp::base_module::PROCESS_STOP;
    
  const mctools::simulated_data & SD = event.get<mctools::simulated_data>("SD");

  //

  const genbb::primary_event & primary_event = SD.get_primary_event();
  const int original_event_id = primary_event.get_auxiliaries().fetch_integer("original_event_id");

  if ((_original_event_id_max_ > 0) && (original_event_id >= _original_event_id_max_)) {
    DT_LOG_WARNING(get_logging_priority(), "original_event_id_max = " << _original_event_id_max_ << " reached");
    _original_event_id_max_reached_ = true;
    return dpp::base_module::PROCESS_STOP;
  }

  //

  int calorimeter_hit = 0;

  if (SD.has_step_hits("calo"))
    calorimeter_hit += SD.get_number_of_step_hits("calo");
  if (SD.has_step_hits("xcalo"))
    calorimeter_hit += SD.get_number_of_step_hits("xcalo");
  if (SD.has_step_hits("gveto"))
    calorimeter_hit += SD.get_number_of_step_hits("gveto");
    
  if (calorimeter_hit < _calorimeter_hit_threshold_)
    return dpp::base_module::PROCESS_STOP;


  int tracker_hit = 0;

  if (SD.has_step_hits("gg"))
    tracker_hit += SD.get_number_of_step_hits("gg");
    
  if (tracker_hit < _tracker_hit_threshold_)
    return dpp::base_module::PROCESS_STOP;


  ++_selected_events_;
    
  return PROCESS_OK;
}
