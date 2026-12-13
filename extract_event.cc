#include <brio/reader.h>
#include <dpp/brio_common.h>
#include <dpp/input_module.h>
#include <dpp/output_module.h>
#include <datatools/multi_properties.h>
#include <datatools/things.h>

#include <falaise/snemo/datamodels/event_header.h>
#include <falaise/snemo/time/time_utils.h>

#include <ios>
#include <string>

int main (int argc, char *argv[])
{
  int run_number = -1;
  int event_number = -1;
  int nb_events = 1;

  std::string udd_path = "./";
  std::string input_filename = "";
  std::string output_filename = "output.brio";

  for (int iarg=1; iarg<argc; ++iarg) {

    std::string arg (argv[iarg]);

    if (arg[0] == '-')
      {
	if (arg=="-r" || arg=="--run")
	  run_number = std::atoi(argv[++iarg]);

	else if (arg=="-e" || arg=="--event")
	  event_number = std::atoi(argv[++iarg]);

	else if (arg=="-n" || arg=="--nb-events")
	  nb_events = std::atoi(argv[++iarg]);

	else if (arg=="-p" || arg=="--path")
	  udd_path = std::string(argv[++iarg]);

	else if (arg=="-i" || arg=="--input")
	  input_filename = std::string(argv[++iarg]);

	else if (arg=="-o" || arg=="--output")
	  output_filename = std::string(argv[++iarg]);

	// else if (arg=="-h" || arg=="--help")
	//   print_help();

	else
	  std::cout <<"*** unkown option " << argv[iarg] << std::endl;
      }

  } // for iarg

  if (event_number < 0) {
    std::cout << "*** missing event number" << std::endl;
    return 1;}

  if (input_filename == "") {

    // build filename using udd_path + run_number
    if (run_number < 0) {
      std::cout << "*** missing run number" << std::endl;
      return 1;}

    if (run_number > 9999) {
      std::cout << "*** unexpected run number = " << run_number << std::endl;
      return 2;}

    input_filename = udd_path + "snemo_run-" + std::to_string(run_number) + "_udd.brio";

  }

  std::cout << "input file = " << input_filename << std::endl;
  std::cout << "output file = " << output_filename << std::endl;

  //

  brio::reader *brio_reader = new brio::reader;
  brio_reader->open(input_filename);
  brio_reader->select_store(dpp::brio_common::event_record_store_label());
  // brio_reader->tree_dump();

  // 

  dpp::input_module input_module;
  input_module.set_single_input_file(input_filename);
  input_module.initialize_simple();

  dpp::output_module output_module;
  output_module.set_single_output_file(output_filename);
  output_module.grab_metadata_store() = input_module.get_metadata_store();
  output_module.initialize_simple();

  //

  const int event_start = event_number;
  const int event_stop = event_number + nb_events;

  for (int event=event_start; event<event_stop; event++) {

    datatools::things brio_event;
    brio_reader->load(brio_event, event);
    // brio_event.tree_dump();

    const snemo::datamodel::event_header & EH = brio_event.get<snemo::datamodel::event_header>("EH");
    std::cout << "[" << EH.get_id() << "] timepoint = " << EH.get_timestamp().to_timepoint() << std::endl;

    output_module.process(brio_event);
  }

  return 0;
}
