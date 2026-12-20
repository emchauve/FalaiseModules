#include <brio/reader.h>
#include <dpp/brio_common.h>
#include <datatools/multi_properties.h>
#include <datatools/things.h>

#include <bayeux/mctools/simulated_data.h>
#include <bayeux/genbb_help/primary_event.h>

#include <ios>
#include <string>

int main (int argc, char *argv[])
{
  std::string input_filename = "";

  for (int iarg=1; iarg<argc; ++iarg) {

    std::string arg (argv[iarg]);

    if (arg[0] == '-')
      {
	if (arg=="-i" || arg=="--input")
	  input_filename = std::string(argv[++iarg]);

	else
	  std::cout <<"*** unkown option " << argv[iarg] << std::endl;
      }

  } // for iarg

  brio::reader *brio_reader = new brio::reader;
  brio_reader->open(input_filename);
  brio_reader->select_store(dpp::brio_common::event_record_store_label());

  datatools::things brio_event;
  brio_reader->load(brio_event, brio_reader->get_number_of_entries()-1);

  const mctools::simulated_data & SD = brio_event.get<mctools::simulated_data>("SD");

  const genbb::primary_event & primary_event = SD.get_primary_event();
  const int original_event_id = primary_event.get_auxiliaries().fetch_integer("original_event_id");

  std::cout << original_event_id << std::endl;

  return 0;
}
