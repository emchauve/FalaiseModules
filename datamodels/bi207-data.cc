#include <array>
#include <stdint.h>
#include <vector>

struct bi207_electron_track_data
{
  uint8_t cd_id;
  uint8_t tcd_id;
  uint8_t ttd_id;
  uint8_t ptd_id;

  uint16_t flag;
  // 0x001 = side
  // 0x002 = delayed
  // 0x004 = multiple ttd solution
  // 0x008 = has kink(s)
  // 0x010
  // 0x020 = has MW vertex
  // 0x040 = has XW0 vertex
  // 0x080 = has XW1 vertex
  // 0x100 = neighbor OM (side)
  // 0x200 = neighbor OM (corner)

  uint16_t nb_cells;
  uint16_t nb_cells_withz;

  uint8_t row_min;
  uint8_t row_max;
  uint8_t layer_min;
  uint8_t layer_max;
  float z_min;
  float z_max;

  float first_vtx[3];
  float source_vtx[3];
  float source_vtx_dy;
  float source_vtx_dz;
  // std::vector<std::array<float,3>> kink_vtx;
  float last_vtx[3];
  float calo_vtx[3];

  float length;
  float theta;
  float phi;

  float chi2ndf;

  double cluster_time;
};

struct bi207_gamma_track_data
{
  float vector[3];

  float length;
  float theta;
  float phi;
};


struct bi207_electron_data
{
  uint16_t om_num;

  float amplitude;
  float charge;
  float energy;
  float time;
  double raw_time;

  bi207_electron_track_data track;
};

struct bi207_gamma_data
{
  uint16_t om_num;

  float amplitude;
  float charge;
  float energy;
  float time;
  double raw_time;

  // bi207_gamma_track_data track;
};

struct bi207_event_data
{
  uint32_t run;
  uint32_t event;

  uint8_t source_id;
  uint8_t source_column;
  uint8_t source_row;
  uint8_t flag;

  // double time;

  std::vector<bi207_electron_data> electrons;
  std::vector<bi207_gamma_data> gammas;

};


//
// summary of branches
//
// run
// event
//
// source_id;
// source_column;
// source_row;
// flag;
//
// electrons
// electrons.om_num
// electrons.ampliutde
// electrons.charge
// electrons.energy
// electrons.time
// electrons.raw_time
// electrons.track
// electrons.track.cd_id
// electrons.track.tcd_id
// electrons.track.ttd_id
// electrons.track.ptd_id
// electrons.track.flag
// electrons.track.nb_cells
// electrons.track.nb_cells_withz
// electrons.track.first_vtx[3]
// electrons.track.source_vtx[3]
// electrons.track.source_vtx_dy
// electrons.track.source_vtx_dz
// electrons.track.last_vtx[3]
// electrons.track.calo_vtx[3]
// electrons.track.length
// electrons.track.theta
// electrons.track.phi
// electrons.track.chi2ndf
// electrons.track.cluster_time

// gammas
// gammas.om_num
// gammas.ampliutde
// gammas.charge
// gammas.energy
// gammas.time
// gammas.track
// gammas.track.vector[3];
// gammas.track.length;
// gammas.track.theta;
// gammas.track.phi;
//
// time

