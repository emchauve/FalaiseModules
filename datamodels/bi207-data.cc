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

  uint16_t nb_cells;
  uint16_t nb_cells_withz;

  float first_vtx[3];
  float source_vtx[3];
  float source_vtx_dy;
  float source_vtx_dz;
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
  // double raw_time;

  bi207_gamma_track_data track;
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

// bi207.electrons
// bi207.electrons.om_num
// bi207.electrons.ampliutde
// bi207.electrons.charge
// bi207.electrons.energy
// bi207.electrons.time
// bi207.electrons.track
// bi207.electrons.track.cd_id
// bi207.electrons.track.tcd_id
// bi207.electrons.track.ttd_id
// bi207.electrons.track.ptd_id
// [...]
//
// bi207.gammas
// bi207.gammas.om_num
// bi207.gammas.ampliutde
// bi207.gammas.charge
// bi207.gammas.energy
// bi207.gammas.time
// bi207.gammas.track
// bi207.gammas.track.vector[3];
// bi207.gammas.track.length;
// bi207.gammas.track.theta;
// bi207.gammas.track.phi;
//
// bi207.time

