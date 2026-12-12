#pragma once

namespace hnl {

// majorana: the HNL is a Majorana fermion, otherwise a Dirac one (half the width, only the lepton-number conserving decays)
void write_branching_ratios(int source, bool majorana = true);

void write_branching_ratios(bool majorana = true);

void write_lifetime(bool majorana = true);

}

