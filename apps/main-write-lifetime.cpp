// write-lifetime [majorana (default) or dirac]
#include <string>

#include "branching_ratios.hh"
#include "util/io.hh"

int main(int argc, char** argv) {
    std::string nature = argc > 1 ? argv[1] : "majorana";
    if (argc > 2 || (nature != "majorana" && nature != "dirac")) {
        hnl::print("usage: write-lifetime [majorana or dirac]");
        return 1;
    }
    hnl::write_lifetime(nature == "majorana");
}
