// The niceops executable: a front end to the library's run_main() (src/niceops.cpp),
// which holds the program, so that other tools can run it in process.

#include "niceops.hpp"

int main(int argc, char* argv[])
{
    return niceops::run_main(argc, argv);
}
