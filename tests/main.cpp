#define DOCTEST_CONFIG_IMPLEMENT
#include "helpers.h"

int main(int argc, char** argv)
{
    NIBR::INITIALIZE();
    NIBR::VERBOSE() = NIBR::VERBOSE_QUIET; // Many tests check that wrong inputs are refused, which would otherwise print errors

    doctest::Context context(argc, argv);
    int result = context.run();

    NIBR::TERMINATE();

    return result;
}
