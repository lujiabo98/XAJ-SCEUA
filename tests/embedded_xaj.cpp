// Run the same embedded entry point used by SCEUA::RunModel.
#include "../XAJ/XAJ.h"

#include <exception>
#include <filesystem>
#include <iostream>

int main(int argc, char* argv[])
{
    if (argc > 2)
    {
        std::cerr << "Usage: embedded_xaj [case-directory]\n";
        return 2;
    }

    try
    {
        std::filesystem::path directory = argc == 2 ? std::filesystem::path(argv[1])
            : std::filesystem::absolute(argv[0]).parent_path();
        directory /= "";
        XAJ(directory.string());
    }
    catch (const std::exception& error)
    {
        std::cerr << "XAJ: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
