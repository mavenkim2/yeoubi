#pragma once

#include <string>

namespace ybi
{

inline void ToLower(std::string &s)
{
    for (char &c : s)
    {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
}

} // namespace ybi
