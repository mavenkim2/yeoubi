#pragma once

#include <string>

namespace ybi
{

struct Volume;

void ProcessVolume(Volume &volume, const std::string &filename, const std::string &gridName);

} // namespace ybi
