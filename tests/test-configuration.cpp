/**********************************************************
 * Piotr T. Różański (c) 2015-2023                        *
 *   Enhanced Matching Pursuit Implementation (empi)      *
 * See README.md and LICENCE for details.                 *
 **********************************************************/
#include <cstdio>
#include <string>
#include <vector>
#include "Configuration.h"
#include "Testing.h"

Configuration parse(std::vector<std::string> args) {
    std::vector<char *> argv;
    for (std::string &arg : args) {
        argv.push_back(arg.data());
    }
    Configuration configuration;
    int error_code;
    ASSERT(configuration.parse(static_cast<int>(argv.size()), argv.data(), error_code));
    return configuration;
}

int main() {
    ASSERT(parse({"/opt/bin/empi", "--gabor", "in.bin", "out.db"}).variant == "SMP");
    ASSERT(parse({"empi", "--gabor", "--mmp3", "in.bin", "out.db"}).variant == "MMP3");
    ASSERT(parse({"empi", "--gabor", "in.bin", "out.db"}).signal_info.empty());
    ASSERT(parse({"empi", "--gabor", "--signal-info", "montage=CAR", "in.bin", "out.db"}).signal_info == "montage=CAR");

    ASSERT(parse({"/opt/bin/empi", "-i", "100", "--gabor", "in.bin", "out.db"}).invocation
           == "empi -i 100 --gabor in.bin out.db");
    ASSERT(parse({"empi", "--gabor", "--residual-log-dir=/home/user/logs/", "--dictionary-output", "/tmp/dict.xml", "/home/user/data/my signal.bin", "/books/out.db"}).invocation
           == "empi --gabor --residual-log-dir=logs --dictionary-output dict.xml 'my signal.bin' out.db");
    ASSERT(parse({"empi", "--gabor", "--signal-info", "unit=fT, it's MEG", "/data/Zażółć_gęślą_jaźń.bin", "out.db"}).invocation
           == "empi --gabor --signal-info 'unit=fT, it'\\''s MEG' Zażółć_gęślą_jaźń.bin out.db");
    ASSERT(parse({"empi", "--gabor", "--signal-info", "=ls", "--residual-log-dir", "logs/", "/", "out.db"}).invocation
           == "empi --gabor --signal-info '=ls' --residual-log-dir logs / out.db");
#ifndef _WIN32
    ASSERT(parse({"empi", "--gabor", "/data/a\\b.bin", "out.db"}).invocation
           == "empi --gabor 'a\\b.bin' out.db");
#endif
    puts("OK");
}
