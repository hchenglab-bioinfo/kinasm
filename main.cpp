#include <signal.h>
#include <sys/prctl.h>

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <exception>
#include <filesystem>
#include <iomanip>
#include <new>
#include <string>
#include <system_error>

#include "CommandRunner.hpp"
#include "OptionParser.hpp"
#include "ProgramMetadata.hpp"
#include "get_time.hpp"
#include "logger.hpp"
#include "sys.hpp"

namespace {

bool is_flag(const char* value, const char* short_name, const char* long_name) {
    return value && (std::string(value) == short_name || std::string(value) == long_name);
}

}  // namespace

int main(int argc, char** argv) {
    prctl(PR_SET_NAME, std::filesystem::path(argv[0]).filename().c_str());  // shown the process name in argv[0]

    if (argc < 2) {
        help(diagnostic_stream(), argv);
        return 1;
    }
    if (is_flag(argv[1], "-h", "--help")) {
        help(output_stream(), argv);
        return 0;
    }
    if (is_flag(argv[1], "-H", "--advanced")) {
        help(output_stream(), argv, true);
        return 0;
    }
    if (is_flag(argv[1], "-v", "--version")) {
        output_stream() << program::version << '\n';
        return 0;
    }

    const std::string command_line = program::cmdline(argc, argv);
    const bool help_only = argc == 2 || std::any_of(argv + 2, argv + argc, [](const char* arg) { return is_flag(arg, "-h", "--help") || is_flag(arg, "-H", "--advanced"); });
    if (!help_only) {
        log_stream() << "Version: " << program::version << '\n';
        log_stream() << "Date: " << getTime() << '\n';
        log_stream() << "Command: " << command_line << "\n";
    }

    struct sigaction child{};
    child.sa_handler = SIG_DFL;
    sigemptyset(&child.sa_mask);
    if (sigaction(SIGCHLD, &child, nullptr) != 0) exit_error(std::string("cannot reset SIGCHLD: ") + std::strerror(errno), Exit::internal);
    const double start_time = realtime();
    int status = 0;
    try {
        status = run_command(argv[1], argc, argv, command_line);
    } catch (const std::bad_alloc& error) {
        exit_error(error.what(), Exit::memory);
    } catch (const std::filesystem::filesystem_error& error) {
        exit_error(error.what(), Exit::io);
    } catch (const std::system_error& error) {
        exit_error(error.what(), error.code() == std::errc::resource_unavailable_try_again ? Exit::memory : Exit::internal);
    } catch (const std::exception& error) {
        exit_error(error.what(), Exit::internal);
    }
    if (status != 0) return status;

    stage_stream()
        << "Real time: " << std::fixed << std::setprecision(3)
        << (realtime() - start_time) << " sec; CPU: " << logger_detail::cputime()
        << " sec; Peak RSS: " << (logger_detail::peakrss() / 1024.0 / 1024.0 / 1024.0) << " GB\n";
    return 0;
}
