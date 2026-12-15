#include "sys.hpp"
#include "logger.hpp"

#include <fcntl.h>
#include <signal.h>
#include <sys/prctl.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cerrno>
#include <cstring>

ProgramExit run_program(const std::string& path, const std::vector<std::string>& argv, const std::string& log) {
    std::vector<char*> args;
    for (const std::string& arg : argv) args.push_back(const_cast<char*>(arg.c_str()));
    args.push_back(nullptr);
    const int log_fd = log.empty() ? -1 : open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC | O_CLOEXEC, 0644);
    if (!log.empty() && log_fd < 0) exit_file_error(log);
    int exec_errno[2];
    if (pipe2(exec_errno, O_CLOEXEC) < 0) exit_error("cannot start " + path + ": " + std::strerror(errno), Exit::io);
    const pid_t parent = getpid();
    const pid_t child = fork();
    if (child < 0) exit_error("cannot start " + path + ": " + std::strerror(errno), Exit::memory);
    if (child == 0) {
        prctl(PR_SET_PDEATHSIG, SIGTERM);
        if (getppid() != parent) _exit(1);
        if (log_fd >= 0) dup2(log_fd, STDOUT_FILENO), dup2(log_fd, STDERR_FILENO);
        execv(path.c_str(), args.data());
        const int error = errno;
        while (write(exec_errno[1], &error, sizeof(error)) < 0 && errno == EINTR) {}
        _exit(127);
    }
    close(exec_errno[1]);
    if (log_fd >= 0) close(log_fd);
    int error = 0, status = 0;
    ssize_t got = 0;
    while ((got = read(exec_errno[0], &error, sizeof(error))) < 0 && errno == EINTR) {}
    const int read_errno = errno;
    close(exec_errno[0]);
    pid_t waited = 0;
    while ((waited = waitpid(child, &status, 0)) < 0 && errno == EINTR) {}
    const int wait_errno = errno;
    if (waited != child) exit_error("cannot wait for " + path + ": " + std::strerror(wait_errno), wait_errno == ECHILD ? Exit::internal : Exit::io);
    if (got < 0) exit_error("cannot run " + path + ": " + std::strerror(read_errno), Exit::io);
    const bool full = got == static_cast<ssize_t>(sizeof(error));
    if (got > 0) exit_error("cannot run " + path + ": " + (full ? std::strerror(error) : "a short exec error report"), full ? Exit::program : Exit::internal);
    return {WIFEXITED(status) ? WEXITSTATUS(status) : 0, WIFSIGNALED(status) ? WTERMSIG(status) : 0};
}
