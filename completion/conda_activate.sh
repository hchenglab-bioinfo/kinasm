if [ -n "${BASH_VERSION:-}" ] && [ -f "${CONDA_PREFIX:-}/share/bash-completion/completions/kinasm" ]; then
    source "${CONDA_PREFIX}/share/bash-completion/completions/kinasm"
fi
