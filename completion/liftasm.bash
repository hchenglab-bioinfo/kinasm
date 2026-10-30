_liftasm_completion()
{
    local cur
    COMPREPLY=()

    cur="${COMP_WORDS[COMP_CWORD]}"

    if [[ $COMP_CWORD -eq 1 ]]; then
        local subcommands="
            collapse
            msreads
            msfix
            gapfill
            file2map
            mapq_boost
            liftover
            clean
            stat
            seq
            bubble
            augment
            deoverlap
            gfa2fa
            depth
            align
            ressit
            split
            sexkmers
        "

        COMPREPLY=($(compgen -W "$subcommands" -- "$cur"))
        return 0
    fi

    COMPREPLY=($(compgen -f -- "$cur"))
    return 0
}


_liftasm_register_completion()
{
    local cmd

    while IFS= read -r cmd; do
        [[ "$cmd" == liftasm* ]] || continue
        complete -F _liftasm_completion "$cmd"
    done < <(compgen -c | sort -u)
}

_liftasm_register_completion
