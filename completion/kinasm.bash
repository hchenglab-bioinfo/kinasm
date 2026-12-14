_kinasm_completion()
{
    local cur
    COMPREPLY=()

    cur="${COMP_WORDS[COMP_CWORD]}"

    if [[ $COMP_CWORD -eq 1 ]]; then
        local subcommands="
            trio
            samples
            collapse
            msreads
            coasm
            msfix
            gapfill
            denovo
            file2map
            mapq_boost
            liftover
            stat
            seq
            bubble
            clean
            augment
            deoverlap
            gfa2fa
            depth
            align
            ressit
            split
        "

        COMPREPLY=($(compgen -W "$subcommands" -- "$cur"))
        return 0
    fi

    COMPREPLY=($(compgen -f -- "$cur"))
    return 0
}


_kinasm_register_completion()
{
    local cmd

    while IFS= read -r cmd; do
        [[ "$cmd" == kinasm* ]] || continue
        complete -F _kinasm_completion "$cmd"
    done < <(compgen -c | sort -u)
}

_kinasm_register_completion
