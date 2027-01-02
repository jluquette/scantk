# scantk presets (design, 2026-12-29)

Joe's request (walkthrough, FRICTION.md item 4): stop re-typing the same resource paths (reference, dbSNP,
Eagle panel, genetic map, 10 Mb chunk list) on every scantk command. Like a conda env: turn a preset on in a
shell and every later scantk command uses it unless told otherwise.

## Commands

    scantk preset add NAME [--ref REF.fa] [--dbsnp DBSNP.vcf.gz] [--eagle-ref 'PANEL_{chrom}.bcf']
                           [--genetic-map MAP.txt.gz] [--chunks CHUNKS.txt] [key=value ...] [--force]
    scantk preset set NAME key=value [key=value ...]   add/change keys; every value checked before any is written
    scantk preset unset NAME key [key ...]
    scantk preset edit NAME             $VISUAL/$EDITOR on a copy; validated on save (paths must be absolute);
                                        invalid: edit again or discard
    scantk preset list                  names; the one active in this shell marked *
    scantk preset show [NAME]           keys, paths, and whether each file exists (default: the active one)
    scantk preset rm NAME
    scantk preset activate NAME         (shell function) turn NAME on in this shell
    scantk preset deactivate            (shell function) turn it off
    scantk preset init [--bashrc yes|no] [--prompt yes|no]
                                        asks whether to add the shell hook to ~/.bashrc and whether to
                                        show the active preset in the prompt
    scantk preset hook [--prompt yes|no]  print the shell hook (for eval)

and on every subcommand: `--no-preset` ignores the active preset (the dispatcher strips it).

Presets live in `${SCANTK_PRESET_HOME:-${XDG_CONFIG_HOME:-~/.config}/scantk/presets}/NAME`, one per user
(no shared/lab-wide directory: decided against). Format: `key = value` lines, `#` comments. Keys now:
`ref dbsnp eagle_ref genetic_map chunks` (files) and one setting, `trace = yes|no` (as `--trace` on every
command while the preset is active; `--no-trace` turns it off for one command; settings get no file checks or
snapshot lines).

Presets are not immutable (Joe: settings such as thread counts will need changing): only the activated
snapshot is frozen. set takes key=value arguments (split at the first =; a word without = is refused), so a
missing word cannot shift later pairs; list-valued settings will use commas. set/unset/edit of the preset
active in the shell re-activate it there through the hook (other shells keep warning until re-activated;
queued jobs keep their snapshot).

## Activation is per shell (environment), like conda

A program cannot change its parent shell, so `activate`/`deactivate` are a shell function (the hook, as
`conda init` installs). The binary refuses `scantk preset activate` with an error saying how to load the hook.
The hook's `scantk` function wraps every scantk call, so it stores no launcher path: each call runs
`command scantk`, the scantk on PATH at that moment (2027-01-02; the hook used to pin the checkout that ran
`preset init`, so switching checkouts on PATH silently kept the old one). The ~/.bashrc line from `init` loads the
hook from the scantk that wrote it, or from the one on PATH if that is gone.
Activation exports SCANTK_PRESET (name), SCANTK_PRESET_SHA (snapshot) and SCANTK_PRESET_TIME. Scripts and
SLURM jobs started from the shell inherit them.

Considered and rejected: a per-project file (`.scantk-preset`, safest, but loses most of the convenience);
a user-wide default (one switch affects every shell).

## Desynchronization (the 7 issues) and what we do

1. Preset edited after activation (e.g. while SLURM jobs wait): activation freezes a read-only snapshot,
   `presets/.snapshots/SHA256`, holding the keys plus the size and mtime of every file they name and a
   fingerprint of the reference (sha256 of the .fai's name and length columns). Commands read the snapshot,
   never the editable file, so queued jobs see exactly what was active at submission. If the editable file
   differs from the snapshot, commands warn (and keep the activated version) until it is activated again.
   If a file the snapshot names changed size or mtime (or the reference fingerprint changed), commands refuse.
2. Jobs outlive the shell's preset: accepted (they keep the preset they were submitted with).
3. tmux/new shells inherit an old preset: the hook prints `scantk: preset NAME active (activated TIME)` when an
   interactive shell starts with one inherited, and the optional prompt marker is recomputed from
   SCANTK_PRESET at every prompt (never stale). Nothing is printed in non-interactive shells (scp/rsync).
4. Environment lost (ssh, cron): rare; commands then fail loudly for the missing options.
5. Hook not loaded: `activate` refuses loudly with instructions.
6. An explicit option overrides the preset for that option only (Joe: the user's choice, their responsibility).
7. Mixing data from different presets in one project: not fully solvable. Phase 2: outputs record the
   reference fingerprint (and preset name/SHA); tools combining inputs (pack -b, collate region, gather,
   refine) refuse different fingerprints and warn on different presets with the same reference.

Every command a preset fills prints what it added on stderr (`[scantk preset: NAME] -R ... --dbsnp ...`, the tag in color on a terminal), so
job logs record it.

## Where keys go (bin/scantk)

| subcommand | ref | dbsnp | eagle_ref, genetic_map |
|---|---|---|---|
| hc | -R | --dbsnp | |
| pack, crev make, count-cigars | -T | | |
| collate region | -T | --dbsnp | |
| collate gather | | --dbsnp | --eagle-ref, --genetic-map |

An option is added only when the command line does not already set it (by any of its names). `chunks` is not
consumed by any subcommand yet: the pipeline will use it for collate's region jobs (hc runs once per
sample with `-@`, not in pieces).

## Pipeline

The Snakemake pipeline (to-do) copies the active snapshot's paths into its config at configure time and runs
every rule with --no-preset, so the run records exactly what it used.
