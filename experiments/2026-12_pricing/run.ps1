# Runs this campaign's jobs.csv with the 2026-10 runner; results go to .\runs,
# .\results_runs.csv and .\progress_runs.txt. Extra arguments (e.g. -Only 'P2_d30_*')
# are passed on to run_jobs.ps1.
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
& "$here\..\2026-10\run_jobs.ps1" -JobsCsv "$here\jobs.csv" -RunsDir "$here\runs" @args
