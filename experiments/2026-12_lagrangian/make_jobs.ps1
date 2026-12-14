# Builds jobs.csv for the effect of the Lagrangian bound in the branch-and-price.
#
#   bp        : bp_chrvrp.py as in ..\2026-10, re-run with the current code so that the
#               counters (cg.inf_early = nodes pruned early by the bound, label counts)
#               are recorded in the run with the bound. B&P is deterministic: a re-run of
#               P2_d40_0_bp reproduced its nodes and LP solves exactly (2026-12-06, 2026-12-07).
#               These runs are also the baseline of ..\2026-12_pricing.
#   bpnolagr  : bp_chrvrp.py --no-lagrangian (a node is declared infeasible only once
#               column generation has converged, as in Lysgaard and Gadegaard 2026)
#
# Instances d30, d40, d50, d60 (S1-S20 are too quick to matter; d90 hits the time limit
# either way). 6 threads, 3600 s. Counters per phase are in each run's <inst>.bp.json,
# entry "cg". summarize.py builds the table by demand-node count.
#
# Run with run.ps1 (uses ..\2026-10\run_jobs.ps1 with this jobs.csv and .\runs).
# Jobs whose runs\<id> folder exists are skipped, so re-running this script only adds jobs.
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$src = Import-Csv "$here\..\2026-10\jobs.csv" | Where-Object { $_.method -eq 'bp' -and $_.label -match '^d(30|40|50|60)_' }
$jobs = New-Object System.Collections.Generic.List[object]
foreach ($m in @('bpnolagr', 'bp')) {
    foreach ($j in $src) {
        $jobs.Add([pscustomobject]@{ id = "$($j.phase)_$($j.label)_$m"; phase = $j.phase; label = $j.label
            instance = $j.instance; Q = $j.Q; method = $m; LB = ''; BETATIGHT = 0; LPREL = 0 })
    }
}
$jobs | Export-Csv -NoTypeInformation -Encoding UTF8 "$here\jobs.csv"
"{0} jobs written to {1}\jobs.csv" -f $jobs.Count, $here
