# Builds jobs.csv for the pricing test: leave demand nodes with dual pi_j <= 0 out of
# the pricing graph (exact, see the docstring of src\bp_chrvrp.py).
#
#   bpnopos : bp_chrvrp.py --drop-nonpositive
#
# The baseline (same code, filter off) is method bp in ..\2026-12_lagrangian\runs, which
# records the same counters (labels created per pricing pass, in the "cg" entry of each
# run's <inst>.bp.json). Instances d30, d40, d50 first; d60 and d90 only if this helps.
# 6 threads, 3600 s. summarize.py builds the table by demand-node count.
#
# Run with run.ps1 (uses ..\2026-10\run_jobs.ps1 with this jobs.csv and .\runs).
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$src = Import-Csv "$here\..\2026-10\jobs.csv" | Where-Object { $_.method -eq 'bp' -and $_.label -match '^d(30|40|50)_' }
$jobs = New-Object System.Collections.Generic.List[object]
foreach ($j in $src) {
    $m = 'bpnopos'
    $jobs.Add([pscustomobject]@{ id = "$($j.phase)_$($j.label)_$m"; phase = $j.phase; label = $j.label
        instance = $j.instance; Q = $j.Q; method = $m; LB = ''; BETATIGHT = 0; LPREL = 0 })
}
$jobs | Export-Csv -NoTypeInformation -Encoding UTF8 "$here\jobs.csv"
"{0} jobs written to {1}\jobs.csv" -f $jobs.Count, $here
