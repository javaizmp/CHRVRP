# Builds jobs.csv for the A_z-f branch-and-cut (cut-set inequalities + tailored Benders
# optimality cuts, expt_agg.py mode 2), which replaces the D_z-f tailored Benders in the
# paper's Table "perf" (column "B&C A_z-f (TB)").
#
# S1-S20, LB=1234, 6 threads, 3600 s, CPLEX seed 10 (fixed in expt_agg.py), as the
# 2026-10 zftbend/azf jobs. Also 80 LP relaxations of A_z-f (one lower bound at a time)
# for Figure lbounds.
#
# Run with run.ps1 (uses ..\2026-10\run_jobs.ps1 with this jobs.csv and .\runs).
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$small = [ordered]@{
    S1='instance10S2V3Y4PxLxn20'; S2='instance10S2V3Y4PxLxn5';  S3='instance10S2V3Y4PxLxn22'
    S4='instance10S2V3Y4PxLxn23'; S5='instance10S2V3Y4PxLxn24'; S6='instance10S2V3Y4PxLxn25'
    S7='instance10S2V3Y4PxLxn26'; S8='instance10S2V3Y4PxLxn27'; S9='instance10S2V3Y4PxLxn10'
    S10='instance10S2V3Y4PxLxn29'
    S11='instance20S2V4Y6PxLxn20'; S12='instance20S2V4Y6PxLxn35'; S13='instance20S2V4Y6PxLxn22'
    S14='instance20S2V4Y6PxLxn23'; S15='instance20S2V4Y6PxLxn24'; S16='instance20S2V4Y6PxLxn25'
    S17='instance20S2V4Y6PxLxn26'; S18='instance20S2V4Y6PxLxn27'; S19='instance20S2V4Y6PxLxn50'
    S20='instance20S2V4Y6PxLxn29'
}
$jobs = New-Object System.Collections.Generic.List[object]
foreach ($k in $small.Keys) {
    $q = $(if ([int]$k.Substring(1) -le 10) { 4 } else { 6 })
    $jobs.Add([pscustomobject]@{ id = "A_${k}_azftbend"; phase = 'A'; label = $k
        instance = "data\instances\small\$($small[$k]).tsp"; Q = $q; method = 'azftbend'
        LB = '1234'; BETATIGHT = 0; LPREL = 0 })
}
# LP relaxation of A_z-f with each lower bound alone (Figure lbounds, previously computed
# for D_z-f). No LB and all LB already exist: 2026-10 jobs P1_*_azf_lpnone / _lp1234.
foreach ($k in $small.Keys) {
    $q = $(if ([int]$k.Substring(1) -le 10) { 4 } else { 6 })
    foreach ($lb in '1', '2', '3', '4') {
        $jobs.Add([pscustomobject]@{ id = "A_${k}_azf_lp$lb"; phase = 'A'; label = $k
            instance = "data\instances\small\$($small[$k]).tsp"; Q = $q; method = 'azf'
            LB = $lb; BETATIGHT = 0; LPREL = 1 })
    }
}
$jobs | Export-Csv -NoTypeInformation -Encoding UTF8 "$here\jobs.csv"
"{0} jobs written to {1}\jobs.csv" -f $jobs.Count, $here
