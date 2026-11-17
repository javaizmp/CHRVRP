# Builds jobs.csv for the 2026-11 supplier-layer test: does D_z-x B&C (zxgsec, the best
# arc-based method) improve when the supplier layer is replaced by the first-arc lengths
# h_k(j) = min_s [t(k_d,s) + t(s,j)] used by the branch-and-price (mode zxgsec_nosup)?
#
# S1-S20, LB=1234, 6 threads, 3600 s, as in the 2026-10 campaign. Both variants are run
# here with the same code and 5 CPLEX seeds each (B&C node counts vary a lot with the seed).
# The LP relaxations (zxdefault, with and without suppliers, LB none/1234) check that the
# bound is unchanged.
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
$seeds = 10, 1, 2, 3, 4          # 10 is the solver default used in 2026-10
$jobs = New-Object System.Collections.Generic.List[object]
foreach ($k in $small.Keys) {
    $inst = "data\instances\small\$($small[$k]).tsp"
    $q = $(if ([int]$k.Substring(1) -le 10) { 4 } else { 6 })
    foreach ($m in 'zxdefault', 'zxdefault_nosup') {
        foreach ($lb in '', '1234') {
            $jobs.Add([pscustomobject]@{ id = "N_${k}_${m}_lp$(if ($lb) { $lb } else { 'none' })"; phase = 'N'; label = $k
                instance = $inst; Q = $q; method = $m; LB = $lb; BETATIGHT = 0; LPREL = 1; seed = '' })
        }
    }
    foreach ($m in 'zxgsec', 'zxgsec_nosup') {
        foreach ($s in $seeds) {
            $jobs.Add([pscustomobject]@{ id = "N_${k}_${m}_s$s"; phase = 'N'; label = $k
                instance = $inst; Q = $q; method = $m; LB = '1234'; BETATIGHT = 0; LPREL = 0; seed = $s })
        }
    }
}
$jobs | Export-Csv -NoTypeInformation -Encoding UTF8 "$here\jobs.csv"
"{0} jobs written to {1}\jobs.csv" -f $jobs.Count, $here
