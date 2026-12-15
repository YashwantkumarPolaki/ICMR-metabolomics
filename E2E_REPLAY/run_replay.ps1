# Run run_all.py inside the isolated copy only. Starts only with enough memory and no other python process.
param([double]$MinCommitGB = 3.0, [double]$MinRamGB = 2.0)

$os = Get-CimInstance Win32_OperatingSystem
$ram = $os.FreePhysicalMemory / 1MB
$commit = $os.FreeVirtualMemory / 1MB
"free RAM {0:N2} GB (need {1}), free commit {2:N2} GB (need {3})" -f $ram, $MinRamGB, $commit, $MinCommitGB
if ($ram -lt $MinRamGB -or $commit -lt $MinCommitGB) { "NOT STARTED: not enough memory."; exit 2 }
if (Get-Process python -ErrorAction SilentlyContinue) { "NOT STARTED: another Python process is running."; exit 3 }

$copy = Join-Path $PSScriptRoot "ICMR_PIPELINE"
if (-not (Test-Path (Join-Path $copy "run_all.py"))) { "NOT STARTED: run setup_replay.py first."; exit 4 }

$temp = "D:\ICMR_TEMP"
foreach ($d in "$temp\home", "$temp\logs", "$temp\joblib", "$temp\matplotlib") {
    New-Item -ItemType Directory -Force $d | Out-Null
}
$env:TEMP = $temp; $env:TMP = $temp; $env:TMPDIR = $temp
$env:JOBLIB_TEMP_FOLDER = "$temp\joblib"; $env:MPLCONFIGDIR = "$temp\matplotlib"
$env:NUMBA_CACHE_DIR = "$temp\numba"; $env:HOME = "$temp\home"; $env:USERPROFILE = "$temp\home"
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$env:PYTHONWARNINGS = "ignore"; $env:PYTHONUTF8 = "1"

$py = Join-Path (Split-Path $PSScriptRoot) ".venv\Scripts\python.exe"   # original environment, copied code
$log = "$temp\logs\e2e_{0:yyyyMMdd_HHmmss}.log" -f (Get-Date)
Set-Location $copy
"running in $copy; log: $log"
cmd /c "`"$py`" run_all.py > `"$log`" 2>&1"
$code = $LASTEXITCODE
Get-Content $log -Tail 15
"exit code $code"
exit $code
