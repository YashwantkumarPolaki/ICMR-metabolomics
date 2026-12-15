# Resume the pipeline from its checkpoints: one process, one thread, D: only, and only with enough memory.
# Usage:  powershell -ExecutionPolicy Bypass -File run_resume.ps1 [-CheckOnly]
param([switch]$CheckOnly, [double]$MinCommitGB = 3.0, [double]$MinRamGB = 2.0)

$os = Get-CimInstance Win32_OperatingSystem
$ram = $os.FreePhysicalMemory / 1MB
$commit = $os.FreeVirtualMemory / 1MB
"free RAM {0:N2} GB (need {1}), free commit {2:N2} GB (need {3})" -f $ram, $MinRamGB, $commit, $MinCommitGB
if ($ram -lt $MinRamGB -or $commit -lt $MinCommitGB) { "NOT STARTED: not enough memory."; exit 2 }
if (Get-Process python -ErrorAction SilentlyContinue) { "NOT STARTED: another Python process is running."; exit 3 }

$temp = "D:\ICMR_TEMP"
foreach ($d in "$temp\home", "$temp\logs", "$temp\joblib", "$temp\matplotlib") {
    New-Item -ItemType Directory -Force $d | Out-Null
}
$env:TEMP = $temp; $env:TMP = $temp; $env:TMPDIR = $temp
$env:JOBLIB_TEMP_FOLDER = "$temp\joblib"; $env:MPLCONFIGDIR = "$temp\matplotlib"
$env:NUMBA_CACHE_DIR = "$temp\numba"; $env:PIP_CACHE_DIR = "$temp\pip"
$env:HOME = "$temp\home"; $env:USERPROFILE = "$temp\home"
$env:STREAMLIT_BROWSER_GATHER_USAGE_STATS = "false"
$env:OMP_NUM_THREADS = "1"; $env:OPENBLAS_NUM_THREADS = "1"; $env:MKL_NUM_THREADS = "1"
$env:PYTHONWARNINGS = "ignore"; $env:PYTHONUTF8 = "1"

Set-Location $PSScriptRoot
$py = Join-Path $PSScriptRoot ".venv\Scripts\python.exe"

& $py verify_checkpoints.py
if ($LASTEXITCODE -ne 0) { "NOT STARTED: checkpoint verification failed."; exit 4 }
if ($CheckOnly) { "Check only: pipeline not started."; exit 0 }

$log = "$temp\logs\run_{0:yyyyMMdd_HHmmss}.log" -f (Get-Date)
"log: $log"
cmd /c "`"$py`" run_pipeline.py --verify-remote > `"$log`" 2>&1"
$code = $LASTEXITCODE
Get-Content $log -Tail 15
exit $code
