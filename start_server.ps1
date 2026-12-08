# Restart script for the pharma_library backend.
# Kills any stale server instances, then starts a fresh one (detached)
# with stdout/stderr captured to log files.
# Usage: right-click -> "Run with PowerShell", or:  powershell -File start_server.ps1
$workdir = $PSScriptRoot
$logdir = "$env:LOCALAPPDATA\Temp\opencode"

Get-CimInstance Win32_Process -Filter "Name = 'python.exe'" |
    Where-Object { $_.CommandLine -match 'app\.py|run_server\.py' } |
    ForEach-Object { Stop-Process -Id $_.ProcessId -Force -ErrorAction SilentlyContinue }
Start-Sleep -Seconds 2

Start-Process python -ArgumentList "run_server.py" -WorkingDirectory $workdir `
    -RedirectStandardOutput "$logdir\server.out.log" `
    -RedirectStandardError "$logdir\server.err.log"
# Wait until the server actually answers (the library cache warm-up takes ~7 s)
$ready = $false
for ($i = 0; $i -lt 40; $i++) {
    Start-Sleep -Seconds 1
    try {
        $r = Invoke-WebRequest -Uri "http://127.0.0.1:5000/health" -UseBasicParsing -TimeoutSec 3
        if ($r.StatusCode -eq 200) { $ready = $true; break }
    } catch { }
}
if ($ready) {
    "Server is UP  ->  http://127.0.0.1:5000/health  ($($r.Content))"
} else {
    "Server did not answer within 40 s - check $logdir/server.err.log"
}
"Logs: $logdir/server.out.log , $logdir/server.err.log"