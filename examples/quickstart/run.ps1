$ErrorActionPreference = 'Stop'

$requestPath = Join-Path $PSScriptRoot 'request.txt'
$expectedPath = Join-Path $PSScriptRoot 'expected_output.txt'
$request = [IO.File]::ReadAllText($requestPath).Trim()
$expected = [IO.File]::ReadAllText($expectedPath).Replace("`r`n", "`n")

$repoRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
if (-not $IsLinux -and -not $IsMacOS) {
    # Windows hosts may disallow named pipes. Capture to a temporary file.
    $actualPath = [IO.Path]::GetTempFileName()
    try {
        $moon = Start-Process -FilePath moon -ArgumentList "run cmd/main -- $request" `
            -WorkingDirectory $repoRoot -NoNewWindow -Wait -PassThru -RedirectStandardOutput $actualPath
        $actual = [IO.File]::ReadAllText($actualPath).Replace("`r`n", "`n")
        if ($moon.ExitCode -ne 0) {
            [Console]::Error.WriteLine($actual)
            exit $moon.ExitCode
        }
    } finally {
        Remove-Item -LiteralPath $actualPath
    }
} else {
    # Read stdout to EOF. Preserve blank lines, column padding and the final
    # newline without a line-oriented PowerShell pipeline or a temporary file.
    $start = [Diagnostics.ProcessStartInfo]::new()
    $start.FileName = (Get-Command moon -CommandType Application | Select-Object -First 1).Source
    $start.WorkingDirectory = $repoRoot
    $start.UseShellExecute = $false
    $start.RedirectStandardOutput = $true
    $start.StandardOutputEncoding = [Text.Encoding]::UTF8
    $start.Arguments = "run cmd/main -- $request"
    $moon = [Diagnostics.Process]::Start($start)
    try {
        $actual = $moon.StandardOutput.ReadToEnd().Replace("`r`n", "`n")
        $moon.WaitForExit()
        if ($moon.ExitCode -ne 0) {
            [Console]::Error.WriteLine($actual)
            exit $moon.ExitCode
        }
    } finally {
        $moon.Dispose()
    }
}

if ([string]::Equals($expected, $actual, [StringComparison]::Ordinal)) {
    Write-Output 'OK: output matches expected_output.txt'
    exit 0
}

$expectedLines = $expected.Split("`n")
$actualLines = $actual.Split("`n")
$lineCount = [Math]::Max($expectedLines.Length, $actualLines.Length)
for ($i = 0; $i -lt $lineCount; $i++) {
    # Quoted lines keep trailing spaces visible.
    $want = if ($i -lt $expectedLines.Length) { ConvertTo-Json -InputObject $expectedLines[$i] -Compress } else { '(end of output)' }
    $got = if ($i -lt $actualLines.Length) { ConvertTo-Json -InputObject $actualLines[$i] -Compress } else { '(end of output)' }
    if (![string]::Equals($want, $got, [StringComparison]::Ordinal)) {
        Write-Output "Line $($i + 1)"
        Write-Output "- $want"
        Write-Output "+ $got"
    }
}
exit 1
