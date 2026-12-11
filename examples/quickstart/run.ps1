$ErrorActionPreference = 'Stop'

$requestPath = Join-Path $PSScriptRoot 'request.txt'
$expectedPath = Join-Path $PSScriptRoot 'expected_output.txt'
$request = [IO.File]::ReadAllText($requestPath).Trim()
$expected = [IO.File]::ReadAllText($expectedPath).Replace("`r`n", "`n")

# Native PowerShell capture splits stdout into lines. Read the process stream
# directly to preserve line endings and the last newline.
$startInfo = New-Object System.Diagnostics.ProcessStartInfo
$startInfo.FileName = (Get-Command moon -CommandType Application -TotalCount 1).Source
$startInfo.Arguments = "run cmd/main -- $request"
$startInfo.WorkingDirectory = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
$startInfo.UseShellExecute = $false
$startInfo.RedirectStandardOutput = $true
$startInfo.StandardOutputEncoding = [Text.Encoding]::UTF8
$process = [Diagnostics.Process]::Start($startInfo)
try {
    $actual = $process.StandardOutput.ReadToEnd().Replace("`r`n", "`n")
    $process.WaitForExit()
    if ($process.ExitCode -ne 0) {
        exit $process.ExitCode
    }
} finally {
    $process.Dispose()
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
