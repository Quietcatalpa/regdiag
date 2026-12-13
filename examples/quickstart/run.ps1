$ErrorActionPreference = 'Stop'

$requestPath = Join-Path $PSScriptRoot 'request.txt'
$expectedPath = Join-Path $PSScriptRoot 'expected_output.txt'
$request = [IO.File]::ReadAllText($requestPath).Trim()
$expected = [IO.File]::ReadAllText($expectedPath).Replace("`r`n", "`n")

# Keep stdout intact, including trailing spaces and the final newline.
# File redirection also works where PowerShell cannot open a named pipe.
$repoRoot = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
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
