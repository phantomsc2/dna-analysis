$ErrorActionPreference = 'Stop'

$projectRoot = Split-Path -Parent $PSScriptRoot
$projectPython = Join-Path $projectRoot '.venv/Scripts/python.exe'
if (-not (Test-Path -LiteralPath $projectPython)) {
    throw 'Create the project environment with uv sync --group notebook first.'
}

$pythonTag = & $projectPython -c "import sys, sysconfig; assert sysconfig.get_platform() == 'win-amd64', 'Windows x64 Python is required'; print(sys.implementation.cache_tag)"
if ($LASTEXITCODE -ne 0) { throw 'Could not detect the project Python build.' }

$buildRoot = Join-Path ([IO.Path]::GetTempPath()) 'dna-analysis-pgenlib-0.95.2'
$wheelDir = Join-Path $buildRoot $pythonTag
New-Item -ItemType Directory -Force -Path $wheelDir | Out-Null

function Save-VerifiedFile($Url, $Destination, $Sha256) {
    if ((Test-Path -LiteralPath $Destination) -and
        (Get-FileHash -LiteralPath $Destination -Algorithm SHA256).Hash -eq $Sha256) {
        return
    }

    $partial = "$Destination.$([Guid]::NewGuid().ToString('N')).part"
    try {
        curl.exe --fail --location --silent --show-error --retry 2 --output $partial $Url
        if ($LASTEXITCODE -ne 0) { throw "Download failed for $Url" }
        if ((Get-FileHash -LiteralPath $partial -Algorithm SHA256).Hash -ne $Sha256) {
            throw "SHA-256 mismatch for $Url"
        }
        Move-Item -LiteralPath $partial -Destination $Destination -Force
    } finally {
        if (Test-Path -LiteralPath $partial) { Remove-Item -LiteralPath $partial }
    }
}

$wheel = Get-ChildItem -LiteralPath $wheelDir -Filter 'pgenlib-0.95.2-*-win_amd64.whl' | Select-Object -First 1
if (-not $wheel) {
    $compilerArchive = Join-Path $buildRoot 'mingw-20.0.exe'
    Save-VerifiedFile 'https://nuwen.net/files/mingw/mingw-20.0.exe' $compilerArchive 'bce8bdaa095848561488d34fd80371a1f36eb0a590202eb534f32e026e5cd8ef'
    $compiler = Join-Path $buildRoot 'MinGW'
    tar.exe -xf $compilerArchive -C $buildRoot
    if ($LASTEXITCODE -ne 0) { throw 'MinGW extraction failed.' }

    $sourceArchive = Join-Path $buildRoot 'pgenlib-0.95.2.tar.gz'
    Save-VerifiedFile 'https://files.pythonhosted.org/packages/3b/29/002d3cac9efa70e3bf45b5f854961a69800f62405e4624cdd9bc3f36c34b/pgenlib-0.95.2.tar.gz' $sourceArchive '3aacd6d336f6fdb31c6ae0b0cc285065c770ed26e5d92bff8b3051e0af5cfd53'
    tar.exe -xf $sourceArchive -C $wheelDir
    if ($LASTEXITCODE -ne 0) { throw 'pgenlib source extraction failed.' }
    $source = Join-Path $wheelDir 'pgenlib-0.95.2'
    Add-Content -LiteralPath (Join-Path $source 'setup.cfg') -Value "`n[build]`ncompiler = mingw32"

    # NumPy and MinGW use different typedefs for this 32-bit type on Windows.
    $pyx = Join-Path $source 'src/pgenlib/pgenlib.pyx'
    $code = [IO.File]::ReadAllText($pyx).Replace(
        'GenoarrToInt32sMinus9(raregeno_buf, difflist_len, &(geno_arr[0]))',
        'GenoarrToInt32sMinus9(raregeno_buf, difflist_len, <int32_t*>&(geno_arr[0]))'
    )
    [IO.File]::WriteAllText($pyx, $code)

    # Link the compiler runtimes and zlib into the extension.
    $setup = Join-Path $source 'setup.py'
    $code = [IO.File]::ReadAllText($setup).Replace(
        'extra_link_args = ["-std=c++11", "-lz"]',
        'extra_link_args = ["-std=c++11", "-static", "-static-libgcc", "-static-libstdc++", "-lz"]'
    ).Replace('extra_compile_args = ["-std=c++11"', 'extra_compile_args = ["-O3", "-std=c++11"')
    [IO.File]::WriteAllText($setup, $code)

    $originalPath = $env:PATH
    $originalCInclude = $env:C_INCLUDE_PATH
    $originalCxxInclude = $env:CPLUS_INCLUDE_PATH
    $originalLibraryPath = $env:LIBRARY_PATH
    try {
        $env:PATH = (Join-Path $compiler 'bin') + ';' + $originalPath
        $env:C_INCLUDE_PATH = Join-Path $compiler 'include'
        $env:CPLUS_INCLUDE_PATH = $env:C_INCLUDE_PATH
        $env:LIBRARY_PATH = Join-Path $compiler 'lib'
        uv build --python $projectPython --wheel --out-dir $wheelDir $source
        if ($LASTEXITCODE -ne 0) { throw 'pgenlib wheel build failed.' }
    } finally {
        $env:PATH = $originalPath
        $env:C_INCLUDE_PATH = $originalCInclude
        $env:CPLUS_INCLUDE_PATH = $originalCxxInclude
        $env:LIBRARY_PATH = $originalLibraryPath
    }
    $wheel = Get-ChildItem -LiteralPath $wheelDir -Filter 'pgenlib-0.95.2-*-win_amd64.whl' | Select-Object -First 1
}

uv pip install --python $projectPython --reinstall --no-deps $wheel.FullName
if ($LASTEXITCODE -ne 0) { throw 'pgenlib installation failed.' }
& $projectPython -c "from pgenlib import PgenReader; print('pgenlib is ready')"
if ($LASTEXITCODE -ne 0) { throw 'The installed pgenlib extension could not be loaded.' }
