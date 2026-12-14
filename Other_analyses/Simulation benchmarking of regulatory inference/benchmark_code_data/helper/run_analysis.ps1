param(
    [switch]$ProfileOnly,
    [int]$Workers=6,
    [string]$ProjectRoot=(Split-Path -Parent $PSScriptRoot),
    [string]$OutputRoot='D:/user_data/Downloads/elncrna_method_benchmark_20261113',
    [string]$ScratchVolume='elncrna-method-scratch-20261113'
)
$ErrorActionPreference='Stop'
if(!(Test-Path -LiteralPath $OutputRoot)){New-Item -ItemType Directory -Path $OutputRoot | Out-Null}
$containerName='elncrna-method-benchmark';$cpus=10;$memory='16g'
if($ProfileOnly){$containerName='elncrna-method-profile';$cpus=4;$memory='8g';$Workers=1}
$dockerArgs=@('run','--rm','--name',$containerName,'--cpus',"$cpus",'--memory',$memory,
    '-e','PYTHONPATH=/opt/benchmark','-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1','-e','MKL_NUM_THREADS=1',
    '--entrypoint','python',
    '--mount',"type=bind,source=$ProjectRoot/benchmark,target=/opt/benchmark",
    '--mount',"type=bind,source=$ProjectRoot/helper,target=/helper,readonly",
    '--mount',"type=bind,source=$ProjectRoot/reference,target=/reference,readonly",
    '--mount',"type=bind,source=$OutputRoot,target=/deliver",
    '--mount',"type=volume,source=$ScratchVolume,target=/scratch",
    'elncrna-benchmark:20261111','/helper/run_native.py','--workers',"$Workers")
if($ProfileOnly){$dockerArgs+='--profile-only'}
& docker @dockerArgs
if($LASTEXITCODE -ne 0){throw "Analysis container failed: $LASTEXITCODE"}
