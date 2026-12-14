param(
    [ValidateSet('primary','background_sensitivity')][string]$Stage,
    [int]$Workers=0,
    [string]$ProjectRoot='C:/Users/user/Documents/Codex/2026-11-04/bi-direct-mediation-study/outputs/elncrna_benchmark',
    [string]$HelperRoot=$PSScriptRoot,
    [string]$ReferenceRoot='D:/user_data/Downloads/elncrna_production_20261111/data/panel',
    [string]$OutputRoot='D:/user_data/Downloads/elncrna_power_imbalance_20261112',
    [string]$ScratchVolume='elncrna-power-scratch-20261112'
)
$ErrorActionPreference='Stop'
if($Stage -eq 'primary') {
    $containerName='elncrna-power-primary'; $repetitions=100; $background=2000; $cpus=8; $memory='16g'
    if($Workers -eq 0){$Workers=6}
} else {
    $containerName='elncrna-power-background'; $repetitions=10; $background=5000; $cpus=3; $memory='8g'
    if($Workers -eq 0){$Workers=2}
}
$dockerArguments=@('run','--rm','--name',$containerName,'--cpus',"$cpus",'--memory',$memory,
    '-e','PYTHONPATH=/opt/benchmark','-e','OPENBLAS_NUM_THREADS=1','-e','OMP_NUM_THREADS=1','-e','MKL_NUM_THREADS=1',
    '--entrypoint','python',
    '--mount',"type=bind,source=$ProjectRoot,target=/opt/benchmark",
    '--mount',"type=bind,source=$HelperRoot,target=/helper,readonly",
    '--mount',"type=bind,source=$ReferenceRoot,target=/reference,readonly",
    '--mount',"type=bind,source=$OutputRoot,target=/deliver",
    '--mount',"type=volume,source=$ScratchVolume,target=/power",
    'elncrna-benchmark:20261111','/helper/run_power_native.py','--stage',$Stage,
    '--repetitions',"$repetitions",'--workers',"$Workers",'--background',"$background")
& docker @dockerArguments
if($LASTEXITCODE -ne 0){throw "Analysis container exited with code $LASTEXITCODE"}
