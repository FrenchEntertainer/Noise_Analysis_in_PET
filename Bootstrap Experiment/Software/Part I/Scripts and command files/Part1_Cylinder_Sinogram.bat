
REM------------------Bootstrap data generation: Cylinder Case, Sinogram bootstrap method


set hist=d:\Aurelien\hist_sauvegarde_6\hist\Debug\hist.exe
set list_mode=D:\Aurelien\data\GE68Cylinder-R4\Ge68Cylinder\GE68Cylinder_v1.lst
set sino=N:\STTData\Aurelien\Experiment_sinograms_500_buvat_extreme\Ge68Cylinder_v1
set prompt=43281988
set delay=2951012

for /L %%i in (0,1,500) do call %hist% -h 1 te-d 2 -A 0 -O 0 -D 1,300 -J %prompt%,%delay% -r 47 -s 3 -T 0 -K 0 -i "%list_mode%" -o "%sino%_%%i.scn" -l "sample-launchHist.log"

