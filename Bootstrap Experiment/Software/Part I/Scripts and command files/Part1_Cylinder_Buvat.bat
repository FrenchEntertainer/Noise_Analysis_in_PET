
REM-------------------Bootstrap data generation: Cylinder case, Buvat's method


set hist=d:\Aurelien\hist_sauvegarde_5\hist\Debug\hist.exe
set list_mode=D:\Aurelien\data\GE68Cylinder-R4\Ge68Cylinder\GE68Cylinder_v1.lst
set sino=D:\Aurelien\data\GE68Cylinder-R4\output\Experiment_sinograms_500_buvat_original\Ge68Cylinder_v1
set prompt=43281988
set delay=2951012

for /L %%i in (0,1,500) do call %hist% -h 1 te-d 2 -A 0 -O 0 -D 1,300 -J %prompt%,%delay% -r 47 -s 3 -T 0 -K 0 -i "%list_mode%" -o "%sino%_%%i.scn" -l "sample-launchHist.log"


