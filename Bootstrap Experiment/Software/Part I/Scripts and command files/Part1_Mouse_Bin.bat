
REM-------------------Bootstrap data generation: Mouse case, Bins bootstrap method

set hist=d:\Aurelien\hist_sauvegarde\hist\Debug\hist.exe
set list_mode=D:\Aurelien\data\m12707\m12707_v1.lst
set sino=H:\Bootstrap\Experiment_sinograms_500_mouse\m12707_v1
set prompt=473721838
set delay=15444999

for /L %%i in (1,1,100) do call %hist% -h 1 -d 2 -A 0 -O 0 -D 1,15,1,585,1,300,1,15,1,2685 -J %prompt%,%delay% -r 31 -s 3 -T 0 -K 0 -i "%list_mode%" -o "%sino%_%%i.scn" -l "sample-launchHist.log"

