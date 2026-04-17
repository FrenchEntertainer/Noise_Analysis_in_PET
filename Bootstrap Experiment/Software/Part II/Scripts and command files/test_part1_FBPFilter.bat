

set sino=N:\STTData\Aurelien\Experiment_sinograms_500\Ge68Cylinder_v1
set recon=c:\Program Files\Concorde Microsystems\microPET Manager\recon.exe
set command_recon=M:\essai_FBPFilter.uPetRecon
set image=E:\Bootstrap_experiment\Experiment_imFBPFilter_500\GE68Cylinder_v1


for /L %%i in (1,1,200) do call "%recon%" -b "%command_recon%" -s "%sino%_%%i.scn" -i "%image%_%%i.img"

