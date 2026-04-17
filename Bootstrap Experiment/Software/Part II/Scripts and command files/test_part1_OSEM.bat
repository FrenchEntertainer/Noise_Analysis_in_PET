
set sino=N:\STTData\Aurelien\Experiment_sinograms_500\Ge68Cylinder_v1
set recon=c:\Program Files\Concorde Microsystems\microPET Manager\recon.exe
set command_recon=D:\Aurelien\data\command\essai_OSEM.uPetRecon
set image=N:\STTData\Aurelien\Experiment_imOSEM_500\GE68Cylinder_v1



for /L %%i in (51,1,500) do call "%recon%" -b "%command_recon%" -s "%sino%_%%i.scn" -i "%image%_%%i.img"

