
set sino=H:\Bootstrap\Experiment_sinograms_250_mouse\m12707_v1
set recon=c:\Program Files\Concorde Microsystems\microPET Manager\recon.exe
set command_recon=D:\Aurelien\data\command\essai_FBPFilter_mouse.uPetRecon
set image=H:\Bootstrap\Experiment_imFBPFilter_500_mouse\m12707_v1


for /L %%i in (1,1,300) do call "%recon%" -b "%command_recon%" -s "%sino%_%%i_1.scn" -i "%image%_%%i_1.img"
for /L %%i in (1,1,300) do call "%recon%" -b "%command_recon%" -s "%sino%_%%i_2.scn" -i "%image%_%%i_2.img"
