path='E:\Bootstrap_experiment\Experiment_sinograms_500_mouse_buvat';

D=dir(path);

for i=3:size(D)
    file_name = D(i).name;
    [aux1,name,ext,aux3]=fileparts(file_name);
    if (strcmp(ext,'.hdr'))
        [a b] = strread(name, '%s %s', 'delimiter', '.')
        splitConcordeFrames(path,a{1});
    end;
end;