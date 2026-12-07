function check_preprocess()
subject = fullfile('subjects','synthetic');
prefix = @(name) fullfile(subject,['subject_' name]);
fprintf('MATLAB %s (%s)\n',version,computer);
set(groot,'defaultFigureVisible','off');
shim = tempname;
mkdir(shim);
copyfile(fullfile(fileparts(mfilename('fullpath')),'prompt.txt'),fullfile(shim,'input.m'));
addpath(shim,'-begin');
cleanup = onCleanup(@() rmpath(shim));
pre_process_func(0,1,'synthetic',prefix('head'),prefix('brain'),prefix('skull'),prefix('scalp'),4);
clear cleanup
s = load(fullfile(subject,'synthetic_preprocessed.mat'));
assert(s.z_start == 4 && isequal([s.res_x s.res_y s.res_z],[2 1.5 3]));
assert(isequal(s.target_cluster_scalp,s.subject_scalp(:,:,4:end)));
assert(isequal(s.target_cluster_brain,s.subject_brain(:,:,4:end)));
for name = ["scalp","brain"]
    full = readmatrix(fullfile(subject,name+"-full-ijk.csv"));
    if name == "scalp"
        points = s.rcv2; mesh = s.FV2;
    else
        points = s.rcv3; mesh = s.FV3;
    end
    assert(isequal(points,full+[1 1 -2]));
    assert(all(ismember(mesh.vertices,points,'rows')));
    writematrix(mesh.vertices,fullfile(subject,name+"-vertices.csv"));
    writematrix(mesh.faces,fullfile(subject,name+"-faces.csv"));
    fprintf('%s: %d sampled points, %d hull vertices, %d faces\n',name,size(points,1),size(mesh.vertices,1),size(mesh.faces,1));
end
[d,p] = direct_search(s.FV3,[11 12 13]);
assert(abs(abs(d)-2)<1e-8 && norm(p-[11 12 11])<1e-8);
[d,p] = inverse_search(s.FV2,[11 12 11]);
assert(abs(abs(d)-2)<1e-8 && norm(p-[11 12 13])<1e-8);
fprintf('Legacy top faces: [11 12 13] <-> [11 12 11], 2 index units\n');
end
