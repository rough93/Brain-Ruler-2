function check_legacy_search(folder)
% Run from the repository root with this harness directory on the MATLAB path.
scalp.vertices = readmatrix(fullfile(folder,'scalp-vertices.csv'));
scalp.faces = readmatrix(fullfile(folder,'scalp-faces.csv'));
pial.vertices = readmatrix(fullfile(folder,'pial-vertices.csv'));
pial.faces = readmatrix(fullfile(folder,'pial-faces.csv'));
cases = readmatrix(fullfile(folder,'cases.csv'));
for k = 1:size(cases,1)
    fig = figure('Visible','off');
    cleanup = onCleanup(@() close(fig));
    if k == 2
        [distance, endpoint] = inverse_search(scalp,cases(k,1:3));
    else
        [distance, endpoint] = direct_search(pial,cases(k,1:3));
    end
    actual = [endpoint(:).' abs(distance)];
    assert(all(abs(actual - cases(k,4:7)) <= 1e-8), 'Search parity case %d failed', k);
    fprintf('Case %d: XYZ and distance (mm): %.10g %.10g %.10g %.10g\n', k, actual);
    clear cleanup
end
end
