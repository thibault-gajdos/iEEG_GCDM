% -------------------------------------------------------
% Export all Sx_*.mat files in current folder to HDF5
% -------------------------------------------------------

files = dir('S*.mat');    % all MAT files starting with "S"
pattern = '^S\d+.*\.mat$'; % S<number>*.mat

for k = 1:numel(files)

    fname = files(k).name;

    if ~regexp(fname, pattern)
        continue;  % skip files that don't match S<number>.mat
    end

    fprintf('Processing %s ...\n', fname);

    % ---- extract subject ID (S1, S2, etc.) ----
    tok = regexp(fname, '^(S\d+)', 'tokens');
    subjectID = tok{1}{1};      % e.g. "S1"
    outname = [subjectID '.h5']; % e.g. "S1.h5"

    % ---- load MAT file ----
    data = load(fname);

    if ~isfield(data, 'trials')
        warning('%s does not contain "trials". Skipping.', fname);
        continue;
    end

    tr = data.trials;

    % ---- remove previous HDF5 file if exists ----
    if exist(outname, 'file')
        delete(outname);
    end

    % -----------------------------
    % Export trial (3D)
    % -----------------------------
    h5create(outname, '/trial', size(tr.trial), 'Datatype', 'double');
    h5write(outname, '/trial', tr.trial);

    % -----------------------------
    % Export time
    % -----------------------------
    h5create(outname, '/time', size(tr.time), 'Datatype', 'double');
    h5write(outname, '/time', tr.time);

    % -----------------------------
    % Export label as true strings
    % -----------------------------
    labels = string(tr.label);  % convert cell → string array

    h5create(outname, '/label', size(labels), 'Datatype', 'string');
    h5write(outname, '/label', labels);

    % -----------------------------
    % Export trialinfo
    % -----------------------------
    h5create(outname, '/trialinfo', size(tr.trialinfo), 'Datatype', 'double');
    h5write(outname, '/trialinfo', tr.trialinfo);

    % Export CSV vectors
    outname_gc = [subjectID '_gc.csv']; % e.g. "S1_gc.h5"
    writematrix(data.good_chns(:), outname_gc);
    outname_gt = [subjectID '_gt.csv']; % e.g. "S1_gt.h5"
    writematrix(data.good_trials(:),  outname_gt);

    fprintf('  → written %s\n', outname);
end

fprintf('Done.\n');
