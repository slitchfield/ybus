% Converts scenario 1 of every GO Challenge 1 network with MATPOWER's psse2mpc, for the
%   ybus_powerflow cross-check (tests/go_matpower_test.rs, docs/GoParserChecklist.md, G4). Run
%   through scripts/generate-go-reference.sh.
%
% Usage: generate_go_reference.m <matpower-dir> <go-dir> <output-dir>
%
% For each <go-dir>/<...>/Network_*/scenario_1/case.raw, writes into the same relative path
%   under <output-dir>:
%   - bus.csv, gen.csv and branch.csv: psse2mpc's matrices as they are, one row per line, in
%     %.17g, which round-trips a double exactly, without a header
%   - baseMVA: the system base
%   - warnings.txt: psse2mpc's warnings, one per line
% Also writes SOURCE, recording the MATPOWER and GO directories and the versions used.

1;

function write_matrix(path, matrix)
    fid = fopen(path, 'w');
    if ~isempty(matrix)
        row_format = [strjoin(repmat({'%.17g'}, 1, size(matrix, 2)), ',') '\n'];
        fprintf(fid, row_format, matrix');
    end
    fclose(fid);
end

args = argv();
if numel(args) ~= 3
    error('usage: generate_go_reference.m <matpower-dir> <go-dir> <output-dir>');
end
[matpower_dir, go_dir, out_dir] = deal(args{1}, args{2}, args{3});
addpath(genpath(matpower_dir));

% Every network folder's first scenario, found by walking the GO directory
pending = {go_dir};
scenarios = {};
while ~isempty(pending)
    dir_path = pending{end};
    pending(end) = [];
    entries = dir(dir_path);
    for k = 1:numel(entries)
        name = entries(k).name;
        if ~entries(k).isdir || any(strcmp(name, {'.', '..'}))
            continue;
        end
        path = fullfile(dir_path, name);
        if strncmp(name, 'Network_', 8)
            if exist(fullfile(path, 'scenario_1', 'case.raw'), 'file')
                scenarios{end + 1} = fullfile(path, 'scenario_1');
            end
        else
            pending{end + 1} = path;
        end
    end
end
scenarios = sort(scenarios);
if isempty(scenarios)
    error('no Network_*/scenario_1/case.raw under %s', go_dir);
end

for k = 1:numel(scenarios)
    scenario = scenarios{k};
    relative = scenario(numel(go_dir) + 2:end);
    target = fullfile(out_dir, relative);
    mkdir(target);
    [mpc, warnings] = psse2mpc(fullfile(scenario, 'case.raw'), 0);
    write_matrix(fullfile(target, 'bus.csv'), mpc.bus);
    write_matrix(fullfile(target, 'gen.csv'), mpc.gen);
    write_matrix(fullfile(target, 'branch.csv'), mpc.branch);
    fid = fopen(fullfile(target, 'baseMVA'), 'w');
    fprintf(fid, '%.17g\n', mpc.baseMVA);
    fclose(fid);
    fid = fopen(fullfile(target, 'warnings.txt'), 'w');
    fprintf(fid, '%s\n', warnings{:});
    fclose(fid);
    printf('converted %s\n', relative);
end

% Where the data came from, so the tests can tell when the output is stale
fid = fopen(fullfile(out_dir, 'SOURCE'), 'w');
fprintf(fid, 'source %s\ngo %s\nMATPOWER %s\nOctave %s\n', matpower_dir, go_dir, mpver, ...
    OCTAVE_VERSION);
fclose(fid);

printf('converted %d scenarios into %s\n', numel(scenarios), out_dir);
