function summary = dce_cli(specFile, outFolder, varargin)
%DCE_CLI Generate (or evaluate) a design from a file and write all outputs.
%
%   DCE_CLI(specFile, outFolder) reads a specification (.json, or an Ngene
%   .ngs script), runs dce_design, writes every output of dce_export into
%   outFolder, says where each file was saved (one line per file, as
%   dce_export prints them; the workbook comes last, "Results saved to: ...")
%   and prints, as the last line, JSON that starts with DCE_RESULT, e.g.
%
%     DCE_RESULT {"ok":true,"name":"wave2","objective":0.0862,...}
%
%   For every model it holds the D-error, the A-error, the S-error (sample
%   size, with the weakest coefficient) and, when a cost coefficient is known,
%   the C-error and the willingness-to-pay ratios (wtp). With Bayesian priors
%   Serror and Cerror are medians over the prior draws unless one of them is
%   the criterion of the model (SerrorStat, CerrorStat say which statistic);
%   SerrorAtPriorMeans and CerrorAtPriorMeans are next to them.
%   For a specification with multinomial logits only, mxlCheck says whether the
%   design also identifies the panel mixed logit that goes with the model and
%   how many respondents its means and spreads need (options 'MxlCheck' and
%   'MxlSpread' of dce_design).
%   Its field files holds the full paths of the files written. On failure it
%   prints DCE_RESULT {"ok":false,"error":"dce:spec:...","message":"..."}
%   and rethrows, so that  matlab -batch  exits with a non-zero status. Output
%   files that exist already are an error (dce:export:exists) before the
%   search starts, unless 'Overwrite' is true. This is the entry point meant
%   for scripts and AI agents:
%
%     matlab -batch "addpath('<toolbox>'); dce_cli('spec.json','out')"
%
%   DCE_CLI(specFile, outFolder, 'Evaluate', designFile) evaluates an existing
%   design (.csv, .xlsx or .ngd) instead of searching.
%
%   DCE_CLI(specFile, outFolder, 'Update', estimatesFile, 'Start', designFile)
%   updates a design after a pilot (see dce_update): the estimates in
%   estimatesFile (.json, .csv, .xlsx or .mat) become the priors, the old
%   design in designFile is evaluated under them, and a new design is searched
%   with the old cards as one of the starts. The files written are those of
%   the new design (of the old one when the search finds nothing better), with
%   <name>_spec.json, the updated specification, and <name>_update.txt, the
%   summary of dce_update; DCE_RESULT has the field update with the priors
%   before and after and the comparison of the two designs. The options
%   'Model', 'Priors', 'SEMultiplier', 'Correlated', 'Map', 'Partial',
%   'MaxEffect', 'Field' and 'Search' are those of dce_update.
%
%   DCE_CLI(..., 'Simulate', true) also simulates the survey with dce_simulate
%   (options 'Respondents', 'Replications', 'Cost', 'Estimate', 'Draws',
%   'StartValues', 'Truth', 'Data' and 'Model') and puts the result under
%   simulation: which model was estimated ('mnl', or 'mxl' with 'Estimate',
%   'mxl': the mixed logit of the specification itself), for every parameter
%   the bias, standard error and power, and with 'Cost' the willingness to
%   pay. 'Truth' is the file of a second specification whose priors are the
%   true values. 'Data', true writes the choices of the first replication to
%   <name>_simulated.csv (files.simulated). 'Model' (name or number) is the
%   model that generates the choices; together with 'Update' it is the model
%   of the update, and the model of the simulation is then 'SimModel'. A
%   'Seed' given in the call is the seed of the design and of the simulation.
%
%   DCE_CLI(specFile, '', 'Check', true) only checks the specification (see
%   dce_check) and writes nothing. DCE_RESULT then holds how the specification
%   is read: the design columns, for every model the coefficients with their
%   level, base level and prior and one sentence on each (reading), the notes,
%   the advice and, under warnings, the advice that points to a likely error.
%   Run it before the search and show the reading to the researcher.
%   Other name-value options are passed to dce_design / dce_evaluate, and
%   'Name' and 'Overwrite' to dce_export. 'Verbose' is 0 unless given: 1 also
%   prints the report, 2 also a line after each stage of the search (useful
%   in long runs); DCE_RESULT stays the last line.
%
%   See also dce_check, dce_design, dce_evaluate, dce_simulate, dce_update,
%   dce_export.

try
    if mod(numel(varargin), 2) ~= 0
        error('dce:options:pairs', 'Options must be name-value pairs.');
    end
    evalFile = '';
    simulate = false;
    simArgs = {};
    simPar = {};
    simSeed = {};
    simModel = {};
    simData = false;
    modelArg = {};
    checkOnly = false;
    exportArgs = {};
    updFile = [];
    updArgs = {};
    oldDesign = [];
    given = struct('name', '', 'overwrite', false);
    keep = true(1, numel(varargin));
    for i = 1:2:numel(varargin)
        switch lower(char(varargin{i}))
            case 'evaluate'
                evalFile = char(varargin{i + 1});
                if isempty(evalFile)
                    error('dce:options:value', 'Option Evaluate needs the name of a design file; it is empty.');
                end
                keep([i i + 1]) = false;
            case 'update'
                updFile = varargin{i + 1};
                if isempty(updFile)
                    error('dce:options:value', 'Option Update needs the file with the estimates of the pilot; it is empty.');
                end
                keep([i i + 1]) = false;
            case 'model'
                modelArg = varargin(i:i + 1);       % of the update, or of the simulation when there is no update (decided below)
                keep([i i + 1]) = false;
            case 'simmodel'
                simModel = {'Model', varargin{i + 1}};
                keep([i i + 1]) = false;
            case {'priors', 'semultiplier', 'correlated', 'map', 'partial', 'maxeffect', 'field', 'search'}
                updArgs = [updArgs varargin(i:i + 1)]; %#ok<AGROW>
                keep([i i + 1]) = false;
            case 'check'
                checkOnly = flagValue(varargin{i + 1}, 'Check');
                keep([i i + 1]) = false;
            case 'simulate'
                simulate = flagValue(varargin{i + 1}, 'Simulate');
                keep([i i + 1]) = false;
            case {'respondents', 'replications', 'cost', 'estimate', 'draws', 'startvalues', 'truth'}
                simArgs = [simArgs varargin(i:i + 1)]; %#ok<AGROW>
                keep([i i + 1]) = false;
            case 'data'
                simData = flagValue(varargin{i + 1}, 'Data');
                simArgs = [simArgs {'Data', simData}]; %#ok<AGROW>
                keep([i i + 1]) = false;
            case 'parallel'
                simPar = varargin(i:i + 1);      % for the search and for the simulation
            case 'seed'
                simSeed = varargin(i:i + 1);     % for the design and for the simulation
            case {'name', 'overwrite'}
                exportArgs = [exportArgs varargin(i:i + 1)]; %#ok<AGROW>
                given.(lower(char(varargin{i}))) = varargin{i + 1};
                keep([i i + 1]) = false;
        end
    end
    args = varargin(keep);
    if ~((islogical(given.overwrite) || isnumeric(given.overwrite)) && isscalar(given.overwrite))
        error('dce:options:value', 'Option Overwrite must be true or false.');
    end
    spec = dd_readspec(specFile);
    if ~isempty(modelArg)
        % Model names the model of the update; without an update it names the model of the simulation
        if ~isempty(updFile)
            updArgs = [updArgs modelArg];
        elseif simulate && isempty(simModel)
            simModel = modelArg;
        elseif simulate
            error('dce:options:value', ['Model and SimModel both name the model of the simulation: give one of them. (Together with ''Update'', ' ...
                'Model is the model of the update and SimModel the model of the simulation.)']);
        else
            error('dce:options:value', ['Option Model needs ''Update'' with the file of the estimates (it then names the model of the update) ' ...
                'or ''Simulate'', true (it then names the model that generates the choices).']);
        end
    end
    if ~simulate && (~isempty(simArgs) || ~isempty(simModel))
        error('dce:options:value', 'Respondents, Replications, Cost, Estimate, Draws, StartValues, Truth, Data and SimModel require Simulate=true.');
    end
    if isempty(updFile) && ~isempty(updArgs)
        error('dce:options:value', 'Option %s belongs to an update after a pilot: it requires ''Update'' with the file of the estimates.', char(updArgs{1}));
    end
    if ~isempty(updFile)
        if checkOnly
            error('dce:options:value', 'Check must be used on its own.');
        end
        if ~isempty(evalFile)
            error('dce:options:value', 'Update and Evaluate cannot be combined: an update evaluates the old design given in ''Start''.');
        end
        % the old cards: evaluated under the new priors and used as a start
        hit = find(strcmpi(args(1:2:end), 'Start'));
        if ~isempty(hit)
            oldDesign = args{2 * hit(end)};
            args([2 * hit - 1, 2 * hit]) = [];
        end
    end
    if checkOnly
        if simulate || ~isempty(evalFile) || ~isempty(args) || ~isempty(exportArgs)
            error('dce:options:value', 'Check must be used on its own.');
        end
        summary = checkSummary(spec);
        fprintf('DCE_RESULT %s\n', dd_asciijson(summary));
        if nargout == 0
            clear summary
        end
        return
    end
    if ~given.overwrite
        % dce_export does not replace files: look for them now, not after the search
        stem = char(given.name);
        if isempty(stem)
            stem = 'design';
            if isfield(spec, 'name') && ~isempty(spec.name)
                stem = regexprep(char(spec.name), '[^A-Za-z0-9_\-]', '_');
            end
        end
        dd_checkfree(dd_fullpath(outFolder), stem, {'csv', 'xlsx', 'json', 'mat', 'txt'});
    end
    simFile = '';
    if simulate && simData
        % the simulated choices: one more file, looked for before the search as well
        simFile = fullfile(dd_fullpath(outFolder), [fileStem(given.name, spec) '_simulated.csv']);
        if isfile(simFile) && ~given.overwrite
            error('dce:export:exists', '%s already exists. Choose another Name or folder, or set Overwrite to true.', simFile);
        end
    end
    up = [];
    if ~isempty(updFile)
        % update after a pilot: two more files, looked for before the search as well
        stem = fileStem(given.name, spec);
        extra = struct('spec', fullfile(dd_fullpath(outFolder), [stem '_spec.json']), 'update', fullfile(dd_fullpath(outFolder), [stem '_update.txt']));
        fe = struct2cell(extra);
        for i = 1:numel(fe)
            if isfile(fe{i}) && ~given.overwrite
                error('dce:export:exists', '%s already exists. Choose another Name or folder, or set Overwrite to true.', fe{i});
            end
        end
        up = dce_update(spec, updFile, oldDesign, updArgs{:}, 'Verbose', 0, args{:});
        r = up.new;
        if isempty(r), r = up.old; end
        if isempty(r)
            error('dce:options:value', 'With ''Search'' false an update needs the old design in ''Start'': there is nothing to evaluate.');
        end
    elseif isempty(evalFile)
        r = dce_design(spec, 'Verbose', 0, args{:});
    else
        r = dce_evaluate(spec, evalFile, 'Verbose', 0, args{:});
    end
    if simulate
        sim = dce_simulate(r, simArgs{:}, simModel{:}, simSeed{:}, simPar{:}, 'Verbose', 0);
        if ~isempty(simFile)
            if ~isfolder(dd_fullpath(outFolder)), mkdir(dd_fullpath(outFolder)); end
            writetable(sim.data, simFile);
            dd_saved('Simulated choices', simFile);
        end
    end
    if ~isempty(up)
        if ~isfolder(dd_fullpath(outFolder)), mkdir(dd_fullpath(outFolder)); end
        sp = up.spec;
        if isfield(sp, 'source'), sp = rmfield(sp, 'source'); end          % the file it was read from; this is a new file
        if isfield(sp, 'start') && ~(ischar(sp.start) || isstring(sp.start)), sp = rmfield(sp, 'start'); end
        writeText(extra.spec, jsonencode(sp, 'PrettyPrint', true));
        writeText(extra.update, up.text);
        dd_saved('Updated specification', extra.spec);
        dd_saved('Summary of the update', extra.update);
    end
    files = dce_export(r, outFolder, exportArgs{:});
    if ~isempty(up)
        files.spec = extra.spec;
        files.update = extra.update;
    end
    if ~isempty(simFile)
        files.simulated = simFile;
    end
    summary = struct('ok', true, 'name', r.name, 'rows', r.rows, 'blocks', max(r.blocks), ...
        'criterion', r.criterion, 'objective', r.objective, ...
        'models', {arrayfun(@modelSummary, r.models)}, ...
        'constraintsOK', r.checks.constraintsOK, 'duplicateTasks', numel(r.checks.duplicateTasks), ...
        'frequenciesOK', r.checks.frequenciesOK, 'seed', r.seed, 'specHash', r.specHash, ...
        'notes', {r.notes}, 'files', files);
    summary.advice = arrayfun(@(a) sprintf('%s (%s): %s', a.topic, a.level, a.text), r.advice, 'UniformOutput', false);
    summary.warnings = arrayfun(@(a) a.text, r.advice(strcmp({r.advice.level}, 'warning')), 'UniformOutput', false);
    if isfield(r, 'sampleSize') && ~isempty(r.sampleSize)
        summary.sampleSize = r.sampleSize;
    end
    if ~isempty(r.mxlCheck)
        x = r.mxlCheck;
        summary.mxlCheck = struct('identified', x.identified, 'respondentsMeans', x.respondentsMeans, 'respondentsSpreads', x.respondentsSpreads, ...
            'weakestSpread', x.weakestSpread, 'respondentsMnl', x.respondentsMnl, 'ratioToMnl', x.ratioToMnl);
        if ~x.identified
            summary.mxlCheck.notIdentified = x.notIdentified;
            summary.mxlCheck.reason = x.reason;
        end
        if ~isempty(x.guard)
            summary.mxlCheck.guard = x.guard;
        end
    end
    if ~isempty(up)
        % the fields above describe the design to field: the new one, or the old cards when they were kept
        summary.update = struct('models', {up.models}, 'priors', up.priors, 'correlated', up.correlated, 'seMultiplier', up.seMultiplier, ...
            'coefficients', table2struct(up.coefficients), 'comparison', up.comparison, 'oldDesignUsedAsStart', up.startUsed, ...
            'oldDesignKept', up.kept, 'notes', {up.notes});
    end
    if ~isempty(r.search) && isfield(r.search, 'starts')
        summary.seconds = r.search.seconds;
        summary.evaluatedScore = r.search.evaluatedScore;
        summary.evaluationReference = r.search.evaluationReference;
        summary.starts = r.search.starts;
        summary.method = r.search.method;
    elseif ~isempty(r.search) && isfield(r.search, 'construction')
        summary.construction = r.search.construction;
    end
    if simulate
        summary.simulation = struct('model', sim.model, 'estimated', sim.estimated, 'respondents', sim.respondents, 'replications', sim.replications, ...
            'converged', sim.converged, 'parameters', table2struct(sim.parameters), 'wtp', table2struct(sim.wtp), 'notes', {sim.notes});
    end
    if simulate
        summary.simulation.successfulFits = sim.successfulFits;
        summary.simulation.seed = sim.seed;
    end
    if simulate && isfield(sim, 'costNotNegative')
        summary.simulation.costNotNegative = sim.costNotNegative;
    end
    if simulate && isfield(sim, 'estimation')
        e = sim.estimation;
        summary.simulation.estimation = struct('method', e.method, 'draws', e.draws, 'drawSets', e.drawSets, 'drawType', e.drawType, ...
            'startValues', e.startValues, 'effectiveDraws', e.effectiveDraws, 'failures', e.failures, 'spreadAtZero', table2struct(e.spreadAtZero));
    end
    if ~isempty(r.blocking)
        summary.blockBalancePsi = r.blocking.Psi;
        summary.levelsAbsentFromABlock = r.blocking.absentLevels;
    end
    fprintf('DCE_RESULT %s\n', dd_asciijson(summary));
catch err
    summary = struct('ok', false, 'error', err.identifier, 'message', err.message);
    fprintf('DCE_RESULT %s\n', dd_asciijson(summary));
    rethrow(err);
end
if nargout == 0
    clear summary
end
end

function s = checkSummary(spec)
% What dce_check finds, as one struct for the DCE_RESULT line.
info = dce_check(spec);
s = struct('ok', true, 'mode', 'check', 'name', info.name, 'rows', info.rows, 'blocks', info.blocks, ...
    'alternatives', {info.alternatives}, 'columns', table2struct(info.columns), 'fixed', {info.fixed}, 'models', {{}}, ...
    'reject', {info.reject}, 'require', {info.require}, 'dominancePairs', {info.dominancePairs}, ...
    'feasibleShare', info.feasibleShare, 'specHash', info.specHash, 'notes', {info.notes});
for m = 1:numel(info.models)
    mm = info.models{m};
    s.models{m} = struct('name', mm.name, 'type', mm.type, 'stat', mm.stat, 'weight', mm.weight, 'criterion', mm.criterion, ...
        'coefficients', table2struct(mm.coefficients), 'reading', {mm.reading}, 'costCoefficient', mm.costCoefficient, 'wtp', {mm.wtp});
    if isfield(mm, 'priorCorrelation')
        s.models{m}.priorCorrelation = mm.priorCorrelation;      % correlated normal prior (priorCovariance)
    end
end
s.advice = arrayfun(@(a) sprintf('%s (%s): %s', a.topic, a.level, a.text), info.advice, 'UniformOutput', false);
s.warnings = arrayfun(@(a) a.text, info.advice(strcmp({info.advice.level}, 'warning')), 'UniformOutput', false);
end

function stem = fileStem(name, spec)
% Stem of the names of the files that dce_export writes.
stem = char(name);
if isempty(stem)
    stem = 'design';
    if isfield(spec, 'name') && ~isempty(spec.name)
        stem = regexprep(char(spec.name), '[^A-Za-z0-9_\-]', '_');
    end
end
end

function writeText(file, txt)
[fid, message] = fopen(file, 'w', 'n', 'UTF-8');
if fid < 0
    error('dce:export:write', 'Cannot write %s: %s', file, message);
end
closeFile = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', txt);
end

function tf = flagValue(v, name)
% A switch of the command line: true or false, or the numbers 1 and 0 (as a caller without logicals writes them).
% Other numbers are not taken for true: they are as a rule a value meant for another option.
if ~((islogical(v) || isnumeric(v)) && isscalar(v) && isreal(v) && (v == 0 || v == 1))
    error('dce:options:value', 'Option %s must be true or false.', name);
end
tf = logical(v);
end

function s = modelSummary(m)
% One model for the DCE_RESULT line: the statistic over the prior draws, the criteria, the willingness to pay when
% a cost coefficient is known, and the noise of a simulated panel criterion.
s = struct('name', m.name, 'type', m.type, 'criterion', m.criterionName, 'stat', m.stat, 'Derror', m.Derror, 'DerrorAtPriorMeans', m.DerrorFixed, ...
    'Aerror', m.Aerror, 'Serror', m.Serror, 'SerrorAtPriorMeans', m.SerrorFixed, 'SerrorStat', m.SerrorStat, 'weakest', m.Sweakest, 'Cerror', m.Cerror, ...
    'CerrorAtPriorMeans', m.CerrorFixed, 'CerrorStat', m.CerrorStat, 'costCoefficient', m.costCoefficient, 'wtp', [], ...
    'identified', m.identified, 'simulationSE', simSE(m, 'se'), 'simulationSEInterval', simSE(m, 'seInterval'), ...
    'simulationSEAtPriorMeans', simSE(m, 'seFixed'), 'simulationSEEvaluations', simSE(m, 'n'));
if ~isempty(m.wtp)
    s.wtp = table2struct(m.wtp(:, {'Ratio', 'Value', 'SE', 'Replications', 'SEatSerror'}));
end
end

function v = simSE(m, what)
% Noise of a simulated panel criterion: the relative standard deviation of one
% evaluation ('se'), its 95% interval, the figure at the prior means and the
% number of evaluations that were made for it ([] for models without it). When
% one of these evaluations is not finite there is no figure, only the number.
v = [];
if isfield(m, 'panelIntegration') && ~isempty(m.panelIntegration) && isfield(m.panelIntegration, 'seMethod') && ...
        strcmp(m.panelIntegration.seMethod, 'repetitions') && (strcmp(what, 'n') || isfinite(m.panelIntegration.se))
    if strcmp(what, 'n')
        v = m.panelIntegration.repetitions.evaluations;
    else
        v = m.panelIntegration.(what);
    end
end
end
