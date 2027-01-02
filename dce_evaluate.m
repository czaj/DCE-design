function result = dce_evaluate(spec, design, varargin)
%DCE_EVALUATE Evaluate an existing design under a specification.
%
%   result = DCE_EVALUATE(spec, design) computes for a given design everything
%   that dce_design reports: D-error, A-error, S-error and (when a cost
%   coefficient is declared in spec.wtp or found by its name) C-error and
%   willingness to pay of every model (at the prior means and over the prior
%   draws), information and covariance matrices,
%   standard errors and S-estimates for one replication, predicted choice
%   shares, level counts, correlations, and whether the design satisfies the
%   constraints of spec. Nothing is searched.
%
%   spec    a struct, a .json file or an Ngene .ngs script (see dce_design).
%   design  level values, one row per choice task:
%           - a numeric matrix with the columns in the order of
%             result.columns (scenario variables first, then the attributes of
%             each alternative in the order of spec.attributes), or
%           - a table with variables named 'alt_attr' (or 'alt.attr'), and a
%             scenario variable by its own name (or as 'alt.attr' in every
%             alternative, as in a design saved by Ngene); a variable 'Block'
%             is used as the blocking; others are ignored, or
%           - a result struct of dce_design, or a .csv / .xlsx / .ngd file.
%
%   Options (name-value, as in dce_design): 'Blocks' (vector), 'Seed',
%   'EvalBayesDraws', 'EvalRandomDraws', 'EvalPanelDraws',
%   'EvalPanelRespondents', 'PanelBayesDraws', 'PanelIntegration',
%   'PanelExactMax', 'EvalNoiseReps', 'DrawType', 'MxlCheck', 'MxlSpread',
%   'Verbose' ('MxlCheck', 'guard' does here what 'report' does). The options of
%   the search are accepted and have no effect here. spec.rows is replaced by
%   the number of rows of the design.
%
%   The criterion of a panel mixed logit model is simulated, so its value
%   moves with 'Seed'. The evaluation is therefore repeated 'EvalNoiseReps'
%   times (default 2) with independent draws, and
%   result.models(m).panelIntegration says how much one evaluation moves: se
%   is the relative standard deviation of the reported criterion, seInterval
%   its 95% interval, seFixed the figure at the prior means, repetitions the
%   values behind them. The reported values stay those of 'Seed'. Every
%   repetition costs one more evaluation of the panel models; 0 switches them
%   off, and more of them narrow the interval (2: 0.52 to 6.3 times the
%   figure, 4: 0.60 to 2.9, 9: 0.69 to 1.8). Compare designs on the same seed
%   and the same numbers of draws: designs that differ in a few levels then
%   share nearly all of this noise, designs with little in common much
%   less.
%
%   Use it to compare designs under the same priors, to check a design made
%   elsewhere (for example in Ngene), or to re-evaluate a fielded design under
%   updated priors.
%
%   See also dce_design, dce_simulate, dce_update, dce_block, dce_report.

spec = dd_readspec(spec);
blocks = [];
if mod(numel(varargin), 2) ~= 0
    dd_err('options:type', 'Options must be name-value pairs.');
end
keep = true(1, numel(varargin));
for i = 1:2:numel(varargin)
    if strcmpi(char(varargin{i}), 'Blocks')
        blocks = varargin{i + 1};
        keep([i i + 1]) = false;
    end
end
varargin = varargin(keep);

if ischar(design) || (isstring(design) && isscalar(design))
    file = char(design);
    if exist(file, 'file') ~= 2
        dd_err('design:file', 'Design file not found: %s', file);
    end
    [~, ~, ext] = fileparts(file);
    if strcmpi(ext, '.ngd')
        design = dce_readngd(file);
    else
        design = readtable(file, 'VariableNamingRule', 'preserve');
    end
elseif isstruct(design) && isfield(design, 'design')
    design = design.design;
end
if istable(design) && isempty(blocks)
    hit = find(strcmpi(design.Properties.VariableNames, 'Block'), 1);
    if ~isempty(hit)
        blocks = design{:, hit};
    end
end
S = size(design, 1);
spec.rows = S;
requestedBlocks = [];
sizes = [];
if isfield(spec,'blocks'), requestedBlocks = spec.blocks; end
if ~isempty(blocks)
    if ~isnumeric(blocks) || ~isreal(blocks) || ~isvector(blocks) || any(~isfinite(blocks))
        dd_err('design:blocks', 'Block labels must be a vector of finite numeric values.');
    end
    blocks = double(blocks(:));
    if numel(blocks) ~= S
        dd_err('design:blocks', 'Blocks must have one entry per row of the design (%d).', S);
    end
    [~, ~, blocks] = unique(blocks);
    if max(blocks) > 1
        spec.blocks = max(blocks);
    elseif isfield(spec, 'blocks') && ~isequal(spec.blocks, 1)
        % one block is no blocking: the specification stays what it is without block labels
        % (a Block column of ones, as in an exported design, must not change the specification and its hash)
        spec = rmfield(spec, 'blocks');
    end
    sizes = accumarray(blocks, 1);
elseif isfield(spec, 'blocks')
    spec = rmfield(spec, 'blocks');
end
% Report violations even if the supplied design has too few rows to meet the bounds.
C = dd_compile(spec, true, sizes);
panelByBlock = strcmp(C.panelUnit,'block') && any(strcmp({C.model.type},'rppanel'));
if ~isempty(requestedBlocks) && requestedBlocks > 1 && panelByBlock && isempty(blocks)
    dd_err('design:blocks', 'This panel specification assigns one block per respondent. Supply a Block column or the Blocks vector.');
end
o = dd_options(C.spec, varargin{:});
D = dd_tolevels(C, design, 'The design');
meas = dd_measures(C, D, blocks, o);
meas = dd_evalnoise(C, D, blocks, o, meas);
result = dd_result(C, D, blocks, o, meas);
if ~result.checks.frequenciesOK
    result.notes{end + 1} = 'Observed level frequencies are outside the specification bounds; compare levelCounts with the specified frequencies.';
end
if panelByBlock && isempty(blocks)
    result.notes{end + 1} = 'Panel mixed logit: no blocks were given, so a respondent is assumed to answer every row.';
end
if ~isempty(blocks) && ~isempty(requestedBlocks) && requestedBlocks ~= max(blocks)
    result.notes{end+1} = sprintf('The file has %d block(s); the specification requested %d. Evaluation uses the block labels in the file.',max(blocks),requestedBlocks);
end
result.mxlCheck = dd_mxlcheck(C, result.levels, result.blocks, o);
result.advice = dd_advice(C, result);
if o.Verbose >= 1
    dce_report(result);
end
end
