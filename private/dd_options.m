function o = dd_options(spec, varargin)
%DD_OPTIONS Search and evaluation options. Internal.
%   Defaults, overridden by spec.search (a struct), overridden by name-value
%   arguments. Names are not case sensitive. Unknown names raise an error.

o = struct( ...
    'Seed', 1, ...                 % one seed fixes starts and draws
    'Restarts', [], ...            % random starts ([] = 12; 4 for costly problems: Bayesian priors, rp models, rppanel models searched with the Laplace (default) or rp surrogate, 25+ parameters, rows x columns >= 600)
    'Kicks', [], ...               % perturb-and-reoptimise rounds that the best start gets ([] = 960; 60 with a panel model; 24 with Bayesian priors or rp models)
    'Method', 'auto', ...          % 'auto', 'swap', 'rowexchange', 'both' or 'exhaustive' (see README: how the search works)
    'CandidateMax', 3000, ...      % candidate tasks for row exchange (all feasible tasks if there are no more)
    'ExhaustiveMax', 2e6, ...      % largest number of designs that Method 'exhaustive' will evaluate
    'KickSize', 2, ...             % random swaps per perturbation
    'Schedule', 'halving', ...     % how the rounds are shared among the best starts: 'halving' (4, 2, 1 chains), or 'adaptive' (in batches, until two chains agree)
    'Extend', 2, ...               % Schedule 'adaptive': times the search may go on (by Kicks rounds) while the best chain still improves
    'MaxPasses', 200, ...          % passes of the local search
    'Tol', 1e-9, ...               % relative improvement that counts
    'MaxTime', Inf, ...            % seconds; when reached, the best design so far is returned
    'Parallel', 'auto', ...        % 'auto' uses an open parallel pool; true opens one; false never
    'BayesDraws', 128, ...         % prior draws during the search
    'EvalBayesDraws', 2048, ...    % prior draws for the reported values
    'ScreenDraws', 8, ...          % prior draws on which moves are ranked before full evaluation
    'ScreenTop', 4, ...            % a quarter of the moves of a column that are evaluated in full
    'FullCheck', false, ...        % evaluate all moves on all prior draws before a search stops
    'RandomDraws', 128, ...        % random-coefficient draws during the search
    'EvalRandomDraws', 1000, ...   % random-coefficient draws for the reported values
    'DrawType', 'sobol', ...       % 'sobol' or 'halton'
    'PanelSurrogate', 'laplace', ... % how rppanel models enter the first search stage: 'laplace', 'mnl' or 'rp'
    'LaplaceDraws', 32, ...        % coefficient draws of the Laplace surrogate
    'PanelPolish', [], ...          % passes of a stage on the simulated panel criterion itself ([] = 0; 3 unless PanelSurrogate is 'laplace')
    'PanelIntegration', 'importance', ... % panel information: 'importance' (draws around the mode of each choice sequence) or 'prior' (the same draws for all sequences)
    'PanelDraws', 32, ...          % draws per choice sequence during the search (importance sampling)
    'EvalPanelDraws', 128, ...     % draws per choice sequence for the reported values
    'PanelExactMax', 5000, ...     % enumerate choice sequences up to this many per respondent
    'PanelRespondents', 500, ...   % simulated respondents of the PanelPolish stage, when sequences are not enumerated
    'EvalPanelRespondents', 8000, ... % simulated respondents for the reported values
    'PanelBayesDraws', 16, ...     % prior draws used for panel evaluations
    'EvalNoiseReps', 2, ...        % panel models: repetitions of the final evaluation with independent draws, from which the noise of the reported values is estimated (0 = none; each costs one evaluation)
    'Normalize', [], ...           % scale each model by its own best value ([] = when several models)
    'Candidates', 3, ...           % best distinct designs that are blocked and fully evaluated
    'Block', true, ...             % assign blocks when spec.blocks > 1
    'BlockRestarts', 30, ...       % random starts of the blocking search (dce_block)
    'Start', [], ...               % starting design (level values, S-by-K) or a result struct
    'MxlCheck', 'report', ...      % multinomial logits only: evaluate the panel mixed logit that goes with the model on the finished design ('report'), not at all ('off'), or return only a design that identifies it ('guard')
    'MxlSpread', [0.5 0.25], ...   % spreads of that mixed logit: the larger of Rel * |prior mean| and Abs / range of the regressor
    'Checkpoint', '', ...          % file that receives the best design after every start
    'Verbose', 1);

names = fieldnames(o);
if isfield(spec, 'search') && ~isempty(spec.search)
    if ~isstruct(spec.search)
        dd_err('options:type', 'spec.search must be a struct of options.');
    end
    f = fieldnames(spec.search);
    for i = 1:numel(f)
        o = setOne(o, names, f{i}, spec.search.(f{i}));
    end
end
if mod(numel(varargin), 2) ~= 0
    dd_err('options:type', 'Options must be name-value pairs.');
end
for i = 1:2:numel(varargin)
    o = setOne(o, names, char(varargin{i}), varargin{i + 1});
end

% A count is a real, finite whole number. Inf equals its rounded value, so a test on that alone lets it through,
% and the run then fails in an allocation or does not end.
notCount = @(v, lowest) ~isnumeric(v) || ~isscalar(v) || ~isreal(v) || ~isfinite(v) || v < lowest || v ~= round(v);
if ~isempty(o.Restarts) && notCount(o.Restarts, 1)
    dd_err('options:value', 'Option Restarts must be a positive integer.');
end
intPos = {'KickSize', 'MaxPasses', 'BayesDraws', 'EvalBayesDraws', 'RandomDraws', ...
    'EvalRandomDraws', 'PanelExactMax', 'PanelBayesDraws', 'Candidates', 'BlockRestarts', ...
    'ScreenDraws', 'ScreenTop', 'PanelDraws', 'EvalPanelDraws', 'LaplaceDraws'};
for i = 1:numel(intPos)
    if notCount(o.(intPos{i}), 1)
        dd_err('options:value', 'Option %s must be a positive integer.', intPos{i});
    end
end
if ~isempty(o.Kicks) && notCount(o.Kicks, 0)
    dd_err('options:value', 'Option Kicks must be a non-negative integer.');
end
if ~isempty(o.PanelPolish) && notCount(o.PanelPolish, 0)
    dd_err('options:value', 'Option PanelPolish must be a non-negative integer.');
end
if notCount(o.PanelRespondents, 0) || notCount(o.EvalPanelRespondents, 0)
    dd_err('options:value', 'Options PanelRespondents and EvalPanelRespondents must be non-negative integers.');
end
if notCount(o.EvalNoiseReps, 0)
    dd_err('options:value', 'Option EvalNoiseReps must be a non-negative integer (0 switches the repetitions of the evaluation off).');
end
if notCount(o.Seed, 0)
    dd_err('options:value', 'Option Seed must be a non-negative integer.');
end
o.DrawType = lower(char(o.DrawType));
if ~any(strcmp(o.DrawType, {'sobol', 'halton'}))
    dd_err('options:value', 'Option DrawType must be ''sobol'' or ''halton''.');
end
if strcmp(o.DrawType, 'sobol') && ~(exist('sobolset', 'file') == 2 && license('test', 'Statistics_Toolbox'))
    % Sobol points need the Statistics and Machine Learning Toolbox. Without
    % it dd_draws uses Halton points; the options then say what was used.
    o.DrawType = 'halton';
end
o.Schedule = lower(char(o.Schedule));
if ~any(strcmp(o.Schedule, {'adaptive', 'halving'}))
    dd_err('options:value', 'Option Schedule must be ''adaptive'' or ''halving''.');
end
if notCount(o.Extend, 0)
    dd_err('options:value', 'Option Extend must be a non-negative integer.');
end
o.Method = lower(char(o.Method));
if ~any(strcmp(o.Method, {'auto', 'swap', 'rowexchange', 'both', 'exhaustive'}))
    dd_err('options:value', 'Option Method must be ''auto'', ''swap'', ''rowexchange'', ''both'' or ''exhaustive''.');
end
if notCount(o.CandidateMax, 10)
    dd_err('options:value', 'Option CandidateMax must be an integer of at least 10.');
end
o.method = o.Method;
o.PanelIntegration = lower(char(o.PanelIntegration));
if ~any(strcmp(o.PanelIntegration, {'importance', 'prior'}))
    dd_err('options:value', 'Option PanelIntegration must be ''importance'' or ''prior''.');
end
if o.PanelDraws < 16 || o.EvalPanelDraws < 16
    dd_err('options:value', 'Options PanelDraws and EvalPanelDraws must be at least 16.');
end
o.PanelSurrogate = lower(char(o.PanelSurrogate));
if ~any(strcmp(o.PanelSurrogate, {'laplace', 'mnl', 'rp'}))
    dd_err('options:value', 'Option PanelSurrogate must be ''laplace'', ''mnl'' or ''rp''.');
end
if ~(isnumeric(o.MaxTime) && isscalar(o.MaxTime) && o.MaxTime > 0)
    dd_err('options:value', 'Option MaxTime must be a positive number of seconds.');
end
if isstring(o.Parallel) && isscalar(o.Parallel)
    o.Parallel = char(o.Parallel);
end
if ischar(o.Parallel)
    o.Parallel = lower(o.Parallel);
    if ~any(strcmp(o.Parallel, {'auto', 'on', 'off'}))
        dd_err('options:value', 'Option Parallel must be ''auto'', true or false.');
    end
elseif (islogical(o.Parallel) || isnumeric(o.Parallel)) && isscalar(o.Parallel)
    o.Parallel = logical(o.Parallel);
else
    dd_err('options:value', 'Option Parallel must be ''auto'', true or false.');
end
if ~((isnumeric(o.Verbose) || islogical(o.Verbose)) && isscalar(o.Verbose))
    dd_err('options:value', 'Option Verbose must be 0 (silent), 1 (summary) or 2 (progress).');
end
if ~(ischar(o.MxlCheck) || (isstring(o.MxlCheck) && isscalar(o.MxlCheck))) || ~any(strcmpi(char(o.MxlCheck), {'report', 'off', 'guard'}))
    dd_err('options:value', 'Option MxlCheck must be ''report'', ''off'' or ''guard''.');
end
o.MxlCheck = lower(char(o.MxlCheck));
v = o.MxlSpread;
if ischar(v) || (isstring(v) && isscalar(v))
    v = str2double(regexp(strtrim(regexprep(char(v), '[\[\],;]', ' ')), '\s+', 'split'));      % from a command line: '0.5 0.25' or '[0.5, 0.25]'
end
if ~isnumeric(v) || numel(v) ~= 2 || ~isreal(v) || any(~isfinite(v(:))) || any(v(:) < 0) || ~any(v(:) > 0)
    dd_err('options:value', ['Option MxlSpread must be two non-negative numbers, not both zero: [Rel Abs], for the spreads max(Rel * |prior mean|, ' ...
        'Abs / range of the regressor).']);
end
o.MxlSpread = double(reshape(v, 1, 2));
if ~isempty(o.Checkpoint)
    folder = fileparts(char(o.Checkpoint));
    if ~isempty(folder) && ~isfolder(folder)
        dd_err('options:value', 'Option Checkpoint: the folder %s does not exist.', folder);
    end
end
o.deadline = posixtime(datetime('now')) + o.MaxTime;
end

function o = setOne(o, names, name, value)
hit = find(strcmpi(name, names));
if isempty(hit)
    dd_err('options:unknown', 'Unknown option ''%s''. Options: %s.', name, strjoin(names', ', '));
end
o.(names{hit}) = value;
end
