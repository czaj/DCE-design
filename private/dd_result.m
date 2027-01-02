function R = dd_result(C, D, y, o, meas)
%DD_RESULT Assemble the result structure of a design. Internal.
%   Rows are sorted by block. meas is the output of dd_measures for (D, y).

S = size(D, 1);
if isempty(y)
    y = ones(S, 1);
end
V = zeros(S, C.K);
for k = 1:C.K
    V(:, k) = C.LV{k}(D(:, k));
end
vn = matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(strrep(C.colName, '.', '_')), {'Task', 'Block'});
T = array2table([(1:S)' y V], 'VariableNames', [{'Task', 'Block'}, vn]);

R = struct();
R.name = C.name;
R.toolbox = ['DCE-design ' C.version];
R.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
R.specHash = C.hash;
R.seed = o.Seed;
% The settings of the integration behind the reported values, also where they were options of the call and are
% not in the specification: with the seed they are what dce_simulate needs to predict the same standard errors.
R.evaluationOptions = struct();
for name = {'DrawType', 'EvalRandomDraws', 'EvalPanelDraws', 'EvalPanelRespondents', 'PanelIntegration', 'PanelExactMax'}
    R.evaluationOptions.(name{1}) = o.(name{1});
end
R.design = T;
R.columns = C.colName;
R.levels = D;
R.blocks = y;
R.rows = S;
R.alternatives = C.altNames;
R.criterion = strjoin(unique({C.model.crit}, 'stable'), '+');      % one letter, or several when the models have criteria of their own
R.weights = C.w';
R.objective = meas.objective;
R.models = meas.models;
R.probabilities = meas.probabilities;
R.meanShare = meas.meanShare;
R.utilityBalance = meas.utilityBalance;
R.maxProbability = meas.maxProbability;
R.levelCounts = meas.levelCounts;
R.correlations = meas.correlations;
R.checks = meas.checks;
% respondents for a t-ratio of 1.96 on every parameter of the criterion that has a non-zero prior
nb = max(y);
R.sampleSize = struct('model', {}, 'replications', {}, 'respondents', {}, 'tasksPerRespondent', {}, 'weakest', {});
for m = 1:numel(meas.models)
    r = meas.models(m);
    se = r.Sestimate;
    se(~r.inCriterion) = NaN;
    if ~any(isfinite(se))
        continue
    end
    [w, iw] = max(se);
    k = nb;
    if strcmp(r.type, 'rppanel') && strcmp(C.panelUnit, 'design')
        k = 1;                      % one replication is one respondent who answers every row
    end
    R.sampleSize(end + 1) = struct('model', r.name, 'replications', w, 'respondents', ceil(w * k - 1e-9), ...
        'tasksPerRespondent', S / k, 'weakest', r.parameters{iw});
end
R.mxlCheck = [];                % the panel mixed logit that goes with a multinomial logit (dd_mxlcheck): filled in by the callers
R.blocking = [];
R.search = [];
R.advice = [];
R.notes = C.notes(:);
for m = 1:numel(meas.models)
    r = meas.models(m);
    if strcmp(r.type, 'rppanel') && C.model(m).Pr == 0
        R.notes{end + 1, 1} = sprintf(['Model %s is a panel mixed logit without random coefficients: there is nothing to integrate over, so its ' ...
            'information is that of a multinomial logit and the option PanelIntegration has no effect (panelIntegration.integration reads ' ...
            '''prior'' whatever was asked for).'], r.name);
    end
    if ~r.identified
        % a prior in the wrong unit makes choices certain, and then nothing is identified: say so, with the size and the task
        why = dd_certain(C.model(m), D);
        if ~isempty(why)
            R.notes{end + 1, 1} = sprintf('Model %s is not identified by this design at the prior means. %s', r.name, why);
        end
    end
end
R.spec = C.spec;
end
