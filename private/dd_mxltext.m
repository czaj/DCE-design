function L = dd_mxltext(mc)
%DD_MXLTEXT The mixed logit check in words. Internal.
%   L = DD_MXLTEXT(mc) returns the lines on result.mxlCheck (dd_mxlcheck) for
%   the report and for the sheet Notes of the workbook ({} without a check).

L = {};
if isempty(mc)
    return
end
c = mc.coefficients;
bayes = '';
if mc.priorMeansOnly
    bayes = ' (the Bayesian priors are not integrated)';
end
L{end + 1} = sprintf(['Mixed logit check: model %s as a panel mixed logit with normal coefficients, spread = max(%g x |prior mean|, %g / range of the ' ...
    'regressor), constants fixed, at the prior means%s; each respondent answers %g tasks'], mc.model, mc.spreadRule(1), mc.spreadRule(2), bayes, mc.tasksPerRespondent);
r = find(c.Spread > 0)';
L{end + 1} = ['  Spreads assumed: ' strjoin(arrayfun(@(p) sprintf('%s %.4g%s', c.Parameter{p}, c.Spread(p), ...
    ternary(strcmp(c.Rule{p}, 'minimum'), ' (minimum)', '')), r, 'UniformOutput', false), ', ')];
if mc.identified
    txt = sprintf('  Identified, D-error %.6g. Respondents for t = 1.96: ', mc.Derror);
    if ~isnan(mc.respondentsMeans)
        txt = sprintf('%s%s on every mean with a non-zero prior (weakest: %s), ', txt, dd_people(mc.respondentsMeans), mc.weakestMean);
    end
    if ~isnan(mc.respondentsSpreads)
        txt = sprintf('%s%s on every spread (weakest: %s)', txt, dd_people(mc.respondentsSpreads), mc.weakestSpread);
    end
    if ~isnan(mc.ratioToMnl)
        txt = sprintf('%s. The multinomial logit needs %s', txt, dd_people(mc.respondentsMnl));
    end
    L{end + 1} = txt;
elseif ~isempty(mc.reason)
    L{end + 1} = sprintf('  NOT IDENTIFIED by any design of this size: %s', mc.reason);
else
    L{end + 1} = sprintf('  NOT IDENTIFIED by this design%s', ternary(isempty(mc.notIdentified), '', [': no usable information on ' strjoin(mc.notIdentified, ', ')]));
end
g = mc.guard;
if ~isempty(g)
    if g.changedDesign
        L{end + 1} = sprintf(['  Guard: the best design did not identify this model; the one returned is the best of the final designs of the starts that does ' ...
            '(%d designs checked; search score %.2g%% higher)'], g.designsChecked, 100 * g.loss);
    elseif g.passed
        L{end + 1} = '  Guard: the best design identifies this model, so it was kept';
    else
        L{end + 1} = sprintf('  Guard: none of the %d design(s) checked identifies this model; the best design was returned', g.designsChecked);
    end
end
end

function v = ternary(c, a, b)
if c, v = a; else, v = b; end
end
