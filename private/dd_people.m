function s = dd_people(n)
%DD_PEOPLE A number of respondents in words that can be read: 57, 12214, 1.96 million, 5.6e+10. Internal.
if n < 1e6
    s = sprintf('%.0f', n);
elseif n < 1e9
    s = sprintf('%.3g million', n / 1e6);
else
    s = sprintf('%.2g', n);
end
end
