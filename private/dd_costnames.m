function names = dd_costnames()
%DD_COSTNAMES Words that mark a coefficient or an attribute as a cost. Internal.
%   Compared with the words (runs of letters, lower case) in the name of a
%   coefficient and of the attributes it multiplies. Used for the warning on
%   the sign of a cost coefficient (dd_advice) and to find the cost
%   coefficient of the willingness to pay when spec.wtp does not name it
%   (dd_wtp).
names = {'cost', 'costs', 'price', 'prices', 'fee', 'fees', 'tax', 'taxes', 'fare', 'fares', 'rent', 'bill', 'payment', 'toll', ...
    'koszt', 'koszty', 'cena', 'ceny', 'oplata', 'oplaty', 'podatek', 'czynsz', 'bid'};
end
