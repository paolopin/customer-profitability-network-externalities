function [results, accounts] = simulation01()
% SIMULATION01  Compare spending limits in the baseline markets.
%    [results, accounts] = simulation01()
%
%    Section 5.1 and Table 3. The five-customer check uses Table 2.
%    results contains ten rows for two pricing policies and five rules.
%    accounts gives one row per customer per market (5,000 rows).
%    Prefixes U_ and I_ denote uniform and individualized pricing.
%    Subtract *_margin from *_fixed to get the spillover S_i.
%    Subtract *_delta from *_fixed to get the repricing gain R_i.
%    SurplusLostPct has the same meaning as GainLostPct in the other files.
%    Both tables stay in memory. No files are written.

% Base MATLAB R2026a. Each full run restores the caller's random stream.
% The seed fixes links and preferences. We integrate retention costs exactly.

seed = 202612;
B = 500; n = 10; kMax = 3;
oldState = rng;
restoreState = onCleanup(@() rng(oldState)); %#ok<NASGU>
rng(seed,'twister');
% A column is one market. Include diagonal draws, then discard self-links.
% Generating all draws here keeps results independent of the order of solves.
u = rand(n+n*n,B);
checkExample();
[sets,W] = coalitions(n);
limits = zeros(B*n,12);
for b = 1:B
    alpha = 1.5 + u(1:n,b);
    links = double(reshape(u(n+1:end,b),n,n) < 0.30);
    links(1:n+1:end) = 0;
    d = max([1; sum(links,2); sum(links,1)']);
    G = (0.7/d)*links;
    % H x = alpha - p (eq:demand), beta = 2 I and marginal cost c = 0.
    % Both pricing policies use exactly the same customers and links.
    [U,I] = market(alpha,2*eye(n)-G,sets,W);
    rows = (b-1)*n+(1:n);
    limits(rows,:) = [b*ones(n,1),(1:n)',U,I];
end
% Check the cost support before applying the loss formula.
Y = limits(:,3:end);
assert(all(isfinite(Y(:))) && min(Y(:))>=0 && max(Y(:))<=kMax, ...
    'The support condition of eq:reconcileloss failed.');
results = [summarize(Y(:,1:5),n,kMax,"Uniform"); ...
           summarize(Y(:,6:10),n,kMax,"Individualized")];
% Independent numerical benchmarks for Section 5.1, computed in Python.
% Columns are error percentage, mean currency loss and percentage of gain
% lost. The first five rows are uniform, the next five individualized.
% This check only diagnoses differences. It never changes the results.
if seed == 202612 && B == 500 && n == 10 && kMax == 3
    expected = [
        4.3873433920447  0.0038884083749509  3.9074345191121;
        4.3854733875343  0.0034705705577936  3.4875522041092;
        4.3853621762902  0.0030501496911428  3.0650742006441;
        0.04200876837644  5.6107795282178e-07  0.00056382333061821;
        0  0  0;
        4.556121868165  0.0041409539499025  3.9872515442314;
        4.5495711141055  0.0036863143962048  3.5494871342716;
        4.5495711141054  0.0032673753991003  3.146098160776;
        0.12182490190309  3.1946045487735e-06  0.0030760283921066;
        0  0  0;
    ];
    actual = results{:,3:5};
    if max(abs(actual(:)-expected(:))) < 1e-9
        fprintf('Baseline check passed for all ten rows.\n');
    else
        warning('Baseline differs from Section 5.1. Check parameters and draws.');
    end
end
names = {'market','account','U_margin','U_shapley','U_ENSC','U_fixed',...
    'U_delta','I_margin','I_shapley','I_ENSC','I_fixed','I_delta'};
accounts = array2table(limits,'VariableNames',names);
disp(results);
end

function [sets,W] = coalitions(n)
% Section 3.4. Row mask+1 represents a subset. Bit i equals one when customer
% i is present. Row 1 is empty and the last row is the full market.
% For each predecessor set T of size s excluding i, assign weight
% 1/(n*nchoosek(n-1,s)) to T with i added and the negative weight to T alone.
% W*V averages marginal contributions over all orderings exactly.
masks = (0:2^n-1)';
sets = false(2^n,n);
weights = zeros(n,1);
for i = 1:n
    sets(:,i) = bitget(masks,i)>0;
    weights(i) = 1/(n*nchoosek(n-1,i-1));
end
W = zeros(n,2^n);
for i = 1:n
    absent = find(~sets(:,i));
    w = weights(1+sum(sets(absent,:),2));
    W(i,absent) = -w';
    W(i,absent+2^(i-1)) = w';
end
end

function [U,I] = market(alpha,H,sets,W)
% Sections 2 and 3. H = 2*I - G. Local A is the block of H for the customers
% present. The demand response matrix in the paper is its inverse. Solve
% linear systems directly and preserve surviving link weights.
% V stores optimized profits. The empty set earns zero. Columns give uniform
% and individualized pricing, respectively.
n = numel(alpha);
V = zeros(2^n,2);
for r = 2:2^n
    keep = sets(r,:);
    A = H(keep,keep); % Never rescale the links after a deletion.
    a = alpha(keep);
    one = ones(size(a));
    % Proposition 3. Solve for demand at zero price and the response to a
    % common price. Column sums give the aggregate intercept and slope.
    % Marginal cost is zero throughout.
    Q = A\[a,one];
    price = sum(Q(:,1))/(2*sum(Q(:,2)));
    % Proposition 2. Local xi stores individualized quantities. The symmetric
    % part determines purchases. Recover prices using the original directed
    % matrix.
    xi = (A+A')\a;
    X = [Q(:,1)-price*Q(:,2),xi];
    P = [one*price,a-A*xi];
    assert(all(X(:)>0) && all(P(:)>0),'Non-interior solution.');
    V(r,:) = sum(P.*X,1);
end
% Section 3.1. The final iteration leaves P and X for all customers. Clearing
% bit i in the full mask locates optimized profit without i. Subtracting it
% gives Delta_i with repricing.
margin = P.*X;
delta = V(end,:)-V(2^n-2.^(0:n-1),:);
% Repeat each removal at the original prices, allowing quantities to adjust.
% The resulting profit loss is m_i + S_i.
fixed = zeros(n,2);
for i = 1:n
    keep = (1:n)~=i;
    old = P(keep,:);
    xPost = H(keep,keep)\(alpha(keep)-old);
    assert(all(xPost(:)>0),'Non-interior demand at unchanged prices.');
    fixed(i,:) = V(end,:)-sum(old.*xPost,1); % m_i + S_i
end
% Section 4.3. Shapley and ENSC allocate all operating profit. ENSC subtracts
% the same discrepancy per account from Delta. The adjusted margin exceeds
% Delta by R_i. Nonnegative unit margins in these simulations also imply S_i
% >= 0.
phi = W*V;
e = delta-(sum(delta,1)-V(end,:))/n; % eq:ensc
tol = 1e-10;
assert(all(fixed(:)>=delta(:)-tol) && all(fixed(:)>=margin(:)-tol));
assert(max(abs(sum(phi,1)-V(end,:)))<tol && max(abs(sum(e,1)-V(end,:)))<tol);
U = [margin(:,1),phi(:,1),e(:,1),fixed(:,1),delta(:,1)];
I = [margin(:,2),phi(:,2),e(:,2),fixed(:,2),delta(:,2)];
end

function T = summarize(y,n,kMax,policy)
% Section 4.2. The rules disagree on a cost interval of length abs(gap). With
% uniform costs the mean loss conditional on an error is half that length.
% This squared loss applies to all five rules.
% Integrate over K exactly. Each account is equally likely to be at risk.
% MeanLoss is per opportunity. Pool losses before normalizing
% by the expected net gain over declining all retention requests.
gap = y-y(:,5);
loss = gap.^2/(2*kMax);
gain = mean(y(:,5).^2)/(2*kMax);
byMarket = reshape(mean(reshape(loss,n,[],5),1),[],5);
assert(all(byMarket(:,3)<=min(byMarket(:,1:2),[],2)+1e-10)); % eq:benchmarks
fprintf('%s: Shapley improves on margins in %d of %d markets.\n',...
    char(policy),sum(byMarket(:,2)<byMarket(:,1)),size(byMarket,1));
rule = ["Margin";"Shapley";"ENSC";"Fixed prices";"Retention value"];
T = table(repmat(policy,5,1),rule,100*mean(abs(gap),1)'/kMax,...
    mean(loss,1)',100*mean(loss,1)'/gain,'VariableNames',...
    {'Policy','Rule','ErrorPct','MeanLoss','SurplusLostPct'});
end

function checkExample()
% Introduction and five-account table. Symmetry gives identical outcomes
% under both policies. This test uses no random numbers.
% The five retention values sum to 8 and operating profit is 5. ENSC therefore
% subtracts 3/5 per account. Symmetry gives R_i = 0.
G = blkdiag([0,1;1,0],(ones(3)-eye(3))/2);
[sets,W] = coalitions(5);
[U,I] = market(2*ones(5,1),2*eye(5)-G,sets,W);
d = [1.5;1.5;5/3;5/3;5/3];
expected = [ones(5,2),d-0.6,d,d];
assert(max(abs(U(:)-expected(:)))<1e-10 && max(abs(I(:)-expected(:)))<1e-10);
end
