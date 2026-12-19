function [results,matching] = simulation04()
% SIMULATION04  Test robustness to costs, risk and network design.
%    [results, matching] = simulation04()
%
%    Appendix B.2, Table B.1 and the market comparisons in Section 5.3.
%    results has 240 rows across eight scenarios, three assignments,
%    two policies and five spending rules. matching has 16 rows, one
%    per scenario and policy. Its Both column counts markets in which
%    positive matching improves margin rankings and raises monetary loss
%    relative to random matching. No files are written.
%    The 12-customer design evaluates 4,096 subsets per market, including
%    the empty set. All three assignments share each subset solve.

% Base MATLAB R2026a. Each full run restores the caller's random stream.
% The seed fixes links and preferences. We integrate retention costs exactly.

seed = 202612; B = 500;
state = rng;
restoreState = onCleanup(@() rng(state)); %#ok<NASGU>
% Rows give [number of customers, probability of a directed link].
design = [10 .30; 6 .30; 10 .10; 10 .60; 12 .30];
labels = ["Baseline","Decreasing","Increasing","Purchases",...
          "Six customers","Sparse","Dense","Twelve customers"];
% Columns below correspond to the eight labels. Cost support is [0,3].
% f(k)=(1-slope)/3+2*slope*k/9. Weight by purchases only in scenario 4.
slope = [0 -1 1 0 0 0 0 0];
assignments = ["Random","Positive","Negative"];
policies = ["Uniform","Individualized"];
out = cell(48,1); paired = cell(16,1);
for g = 1:size(design,1)
    n = design(g,1); prob = design(g,2);
    % Reset for each design. At n=10 the three densities use the same
    % uniforms, so their unscaled links are nested. At different n the
    % dimensions change and no market-by-market size comparison is made.
    rng(seed,'twister');
    u = rand(n+n*n,B);
    [sets,W] = coalitions(n);
    Y = zeros(n*B,5,3,2);
    X = zeros(n*B,3,2);
    fprintf('Solving n = %d, link probability %.2f\n',n,prob);
    for b = 1:B
        a = 1.5+u(1:n,b);
        links = double(reshape(u(n+1:end,b),n,n)<prob);
        links(1:n+1:end) = 0;
        d = max([1;sum(links,2);sum(links,1)']);
        G = (0.7/d)*links;
        % Column j of G records influence exerted by j. As in 5.3,
        % resolve ties in outgoing Bonacich centrality by position index.
        score = (eye(n)-G'/2)\ones(n,1);
        [~,order] = sortrows([round(score,10),(1:n)'],[1 2]);
        alpha = zeros(n,3);
        alpha(:,1) = a;
        alpha(order,2) = sort(a,'ascend');
        alpha(order,3) = sort(a,'descend');
        rows = (b-1)*n+(1:n);
        [limits,qty] = market(alpha,2*eye(n)-G,sets,W);
        Y(rows,:,:,:) = limits;
        X(rows,:,:) = qty;
        if mod(b,100)==0, fprintf('  %d of %d markets\n',b,B); end
    end
    assert(all(isfinite(Y(:))) && all(isfinite(X(:))));
    % The first four scenarios share prices and quantities. Only the cost
    % density or risk weights change. Each remaining design changes n or link
    % probability and requires a new equilibrium.
    if g==1
        scenarios = 1:4;
    else
        scenarios = g+3;
    end
    for z = scenarios
        for p = 1:2
            for j = 1:3
                y = Y(:,:,j,p);
                q = ones(n,B)/n;
                if z==4
                    % Risk is proportional to equilibrium purchases BEFORE
                    % departure, normalized within market and policy.
                    x = reshape(X(:,j,p),n,B);
                    q = x./sum(x,1);
                end
                [t,rev,loss] = evaluate(y,q,3,slope(z));
                meta = table(labels(z),n,prob,assignments(j),policies(p),...
                    'VariableNames',{'Scenario','N','LinkProb','Matching','Policy'});
                out{6*(z-1)+2*(j-1)+p} = [meta(ones(5,1),:) t];
                if j==1
                    baseRev = rev; baseLoss = loss;
                    if z==1
                        % Additional scale check for the original random
                        % assignment only. All limits are below 1.5 here.
                        assert(min(y(:))>=0 && max(y(:))<=1.5);
                        small = evaluate(y,q,1.5,0);
                        assert(max(abs(small.ErrorPct-2*t.ErrorPct))<1e-9);
                        assert(max(abs(small.GainLostPct-t.GainLostPct))<1e-9);
                    end
                elseif j==2
                    % Compare absolute expected loss, before dividing by
                    % retention gains. Use strict differences within market.
                    fewer = rev<baseRev;
                    higherLoss = loss>baseLoss+1e-12;
                    paired{2*(z-1)+p} = table(labels(z),policies(p),...
                        sum(fewer),sum(higherLoss),sum(fewer & higherLoss),...
                        'VariableNames',{'Scenario','Policy','FewerReversals',...
                        'HigherLoss','Both'});
                end
            end
        end
    end
end
results = vertcat(out{:});
matching = vertcat(paired{:});
% The console groups outcomes by matching. Table B.1 separates pricing
% policies. See README.md for the column mapping.
validateResults(results,matching);
fprintf('\nPanel A. Random matching: percentage of retention gain lost\n');
showPanel(results(results.Matching=="Random",:));
fprintf('\nPanel B. Positive vs random, market counts out of %d\n',B);
disp(matching);
fprintf('\nPanel C. Negative matching: percentage of retention gain lost\n');
showPanel(results(results.Matching=="Negative",:));
fprintf('\nLimits outside the cost support (effective limits used):\n');
disp(results(results.Clipped>0,{'Scenario','Matching','Policy','Rule','Clipped'}));
end

function showPanel(T)
% Rules are always ordered as in Table 3. Exact retention has zero loss.
A = T(1:5:end,{'Scenario','Policy'});
A.Margin = T.GainLostPct(1:5:end);
A.Shapley = T.GainLostPct(2:5:end);
A.ENSC = T.GainLostPct(3:5:end);
A.Adjusted = T.GainLostPct(4:5:end);
disp(A);
end

function [T,marginReversals,marginLoss] = evaluate(y,q,K,s)
% Rows of y run through all n positions in one market before moving to the
% next. q has one column per market. K is the upper cost bound. s selects a
% decreasing (-1), uniform (0) or increasing (+1) density.
% Section 4.1. Compare every unordered pair regardless of departure risk.
% An exact tie (tolerance 1e-10) does not count as a strict reversal.
[n,B] = size(q);
assert(max(abs(sum(q,1)-1))<1e-10 && all(q(:)>=0));
pairs = nchoosek(1:n,2);
block = reshape(y,n,B,5);
diffs = block(pairs(:,1),:,:)-block(pairs(:,2),:,:);
diffs(abs(diffs)<=1e-10) = 0;
counts = reshape(sum(sign(diffs).*sign(diffs(:,:,5))<0,1),B,5);
marginReversals = counts(:,1);
reversalPct = 100*mean(counts,1)'/size(pairs,1);

% Section 4.2, eq:loss. Costs are independent conditional on the account.
% D here is the vector of retention values Delta_i. A limit beyond the
% support is clipped for integration only. Rankings use the raw limits.
D = y(:,5);
assert(all(D>=0 & D<=K),'Retention value outside integration range.');
t = min(K,max(0,y));
clipped = sum(t~=y,1)';
% Exact integration for any of the three densities on [0,K].
% Density at D is fD, slope is 2*s/K^2. For signed gap v=t-D,
% error = |F(t)-F(D)|. Loss integrates |k-D|f(k) between D and t.
% The gain over declining all requests is this same loss evaluated at t=0.
v = t-D;
fD = (1-s)/K + 2*s*D/K^2;
err = abs(v.*(fD+s*v/K^2));
cost = v.^2.*(fD/2+2*s*v/(3*K^2));
benefit = D.^2.*((1-s)/(2*K)+s*D/(3*K^2));
assert(min(cost(:))>=-1e-12 && max(err(:))<=1+1e-12);
% Sum within each market using q, then average the 500 markets equally.
% The percentage uses a ratio of pooled amounts, never a mean of ratios.
L = reshape(sum(reshape(cost,n,B,5).*q,1),B,5);
G = sum(reshape(benefit,n,B).*q,1)';
marginLoss = L(:,1);
meanLoss = mean(L,1)';
gain = mean(G);
assert(gain>0 && all(L(:,5)==0));
% ENSC optimality applies only with uniform costs, equal risk and feasible
% limits. Its performance in the other cases is an empirical comparison.
if s==0 && all(q(:)==1/n) && ~any(clipped)
    assert(all(L(:,3)<=min(L(:,1:2),[],2)+1e-10));
end
rules = ["Margin";"Shapley";"ENSC";"Adjusted margin";"Retention value"];
T = table(rules,reversalPct,100*(q(:)'*err)'/B,meanLoss,...
    repmat(gain,5,1),100*meanLoss/gain,clipped,...
    'VariableNames',{'Rule','ReversalPct','ErrorPct','MeanLoss',...
    'OptimalGain','GainLostPct','Clipped'});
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

function [Y,qty] = market(alpha,H,sets,W)
% Sections 2 and 3. H = 2*I - G. Local A is the block of H for the customers
% present. The demand response matrix in the paper is its inverse. Solve
% linear systems directly and preserve surviving link weights.
% V stores optimized profits. The empty set earns zero. The first J columns
% use uniform pricing and the next J use individualized pricing. Each block
% contains the three matching assignments.
[n,J] = size(alpha);
V = zeros(2^n,2*J);
for r = 2:2^n
    keep = sets(r,:);
    A = H(keep,keep); % Surviving links retain their original weights.
    a = alpha(keep,:);
    one = ones(size(a,1),1);
    % Proposition 3. Solve for demand at zero price and the response to a
    % common price. Column sums give the aggregate intercept and slope.
    % Marginal cost is zero throughout.
    Q = A\[a,one];
    price = sum(Q(:,1:J),1)/(2*sum(Q(:,end)));
    % Proposition 2. Local xi stores individualized quantities. The symmetric
    % part determines purchases. Recover prices using the original directed
    % matrix.
    xi = (A+A')\a;
    X = [Q(:,1:J)-Q(:,end)*price,xi];
    P = [one*price,a-A*xi];
    assert(all(X(:)>0) && all(P(:)>0),'Non-interior solution.');
    V(r,:) = sum(P.*X,1);
end
% Section 3.1. The final iteration leaves P and X for all customers. Clearing
% bit i in the full mask locates optimized profit without i. Subtracting it
% gives Delta_i with repricing.
margin = P.*X;
qty = reshape(X,n,J,2); % Full-market purchases for the risk weights.
delta = V(end,:)-V(2^n-2.^(0:n-1),:);
% Repeat each removal at the original prices, allowing quantities to adjust.
% The resulting profit loss is m_i + S_i.
fixed = zeros(n,2*J);
for i = 1:n
    keep = (1:n)~=i;
    old = P(keep,:);
    a = alpha(keep,:);
    post = H(keep,keep)\([a,a]-old);
    assert(all(post(:)>0),'Non-interior demand at unchanged prices.');
    fixed(i,:) = V(end,:)-sum(old.*post,1);
end
% Section 4.3. Shapley and ENSC allocate all operating profit. ENSC subtracts
% the same discrepancy per account from Delta. The adjusted margin exceeds
% Delta by R_i. Nonnegative unit margins in these simulations also imply S_i
% >= 0.
phi = W*V;
e = delta-(sum(delta,1)-V(end,:))/n;
assert(all(fixed(:)>=delta(:)-1e-10) && all(fixed(:)>=margin(:)-1e-10));
assert(max(abs(sum(phi,1)-V(end,:)))<1e-10);
assert(max(abs(sum(e,1)-V(end,:)))<1e-10);
Y = reshape(cat(2,reshape(margin,n,1,[]),reshape(phi,n,1,[]),...
    reshape(e,n,1,[]),reshape(fixed,n,1,[]),reshape(delta,n,1,[])),n,5,J,2);
end

function validateResults(T,M)
% Numerical cross-checks only. None of the following constants enter
% market generation, equilibrium, rankings, cost integration or summaries.
% Independent Python calculation using inverse deletion identities,
% predecessor sets and two-point Gauss quadrature on the decision interval.
% Columns: margin, Shapley, ENSC, adjusted margin. Each block contains
% random, positive, negative matching with uniform pricing listed first.
ref = [
    % Scenario 1
    3.9074345191 3.4875522041 3.0650742006 0.00056382333062;
    3.9872515442 3.5494871343 3.1460981608 0.0030760283921;
    4.7098216288 3.9895036807 3.4196238847 0.00056199658159;
    4.3180563096 3.8075253779 3.2642346128 0.0032206210952;
    2.9713297446 2.9539256652 2.6823218852 0.00070883683692;
    3.6124428376 3.2873704346 3.0217300315 0.0029148047983;
    % Scenario 2
    3.217145203 2.889121292 2.6164011035 0.00046623500007;
    3.3307338711 2.9309319823 2.6754401655 0.0023539241784;
    3.752253984 3.2225954936 2.922710634 0.00043436328698;
    3.4485372131 3.0671320247 2.7846410752 0.0024018425304;
    2.5611332505 2.5168217424 2.2864302799 0.00061299606857;
    3.1698846559 2.7834969521 2.5618549368 0.0022889488473;
    % Scenario 3
    10.504000997 9.206298245 7.3526994658 0.0014964002876;
    10.130267583 9.3372890088 7.5500308073 0.0098327357102;
    13.10079384 10.709765504 7.7739745146 0.0016804214094;
    11.919249088 10.279922168 7.4567623552 0.0103782485;
    7.2774906104 7.5425553432 6.8383128857 0.0017149540807;
    8.0525855659 8.3426835471 7.635611645 0.0091939560256;
    % Scenario 4
    3.8890648028 3.4223665004 2.7793610557 0.00050634430907;
    3.9805753869 3.5529172741 2.9743304328 0.003122322878;
    5.0178573212 4.0844313862 3.037208446 0.00056973259389;
    4.4958919539 3.8683481785 3.0103809805 0.0032908733097;
    2.5955983818 2.7298048956 2.4769898583 0.00055021448645;
    3.3895416336 3.2273288279 2.9296678991 0.0029346012012;
    % Scenario 5
    3.7718785813 3.1950269425 2.6998143987 0.0017055695507;
    4.0375711226 3.3228530866 2.8482146034 0.011185750251;
    4.546190148 3.6885653596 3.0696388939 0.0017638411302;
    4.3077916538 3.5429732808 2.9564771542 0.011610412535;
    2.8627666929 2.6699763584 2.3017897003 0.0021348818821;
    3.7402519911 3.1041795472 2.7375678913 0.010577181853;
    % Scenario 6
    2.5590582711 1.9360930515 1.3506385195 0.00067395852899;
    2.8603074356 2.0444581417 1.4596974954 0.017124771161;
    3.4076343222 2.5302548559 1.7241698947 0.00071635742131;
    3.2457726576 2.3625164173 1.6076586988 0.020096324029;
    1.5671778814 1.3120610689 0.95301562527 0.00096890353107;
    2.4735816447 1.754678 1.3200011964 0.014856223212;
    % Scenario 7
    5.859913102 5.5551281024 5.3047812013 0.00047351697553;
    5.7559169272 5.5507809035 5.3118157403 0.00060535924393;
    6.4925573731 5.9120333152 5.5553603065 0.00045805654639;
    6.0067509615 5.7213786201 5.3742156007 0.00057808063665;
    5.1372401934 5.1698064889 5.0215157445 0.0005321820452;
    5.4798911044 5.3767675031 5.2458428638 0.00062950410448;
    % Scenario 8
    3.9517473731 3.55817167 3.175299497 0.00038844270666;
    4.0068793236 3.6135188297 3.2477658509 0.002037495687;
    4.7937221453 4.0717679105 3.5437879266 0.00039380445697;
    4.3552553016 3.8697111517 3.3628790014 0.0021397201326;
    3.0395080023 3.0399249708 2.7996260534 0.00047269358147;
    3.6433308502 3.3647539782 3.1326145588 0.001919487625;
];
pairedCounts = [
    409 403;
    409 387;
    409 416;
    409 415;
    259 223;
    408 384;
    395 394;
    449 446;
];
computed = reshape(T.GainLostPct,5,[])';
gap = abs(computed(:,1:4)-ref);
assert(max(gap(:))<1e-7,'Check the seed, assignments and cost integration.');
assert(isequal(reshape(M.Both,2,[])',pairedCounts),'Paired comparison failed.');
assert(max(abs(T.ErrorPct([1 6])-[4.387343392;4.556121870]))<1e-7);
fprintf('All 192 loss shares and 16 paired counts verified.\n');
fprintf('Baseline cost range check passed for both pricing policies.\n');
end
