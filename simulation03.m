function [results,accounts] = simulation03(savedResults)
% SIMULATION03  Compare customer rankings and retention losses.
%    [results, accounts] = simulation03()
%    simulation03(results)
%
%    Section 5.3 and Figure 2. Hold the network and set of intercepts
%    fixed, reassign intercepts to positions and reoptimize both policies.
%    results contains 30 rows for three assignments and five rules under
%    each policy. Figure 2 uses only the reported margin.
%    accounts has 30,000 rows keyed by Market, Position, Matching and
%    Policy. Position tracks a network location. Alpha can change there.
%    Passing saved results skips the solves and checks and returns [] for
%    accounts. Both calls replace simulation03.pdf in the current folder.

% Base MATLAB R2026a. Each full run restores the caller's random stream.
% The seed fixes links and preferences. We integrate retention costs exactly.

if nargin == 1
    results = savedResults;
    accounts = [];
    drawFigure(results);
    return
end
seed = 202612; B = 500; n = 10; kMax = 3;
oldState = rng;
restoreState = onCleanup(@() rng(oldState)); %#ok<NASGU>
rng(seed,'twister');
% Same matrix, same order of draws as simulation01.m (Appendix B).
% The first ten draws in a column give the original random assignment.
u = rand(n+n*n,B);
[sets,W] = coalitions(n);
Y = zeros(B*n,5,3,2);
intercept = zeros(B*n,3);
centrality = zeros(B*n,1);
for b = 1:B
    a = 1.5+u(1:n,b);
    links = double(reshape(u(n+1:end,b),n,n)<0.30);
    links(1:n+1:end) = 0;
    d = max([1;sum(links,2);sum(links,1)']);
    G = (0.7/d)*links;
    % eq:utility. G(i,j) is the influence of j ON i. To rank senders
    % use the transpose as in Appendix B.1.
    % This Bonacich score measures the response of aggregate purchases
    % to a change in one intercept at fixed prices, multiplied by beta=2.
    % It depends only on the network and slope, never on realized profit.
    score = (eye(n)-G'/2)\ones(n,1);
    % Resolve numerical ties by position index, independent of preferences.
    % Use identical position order for both directed assignments.
    [~,order] = sortrows([round(score,10),(1:n)'],[1 2]);
    alpha = zeros(n,3);
    alpha(:,1) = a;                     % Random: preserve the baseline
    alpha(order,2) = sort(a,'ascend');  % Positive: high a, high score
    alpha(order,3) = sort(a,'descend'); % Negative: high a, low score
    assert(isequal(sort(alpha,1),repmat(sort(a),1,3)));
    % Rearrangement check. This comparison concerns the score-weighted
    % intercepts. It makes no claim of optimal retention decisions.
    total = score'*alpha;
    assert(total(2)>=total(1)-1e-8 && total(1)>=total(3)-1e-8);
    rows = (b-1)*n+(1:n);
    centrality(rows) = score;
    intercept(rows,:) = alpha;
    Y(rows,:,:,:) = market(alpha,2*eye(n)-G,sets,W);
    if mod(b,100)==0, fprintf('Solved %d of %d markets.\n',b,B); end
end
assert(all(isfinite(Y(:))) && min(Y(:))>=0 && max(Y(:))<=kMax,...
    'Check the cost support before applying the squared loss formula.');
assignment = ["Random","Positive","Negative"];
policy = ["Uniform","Individualized"];
blocks = cell(6,1);
raw = cell(6,1);
% Keep the market key so the paired comparison in Appendix B.2 can be
% reconstructed from the account table.
keys = [repelem((1:B)',n),repmat((1:n)',B,1)];
for j = 1:3
    for p = 1:2
        k = 2*(j-1)+p;
        y = Y(:,:,j,p);
        blocks{k} = summarize(y,n,kMax,assignment(j),policy(p));
        if nargout>1
            raw{k} = table(keys(:,1),keys(:,2),repmat(assignment(j),B*n,1),...
                repmat(policy(p),B*n,1),centrality,intercept(:,j),...
                y(:,1),y(:,2),y(:,3),y(:,4),y(:,5),...
                'VariableNames',{'Market','Position','Matching','Policy',...
                'Centrality','Alpha','Margin','Shapley','ENSC','Adjusted','Delta'});
        end
    end
end
results = vertcat(blocks{:});
if nargout>1, accounts = vertcat(raw{:}); end
% Simulation 1 results verified in MATLAB. Check every random-assignment
% row for error frequency, mean loss and percentage of retention gain lost.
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
actual = results{1:10,{'ErrorPct','MeanLoss','GainLostPct'}};
assert(max(abs(actual(:)-expected(:)))<1e-9,'Section 5.1 check failed.');
fprintf('All ten baseline rows reproduced.\n');
% Additional independent checks for the reported margin (NumPy).
% Rows follow the three assignments, uniform then individualized.
% Each reversal count has denominator 500 * nchoosek(10,2) = 22500.
r = results(results.Rule=="Margin",:);
assert(isequal(r.ReversedPairs,[2368;2726;1017;1213;1738;2072]),...
    'Check centrality orientation, ties and assignment order.');
ref = [3.90743452;3.98725154;4.70982163;4.31805631;2.97132974;3.61244284];
assert(max(abs(r.GainLostPct-ref))<1e-7,'Check matching and loss calculations.');
fprintf('All six matching checks passed.\n');
disp(results(:,{'Matching','Policy','Rule','ReversalPct','ErrorPct','GainLostPct'}));
drawFigure(results);
end

function T = summarize(y,n,kMax,assignment,policy)
% Section 4.1: compare each unordered pair within the SAME market.
% Count a strict reversal only if signs differ and neither gap is a tie.
% A reported tie despite unequal retention values is recorded separately.
% Both rates have all 45 pairs per market as denominator.
pairs = nchoosek(1:n,2);
B = size(y,1)/n;
block = reshape(y,n,B,5);
gap = block(pairs(:,1),:,:)-block(pairs(:,2),:,:);
gap = reshape(gap,[],5);
gap(abs(gap)<=1e-10) = 0;
flips = sum(sign(gap).*sign(gap(:,5))<0,1)';
ties = sum(gap==0 & gap(:,5)~=0,1)';
% ENSC shifts every retention value in a market by the same amount. It
% preserves the ranking even when it changes the decision.
assert(all(flips([3 5])==0),'ENSC must preserve the retention ranking.');
% Sections 4.2 and 5.1: exactly one customer is at risk, equally likely.
% Integrate uniform retention costs analytically. Normalize AFTER pooling.
% The optimal gain is relative to declining every retention request.
deviation = y-y(:,5);
mae = mean(abs(deviation),1)';
loss = mean(deviation.^2,1)'/(2*kMax);
gain = mean(y(:,5).^2)/(2*kMax);
byMarket = reshape(mean(reshape(deviation.^2,n,B,5),1),B,5);
assert(all(byMarket(:,3)<=min(byMarket(:,1:2),[],2)+1e-10));
rules = ["Margin";"Shapley";"ENSC";"Adjusted margin";"Retention value"];
T = table(repmat(assignment,5,1),repmat(policy,5,1),rules,...
    flips,100*flips/size(gap,1),100*ties/size(gap,1),mae,...
    100*mae/kMax,loss,repmat(gain,5,1),100*loss/gain,...
    'VariableNames',{'Matching','Policy','Rule','ReversedPairs',...
    'ReversalPct','ReportTiePct','MeanAbsError','ErrorPct','MeanLoss',...
    'OptimalGain','GainLostPct'});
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

function Y = market(alpha,H,sets,W)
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

function drawFigure(T)
% Panel (a) measures strict reversals and panel (b) the gain lost. Both use
% conventional margin only. Both panels start at zero, with distinct units.
names = ["Negative","Random","Positive"];
policies = ["Uniform","Individualized"];
data = zeros(3,2,2);
for j = 1:3
    for p = 1:2
        pick = T.Rule=="Margin" & T.Matching==names(j) & T.Policy==policies(p);
        assert(nnz(pick)==1,'Pass the results table from Simulation 3.');
        data(j,p,1) = T.ReversalPct(pick);
        data(j,p,2) = T.GainLostPct(pick);
    end
end
fig = figure('Color','w','Units','centimeters','Position',[2 2 20 10]);
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
headers = ["(a) Customer rankings","(b) Retention decisions"];
units = ["Customer pairs reversed (%)","Retention gain lost (%)"];
for q = 1:2
    ax = nexttile(t);
    bars = bar(ax,1:3,data(:,:,q),0.84,'grouped');
    bars(1).FaceColor = [0.14 0.25 0.38];
    bars(2).FaceColor = [0.65 0.80 0.80];
    set(bars,'EdgeColor',[0.12 0.18 0.24],'LineWidth',0.6);
    set(ax,'Color','w','XColor','k','YColor','k','Box','off',...
        'TickDir','out','FontName','Times New Roman','FontSize',11,...
        'XTick',1:3,'XTickLabel',cellstr(names),'XLim',[0.48 3.52],...
        'YLim',[0 1.16*max(max(data(:,:,q)))]);
    title(ax,headers(q),'Color','k','FontWeight','normal');
    ylabel(ax,units(q),'Color','k');
    xlabel(ax,'Matching','Color','k');
    if q==1
        lg = legend(ax,bars,{'Uniform pricing','Individualized pricing'},...
            'Orientation','horizontal','Box','off','Color','w','TextColor','k');
        lg.Layout.Tile = 'south';
    end
end
exportgraphics(fig,fullfile(pwd,'simulation03.pdf'),'ContentType','vector',...
    'BackgroundColor','white');
end
