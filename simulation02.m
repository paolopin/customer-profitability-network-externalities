function [results,repricing] = simulation02(savedResults)
% SIMULATION02  Measure the cost of ignoring repricing.
%    [results, repricing] = simulation02()
%    simulation02(results)
%
%    Section 5.2, Figure 1 and Corollary 2. Compare five link strengths
%    and three intercept spreads using the same 500 markets.
%    results contains 150 rows across both policies and all five rules.
%    repricing contains the 30 adjusted-margin rows used for Figure 1.
%    Passing saved results redraws the plot without solving or validating
%    markets. Both calls replace simulation02.pdf in the current folder.

% Base MATLAB R2026a. Each full run restores the caller's random stream.
% The seed fixes links and preferences. We integrate retention costs exactly.

seed = 202612; B = 500; n = 10; kMax = 3;
strength = [0 0.3 0.5 0.7 0.9];
halfWidth = [0.10 0.50 0.65];  % alpha is uniform on [2-h,2+h]
% Even at h=.65 the highest possible optimal uniform price (1.325)
% is below the smallest demand intercept (1.35). Check quantities too.
% Optional plotting shortcut. Reconstruct the curves by matching keys so
% the input table may be sorted in any order. No random draws are needed.
if nargin == 1
    results = savedResults;
    repricing = results(results.Rule=="Adjusted margin",:);
    policies = ["Uniform","Individualized"];
    curves = zeros(numel(strength),numel(halfWidth),2);
    for p = 1:2
        for ell = 1:numel(strength)
            for j = 1:numel(halfWidth)
                pick = repricing.Strength==strength(ell) & ...
                    repricing.HalfWidth==halfWidth(j) & repricing.Policy==policies(p);
                assert(nnz(pick)==1,'Pass the results table from Simulation 2.');
                curves(ell,j,p) = repricing.GainLostPct(pick);
            end
        end
    end
    drawFigure(strength,halfWidth,curves);
    return
end
oldState = rng;
restoreState = onCleanup(@() rng(oldState)); %#ok<NASGU>
rng(seed,'twister');
u = rand(n+n*n,B);
[sets,W] = coalitions(n);
L = numel(strength); J = numel(halfWidth);
blocks = cell(2*J*L,1);
curves = zeros(L,J,2);
% Vary weights on the same adjacency matrices. A shared uniform draw for each
% position preserves the intercept ordering across spreads. The baseline uses
% strength 0.7 and half-width 0.5.
for ell = 1:L
    fprintf('Interaction strength %.1f (%d of %d)\n',strength(ell),ell,L);
    % Rows are customer positions. Dimensions 2 to 4 index spending rule,
    % intercept half-width and pricing policy, respectively.
    Y = zeros(B*n,5,J,2);
    for b = 1:B
        alpha = 2+(2*u(1:n,b)-1)*halfWidth;
        links = double(reshape(u(n+1:end,b),n,n)<0.30);
        links(1:n+1:end) = 0;
        d = max([1;sum(links,2);sum(links,1)']);
        H = 2*eye(n)-(strength(ell)/d)*links;
        rows = (b-1)*n+(1:n);
        Y(rows,:,:,:) = market(alpha,H,sets,W);
    end
    for j = 1:J
        for p = 1:2
            y = Y(:,:,j,p);
            if ell == 1
                % No links means zero spillovers. Under individualized
                % pricing there is also no repricing after a departure.
                assert(max(abs(y(:,4)-y(:,1)))<1e-10);
                if p == 2, assert(max(abs(y(:,4)-y(:,5)))<1e-10); end
            end
            T = summarize(y,strength(ell),halfWidth(j),p,kMax);
            blocks{2*J*(ell-1)+2*(j-1)+p} = T;
            % Rule four isolates the gain from anticipating repricing. The
            % firm can revise prices after departure under every rule.
            curves(ell,j,p) = T.GainLostPct(4);
        end
    end
end
results = vertcat(blocks{:});
repricing = results(results.Rule=="Adjusted margin",:);
% Section 5.1 replication check using the original ten rows.
base = results.Strength==0.7 & results.HalfWidth==0.5;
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
actual = results{base,{'ErrorPct','MeanLoss','GainLostPct'}};
assert(max(abs(actual(:)-expected(:)))<1e-9,'Section 5.1 check failed.');
fprintf('All ten baseline rows reproduced.\n');
disp(repricing(:,{'Strength','HalfWidth','Policy','ErrorPct','GainLostPct'}));
if any(results.Clipped>0)
    fprintf('Limits outside [0,3] by setting and rule (out of 5000):\n');
    disp(results(results.Clipped>0,{'Strength','HalfWidth','Policy','Rule','Clipped'}));
end
drawFigure(strength,halfWidth,curves);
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
% contains the three intercept spreads.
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

function T = summarize(y,g,h,p,kMax)
% Section 4. A negative limit rejects every positive request. Truncation
% preserves the decision but can break reconciliation. Do not impose the
% reconciliation bound on the resulting effective limits.
delta = y(:,5);
assert(all(isfinite(y(:))) && all(delta>=0 & delta<=kMax));
effective = min(kMax,max(0,y));
clipped = sum(effective~=y,1)';
gap = effective-delta;
% Integrate the uniform retention expense exactly. For adjusted margins
% inside the cost range, loss is R_i^2/(2*kMax). The denominator is the
% expected net gain over declining every request, pooled across markets.
loss = mean(gap.^2,1)'/(2*kMax);
gain = mean(delta.^2)/(2*kMax);
policies = ["Uniform","Individualized"];
rules = ["Margin";"Shapley";"ENSC";"Adjusted margin";"Retention value"];
T = table(g*ones(5,1),h*ones(5,1),repmat(policies(p),5,1),rules,...
    100*mean(abs(gap),1)'/kMax,loss,100*loss/gain,clipped,...
    'VariableNames',{'Strength','HalfWidth','Policy','Rule','ErrorPct',...
    'MeanLoss','GainLostPct','Clipped'});
end

function drawFigure(g,h,curves)
% Only the adjusted margin isolates the cost of ignoring repricing.
% Panels have different vertical scales. Nested markers keep nearly
% coincident observations visible. Each series shares the same markets.
fig = figure('Color','w','Units','centimeters','Position',[2 2 20 10.5]);
% Set the axes and text explicitly for users running MATLAB in dark mode.
fig.Color = 'white';
t = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
titles = ["(a) Uniform pricing","(b) Individualized pricing"];
styles = {'-o','--s',':^'};
colors = [0.10 0.18 0.28;0.05 0.43 0.52;0.72 0.27 0.08];
for p = 1:2
    ax = nexttile(t);
    hold(ax,'on');
    for j = 1:numel(h)
        plot(ax,g,curves(:,j,p),styles{j},'Color',colors(j,:),...
            'LineWidth',1.45,'MarkerSize',12-2*j,...
            'DisplayName',sprintf('h = %.2f',h(j)));
    end
    set(ax,'Color','white','XColor','k','YColor','k',...
        'FontName','Times New Roman','FontSize',11,'Box','off',...
        'TickDir','out','XTick',g,'XLim',[-0.04 0.94],...
        'YLim',[-0.035 1.14]*max(max(curves(:,:,p))));
    ax.YAxis.Exponent = 0;
    if p == 1
        yticks(ax,0:0.0005:0.0025);
    else
        yticks(ax,0:0.002:0.010);
    end
    title(ax,titles(p),'FontWeight','normal','Color','k');
    xlabel(ax,'Interaction strength','Color','k');
    ylabel(ax,'Retention gain lost (%)','Color','k');
    if p == 1
        lg = legend(ax,'Orientation','horizontal','Box','off');
        lg.TextColor = 'k';
        lg.Color = 'white';
        lg.Layout.Tile = 'south';
    end
end
exportgraphics(fig,fullfile(pwd,'simulation02.pdf'),'ContentType','vector',...
    'BackgroundColor','white');
end
