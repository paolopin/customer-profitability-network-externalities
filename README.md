# Customer Profitability Analysis with Network Externalities

Replication code for the December 2026 manuscript by Yongli Li, Chao Liu, Paolo Pin and Longji Wang.

How much should a firm spend to retain one customer when that customer's departure affects purchases on other accounts? These simulations compare five spending limits under uniform and individualized pricing. They measure how often a manager makes the wrong decision and how much expected profit those decisions cost.

## Run the simulations

Use **base MATLAB R2026a**. The four functions generate their own markets and include their own local helpers. No additional toolboxes, input data, reference CSV files or setup scripts are needed.

Download the repository, extract it if necessary and set MATLAB's **Current Folder** to the directory containing the four `.m` files. Run the following in the Command Window. Each function can also run independently.

```matlab
[r1, accounts1] = simulation01();
[r2, repricing] = simulation02();
[r3, accounts3] = simulation03();
[r4, matching]  = simulation04();
```

| Function | Paper | Returned tables in the example above |
| --- | --- | --- |
| [simulation01.m](simulation01.m) | Section 5.1, Table 3 | `r1` has 10 policy–rule combinations. `accounts1` has 5,000 customer rows. The function also checks the five-customer example in Table 2. |
| [simulation02.m](simulation02.m) | Section 5.2, Figure 1 | `r2` has 150 rows. `repricing` contains the 30 adjusted-margin observations plotted in the figure. |
| [simulation03.m](simulation03.m) | Section 5.3, Figure 2 | `r3` has 30 rows. `accounts3` has 30,000 observations by market, position, assignment and pricing policy. |
| [simulation04.m](simulation04.m) | Appendix B.2, Table B.1 | `r4` has 240 rows. `matching` has 16 paired comparisons by scenario and policy. |

**File output.** Simulations 2 and 3 write vector graphics to `simulation02.pdf` and `simulation03.pdf` in the current folder. Each run replaces the corresponding PDF. Use a writable folder and keep any figures you want to preserve elsewhere. Simulations 1 and 4 write no files.

Tables remain in the MATLAB workspace. To save all results and later regenerate the two figures without solving the markets again, run these commands after the full run.

```matlab
save('results.mat','r1','accounts1','r2','repricing','r3','accounts3','r4','matching')
load('results.mat','r2','r3')
simulation02(r2);
simulation03(r3);
```

The redraw calls skip numerical validation. Use the complete results tables as inputs. For MATLAB help, type `help simulation01` or the name of another function after `help`.

## Reading the results

The firm faces one retention request at a time. The manager approves a cost at or below the selected limit. The benchmark is the operating profit the firm would lose if the customer departed and the firm then optimized prices for the remaining customers.

| Rule | Spending limit |
| --- | --- |
| Margin | Revenue less variable cost on the account at risk. |
| Shapley | Average contribution to optimized profit across all customer orders, computed exactly from subsets. |
| ENSC | Retention value less an equal share of the discrepancy between total retention values and operating profit. ENSC stands for egalitarian nonseparable contribution. |
| Adjusted margin | Reported margin plus the net loss on other accounts at unchanged prices. Remaining customers can change quantities. |
| Retention value | Full-market profit less optimized profit after departure. This rule has zero decision loss by construction. |

Simulation 1 labels the adjusted margin `Fixed prices` and calls the percentage of gain lost `SurplusLostPct`. The other functions use `Adjusted margin` and `GainLostPct`. All rules allow the firm to revise prices after a departure. The adjusted rule ignores that prospective recovery when setting the spending limit.

For example, the following reconstructs the spillover and repricing terms in Section 3.1 for uniform pricing.

```matlab
S = accounts1.U_fixed - accounts1.U_margin;
R = accounts1.U_fixed - accounts1.U_delta;
assert(max(abs(accounts1.U_margin + S - R - accounts1.U_delta)) < 1e-10)
```

Use the `I_` columns for individualized pricing.

### Measures and denominators

- **ErrorPct** is the probability of a different decision from the retention-value rule, expressed as a percentage.
- **MeanLoss** is expected operating profit forgone per opportunity, averaged over correct and incorrect decisions.
- **OptimalGain** is the expected net gain from optimal retention relative to declining every request.
- **GainLostPct** is 100 times pooled expected loss divided by pooled optimal gain. A value of 0.0031 means 0.0031%. The code pools amounts before taking the ratio.
- **ReversalPct** counts strictly opposite rankings relative to retention values. All unordered pairs within each market enter the denominator, including ties. Differences up to `1e-10` in absolute value count as ties. **ReportTiePct** records ties in the rule when retention values differ.
- **Clipped** counts limits outside the cost range. For decisions the code uses the nearest endpoint. Rankings use the original amounts. Clipping can prevent the effective limits from summing to operating profit.

For uniform costs on $[0,3]$, let $t_i$ be the effective limit and $\Delta_i$ the retention value, both in this interval. The error probability is $|t_i-\Delta_i|/3$, expected loss is $(t_i-\Delta_i)^2/6$, and optimal gain is $\Delta_i^2/6$. The code integrates over costs analytically. With the adjusted margin inside the range the gap is the repricing gain $R_i$, so expected loss is $R_i^2/6$ (Corollary 2).

## Reproduce the design

Every full run uses `rng(202612,'twister')` and restores the previous random stream on exit. Each column of the draw matrix represents one market. The first $n$ draws determine demand intercepts. The next $n^2$ draws fill the adjacency matrix in MATLAB column order, including diagonal draws that are subsequently discarded.

- **Baseline.** 500 markets of ten customers, directed link probability 0.30, intercepts uniform on $[1.5,2.5]$, common slope 2 and zero marginal cost. Each account has the same probability of being at risk. The largest row or column sum of a nonempty interaction matrix is 0.7. After a deletion the remaining links retain their weights.
- **Figure 1.** Keep the same underlying draws and vary interaction strength over 0, 0.3, 0.5, 0.7 and 0.9. Intercepts are centered at 2 with half-widths 0.10, 0.50 and 0.65. The two panels use different vertical scales.
- **Figure 2.** Entry $G_{ij}$ measures the influence of customer $j$ on customer $i$. The outgoing score is twice the response of total purchases to a change in one intercept at fixed prices. Scores are rounded to ten decimals before breaking ties by position index. Positive matching assigns larger intercepts to more influential positions. Negative matching reverses that order. Random matching retains the baseline draw.
- **Table B.1.** Change one feature at a time. Decreasing and Increasing use cost densities $2(3-k)/9$ and $2k/9$ on $[0,3]$. Purchases weights departure risk by pre-departure quantities within each market. The other scenarios vary market size (6 or 12) or link probability (0.10 or 0.60). The seed restarts for each design. Compare different market sizes in aggregate.

Exact Shapley calculations use $2^n$ subsets per market, including the empty set. The 12-customer design in Simulation 4 uses 4,096 subsets and is the most computationally demanding. The pricing formulas assume interior solutions. Changing parameters may invalidate those assumptions and the embedded checks.

### Reading Table B.1 from Simulation 4

The manuscript separates pricing policies into panels. The MATLAB console groups results by assignment. Select the same policy and scenario across the following outputs.

| Manuscript columns | Console output | MATLAB variable |
| --- | --- | --- |
| Random matching, four rules | Panel A | `r4` with `Matching == "Random"`, using `GainLostPct` |
| Negative matching, margin and Shapley | Panel C | `r4` with `Matching == "Negative"`, using `GainLostPct` |
| Markets out of 500 | Panel B | `matching.Both` |

The last column counts markets in which positive matching yields fewer margin ranking reversals **and** higher expected monetary loss than random matching. The loss comparison uses a tolerance of `1e-12` and precedes division by optimal gain. Match scenarios by name because the printed row order differs from the paper.

## Check a replication

Table 3 reports the following percentages of the attainable retention gain lost.

| Pricing | Margin | Shapley | ENSC | Adjusted margin | Retention value |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 3.9074 | 3.4876 | 3.0651 | 0.0006 | 0 |
| Individualized | 3.9873 | 3.5495 | 3.1461 | 0.0031 | 0 |

Simulation 1 should report that Shapley improves on margins in 473 of 500 markets under each policy. Simulations 2 and 3 should reproduce all ten baseline rows. Simulation 3 also checks six matching results. Simulation 4 checks 192 loss shares and 16 joint counts. The baseline joint counts are 409 under uniform pricing and 403 under individualized pricing.

Two clipping diagnostics are expected. Simulation 2 finds four ENSC limits outside the range under uniform pricing at strength 0.9 and half-width 0.65. Simulation 4 finds one in the six-customer design under positive matching and uniform pricing. Neither changes the baseline results.

Embedded reference values serve only to check computed outputs. If a check fails, verify that MATLAB is calling the intended file with `which simulation01 -all` (substitute the relevant function name) and that the original parameters and draw order are intact.
