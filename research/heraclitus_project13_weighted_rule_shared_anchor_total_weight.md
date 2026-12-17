# Project 13: keep the shared anchor and the total expression weight

The first of the two weighted-rule transfers can use a smaller local error envelope. The exact original comparison supplies *more* than independent bounds on all relative values: it controls each raw valuation discrepancy by the weight of a marked expression, and the marked collection has a **total** weight budget. Regroup the errors before applying the budget.

## Original ledger (checked against the obfuscated archive)

- [M08194:61–65](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M08194.lean#L61-L65), w761117: total marked expression weight ≤35m³. The collection contains the common lifted expression up(true,r.S), the distinguished meet with up(false,r.K(T.o)), and both meet expressions for each f in the rule. It bounds individual weights as well. [M08194:68–78](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M08194.lean#L68-L78) separates the relative-value perturbation statements from the weighted absorber.
- [M62180:17–45](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M62180.lean#L17-L45), w164913, in particular w918993 and lines 32–44: raw evaluation error of a marked expression x is ≤wt(x)ε. The lift identity w727355 aligns each evaluation and its meet. The original proof specializes to independent relative bounds 2wε, dropping the shared left expression and actual weights. This raw source edge is essential; the output statement of w164913 alone would not suffice for the improvement.
- [M03919:21–29,37–61](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M03919.lean#L21-L61), w132419: set w=35m³ and ε=1/(1200m⁶), use nonnegative weights c_f=dp(r.z,f.ϖ) f.g with total C≤k², and use the additive term e=14mwε/N. [M81095:32–80](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M81095.lean#L32-L80) contains w915868 and w739605, with 1≤k≤m, 0≤γ≤k and mN≥1.
- [M71893:47–79](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M71893.lean#L47-L79) is the second consumer, with its own weights bounded by 3k per item, C≤3k², η=1/(20k⁴), and scale l₀. [M54510:26–41](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-13/src/P/M54510.lean#L26-L41) is its relative rescaled transfer. [Reading edition #1050](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/bfcf978a3810025d46e1dc06706d57251a79a581) explains the rounded budgets.

## First transfer: 560 replaces 700 in the local envelope

Write U=old anchor valuation−new anchor valuation and V_R,V_a(f),V_b(f) for the corresponding signed errors of the meets. A relative error is U−V, since the same left expression occurs in every relative value. The increment in the defect “left side minus right side” is exactly
```
(C+γ)U + (C−γ)V_R − Σ_f c_f(V_a(f)+V_b(f)).
```
When roles read the same marked expression, group their coefficients **before** taking absolute values. The ungrouped positive and negative coefficient masses are each 2C if C≥γ and each C+γ if C<γ. Hence every grouped coefficient has magnitude ≤max(2C,C+γ)≤2m², including repeated expressions or the edge case C=0. Bound each marked error by its own expression weight times ε and sum over distinct expressions, no more than the source's total weight w. The increase is at most 2m²wε, with no extra slack assumption or new exponent comparison.

Let ε=1/(B m⁶) at this numerical step. Then the inherited e≤490/(Bm) because mN≥1. The transfer adds ≤70/(Bm). The combined bound is therefore **560/(Bm)**, rather than the rounded 700/(Bm) for the independent 2wε relative bounds. At the original ε the bound is 7/(15m). The local absorber would allow B=560 if the inputs were supplied at that tolerance; this does **not** by itself authorize weakening the parameters that construct those inputs farther upstream.

For comparison the independent-relative model really has worst-case 700/(Bm) under its scalar hypotheses: choose k=m, N=1/m, C=m², γ=0; the additive term is 490/(Bm), and independently saturated signed relative errors contribute 210/(Bm). This is a sharpness statement about that model, not an asserted arithmetic equality case for the original valuations. With only separate uniform raw anchor and meet caps α and β and no total-weight budget, the exact box coefficient is (C+γ)α+(|C−γ|+2C)β. Thus keeping the shared anchor and keeping total weight are separate improvements.

## Second transfer: preserve the distinction

The call in M71893 supplies separate scaled relative-value errors, not the raw marked expression budget above. No 560 transfer follows. At fixed k and q=m_T·l₀, the worst-case scalar envelope from its independent bounds is 1/q+9/(20k²), since max(|C−γ|+2C)=9k² for 0≤C≤3k² and 0≤γ≤k. This envelope is ≤1/k exactly when q≥20k²/(20k−9); for fixed known C,γ the exact test instead uses |C−γ|+2C. This is a sensitivity bound for the original call, not a change to its constructed scale or a Frobenius comparison.

Proof by exact linear identity and original source inspection. The modified estimate was not inserted into or rebuilt in Lean. It does not recover the global absolute-shtuka definition.
