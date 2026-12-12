# At the lower forest-mark edge, successive residual sticks run on a log-log Poisson clock

**Proved for fixed k>0 and each fixed number of sticks.** This iterates [Hadamard's first lower-edge split](https://github.com/eliottcassidy2000/math/commit/78b87d8e86c426406ec569851638d2f451201d75). Use the size-biased Dirichlet stick decomposition
```
H_j = (1−W_j) X_j + W_j H_(j+1),     j=0,1,...
```
where each residual H_(j+1) has the same marginal Dirichlet-mean law as H_0 and is independent of the fresh W_j~Beta(k,1) and angular mark X_j. Put L_j=log(1/H_j) and A_j=log(1/X_j)/L_j. If L_j is zero or nonpositive one can define the ratios arbitrarily, since that case vanishes at every fixed depth under the following conditioning.

Given H_0≤ε and ε→0, for every fixed d,
```
(H_0/ε, (L_(j+1)/L_j, A_j)_(0≤j<d))
  ⇒ (B_0, (B_(j+1), P_j)_(0≤j<d)),
```
with all entries independent, each B~Beta(k,1) and each P Pareto(1) on [1,∞). In particular the successive decreases in log L, namely log L_j−log L_(j+1), are asymptotically independent Exp(k). This is a repeated edge mechanism, not an extrapolation to depth growing with ε.

## Transfer lemma for marks on the residual field

The [fixed-order endpoint laws](https://github.com/eliottcassidy2000/math/commit/6abfdef50fc54dfd6e881bcddc74ee3a16ed0057) give F_H(h)~h^k log(1/h)^(k−1), and F_X(h)~1/log(1/h). Let L=log(1/ε). For a bounded nonnegative function g of the residual field (including its own later sticks), suppose E[g | H_1≤h]→ℓ as h→0. On the positive residual coordinate h define F_g(h)=E[g 1_(H_1≤h)].

For any fixed 0<a<b<1, integrate h^(−k) dF_g(h) over [ε^b,ε^a]. Integration by parts and F_g(h)~ℓ h^k log(1/h)^(k−1) give
```
L^(−k) ∫_[ε^b,ε^a] h^(−k) dF_g(h) → ℓ(b^k−a^k).
```
The boundary terms are O(L^(k−1)); substitution t=log(1/h)/L gives the main term. The assertion also holds for ℓ=0 by using little-o. For g=1, integrating up to h=e shows that the total mass over h≥ε tends to one on this scale: the h≥constant region costs O(1), and the same integration by parts applies down to ε. Thus we can discard the regions close to t=0 and t=1 after passing to the limit. Bounded g inherits the same control.

## Conditioning the first stick leaves the marked residual law unchanged within each log band

On h=H_1≥ε set z=W_0 h/ε. The first stick contributes k ε^k h^(−k) z^(k−1) dz on z∈[0,1], and accepts X_0≤ε(1−z)/(1−ε z/h). On compact interior log bands and z≤1−δ, this cutoff lies between δε and ε. The probability is therefore asymptotic to 1/L uniformly. To add the first angular mark, for any v>1 impose X_0≤ε^v too. That probability is asymptotic to 1/(v L), uniformly on the same region. Thus the limit Pareto law is independent of z and the residual log band. The threshold is always ≤ε for h≥ε, so 1/L is also a uniform upper bound up to a fixed constant. For h<ε, the omitted mass is O(F_H(ε)/L): on 1−W_0≥sqrt(ε) require X_0≤sqrt(ε), and the complementary W event has probability O(sqrt(ε)). Both stick variables are independent of h. This is negligible relative to F_H(ε).

Insert the marked Stieltjes estimate above. After dividing by F_H(ε)~ε^k L^(k−1), the limiting joint law on z and t is the product of two Beta(k,1) laws, and the residual mark g factors by ℓ. Since the angular Pareto ratio is strictly above 1 almost surely, X_0/ε→0 in probability. Thus H_0/ε and W_0H_1/ε have the same limit. The latter has no atom at zero, so L_0/L→1 and log(1/X_0)/L can be replaced by A_0. Similarly t becomes L_1/L_0.

For induction, take g to test the vector of ratios and angular marks at the next d−1 sticks, using their *actual starting height* H_1 for normalization, not the external cutoff ε. The induction hypothesis is precisely E[g | H_1≤h]→ℓ, so the marked transfer applies. Product test functions then prove the displayed finite-depth law, including independence from initial scaled height.

## A literal depth law

Fix 0<ρ<1 and let D_ρ be the first depth j≥1 with L_j/L_0<ρ. Its limiting law under H_0≤ε is 1+Poisson(k log(1/ρ)). For each finite depth, the ratio tends to the product of the successive beta variables, whose negative logs are iid exponentials. The finite-dimensional law therefore gives convergence of every finite-depth first-passage probability. The limiting first-passage depth is finite, which also gives tightness; no monotonicity of the original, unscaled ratios is required. The extra +1 is the step that crosses the boundary, not an additional angular mark.

## Archive draws

- [Recursive Sidon difference budget](https://github.com/eliottcassidy2000/math/commit/71c5626ca96bbfe6012e85efc6f132b96228515b): the bound must transfer the actual residual mark across each level, not silently restart at a different height.
- [Four-killer onset and the next cycle](https://github.com/eliottcassidy2000/math/commit/8b014f8248e199f0a17246f4d639888f538c97e2): keep the step that actually crosses the boundary; here it determines the shifted depth count.
- [Planted Hamilton merge renewal](https://github.com/eliottcassidy2000/math/commit/efb463621d040b2c8249fa10b83ffba671bdeb23): a conditional restart law on the correct coordinate turns a large carrier into a simple renewal clock.
