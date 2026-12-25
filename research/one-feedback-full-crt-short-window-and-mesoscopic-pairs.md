# Short-window one-feedback radiation: full CRT means and mesoscopic pair counts

[Parmenides' growing odd-modulus cutoff count](https://github.com/eliottcassidy2000/each-problem/commit/52dc366691c01c7dc61689dfe3cd575dc45d7cde) balances all reflected address orbits through X. The full mixed-CRT simultaneous-pair mixer gives a stronger *local-in-height* result: arithmetic means are balanced even on short windows, and this yields a mesoscopic pair count without assuming Poisson occupancy.

Let B(0)=1, B(2u)=B(u)+u+(u mod 2), B(2u+1)=B(u), and c(n)=(B(2n)-1)/2. Reflect the binary word of 2n by reversed complement; this preserves the coefficient and is an involution on positive addresses (see [reflection collision law](https://github.com/eliottcassidy2000/each-problem/commit/24ac2d3d1bd60686e83474c89d4921e006c3ed55)). Count reflected orbits, retaining multiplicity when distinct reflected orbits have the same coefficient.

**Theorem.** Fix 0<delta<1/2. There are eta,gamma>0 such that, uniformly for integer X<=Y<=2X, X^(1/2+delta)<=H<=X, every integer M<=exp(eta sqrt(log X)), and every residue a mod M,
```
# {reflected orbits with Y<=c<Y+H, c=a mod M}
   = (log 2) H/M * (1+O(exp(-gamma sqrt(log X)))).
```
The modulus may be even or odd. Consequently the number of ordered distinct reflected orbits (o,o') with
```
X<=c(o)<2X, 0<=c(o')-c(o)<H, c(o')=c(o) mod M
```
is (log 2)^2 XH/M with the same relative asymptotic. This is a mesoscopic count, including exact coincidences but not isolating them. It is **not** a second factorial moment at one integer.

## 1. Uniform full modular mixer

Set f(n)=(B(n)-1)/2 and K=2M. The random binary-digit chain acts on (n mod K, f mod M): digit 1 updates n->2n+1 and leaves f alone; digit 0 updates n->2n and increments f by ceil(n/2). The uniform measure on K*M states is stationary: every output state has precisely two predecessors (solve the doubling equation, then undo the additive f shift). We use the simultaneous-pair argument in the following explicit form.

There is an absolute rho<1 so that every nontrivial f-Fourier character has sup norm contraction rho in O(log(2M)) bits. Here are the two cases (the full mixer follows directly from the equal-address paired-path argument, rather than from an eigenvalue estimate).

Write M=2^a m, m odd. If a character has dyadic order 2^b>1, take j=a-b and n=2^j u+r with 0<=r<2^j. Compare n and n+K, and n'=2^j(u+1)+r and n'+K for u even. The suffix peel and parity recursion give
```
[B(n'+K)-B(n')]-[B(n+K)-B(n)] = -2^b m.
```
Indeed K/2^j=2^(b+1)m, so stripping the fixed r suffix leaves B(u+D)-B(u) plus a constant, D=2^(b+1)m; adjacent differences at even u change by -D/2. After dividing by 2 for f, the two character differences are negatives of each other, including their odd component unchanged. At least one chosen pair has chord >=sqrt(2). Take L minimal with 2^L>=2K. The first K of the 2^L suffix addresses starts at a multiple of 2^(j+1) and partitions into K/2 pairs (n,n'); choose the better pair crossing K in each. They are disjoint, with common final n modulo K, and give constant loss >=(1-1/sqrt(2))/4 in the Fourier sup norm.

If the character is trivial on 2^a but has odd order d|m, m>=3, choose L minimal with 2^L>=10m+4. Put h=(m-1)/2, n=4w-2h and Delta(n)=B(n+m)-B(n). Select 2m consecutive w for which n,n+1,n+m,n+1+m lie in the suffix interval. The recursion gives
```
Delta(n+1)-Delta(n) = 3w+2-h+(h mod 2)-(w mod 2).
```
For d>3, both parity subsequences of m terms have mean character zero (nontrivial order of the step 6 modulo d), so the mean squared chord is 2. At least one third of w have chord >=1; for d=3 at least half have chord sqrt(3). Multiplication by the inverse of 2 modulo odd d incorporates the f scaling without changing this reasoning. Choose one of the two pairs with chord >=1/2. These are edges of the acyclic integer step-m graph, so at least half can be matched disjointly, at least m/3 pairs. Append common digit 1 to equalize parity and then a further a common bits. The pair endpoints now agree modulo K and their odd f-phase differences have not changed; taking every common continuation preserves the paired fraction. With 2^L<23m the block loss is at least (1-sqrt(15)/4)/69, an absolute constant. Pad the shorter block lengths to a common O(log(2M)) length; sup norm is nonincreasing under extra steps.

Fourier inversion thus gives joint total variation after t bits
```
TV <= M rho^floor(t/(C log(2M))) + O(M 2^(-t))
```
since the n-marginal is a consecutive interval modulo 2M. In particular this is uniform from every incoming state, including a frozen leading prefix. Appending a fixed suffix cannot worsen TV; under the uniform pre-suffix state, the final f remains uniform conditional on the final n even if n's distribution is restricted. Hence c=f(n)+ceil(n/2) is uniform modulo M after the suffix. This last statement is stronger than mixing of n alone.

## 2. Physical short windows and relative, not absolute, error

Write n=2^k x with k-bit n (x in [1/2,1)). Let y be the reversed complement of the k bits, scaled by 2^k. The digit recursion gives
```
|B(n)-n y| <= k+1,
|c(n)/2^k - x(1+y)/2| <= (k+3)/2^k.
```
For the first bound, at each zero bit the recursion contributes floor(n/2^(i+1)) plus a parity term; subtract the corresponding n/2^(i+1) contribution to n y. Each discrepancy has magnitude at most 1. The second bound is immediate.

In each shell freeze ell leading and ell trailing bits. This partitions the rectangle [1/2,1)x[0,1) into equal dyadic cells, with exactly 2^(k-2ell) middle choices per cell. Fix t=k-2ell approximately delta k (rounded appropriately), so ell approximately (1-delta)k/2. The full mixer makes c mod M uniform to absolute error epsilon on *each cell*, where epsilon <= exp(-gamma sqrt(log X))/M for sufficiently small eta and a suitable gamma, since all relevant k are log_2 X+O(1). This is uniform in the two frozen ends and M. Positive c between Y and Y+H forces n between Y-O(1) and 2(Y+H)+O(1) by 1<=B(n)<=n+1; only a bounded number of shells matter.

To bracket a height interval, the unclassified boundary cells in shell k have total population O(2^k*2^(-ell)+k): the map x(1+y)/2 is Lipschitz, monotone in y with derivative >=1/4, and the approximation error is O(k/2^k). Thus all boundary populations together are O(X^(1/2+delta/2)+log X). This is o(H) with power room. Importantly even on these boundary cells the number of addresses in a specified residue is at most (1/M+epsilon) times the cell population. So the boundary error in the residue count is O((1/M+epsilon)X^(1/2+delta/2)), not O(X^(1/2+delta/2)) without residue normalization.

Unclassified cells aside, the bit-reversal net weights all cells exactly. Converting to Lebesgue area shell by shell produces the integral
```
integral_0^1 integral_{2Y/(1+y)}^{2(Y+H)/(1+y)} dn dy = 2H log 2.
```
This says the total cell population selected inside the window differs from 2H log 2 by at most the boundary error before normalization. Multiplying by 1/M with per-cell error epsilon and summing proves the uniform ordinary-address count (2 log 2) H/M with the stated relative error. This is a short-window *representation count*; unlike a crude full-cutoff error, it scales with H.

Reflection preserves the target value, hence also the residue and window. Fixed words are determined by at most half their bits, so there are O(sqrt(X)) fixed words across all relevant shells. Burnside gives half the ordinary address count plus half the fixed count. Even charging every fixed word to one residue costs only O(M sqrt(X)/H) relatively, which is negligible in the given range. This proves the theorem including mixed moduli.

## 3. Mesoscopic pair count

Sum the theorem's short-window representation count with Y=c(o) over every reflected orbit o in [X,2X), prescribing residue c(o) mod M. The same theorem with H=X shows there are (log 2)X such first orbits after summing over residue classes (or just M=1). The relative error is uniform, so the pair count follows. Removing the identical pair for each o costs O(X), negligible compared to XH/M. Distinct orbits with identical coefficient still occur and are deliberately retained; the result controls integrated pair counts over intervals of length H>=X^(1/2+delta), not the limit H=1.

An exact census at X=2^16,2^18,2^20,2^22 gives respectively 90,881; 363,433; 1,453,675; 5,814,581 ordinary positive representations through X. At 2^22 their ratio to X is 1.38630414, close to 2 log 2. The mod-7 total variation of the representation residues is still .05366651; mod 8 is .00062782. At this finite size there is a real arithmetic mode; the theorem shows that this *first-moment* mode cannot persist at growing scales. It does not address the equality-conditioned joint law.

## Translations

[Near-address collision](https://github.com/eliottcassidy2000/math/commit/1c6c6fc37a034dd18383234a3e1d31688f7cce5d) and [pointwise reflected separation](https://github.com/eliottcassidy2000/each-problem/commit/24ac2d3d1bd60686e83474c89d4921e006c3ed55) identify genuinely long-range competitors. [Prime triple conductor decoder](https://github.com/eliottcassidy2000/math/commit/fd9b376048a83bd673419ffd535e0a1ad1fbcec8) similarly balances a marked aggregate while leaving actual prime occurrences unresolved. The common lesson is to put the exact cutoff inside the arithmetic average before discussing named equality.

Next: isolate the H=1 atom, e.g. by a genuine two-address height coincidence estimate rather than further first-moment mixing. No proof of the conjectural one-feedback image density, or unrestricted Chan–Pak, follows.
