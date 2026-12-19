# The finite Rule 30 gap strip: the seven-eighths phase law

The [two-pole theorem](https://github.com/eliottcassidy2000/math/blob/3e58928be48f7f396d39c141b5f169b2a679f5ad/research/rule30-gap-share-all-laurent-orders-two-poles.md) counts the maximum polynomial degree across a band, and gives sharp polar values at alternating losses. The missing losses have the **same** leading alternating profile with amplitude exactly **7/8** as large, at every depth. Here the observable is the finite gap-share strip coefficient, not a stationary trace of the public singleton.

Let (f_K(u)=\sum_{b\ge0} h_K(b)u^b), where (h_K(b)) is the coefficient at Laurent degree (3b+39-K). For every integer (j\ge0),

    lim_{u→i} (1+u²)^(j+1) f_(3+2j)(u) = −4(−i)^j,
    lim_{u→i} (1+u²)^(j+1) f_(4+2j)(u) = −(7/2)(−i)^j.
The first line is the existing sharp ray; the second is the extension. Values at −i are conjugate. Equivalently, set (g_K(b)=h_K(b)-h_K(b-2)), with negative indices zero. For (j\ge1), the coefficient of (b^j) in the eventual residue polynomial of (g_{3+2j}) is zero when (b+j) is odd and otherwise

    −2^(3−j) · (−1)^((b+j)/2) / j!.
The residue polynomial of (g_{4+2j}) has 7/8 times that leading coefficient on every class mod four. In particular the order-four oscillation does not disappear on the intervening losses. For (j\ge3) the unfiltered (h) curves already have this ratio at degree (j), since their real poles have smaller order.

## Why a next-order check suffices

Use the local scalar reduction of the two-pole proof. Write (p=1+u^2); near (i) the singular contribution to (\sum_K f_K(u)y^K) is

    y³(A₀(u)+y A₁(u)+O(y²)) /
       (p−y² λ₂(u)−y³ λ₃(u)+O(y⁴)).
All omitted terms regular in (u) are irrelevant after multiplication by (p^{j+1}). At loss (4+2j), the only ways to get (j) returns are to take the next numerator or to upgrade exactly one of the minimum returns. Thus its order-((j+1)) polar coefficient is

    A₁(i) λ₂(i)^j + j A₀(i) λ₂(i)^(j−1) λ₃(i).
The second summand is omitted at (j=0). In particular, losses four and six determine the entire sequence, not just its first two values.

At loss four, the eventual samples at budgets (12+r) are (A=(6,0,14,0)), with stride-four slopes (D=(2,0,2,0)). Its contribution modulo a polynomial is

    u¹² [ (1−u⁴) Σ Aᵣuʳ + u⁴ Σ Dᵣuʳ ] / (1−u⁴)².
With (p=1+u²), the limit of (p f_4) at (i) is ((6-14)/2 + 1/2=-7/2). The (1/2) is the differentiated slope term; ignoring it gives the wrong answer. At loss six, the slopes ((2,7,2,-7)) give (p²f_6\to 14i/4=7i/2). The sharp ray gives (A_0(i)=-4, λ_2(i)=-i), so the entire loss-six value is already (A_1(i)λ_2(i)). Therefore (λ_3(i)=0), giving the asserted ratio at every depth. This is vanishing at the pole, not a claim that the third-order return polynomial is identically zero.

For the coefficient version, multiplying by (1-u²) doubles the coefficient at (i) and lowers real pole orders by one. At (j\ge1) the remaining real poles do not contribute to (b^j). Use ([u^b](1-u/i)^{-j-1}=i^{-b}\binom{b+j}{j}) and (p=(1-u/i)(1-u/(-i))). The conjugate values add on exactly the two stated parity classes.

## Replay

Append this to the linked two-pole Node replay. The all-zero block of full stride-four second-difference state vectors is longer than the maximum transition slack; thereafter the same homogeneous finite-slack recurrence keeps the state zero. This avoids inferring the residue polynomials from samples alone.

~~~js
const V = band(A, 44, 3, 33); // losses zero through six
let M = V.L;
for (let t=0;t<2;t++) M=M.slice(4).map((z,b)=>diff(z,M[b]));
const first=5;
if (M.slice(first,first+V.maxslack).length!==V.maxslack ||
    M.slice(first,first+V.maxslack).some(z=>z.size))
  throw Error("stride-four recurrence did not close");
const value=(K,b)=>BigInt(V.out[b].find(([e])=>e===39-K)?.[1]??0);
const base=K=>[0,1,2,3].map(r=>String(value(K,12+r))).join();
const slope=K=>[0,1,2,3].map(r=>String(value(K,16+r)-value(K,12+r))).join();
if(base(4)!=="6,0,14,0" || slope(4)!=="2,0,2,0" || slope(6)!=="2,7,2,-7")
  throw Error("phase data");
~~~

The competing periods here belong specifically to gap share: [elapsed share](https://github.com/eliottcassidy2000/math/blob/1003d04023f5206c6ffa1027ea89b72963fba059/research/rule30-elapsed-share-all-laurent-orders-single-pole.md) instead has one pole-bearing component with return cost eight.

The archive's [carrier versus observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) distinction matters: a two-budget difference suppresses the real-pole contribution without changing the strip. This is akin to the separate [Rule 90/150 subtraction of the common placement count](https://github.com/eliottcassidy2000/abstract-structures/blob/5108cba88dcbed5c96f9d55a3d1f8e0835c93083/abstract-concepts/rule90-rule150-dyadic-inventory-comparison.md#an-exact-finite-identity-before-scaling), not an identification of their states or a proof about Gilbreath's conjecture.
