# Project 04 caller: separate the growth guard from the final height cutoff

[The original caller M18681 / w421437](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M18681.lean) assumes p>1000 B(60d²)+(A(d))^600. [The sharp isolated real interface](https://github.com/eliottcassidy2000/math/blob/debfed9c4da4c753bea2782ea55ecb6b39b9791e/research/absolute-shtuka-project04-exact-uniform-real-exponent.md) replaces the last exponent by 193. This note traces the remaining uses in the caller: the proof also works, at the level of the decoded ordinary argument, with

```
p > max(1000 B(60d²), (A(d))^193).
```

No new arithmetic premise or Lean build is claimed.

## The separate guard is already active at absolute 10^199

Write a=A(d), x=log p. The caller's early growth helper [M86158 / w030347](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-04/src/P/M86158.lean) supplies x≥1 and the dominating inequality 10^40 a²x⁴≤p^(1/4). But the actual application to w788521, after normalizing 1−5(7/6)/6=1/36, only needs

```
36·10^40 (x³+1) ≤ p^(1/4).
```

On x≥12 the ratio exp(x/4)/(x³+1) strictly increases: its logarithmic derivative is 1/4−3x²/(x³+1)>0. There is one threshold in that range with 198.13 < log10 p_guard < 198.14. Thus 199 is the first integer base-ten exponent whose entire upper tail passes; since a≥10^30, 7 is the first uniform integer exponent of a for this guard alone. The example a=10^30,p=10^190 shows why 6 fails, with no claim that it comes from a curve. The bracket below uses integer arithmetic; the quoted threshold is for this explicit numerical guard, not for the hypothesis w788521 itself.

## Caller dependency split

1. The B branch is needed in the original call to w646797 to obtain the radical inequality; it needs p>1000 B(60d²), not a sum.
2. The a branch guarantees p>a². Since a≥10^30 d⁷, this gives every early elementary comparison in M18681 (p>10^40, p>6d, p≥1000, p≥288² and p≥5). The same branch gives x≥1 and p>10^199, so the displayed growth guard suffices directly in the call to w788521 without w030347's stronger package. The ceiling 288 and coefficient 3600 are unchanged.
3. The remaining dependency on p>a^600 occurs in the invocation of w405827. Use the [ordinary real-interface replacement](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2a725e1bed78e1f5c19932e090adb717ee74d869/sources/heraclitus_project04_serre_wb_sharp_real_cutoff_193.md) at exponent 193. There is no added assumption on the height, radical or discriminant. Upstream claims about the truncated prime sum and the image bound are still assumptions of this caller.

This audit distinguishes a numerical guard from the expensive condition the final height contradiction actually needs. The least 193 result at the isolated real interface is **not** a lower bound on what stronger arithmetic information could achieve.

## The caller's integer degree remembers a small staircase

The caller takes d in ℕ, but holds a=A(d) fixed during its local estimate. If one instead asks for a uniform cutoff at a fixed numerical a over eligible integer d, the worst d is n=⌊u⌋, u=(a/10^30)^(1/7), by height monotonicity. Set t=log a; let α_R(t) and α_N(t) denote the sharp real p-exponents with d maximized over reals and integers, respectively (p is still real in this comparison). Then
```
t u (α_R(t) − α_N(t)) = 360 {u} + O(1/t + 1/u)
```
uniformly in the degree phase {u}. For comparison, the [height correction to the smooth scalar inverse](https://github.com/eliottcassidy2000/math/blob/d9443e57b1ba16ce84406fa1d48362c8ee275d85/research/absolute-shtuka-project04-asymptotic-real-exponent.md) is also order 1/(ut); floor loss can be larger and vanishes exactly on a rung. As in the [doubling-collar wheel separation](https://github.com/eliottcassidy2000/abstract-structures/blob/9b90c973bd47eff532be248da59521373dc4267e/concepts/residue-tree-precision/doubling-collar-height-wheel-equidistribution.md), the smooth scale does not determine the retained discrete phase. Here the phase is the fractional part of u, not a prime residue.

To see the estimate, write the exact height as d+H=7200 a d³ x² W(t,d,x), using the earlier height expression but leaving d free. Uniformly for d∈[u−1,u] and x∼(1200/7)t, its displayed formula gives W=1+O(1/u), ∂_(log d)log W=O(1/u), ∂_x log W=O(1/u), by differentiating the finite sum; feedback and its derivatives are exponentially smaller than 1/u. The boundary equation is x=700 log 10+120 log(d+H). At x=(1200/7)t it is feasible for all such d when t is large, since the positive 240 log t term dominates the bounded terms. The real upper cutoff bounds both roots and gives x∼(1200/7)t. Along the root, implicit differentiation in log d gives
```
∂_(log d) x = [360+120∂_(log d)log W]/[1−240/x−120∂_x log W]
             = 360+O(1/t+1/u).
```
Integrate from n to u and use u log(u/n)={u}+O(1/u). This is a comparison at fixed a, not a statement about the degree-dependence of the input function A(d) or a claim that the feasible real p is prime.

## Exact check of the growth-guard bracket

```js
const S=10n**14n,T=10n**8n;
let left=0n;
for(let i=0n;i<100n;i++){let j=2n*i+1n;left+=2n*S*9n**j/(j*11n**j);}
const j=201n,tail=2n*S*9n**j*121n/(j*11n**j*40n)+1n;
const lo=230258509n,hi=230258510n;
if(!(left>lo*(S/T)&&left+100n+tail<hi*(S/T)))throw Error('log bracket');
function compare(a,L){
 const D=100n*T,n=a*L;
 const num=36n*(n**3n+D**3n),den=D**3n;
 const l=den**400n*10n**(a-16000n),r=num**400n;
 return l<r?-1:l>r?1:0;
}
if(compare(19813n,lo)!==-1||compare(19814n,hi)!==1)throw Error('guard bracket');
console.log('198.13 < log10 p_guard < 198.14');
```
