# Uniform all-order escort law and the Poisson endpoint crossover at first support

Status: proved for the first-complete-support fair residue bank q=4^p−3^p, p≥2. This is a finite model, not ordinary integer Collatz termination or Gilbreath.

The [canonical digit proof and fixed-order moments](https://github.com/eliottcassidy2000/math/commit/79f0d1b68d76e02aeb3d75c312130af929c43396) identifies residue classes with words in {0,1,2,3}^p modulo common integer shift (within that cube). The [earlier cutoff-window proof](https://github.com/eliottcassidy2000/math/commit/1312d2db2ea0c6b8c1971cb5380c787fcf910576) controls the much later period count. The [archived independent marker bank](https://github.com/eliottcassidy2000/math/commit/b5b4502989859d3637f62badddf8d5399f84e5c2) distinguishes rare-site occupancy from conditional signal size, and the [cyclic Gilbreath paired-period register](https://github.com/eliottcassidy2000/math/commit/7ae7408264c779294bc4ecde76a52d70b59f46a7) distinguishes a literal named quotient fiber from its raw lifts. Here the literal common-shift fibers permit a precise escort-law analogue: a small number of tilted endpoint digits changes the span of the sampled residue, even though the partition sum has no additional anomaly there.

## 1. Uniform statement

Normalize the individual raw weight by the maximum product-digit mass (3/8)^p:
    a(d)=3^{−(n_0(d)+n_3(d))}.
The normalized residue mass M(y) is the sum of a(d) over its common-shift fiber. For an arbitrary **real order gamma≥0**, define
    Z_p(gamma)=Σ_y M(y)^gamma,
    B_p(gamma)=[2(1+3^{−gamma})]^p,
    C_p(gamma)=(2+2·3^{−p})^gamma.
The zero residue is the constant-word class, with normalized mass 2+2·3^{−p}. Let Q_gamma be the pushforward of the independent product word whose single-digit probabilities are (z,1,1,z)/(2+2z), z=3^{−gamma}. This is the raw power-tilted cube, not the original fair digit law except at gamma=1. Let E_gamma be the residue escort law M(y)^gamma/Z_p(gamma).

There exist absolute c,C>0 such that uniformly over **all** p≥2, gamma≥0,
    Z_p(gamma) = (B_p(gamma)+C_p(gamma))(1+O(e^{−cp})),
    TV(E_gamma, (B_p Q_gamma + C_p delta_0)/(B_p+C_p)) ≤ C e^{−cp}.
The double-counted raw constant-word contribution 2+2·3^{−gamma p} can equally be subtracted in the partition formula; it is uniformly exponentially small relative to B_p+C_p. Constants are absolute, not claimed numerically optimal. At gamma=0 the escort is the uniform q-residue law.

This strengthens the fixed-order product entropy rate and the order-p two-sector window to a single exponentially accurate **distributional** approximation valid even for arbitrarily large orders.

## 2. Low and sublinear orders: one dominant raw word per relevant fiber

For 0≤gamma≤1, the tilted raw mass of words missing 0 or 3 is at most 2(7/8)^p; endpoint probability is at least 1/8. Every nonsingleton fiber belongs to this exceptional set. Grouping at most four nonnegative masses into one changes the power sum by at most a constant times their raw power sum (including at gamma=0). Consequently the partition and the escort differ in relative mass/TV by O((7/8)^p) from B_p and Q_gamma. The extra C_p is negligible.

For gamma≥1, under the raw escort the expectations of (n_2−n_0)/p and (n_1−n_3)/p are (1−z)/(2+2z)≥1/4. Let good mean BOTH differences ≥p/8. [Hoeffding 1963, Theorem 2](https://userpages.cs.umbc.edu/lomonaco/f08/643/hwk643/Hoeffding.pdf) applied to independent summands in [-1,1] gives bad probability ≤2e^{−p/128}. This is a fixed bias gap uniform in gamma.

A good word contains both 1 and 2. Its only possible nontrivial shifts are ±1, with exact raw weight ratios 3^{n_0−n_2} and 3^{n_3−n_1}, each ≤3^{−p/8}. At most one good word belongs to any fiber, because each good word strictly dominates all its shifts. With a good representative d,
    M(y)^gamma = a(d)^gamma [1+O(gamma 3^{−p/8})]
uniformly for 1≤gamma≤p/512. Every fiber without a good representative satisfies M(y)^gamma≤4^{gamma−1}Σ_{d in fiber}a(d)^gamma by convexity; therefore their total contribution relative to B_p is at most 2·4^{gamma−1}e^{−p/128} = O(e^{−cp}). The raw bad mass on fibers with a good representative is also negligible. Hence the unnormalized power-mass measure itself is exponentially close in total variation (or l1 after scaling by B_p) to B_p Q_gamma. The added C_p ≤3^{p/512} is exponentially negligible relative to B_p≥2^p. No uniform-in-order use of the fixed-order exceptional endpoint probability is needed.

## 3. Intermediate-to-linear orders: the two sectors

Let c0=1/512. For c0 p≤gamma≤2p, the exact span masses are as follows (canonical representative has min 0):
* Span 0: one constant class, M=2+2·3^{−p}.
* Span 1: each nonconstant binary pattern with h of one kind, p−h of the other, has M=1+3^{−h}+3^{−(p−h)}.
* Span 2: with n_0,n_2≥1, M=3^{−n_0}+3^{−n_2}.
* Span 3: with n_0,n_3≥1, M=3^{−(n_0+n_3)}.

Fix a sufficiently small epsilon>0 with the binary entropy in nats H(epsilon)<(c0/4)log(3/2). For span one and min(h,p−h)≥epsilon p, M^gamma=1+O(p 3^{−epsilon p}). There are 2^p(1+O(e^{−cp})) such classes. For the remaining span-one classes use count ≤2 exp(p H(epsilon)) up to a polynomial factor and M≤4/3+3^{1−p}. Relative to the constant mass C_p, their contribution is O(e^{−cp}) since gamma≥c0 p and (4/3+o(1))/(2+o(1))<1 with logarithmic gap tending to log(3/2).

For span two, if min(n_0,n_2)≥epsilon p, M≤2·3^{−epsilon p}, giving superexponential suppression despite at most 3^p words. Otherwise the count is at most
    2 Σ_{j≤epsilon p} binom(p,j) 2^{p−j},
while M≤2/3. Their mass relative to 2^p is O(e^{−cp}). The split is by the **minority endpoint**, not the sum of the endpoint counts; the latter does not bound this mass. For span three split at n_0+n_3≤epsilon p: count at most Σ_{j≤epsilon p} binom(p,j)2^p, weight≤1/9; if larger, weight≤3^{−epsilon p}. Again the total is O(2^p e^{−cp}).

Thus the unnormalized measure is exponentially close to a constant atom of mass C_p plus mass 2^p uniform over the nonconstant internal binary patterns. Meanwhile B_p=2^p(1+O(e^{−cp})), and Q_gamma is exponentially close to the pushforward of uniform internal binary words (product probability of any endpoint ≤p3^{−gamma}). The two constant internal words map to zero and account for only 2^{1−p}; the remaining ones are distinct residues. This proves both conclusions in this regime.

## 4. Arbitrarily large orders

For gamma≥2p, the nonconstant span-one classes are at most 2^p and have M/(2+2·3^{−p})≤2/3+o(1); their total relative to C_p is bounded by exp(−cp) since 2(2/3)^2=8/9<1. All other nonconstant classes have M/(2+2·3^{−p})≤1/3, and at most 4^p of them contribute at most (4/9)^p. Also B_p/C_p=O(2^{−p}). The escort and mixture are both exponentially close to delta_0. This handles all gamma, with no upper growth restriction.

## 5. Two different transitions

At gamma=p+v with v fixed, the escort is asymptotically a mixture of a single zero residue, weight 2^v/(1+2^v), and an essentially uniform sector of 2^p−2 internal binary patterns. The partition Z_p/2^p→1+2^v. This is the high-order mass condensation.

But at gamma satisfying p 3^{−gamma}→lambda in (0,infinity), the scalar partition has **no** quotient anomaly: Z_p/2^p→e^lambda. The escort has a separate geometric/statistical transition. Under Q_gamma, (n_0,n_3) converges jointly to independent Poisson(lambda/2) variables: the generating function is [1+z/(2+2z)·(s+t−2)]^p, which converges to exp[(lambda/2)(s−1)+(lambda/2)(t−1)]. Both internal digits occur with probability 1−o(1). Consequently the probabilities of spans 1,2,3 converge respectively to
    e^{−lambda},
    2(e^{−lambda/2}−e^{−lambda}),
    (1−e^{−lambda/2})².
The escort itself has exactly the same limiting law by the uniform TV comparison. This sits at the order log_3 p+O(1), well separated from order p. If gamma→infinity but gamma−log_3 p→−infinity, span 3 dominates. If gamma−log_3 p→+infinity and gamma−p→−infinity, span 1 dominates. If gamma−p→+infinity, span 0 dominates. The interval where rank/geometry changes is not the interval where the single atom condenses.

All of these laws concern a finite modular observer of a chosen equal-slope bank. They do not prove any assertion about universal positive Collatz trajectories.

## 6. Numerical replay

The following sums the exact span multiplicities by multinomial counts, with log-domain floating point evaluation of real powers. It is a numerical illustration, not an exact proof of the uniform asymptotic. At p=320 and gamma=log_3 p, the measured span probabilities approximately (0.368454,0.477573,0.153973) approach (0.367879,0.477302,0.154818). 84 finite parameter checks, including large orders; errors below numerical precision at the largest p.

```js
const replay=()=>{const logadd=(a,b)=>a===-Infinity?b:b===-Infinity?a:Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));const ln3=Math.log(3),ln2=Math.log(2);
function calc(p,g){let fac=[0];for(let i=1;i<=p;i++)fac[i]=fac[i-1]+Math.log(i);const choose=(n,k)=>fac[n]-fac[k]-fac[n-k];let z=[g*(ln2+Math.log1p(3**(-p))),-Infinity,-Infinity,-Infinity];
for(let h=1;h<p;h++)z[1]=logadd(z[1],choose(p,h)+g*Math.log1p(3**(-h)+3**(h-p)));
for(let a=1;a<p;a++)for(let c=1;c<=p-a;c++)z[2]=logadd(z[2],fac[p]-fac[a]-fac[c]-fac[p-a-c]+g*logadd(-a*ln3,-c*ln3));
for(let m=2;m<=p;m++)z[3]=logadd(z[3],choose(p,m)+p*ln2+Math.log1p(-(2**(1-m)))-g*m*ln3);
let l=z.reduce(logadd,-Infinity),b=p*(ln2+Math.log1p(3**(-g))),ap=logadd(b,z[0]);return{err:Math.abs(Math.expm1(l-ap)),sectors:z.map(v=>Math.exp(v-l))}}
let rows=[],checks=0;
for(let p of [10,20,40,80,160,320]){let max=0;for(let g of [0,.5,1,2,Math.log(p)/ln3-1,Math.log(p)/ln3,Math.log(p)/ln3+1,p/8,p/2,p-1,p,p+1,2*p,10*p]){let r=calc(p,g);max=Math.max(max,r.err);checks++}let q=calc(p,Math.log(p)/ln3),pred=[0,Math.exp(-1),2*(Math.exp(-.5)-Math.exp(-1)),(1-Math.exp(-.5))**2];rows.push({p,max,logOrder:q.sectors,pred})}return {checks,rows}
};
console.log(replay());
```
