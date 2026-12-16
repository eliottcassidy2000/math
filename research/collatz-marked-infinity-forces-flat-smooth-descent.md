# A marked infinity forces every smooth Collatz descent function to be flat

Take the shortcut map T(n)=n/2 on even n and (3n+1)/2 on odd n. Let v(n)=F(n,1/n), with the first argument read in the 2-adic integers. Assume F(z,t) is continuous in (z,t), F(z,0)=0 for all z, and its derivatives in t through order r are jointly continuous on a common neighborhood of t=0. Suppose eventually v(n)≤0 and v(Tn)≤v(n). Then **all t-derivatives through order r vanish at t=0 for every z**. This holds even for weak descent and says nothing about which positive orbits reach {1,2}.

The two coordinates are essential. The completion is the compact subset consisting of (n,1/n) for positive n and (z,0) for every 2-adic z. It retains the ordered binary address at the limit while keeping individual integers isolated. The map on the limit is the usual 2-adic T. The well-ordered arithmetic scale is additional data, not part of a mere relabeling of a discrete functional graph.

## Proof: transport the first nonzero jet to an expanding fixed point

Induct on j=1,…,r. Assume all lower coefficients already vanish. Set b(z)=−(∂_t^j F)(z,0)/j!. Taylor expansion uniformly in z and the availability of positive n→∞ with n→z 2-adically give b(z)≥0. The same expansion in v(Tn)≤v(n) gives
\[
b(Tz)\ \ge\ \lambda(z)^j b(z),\qquad
\lambda(z)=\begin{cases}1/2&z\text{ even},\\3/2&z\text{ odd}.\end{cases}
\]
Indeed the parity is eventually fixed, Tn/n→λ(z), and Tn→Tz 2-adically. Since T(−1)=−1 with λ(−1)=3/2, b(−1)=0. Every point that eventually maps to −1 also has b=0.

Those backward addresses are dense. At any level k, choose an integer a in the desired class modulo 2^k. The first k parity bits are constant on that class, and if o is their number of ones then
\[
T^k(a+2^k u)=T^k(a)+3^o u\qquad(u\in\mathbb Z_2).
\]
This follows by composing the fixed affine branches. The odd multiplier is a 2-adic unit, so exactly one point in this class maps to −1. Continuity gives b=0 everywhere. The same argument applies to the coordinate t=n^{−α} for any α>0, replacing the exponent j on λ by αj.

Thus a C∞ candidate is flat uniformly at the boundary (for every k, v(n)=O(n^{−k})). If every fiber is real analytic throughout one common connected interval containing zero, it vanishes on that interval, so strict negative descent is impossible there. This is a statement about the specified two-coordinate compactification and ordinary transverse smoothness, not about all exotic smooth structures. An invertible smooth transverse change of chart preserves vanishing jets.

## An exact smooth criterion, with an explicit remaining burden

Positive Collatz is equivalent to the existence of a C∞ function f(t) on the real line, flat at zero, such that f(1/n)<0 for all n>0 and f(1/Tn)<f(1/n) for n outside {1,2}. In one direction, any negative sublevel on the marked positive integers is finite because f(1/n)→0. Strict descent cannot stay forever in that finite set outside the cycle.

In the other direction, assume Collatz and write τ(n) for first entry into {1,2}. Set H(n)=max_{0≤i≤τ(n)}(T^i(n)+i). Then H(n)≥n and H(n)≥H(Tn)+1 outside the cycle. Prescribe f(1/n)=−exp(−H(n)). Interpolate by smooth bumps with value one at their centers, supported on disjoint intervals of radius 1/(10n²) around 1/n and use zero elsewhere. For each derivative order j, its size on the nth interval is bounded by a constant times n^(2j) exp(−n), giving a smooth extension flat at zero. This construction is conditional: it uses a finite stopping time for every n. Merely building the compactification, or drawing a smooth curve through a finite set of marks, does not supply that missing input.

## Three consecutive-start controls

The first common vertex on the two forward tails, with shortcut times from each named seed, is as follows. The first descent clocks count steps to a value below the seed.

| Seeds | First common vertex | Meeting clocks | First descent clocks |
|---|---:|---|---|
| 3, 4 | 4 | (3,0) | (4,1) |
| 10, 11 | 10 | (0,5) | (1,5) |
| 31, 32 | 8 | (64,2) | (56,1) |

The third pair is in the family (2^k−1,2^k): the marked first k parity bits are 1^k versus 0^k, with values 3^k−1 versus 1 at time k. Indeed along the first branch T^j(2^k−1)+1=3^j2^(k−j) until j=k. Thus the finite odd cylinders approach the same 2-adic fixed point used in the jet obstruction, while the finite even cylinders approach zero. This exact prefix says nothing about first crossings or meetings after time k.

Three archive checks distinguish the information used here: the [horned tournament cut blind spot](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/research/alexander-horned-sphere-tournament-cut-blind-loop.md) shows that intrinsic cut data need not recover an exterior invariant; [paid Collatz child ports](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/05-knowledge/results/collatz_shapes_and_completion_20261011.md) retain order and terminal receipts, not just an absorbing graph picture; [the Pascal tower study](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/05-knowledge/results/collatz_pascal_tower_lyapunov_20261005.md) measures a renewal/Fourier exponent, not a pointwise decreasing function. The new test is the jet inequality and its propagation along the dense backward addresses. It does not identify intransitive tournaments with wild embeddings or give a proof of Collatz.

### Integer replay
```js
const T=n=>n%2?(3*n+1)/2:n/2;
function orbit(n){const a=[];while(!a.includes(n)){a.push(n);n=T(n);}return a;}
for(const [a,b,c,i,j,d,e] of [[3,4,4,3,0,4,1],[10,11,10,0,5,1,5],[31,32,8,64,2,56,1]]){
 const p=orbit(a),q=orbit(b),m=p.findIndex(x=>q.includes(x));
 if(m!==i||p[m]!==c||q.indexOf(c)!==j||p.findIndex(x=>x<a)!==d||q.findIndex(x=>x<b)!==e)
  throw Error('marked control');
}
```
