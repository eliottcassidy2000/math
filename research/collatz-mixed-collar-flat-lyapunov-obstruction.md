# A smooth Collatz Lyapunov function must be flat at the 2-adic end

**Result.** In the mixed real-height/2-adic collar below, every nonnegative, radially smooth height that starts at zero on the end and never decreases on the actual positive integer edges is flat to every radial order. Analytic radial heights cannot give a positive descent certificate, irrespective of how many 2-adic digits their coefficients read. Smooth flat heights can give such a certificate, but their existence with a uniform increase off the terminal cycle is equivalent to Collatz.

This is an additional restriction on the height in the [marked-boundary formulation](https://github.com/eliottcassidy2000/math/blob/828f389a9e72d5714ecb0cdd0524606d6ab0e654/research/littlewood-collatz-marked-height-boundary-and-smoothing-obstruction.md), not another proof that boundary-only heights are constant. The distinction is the same one made by the [horned-sphere tournament archive](https://github.com/eliottcassidy2000/math/blob/5b0651d53bde2ef79bc1f0e779c699afeb48b643/research/alexander_horned_sphere_tournament_spectrum_and_holonomy_20261213.md): the intrinsic labeled tower does not determine its ambient readout. Here the ambient read is the transverse jet. The [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) and the [archived coefficient-versus-actual stopping time](https://github.com/eliottcassidy2000/math/blob/6084f3b0f7c77b1e89286fcffa84c32f995aa89d/05-knowledge/results/collatz_last_dip_cst_alphabet_exotic_20261005.md) supply the two separate marks.

## The flatness obstruction

Use shortcut Collatz T, with T(n)=n/2 for even n and (3n+1)/2 for odd n. Put the marked integer n at (r_n,n), r_n=1/(n+1), in [0,1] × Z₂. Its closure adds precisely the end {0} × Z₂, since every 2-adic residue class contains arbitrarily large positive integers. On the integer marks the radial update is

    even: r ↦ 2r/(1+r)
    odd:  r ↦ 2r/3.

The map extends continuously to the end with base map T. Let V(r,x) have continuous radial derivatives of every order, jointly in (r,x), on [0,ε) × Z₂, and V(0,x)=0. On the sufficiently large integer marks assume V(r_n,n)≥0 and V(r_{T(n)},T(n))≥V(r_n,n). No inequality off the integer marks is assumed.

Induct on d≥1. If all lower radial coefficients vanish, write V(r,x)=a_d(x)r^d+o(r^d) uniformly in x (compactness and continuity of the d-th derivative). For each x pick positive n→∞ converging 2-adically to x. Taking limits of the normalized nonnegativity and of the edge inequality gives

    0 ≤ a_d(x) ≤ ρ(x)^d a_d(Tx),   ρ(even)=2, ρ(odd)=2/3.

Now −1 is an odd fixed point. The inequality forces a_d(−1)=0. Its backward orbit is dense: given any first L parity bits, apply their inverse branches 2z or (2z−1)/3 backwards from −1. Each branch has the prescribed parity, so the resulting point lands in that cylinder. The parity cylinders are exactly the residue classes mod 2^L, equivalently by [Bernstein–Lagarias conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). The inequality pulls zero back to each preimage; continuity makes a_d identically zero. Induction proves flatness. The proof for C^d gives vanishing through order d. For a function analytic in r on the collar at each fixed x, the zero Taylor series implies V=0 on the whole radial interval by the one-variable identity theorem. This does **not** exclude proofs using a different collar, nonlocal observables, or exotic smooth structures in some other way.

For comparison, on the finite parity board of depth L, if a height may lose at most η along each parity edge, its oscillation is at most Lη. Appending the desired parity word gives a directed path of length L from any state to any other. The bound is sharp: minus η times directed distance from the all-zero state has an all-ones state at distance L and loses at most η per edge. At depth zero the read is indiscrete. Tournament completions keeping those edges cannot remove the obstruction. The flatness argument is stronger and different: an extra real coordinate has already been added, and nevertheless **none of its finite Taylor orders** suffices.

## A flat smooth witness would suffice

Suppose V>0 on every mark, zero at the end, and V(Tn)≥e V(n) on the marks off A={1,2}. Boundedness forces every orbit to hit A. Conversely, assuming all marks hit A, let h(n) be their first hitting time and prescribe exp(−2^h(n)) on each mark. Before the hit this grows by a factor at least e, and the values are at most exp(−n/2), since n≤2⋅2^h(n) follows from T(n)≥n/2. Put each value on a smooth unit-profile bump centered at r_n with support radius 1/(10(n+1)^2). The supports are disjoint, and order-m derivatives are bounded by a constant times (n+1)^(2m) exp(−n/2), so the sum extends smoothly with all derivatives zero at 0. The function can even be independent of x. This converse uses the unknown hitting times and is not itself a proof of Collatz.

## Three finite transition checks

For seeds 3/4, 10/11, 31/32 the respective first strict drop times are 4/1, 1/5, 56/1. The independent [marked-arrival cooling clock](https://github.com/eliottcassidy2000/math/blob/e2d8ea2eb1256a356f4d159e9a089765fee72e8b/research/collatz-parity-tilings-cooling-lag-and-smoothing-obstruction.md) further distinguishes their lifts. If instead the pairs name **depths**, counting coefficient cylinders born at their first crossing gives 0→1, 12→0, and 1,900,470→5,936,673. Neither reading is the [31→32 first simultaneous square-marked join](https://github.com/eliottcassidy2000/math/blob/82205518aa69a424ec2bd4e549a6bce330ba697d/research/collatz-shared-seed-exact-length-32-two-raw-square-fresh-joins.md).

```js
const eq=(a,b)=>{if(a!==b)throw Error(a+' != '+b)};
const T=n=>n%2n?(3n*n+1n)/2n:n/2n;
for(const [n,t] of [[3n,4],[4n,1],[10n,1],[11n,5],[31n,56],[32n,1]]){
  let x=n,j=0;
  do { x=T(x); if(++j>56)throw Error('horizon'); } while(x>=n);
  eq(j,t);
}
let a=[1n];
const expect=new Map([[3,0n],[4,1n],[10,12n],[11,0n],[31,1900470n],[32,5936673n]]);
for(let j=1;j<=32;j++){
  let b=Array(j+1).fill(0n),fresh=0n;
  for(let k=0;k<a.length;k++)for(let bit=0;bit<2;bit++){
    if(3n**BigInt(k+bit)<2n**BigInt(j))fresh+=a[k];
    else b[k+bit]+=a[k];
  }
  if(expect.has(j))eq(fresh,expect.get(j));
  a=b;
}
```
