# From a tilted inverse subsolution to a physical first-exit counting lower bound (exponent >0.862)

**Theorem (finite certificates plus elementary stopping frontier).** Put p=−log₂(11/20)=0.86249647625… . There is a constant c>0 such that for every sufficiently large X at least cX^p positive integers ≤X reach 1 under ordinary Collatz, even with all intermediate values before reaching 1 bounded by X. In particular at least X^0.862 do so for all sufficiently large X. The same exponent applies to reaching any prescribed positive integer relatively prime to 3, with a target-dependent constant.

This is an independently reproducible certificate using a weighted reverse-tree min-lift bank and a physical stopping frontier, as opposed to the scalar abscissa argument. It improves the exponent in the classical [Krasikov–Lagarias 2003 benchmark](https://arxiv.org/abs/math/0205002), but **no best-known claim is made**: larger later difference-inequality certificates have been reported. This is a partial density theorem, not a proof of Collatz.

## 1. General finite-bank to physical counting lemma

Let z∈(0,1), p=−log₂ z. Work on positive odd unit parents w and live odd unit children u=(2^e w−1)/3, e≥1, as in the [max/min inverse bank](https://github.com/eliottcassidy2000/math/commit/7736182443451f6e951cca81a3590902935bd05c). Suppose for some finite depth k there is a vector U_r>0 on unit residues mod3^k and a cutoff E_max such that all actual parent lifts satisfy

    Σ_(1≤e≤E_max, u integral unit) z^e U(u) ≥ σ U(w),
    σ > z^(log₂3) = 3^(−p).                                 (1)

Here U(w)=U_(w mod3^k); its extrema are positive finite constants U_min,U_max. There is no assumption that the physical integer roots are typical under Haar or that a backward path is growing at every step.

Since u < (2^e/3) w, define a positive edge weight

    W(w,u)=(w/u)^p U(u)/U(w) ≥ 3^p z^e U(u)/U(w).

The total outgoing weight of the bounded inverse edges is ≥3^p σ>1. Along any path the product telescopes exactly to (w0/m)^p U(m)/U(w0), where w0 is its starting parent and m its current endpoint. This is why the actual ratio can be retained instead of approximating the path by its excess exponent.

For the target 1 choose w0=5, which maps to 1 under the odd Syracuse map and is not periodic. Form its rooted tree with just the permitted finite edges from (1), stopping a branch the **first** time its positive odd endpoint exceeds Y. All nodes prior to the stopped frontier are positive integers ≤Y. No two nodes in the tree can share their value: the forward odd map is deterministic, so equal values at two depths would force the starting vertex periodic, and equal values at one depth force all ancestors equal. Consequently the pre-frontier tree is finite, including branches that locally descend, and each internal node has at least one child. Its total stopped-frontier weight is at least 1 by induction from the outgoing-weight inequality. Every frontier endpoint m lies in

    Y < m ≤ (2^E_max/3) Y,

and its telescoped weight is at most (w0/Y)^p U_max/U(w0). There are therefore at least

    [U(w0)/U_max] (Y/w0)^p

distinct actual frontier endpoints in that interval, each reaching w0 then 1. Every reverse odd state before the frontier is ≤Y or that bounded overshoot. The intervening ordinary Collatz values, including 3u+1, are at most 2^E_max Y (for Y≥w0); the already known short path of w0 to 1 costs only a fixed constant. Set Y=X/2^E_max. This proves the claimed bounded-height count with an explicit positive constant. If the original target a is any positive integer prime to 3, choose a live positive odd inverse ancestor w0 which reaches a under the full Collatz map and is nonperiodic. Such ancestors exist with arbitrarily large even/odd admissible halving exponents e in the two allowed mod-six classes; at most one immediate predecessor can lie on a cycle through a, and if a is even the same construction reaches a after exactly e halvings. Choosing a noncyclic seed, and absorbing its fixed path to a into the height bound, proves the target-dependent variant.

The essential distinction from the Dirichlet-series criterion is this **stopping frontier at every height**. Divergence of a sum only gives an abscissa or limsup counting exponent; the rooted finite weighted tree gives the lower bound for every sufficiently large X even with bounded intermediate states.

## 2. Exact depth-12 lower-bank certificate at z=11/20

Set k=12, M=3^k, K=2^24, z=550/1000=11/20. All 354294 unit coordinates are normalized by K during the vector search. The exact downward cycle algorithm below after 100 iterations gives

    min U = 59042, max U ≤ 16777216,
    inf_(all three lifts per coordinate) T_z U / U ≥ 6506291/16777216
      = 0.387805163860321... .

The worst certified coordinate is 109546. The required threshold z^(log₂3)≈0.387690000013826. Use σ=38775/100000=0.38775 and E_max=40. The integer comparisons included below prove (1) after discarding all exponents larger than 40:

    (6506291/K−σ) > (K/59042) z^41/(1−z),
    σ^10000 > z^15849,   3^10000 >2^15849.

Since z<1, the last two comparisons give σ>z^(log₂3) without floating transcendental estimates. Also (11/20)^500 2^431<1 certifies p>431/500=0.862. This is a certificate of the actual weighted lower inequality, not a convergence claim inferred from 100 normalizations.

### Exact downward cyclic evaluation

Represent every parent lift w by its unit residue modulo 3M. Define H(v)=U((v−1)/3) when v≡1 mod3 and (v−1)/3 is prime to3, zero otherwise. The full geometric sum G(w)=Σ_(e≥1)z^e H(2^e w mod3M) satisfies

    G(v/2)=z[G(v)+H(v)].

Compute a downward seed for G(1) from the first 64 terms, processing them backward and flooring after each multiplication by z (starting at zero). It is a lower bound by positivity. Repeatedly run around the unit cycle v→v/2 mod3M, rounding each update down. Because each step is monotone, every generated integer is a rigorous lower bound on its corresponding full geometric value. The first cycle from 1 visits all 2M units (2 has full order modulo a power of three), so taking the minimum over the three lifts of r provides S_r≤min T_z U on all its physical lifts. The iterative normalization is merely a way of finding a positive candidate vector. The final comparisons are direct exact integer tests at all residues.

All products used in the certificate are integers <2^53 (the ratio and normalization products are <2^49). The floating quotient followed by floor in this code cannot cross an integer for the geometric updates at this scale: numerators are bounded <2^36 and the divisor is 1000; a nonzero fractional part is at least 1/1000 whereas the quotient ULP is smaller than 2^−24. The final lower-ratio condition is tested by integer cross multiplication, so the proposal of its value via flooring is not trusted. Even rounding in the *normalization search* would only change the candidate, not the certificate.

```js
function minBank(k,K=1000000,iter=100,a=55,b=100){
 const n=3**k,m=3*n,L=2*n,U=new Uint32Array(n),S=new Uint32Array(n);
 for(let r=1;r<n;r++)if(r%3)U[r]=K;
 const powers=[];let x=1;for(let e=1;e<=64;e++){x=2*x%m;powers.push(x)}
 const H=v=>{if(v%3!==1)return 0;let q=(v-1)/3;return q%3?U[q]:0};
 function run(){
  S.fill(Math.ceil(K*a/(b-a))+1);let c=0;
  for(let j=63;j>=0;j--)c=Math.floor(a*(c+H(powers[j]))/b);
  let v=1,g=c;
  for(let j=0;j<L;j++){
   let r=v%n;if(g<S[r])S[r]=g;
   g=Math.floor(a*(g+H(v))/b);
   v=v%2?(v+m)/2:v/2;
  }
  if(v!==1)throw Error("cycle");
  let max=0;for(let r=1;r<n;r++)if(r%3)max=Math.max(max,S[r]);return max;
 }
 for(let t=0;t<iter;t++){let max=run();for(let r=1;r<n;r++)if(r%3)U[r]=Math.max(1,Math.floor(K*S[r]/max));}
 run();let lower=K,min=K,worst=null;
 for(let r=1;r<n;r++)if(r%3){min=Math.min(min,U[r]);let v=Math.floor(K*S[r]/U[r]);if(v<lower){lower=v;worst=r}}
 return {k,K,iter,a,b,lower,min,worst,threshold:Math.pow(a/b,Math.log2(3)),p:-Math.log2(a/b)};
}
const r=minBank(12,2**24,100,550,1000);
if(r.lower!==6506291||r.min!==59042||r.worst!==109546)throw Error("certificate replay");
const K=16777216n,l=6506291n,a=550n,b=1000n,u=59042n,s=38775n,q=100000n,E=40n;
if((l*q-s*K)*(b-a)*b**E*u<=K*K*q*a**(E+1n))throw Error("tail");
if(3n**10000n<=2n**15849n||s**10000n*b**15849n<=q**10000n*a**15849n)throw Error("weighted branching");
if(a**500n*2n**431n>=b**500n)throw Error("exponent");
console.log(r);
```

For an explicit constant, our root w0=5 has U(w0)≥59042; we may take c=(59042/16777216)(5·2^40)^(-p), after increasing the threshold enough so that Y=X/2^40≥5. Many constants in this implementation are merely safe, not optimized.

## 3. Related pressure checks and scope

For independent downward-cycle replays at z=1/2 and K=10^6, 100 rounds, depths 4,6,8,10 gave exact lower ratios .257146,.276745,.291421,.299065. Those are slightly weaker than the separately announced high-precision values but independently confirm the algorithm. The tilted depth-11 bank at z=.555, K=2^24, 100 rounds gave 6615157/K>.39329, and at z=.554 it gave 6584280/K>.39216; the depth-12 z=.550 bank above gives the largest exponent among these tested banks. No depth-15 replay is claimed. The novelty of this proof package is the **direct finite tilted subsolution → actual stopped tree** conversion, not the general idea that Collatz inverse inequalities can yield a power-law lower count.

Other mechanisms in the collaboration remain distinct: [pointwise positive-height upper pressure](https://github.com/eliottcassidy2000/math/commit/7d481bd3ffc470fadca14e0ec63a89ba356410e6) bounds a physical partition sum, and the [root Dirichlet identity](https://github.com/eliottcassidy2000/each-problem/commit/62d75990eafe97f50ecefcdad6e65f515c1804d2) explains the critical pressure at z=1/2. Here z>1/2 and a strict lower subsolution supplies actual branching weight. The [finite Haar gap and maximal cylinder](https://github.com/eliottcassidy2000/math/commit/8db68ae5a2adee72b882f10a9b7bb4a92ac4adad) do not contradict this lower bound, and the construction neither requires nor proves uniform min pressure at z=1/2. The reverse flow weights are not a proof that every positive integer belongs to a rooted tree.
