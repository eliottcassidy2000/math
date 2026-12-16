# The affine terminal pencil gives a relative Euler-product formula

For the [exact cap-18 terminal packet](https://github.com/eliottcassidy2000/math/blob/25636b24ff19a8f00ba628ad82ad8aa497b4e3e1/research/gilbreath-exact-terminal-wheel-primorial-or-double.md), let L be the middle length, P the odd primorial through L, and V(L)=prod_(p≤L)(1−1/p). The earlier [fixed versus affine comparison](https://github.com/eliottcassidy2000/math/blob/7a42691dde5bb75791fd27a3206b66536445e68c/research/gilbreath-affine-terminal-singular-series-primorial-comparison.md) had an additive O(log L) error in its logarithm. The affine system has its own more precise, universal tail:
```
S_aff = C/P · V(L)^(−L−1)
        · product_(p>L) (1−(L−1)/p)/(1−1/p)^(L−1)
        · (1+O(log L/L)).
```
Here C is the ten-offset constant of the [fixed-terminal calculation](https://github.com/eliottcassidy2000/math/blob/49b6a950af886849437592278308a3ec9f14885b/research/gilbreath-exact-terminal-singular-series-growth.md). The formula is a relative asymptotic for the *local* Euler product, not a prime-count asymptotic in a growing dimension. The L−1 tail cannot simply be changed back to L at this relative precision.

## One large pencil plus eleven outsiders

For p>L large, the L middle lines x+2jA+70=0 are a pencil: they meet at (A,x)=(0,−70), and their directions are distinct. None of the eleven remaining lines meets that pencil point when p>190. There are no coincident lines: the only repeated constants outside the pencil belong to adjacent head marks, while any two middle directions are distinct. Other parallel pairs can occur at primes very near L and are included below.

The number of points outside N distinct affine lines is p²−Np+b2, where b2 is the sum of multiplicity minus one at the actual intersection points. The pencil contributes L−1. Away from its center at most one pencil line is incident, so each outsider–pencil intersection adds one *per outsider*, even at several-fold incidences. Every outsider can be parallel to at most one pencil line, so there are 11L−r such incidences with 0≤r≤11. The outsider-only intersections contribute a number e between zero and binom(11,2)=55, since multiplicity minus one is at most the number of pairs through the point. Thus
```
p² times the local avoidance probability
 = (p−12)(p−(L−1)) + 11−r+e,
                    0≤11−r+e≤66.
```
This works at every p>L once L>190, including p=L+2 and p=L+4 when prime. A pair-collision bound alone would cost quadratic in L; using the pencil separates the exact linear term from a bounded defect.

The relative effect of the bounded defects is at most
```
O(sum_(p>L) 1/[(p−12)(p−L+1)]) = O(log L/L)
```
by summing over all integers, splitting at 2L. The factor from (1−12/p)/(1−1/p)^12 has product 1+O(1/L). At p≤L the comparison to the fixed system is exact: one odd-prime A-class survives, and p=2 adds no constraint on A. The ten-offset truncation differs from C by relative O(1/L). These observations prove the stated formula without using PNT in the tail. With k outsiders in place of eleven, the same argument gives (p−k−1)(p−L+1) plus a correction between zero and k+binom(k,2), provided there are no coincident lines and no outsiders through the pencil point.

## The mean hides a rare translation class

At p=L+s with fixed positive s, sample A uniformly. For A=0 there are p−10 surviving x values. Otherwise normalize by 2A and the initial middle mark, as in the [closing-strip residue equations](https://github.com/eliottcassidy2000/math/blob/25636b24ff19a8f00ba628ad82ad8aa497b4e3e1/research/gilbreath-exact-terminal-wheel-primorial-or-double.md). The missing residues are −1,...,−s; for each outsider and missing residue at most one nonzero inverse translation beta makes it hit. Hence all but at most 11s of the nonzero A classes have exactly s surviving x values. For each fixed integer q≥2, the qth local moment of the number of surviving x values is asymptotic to p^(q−1), though its mean tends to s+1. This is a rare-class effect, not a uniform-in-A bound.

In fact for p>664 the exact small-phase histograms are as follows (entries are allowed x, then number of A classes):
```
s=2:   (0,3), (1,12), (2,p−16), (p−10,1).
s=4:   (2,8), (3,20), (4,p−29), (p−10,1).
```
Thus if one samples a uniform pair (A,x) **conditioned on local avoidance**, the probability of A=0 is exactly 1/3 at p=L+2 and 1/5 at p=L+4. Under unconditioned sampling of A it is only 1/p. Those weights are not a claim about actual translations of prime blocks. The tilted local law shows precisely why replacing the two-variable singular series by the factor at a generic nonzero A is not a relative approximation whenever one of these nearby primes is present.

## Short integer replay of the two exceptional histograms

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const fr=(a,b)=>{const g=gcd(a,b);return [a*Math.sign(b)/g,Math.abs(b)/g].join("/")};
const U=[-35,-35,-33,-26,-18,-18], W=[16,30,40,52,60];
for(const s of [2,4]){
 const S=Array.from({length:s},(_,i)=>new Set(U.map((v,j)=>fr(5-i-j,v))
  .concat(W.map((v,j)=>fr(s-1-i-j,v))).filter(z=>z!=="0/1")));
 const all=new Set(S.flatMap(x=>[...x])), c={};
 for(const z of all){const k=s-S.filter(x=>x.has(z)).length;c[k]=(c[k]??0)+1;}
 if(JSON.stringify(c)!==(s===2?'{"0":3,"1":12}':'{"2":8,"3":20}'))throw Error("rational classes");
}
for(const [L,p,H] of [[675,677,{"0":3,"1":12,"2":661,"667":1}],
                       [715,719,{"2":8,"3":20,"4":690,"709":1}]]){
 const C=[0,0,4,18,34,34,...Array(L).fill(70),102,130,150,174,190],h={};
 for(let A=0;A<p;A++){const d=p-new Set(C.map((c,j)=>(2*j*A+c)%p)).size;h[d]=(h[d]??0)+1;}
 if(JSON.stringify(h)!==JSON.stringify(H))throw Error("modular histogram");
}
```
For the histogram one must compare inverse-translation candidates from every pair of missing residues, not only compare to the first missing residue. For s=2 and s=4 the maximum absolute cross-difference of the unreduced numerator/denominator pairs is respectively 195 and 265 (loop over all pairs (a,b),(c,d) and take max |ad−bc|). The denominators have absolute value at most 60. Thus the rational histograms above agree with their modular versions for p>664, with room to spare.

Archive transfers: [the blue/black tournament line read](https://github.com/eliottcassidy2000/math/blob/ada2a00560221cebc511c7874e72760be206b3ba/05-knowledge/results/metagraph_parity_views_20261203/COLOR.md) distinguishes incidence totals from named line meetings; [seven-line square-root surfaces](https://github.com/eliottcassidy2000/math/blob/ada2a00560221cebc511c7874e72760be206b3ba/05-knowledge/results/six_seven_geometry_20261025/SYNTHESIS.md) suggest isolating the specific concurrence rather than perturbing every line; [Petersen's norm-lattice chart](https://github.com/eliottcassidy2000/math/blob/ada2a00560221cebc511c7874e72760be206b3ba/05-knowledge/results/petersen_norm_R10_golay_parity_20261211.md) motivates an incidence normal form before counting reductions. The [earlier mean singular series for the tent slope](https://github.com/eliottcassidy2000/math/blob/ada2a00560221cebc511c7874e72760be206b3ba/research/gilbreath-tent-mean-singular-series-line-arrangements.md) supplied the arrangement identity; the large-pencil uniform defect is the refinement here.
