# What the cyclic tournament simplex metric forgets at composite sizes

The [cyclic 13-vertex integral dictionary](https://github.com/eliottcassidy2000/math/blob/b9d591b6d01d604892555eb57ec4dcaa6e97eb7f/research/tournament-ternary-thirteen-integral-simplex-and-smith-clocks.md) reads the anchored simplex metric from the squared skew matrix. This raises a reverse question: can that metric recover the arcs? For named cyclic coordinates it can, up to converse, at **every prime size**. At **every odd composite size** there is an ambiguity beyond converse. At a prime square the imprimitive exception is completely classified.

Use a skew circulant sign chart S with S_ij=a(j−i), a(0)=0 and a(−r)=−a(r)∈{±1} for r≠0. The [anchored tournament simplex](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md) has Gram I−S². Its rows all have squared norm n, so even their labelled pair distances alone determine that Gram. Every circulant tournament has zero score divergence.

## Prime rigidity

If two charts give the same metric, their squares agree. At a primitive nth root ζ the Fourier eigenvalues are A(ζ),B(ζ) for the two integer coefficient polynomials. Equality of squares in the cyclotomic field forces B(ζ)=A(ζ) or −A(ζ). Therefore the same sign holds on every primitive frequency by Galois conjugacy. For prime n these are all the nonzero frequencies, and the zero frequency vanishes by skewness. Inverting the finite Fourier transform gives exactly the original or its converse. For arbitrary n the same proof gives one sign per nonzero cyclotomic frequency packet, with no constraint attributed to packets where the eigenvalue is zero.

## An exact odd-index construction

Let H be a nontrivial proper subgroup of Z/n with n odd. On each coset different from H, use a constant sign taken from an odd quotient tournament; inside H use an independent odd tournament. Write the resulting sign function as l+h, with l lifted from the quotient, vanishing on H, and h supported on H. Their cyclic convolution vanishes: on a fixed translated H-coset, l is constant and Σ_H h=0. Therefore l+h, −l+h, l−h, and −l−h have identical convolution squares, hence identical simplex metrics. All are distinct and two are not related merely by global converse. This is a labelled circulant statement; it need not imply that the graphs are nonisomorphic after arbitrary relabellings.

More generally flip the Fourier packets that factor through the quotient Z/n→(Z/n)/H. Their sum is the coset-average projector L. This operation sends a to a−2La. The new chart has unit signs iff a is constant on every coset outside H. Indeed a coset containing both signs forces La=0 if both new values are to be unit signs, impossible for a mixed coset of odd size. The zero coset has average zero by skewness, so remains unchanged. This pins the obstruction to the cyclic modules, not a numerical metric coincidence.

## Exact prime-square fibers and count

At n=p² there are just two nonzero frequency packets, of orders p and p². Up to global converse, the only possible new chart therefore flips the quotient packet of order p, already classified above. Consequently all labeled distance fibers have size 2, except the coset-constant charts described above, which have size 4. Both packets are nonzero in those charts, since both quotient and inner tournament are nonzero and their Fourier contributions have disjoint support. The exceptional count is 2^(p−1), independently choosing the two p-vertex tournament patterns. The number of distinct labelled distance arrays is exactly
```
2^((p²−3)/2) − 2^(p−3).
```
For n=9 the 16 labelled cyclic sign charts give seven arrays: one fiber of size four and six of size two. An explicit pair keeps the quotient signs and flips only {3,6}: their forward residue sets are {1,3,4,7} and {1,4,6,7}. They are not converses in the marked labeling. This is the score-zero part of the frieze/simplex discussion; it supplies no physical Mondrian seam or packing.

## Replay
```js
for(const p of [3,5]){
 const n=p*p, m=(n-1)/2, G=new Map();
 for(let q=0;q<2**m;q++){
  const a=new Int8Array(n);
  for(let j=1;j<=m;j++){a[j]=(q>>(j-1)&1)?1:-1;a[n-j]=-a[j];}
  const k=Array.from({length:m},(_,l)=>{
    let j=l+1,s=0;for(let i=0;i<n;i++)s+=a[i]*a[(i+j)%n];return s;
  }).join();
  G.set(k,(G.get(k)??0)+1);
 }
 if(G.size!==2**((n-3)/2)-2**(p-3)||
    [...G.values()].filter(x=>x===4).length!==2**(p-3)||
    [...G.values()].some(x=>x!==2&&x!==4))throw Error(p);
}
```
