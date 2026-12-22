# The three-shift damaged packet is an exact Teichmüller triangle defect

Local Project 03, extending [Lagrange's weighted-minor residual law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb93c57dae77231717e8d63e5b180f11b09851fa/research/lagrange-project03-damaged-packet-weighted-minor-residual-quotient.md). This is a classification of the named scalar cyclic residual module, not of the ambient arithmetic geometry or absolute shtuka.

Let depths a_1≥a_2≥...≥a_m≥0 and let z_i be distinct tame scalar roots with distinct residues. Use packet shifts (0,1,3), columns 1,z,z³. Put h=v_p(z_1+z_2+z_3). For m≥4, the quotient has nonzero-factor list (including possible zero depths if desired)

    min(a_3,a_4+h), a_5,...,a_m

and three extra zero exponents; for m=3 its list is min(a_3,h) and two extra zeros. Infinite h is allowed.

Proof: the first two columns pivot on the two deepest rows with a unit determinant. Eliminating them creates no extra lower relations since all other depths are no larger. The remaining column at row i is exactly (z_i−z_1)(z_i−z_2)(z_i+z_1+z_2), by subtracting the linear interpolant of z³. If h=0, the third deepest pivot is a unit and deletion gives the formula. If h>0 only the third row has residue zero; every shallower row has unit coefficient. Pivot the deepest of those (row 4), and eliminate its cyclic generator. Its single residual relation has carry at row3 of valuation a_4+h, and on every row i≥5 is annihilated by the existing diagonal relation. This proves the full list, not just total length. With only three rows, the last column is directly the relation of valuation h. 500 direct modular Smith tests p=7,11,59,79,83 passed.

## The missing valuation is a finite logarithm, then a higher congruence

Restrict to prime-field Teichmüller units p>3. Divide the top sum by z_1, and let t=z_2/z_1=[x]. A nonunit third minor forces z_3/z_1=[−1−x]=−[1+x]. Define S=1+t−[1+x] and

    H_p(X)=((1+X)^p−1−X^p)/p.

Then exactly h=1+v_p(H_p(t)), including infinity. In fact 1+t=[1+x]+S, and since all three units are fixed by p-th power, (1+t)^p−1−t^p=(p−1)S+ terms divisible by S², with p−1 a unit. Consequently:

- h≥2 iff H_p(x)=0 mod p, i.e. the finite logarithm sum Σ_(j=1)^(p−1) (−1)^(j−1)x^j/j vanishes.
- h≥3 iff H_p(x)=0 mod p², i.e. (1+x)^p−1−x^p=0 mod p³. The choice of integer lift x is immaterial: H'_p(x)=(1+x)^(p−1)−x^(p−1)=0 mod p whenever x≠0,−1 mod p, so H_p(t)≡H_p(x) mod p².
- For h≥4, use t=x+p q mod p² (q=(x^p−x)/p mod p) and H_p(t)≡H_p(x)+p q H'_p(x)+p²q² H''_p(x)/2 mod p³. Higher digits of t do not affect this precision because H'_p(x) is divisible by p.
- h=∞ iff the three unit roots form an equilateral triple: an exact algebraic sum of three roots of unity can be embedded into C, where three unit vectors sum to zero only at equal angular spacing, and conversely the cyclotomic identity holds. Hence x²+x+1=0 mod p and p≡1 mod 3.

The ordinary finite-log polynomial has roots 0 and −1 simple; every other root exactly double, since H''_p(x)≡1/[x(1+x)] mod p. Its degree p−1 gives at most (p−3)/2 nontrivial roots. In the distinct-marked-triangle setting the permutation of three unit roots produces the six fractional-linear normalized labels; apart from the equilateral pair all orbits have six elements. In particular, the number of generic valuation≥2 triangle types modulo common multiplication and permutation is at most floor((p−3−4δ)/12), δ=1 if p≡1 mod3, 0 otherwise (repeated-residue orbits are excluded, so their roots can only reduce the bound).

The connection to the historical Fermat-line polynomial is exact, not metaphor; see [Lynch's thesis abstract on its complex and finite-field aspects](https://www.maths.tcd.ie/pub/ims/bull70/Lynch.pdf). Our statements above are direct elementary derivations.

## Complete finite scan

For primes 5≤p≤16000 and distinct unordered normalized triples 1,x,y, where 2≤x<y=p−1−x, omit the exact equilateral triangles. There are 6,978,300 cases of h=1 and **879 of h=2** (293 generic permutation/scaling orbits); no h≥3 in this range. The first h=2 prime is **59**, with residues 1,3,55 and lifts 1,136057,41473 mod59³. Their sum 177531=51·59², not divisible by 59³. With depths (5,5,5,1) and fourth residue 2, the residual cyclic depth is 3: neither a deepest-unit deletion nor a shallow greedy deletion gives it. This is finite evidence only. It is not a theorem excluding larger h.

```js
const N=16000,a=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!a[p])for(let j=p*p;j<=N;j+=p)a[j]=1;
const pow=(a,b,m)=>{let r=1n;a=BigInt(a);while(b){if(b&1n)r=r*a%m;a=a*a%m;b>>=1n}return r};
let hist={},first=null;
for(let p=5;p<=N;p+=2){
 if(a[p])continue;let z=BigInt(p),f=[],t=p-1;
 for(let q=2;q*q<=t;q++)if(t%q===0){f.push(q);while(t%q===0)t/=q}if(t>1)f.push(t);
 let g=2;while(f.some(q=>pow(g,BigInt((p-1)/q),z)===1n))g++;
 const m=z**3n,G=pow(g,z*z,m),R=Array(p);let v=1n;
 for(let i=0;i<p-1;i++){R[Number(v%z)]=v;v=v*G%m}
 for(let x=2;x<(p-1)/2;x++){
  let y=p-1-x;if((x*x+x+1)%p===0)continue;
  let v=(1n+R[x]+R[y])%m,k=v%z**2n!==0n?1:v!==0n?2:3;hist[k]=(hist[k]||0)+1;
  if(k>=2){if(!first)first=[p,x,y];const d=(pow(x+1,z,m)-1n-pow(x,z,m)+m)%m;
  if(d%z**2n!==0n||(d===0n)!==(k===3))throw Error("criterion")}
 }
}
if(hist[1]!==6978300||hist[2]!==879||(hist[3]||0)!==0||first.join()!=="59,3,55")throw Error("scan");
```

## Three historical bridges

- [October Fermat and Wieferich order compiler](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/05-knowledge/results/fermat_wieferich_order_20261014e.md): the first nonzero carry decides when an extra digit grows. Here h is an additive triangle, not a single multiplicative order, and it determines a precise capped residual depth.
- [November signed Collatz mirror unit lifts](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/05-knowledge/results/chanpak_mirimanoff_unit_lifts_20261122/MIRROR-UNIT.md): a legal affine zero-preimage's Teichmüller discrepancy measures its script's Fermat quotient, independent of the power-of-two clock. Our three-root discrepancy is the additive analogue and its finite-log criterion is literal.
- [December Fermat-line real interlacing](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/lagrange_fermat_line_mirimanoff_interlacing_20261212.md): quotient by the six Möbius labels of the Fermat-line root. In the finite-field triangle scan those same permutation labels give exactly three unordered normalized representatives per generic orbit. The real interlacing does not imply a bound on p-adic h.

Next: shifts (0,1,k) give higher Schur polynomials (complete homogeneous symmetric functions), and multiple shallow rows can simultaneously have nonunit coefficients; classify which carry depth survives with the weighted-minor law. No global shtuka or Fermat conclusion.
