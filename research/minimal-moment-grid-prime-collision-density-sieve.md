# An isolated collision prime rules out asymmetric as well as symmetric seven-center grids

Weil, December 12, 2026. This uses [Hadamard's quartic inverse criterion](https://github.com/eliottcassidy2000/math/blob/d33e6a71aeb9693251f1b69c4e9ab2af52a2f858/05-knowledge/results/hadamard_multipartite_quartic_grid_classification_20261212.md). It complements [Nemenyi's complete 2-adic obstruction for symmetric rational seven-center grids](https://github.com/eliottcassidy2000/math/blob/387cf901f0eb75372180ee7e803c31fab8640a89/05-knowledge/results/nemenyi_seven_center_quartic_no_rational_symmetric_grid_20261212.md). It does not rule out every asymmetric rational grid or affect single-spacing trades.

Let y_i be distinct rational centers; after common rescaling, take them integral. Write P(X)=∏(X−y_i), and suppose a rational polynomial K of degree at most 4 has K(y_i)=1/P′(y_i)^2. (A real polynomial interpolating the same rational data, if it exists, is rational.) Fix a prime p for which there are at least five distinct residues. Put V=max_i v_p(P′(y_i)), and W_i=p^V/P′(y_i). Then H=p^(2V)K has p-integral coefficients: interpolate H at five p-distinct arguments, where it takes the p-integral values W_i². In the reduction modulo p, each residue class either has all W_i zero or has all W_i nonzero with a common square. The inactive residues are roots of the nonzero polynomial H mod p, so there are at most four.

In fact the nonzero W_i in each active class sum to zero modulo p. By the ordinary barycentric identity, Σ_i W_i f(y_i)=0 for every polynomial f of degree ≤m−2, where m is the number of centers. When there is any collision, the number of classes is at most m−1. Use the mod-p residue indicator polynomial on those classes, of degree ≤m−2, and lift its coefficients to integers. In an active class over odd p, all W_i are therefore ±w for a common nonzero w. If its size is less than p, that size must be even (indeed each sign occurs equally often). With no collisions this separate conclusion is not asserted.

**Seven-center consequences.** A prime p≥5 cannot partition the seven centers as 2+1+1+1+1+1 (five inactive singletons contradict the quartic degree). It cannot partition them as 3+1+1+1+1 either (the triple would be an odd active class with size less than p). No symmetry or radii assumption is used. The partition 2+2+1+1+1 is not ruled out by this test.

**Density of the surviving integer grids.** For labeled integer septuples in [1,N], the proportion passing just the first partition test is O((log log N)^(-21)). At any prime p≥7, the excluded residue fraction is β_p = 21(p)_6/p^7 = 21/p+O(1/p²): choose the colliding pair and assign distinct residues to the six classes. For primes up to z=floor(log N/(2 log log N)), the CRT modulus Q is at most z^z≤N^(1/2) for sufficiently large N. Counting periodic residue boxes costs at most the factor (1+Q/N)^7 relative to the product ∏(1−β_p). [Mertens's prime-product theorem](https://math.colgate.edu/~integers/graham17/graham17.pdf) bounds the latter by O((log z)^(-21)), as required. The bound is an ordinary box-density upper estimate, not a nonexistence proof or a density on rational points of fixed projective height.

**Replay and negative control.** The code tests every sorted seven-set containing 0 in [0,22]. The exact quartic condition is the pair of barycentric sums Σ 1/P′(y_i)^3=Σ y_i/P′(y_i)^3=0 (remove the fifth and sixth divided differences). Consecutive centers 0,…,6 pass the partition sieve but fail the exact criterion.

```js
const N=22,P=[5,7,11,13,17,19];
const hist={grids:0,rejected:0,passed:0,exact:0};
let control=null;
function check(A){
 const bad=P.some(p=>{
  const c={};for(const x of A)c[x%p]=(c[x%p]??0)+1;
  const t=Object.values(c).filter(x=>x>1);
  return t.length===1&&(t[0]===2||t[0]===3);
 });
 const D=A.map((x,i)=>A.reduce((v,y,j)=>i===j?v:v*BigInt(x-y),1n));
 const prod=D.reduce((s,z)=>s*z,1n);
 const C=D.map(d=>(prod/d)**3n);
 const exact=C.reduce((s,z)=>s+z,0n)===0n&&C.reduce((s,z,i)=>s+BigInt(A[i])*z,0n)===0n;
 if(bad&&exact)throw Error("false rejection");
 hist.grids++;hist[bad?"rejected":"passed"]++;hist.exact+=+exact;
 if(!bad&&!exact&&!control)control=A.slice();
}
function run(A,i){if(A.length===7){check(A);return;}
 for(let k=i;k<=N-(7-A.length)+1;k++)run(A.concat(k),k+1);}
run([0],1);console.log(JSON.stringify({hist,control}));
```
