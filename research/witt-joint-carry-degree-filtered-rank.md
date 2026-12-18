# Joint Witt carry rank with a total-degree ceiling

18 December 2026. [Heraclitus's single-digit tensor carry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/585e57c6be2006213c30032574eabcb60a2293ea/sources/heraclitus-witt-higher-precision-exact-tensor-carry.md) costs m−1 for a fixed pure output at m=p^r. [Ramanujan](https://github.com/eliottcassidy2000/math/blob/4de502e8daa2ad6dcf9cdba0e9bd8239ff6abc12/research/ramanujan-witt-simultaneous-carry-curvilinear-minimum.md) and [Hardy](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1a2254866ebdd92d505cf3968cf2bb2fbd1b241e/sources/hardy-witt-mixed-direction-carry-perfect-imperfect-ranks.md) show why a separately chosen scalar report need not pay for every marked axis. Here the output is a **vector**, and the same scalar products must serve every output. The minimum number of shared rank-one terms is exactly **d(m−1)** for d independent outputs, provided their corrections are supported in total degree at most m. No optimality assumption on any individual output is needed.

Let H=K[y_1,...,y_d]/(y_i^(pm)), characteristic p, with augmentation ideal J. Take F:H→K^d with F(y_i^m)=e_i and F of every monomial of total degree >m equal to zero. Each component is the appropriate pure new coefficient plus an old functional (coordinate exponents <m); in degree m, *all* mixed entries are allowed and so are all lower-degree old terms. Consider B:J×J→K^d, B(a,b)=F(ab). A shared rank-one term is ℓ(a)r(b)v with v a fixed output vector. The same theorem applies with extra variables and independent named columns by restricting to d marked variables for the lower bound and setting the unwanted entries to zero for the attaining lift.

## Sharp lower bound by avoiding powers at every degree

For 1≤j<m let V_j be the homogeneous degree-j probes, and take the bidegree block C_j: V_j→Hom(V_(m−j),K^d). Extend scalars to an algebraic closure, which does not change flattening ranks. For every nonzero linear form L=Σ a_i y_i, the kernel of C_j misses L^j, since
```
C_j(L^j)(L^(m−j)) = F(L^m) = (a_1^m,...,a_d^m) ≠ 0.
```
The projective power locus [L^j] has dimension d−1: the morphism has finite fibers, since proportional powers have proportional linear factors (also when p divides j). A linear kernel avoiding this locus has codimension at least d by the [projective dimension theorem](https://www.therisingsea.org/notes/hartshorne1-7.pdf#page=2). Compare the archive's [Witt projective-avoidance card](https://github.com/eliottcassidy2000/abstract-structures/blob/f0afddf28a4ced519e67366b906ff6f9aebdfc70/abstract-concepts/fractional-witt-character-support-and-projective-avoidance.md): here the locus is a power image rather than a finite character support, and avoidance gives a *lower* bound.

In the left flattening of B choose a full-rank d×d minor of each C_j. The matching rows have degree j, the columns have probe degree m−j and an output label. These minors use disjoint rows and columns across j. Order them by increasing j. Each strictly lower block vanishes by the total-degree ceiling; the assembled d(m−1)-square minor is invertible. Every shared rank-one term gives at most one unit of flattening rank. Conversely the bare coordinate lifts have exactly d(m−1) explicit terms, indexed by (i,j), each pairing the y_i^j and y_i^(m−j) probes and feeding output i.

The cap is on the **probe degree** of the correction, not on the composition-algebra filtration. Unrestricted old terms can occupy those formerly zero blocks, so this proof does not give the same universal bound there. In characteristic two at m=2,d=2, recording just the sum permits the all-ones rank-one matrix by an old xy correction; keeping the two outputs requires two channels even if neither reported axis is individually optimized. As in the [four-coset gluing archive](https://github.com/eliottcassidy2000/math/blob/60d44134e4eadbbb34c8eaf41988ba412e5c284e/research/lonely-runner-four-coset-tensor-seam-recursion.md), the named interface and a marginal are different objects, but the counts themselves do not transfer.

## Exact replay

For the degree-m-only blocks the exhaustive census is (p,m,d; cases; min/max flattening rank): (2,2,3; 512; 3/3), (3,3,2; 81; 4/5), (2,4,2; 64; 6/9). A second census allows all old terms of degree ≥m; lower terms are set to zero, not enumerated. It restricts both inputs to the old positive box; any positive input outside that box sees zero, since the pure degree-m terms require both input degrees positive. The respective censuses are (4096; 3/6), (729; 4/7), (4096; 6/14). These support testing the unrestricted question but are not its proof. All ranks counted here are flattenings, not assertions about the tensor rank of every individual lift.

```js
function test(p,m,d,uncapped=false) {
 const all=[];function gen(a){if(a.length===d){all.push(a);return;}for(let k=0;k<=m;k++)gen([...a,k]);}gen([]);
 const deg=a=>a.reduce((s,x)=>s+x,0);
 const U=all.filter(a=>deg(a)>0&&(uncapped?a.every(x=>x<m):deg(a)<m)), C=all.filter(a=>(uncapped?deg(a)>=m:deg(a)===m)&&a.every(x=>x<m));
 const ids=new Map(C.map((a,i)=>[a.join(),i]));
 const pure=a=>a.findIndex(x=>x===m);
 function rank(A){let r=0;for(let j=0;j<A[0].length&&r<A.length;j++){
  const i=A.findIndex((x,i)=>i>=r&&x[j]);if(i<0)continue;
  [A[i],A[r]]=[A[r],A[i]];const inv=Array.from({length:p},(_,k)=>k).find(k=>k*A[r][j]%p===1);
  for(let l=r+1;l<A.length;l++){const c=A[l][j]*inv%p;if(c)A[l]=A[l].map((x,k)=>(x-c*A[r][k]+p*p)%p);}r++;
 }return r;}
 let lo=Infinity,hi=0,T=p**(d*C.length);
 for(let n=0;n<T;n++){const z=Array.from({length:d*C.length},(_,i)=>Math.floor(n/p**i)%p);
  const A=U.map(a=>U.flatMap(b=>{const w=a.map((x,i)=>x+b[i]);return Array.from({length:d},(_,i)=>{
   if(deg(w)<m)return 0;const k=pure(w);if(w.some(x=>x>=m))return Number(k===i&&deg(w)===m);return z[d*ids.get(w.join())+i];
  });}));
  const r=rank(A);lo=Math.min(lo,r);hi=Math.max(hi,r);
 } if(lo!==d*(m-1))throw Error("wrong minimum");
 return {p,m,d,T,lo,hi};
}
for (const [p,m,d] of [[2,2,3],[3,3,2],[2,4,2]]) {
 console.log(test(p,m,d),test(p,m,d,true));
}
```

This is a finite coefficient-interface theorem, not a reconstruction of the advertised absolute shtuka or a comparison on its Lean witness.
