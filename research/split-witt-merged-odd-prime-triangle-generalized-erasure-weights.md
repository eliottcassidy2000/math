# Generalized erasure hierarchy after physically merging triangle reports

Continue [Shannon's merged second erasure weight](https://github.com/eliottcassidy2000/abstract-structures/blob/a09d2e591d19857f6a7166eb334733201ce0ed8b/abstract-concepts/witt-projective-triangle-second-erasure-weight.md), [Euler's change in the minimizing pairs](https://github.com/eliottcassidy2000/absolute-shtuka/blob/55085757a7446f17d2f3f6428eb09f5965fd6f05/sources/split-witt-merged-odd-prime-triangle-second-erasure-weight.md), and the [ordered vector-gauge hierarchy](https://github.com/eliottcassidy2000/math/blob/1b2cfc8b236b1a9a0e53fb8dde612d133f719448/research/split-witt-odd-prime-triangle-generalized-weights-and-second-shell.md).

Use the oriented report g(a)+g(b)−g(a+b) on V=F_p^r, p odd, g(0)=0, but keep **one** read per nonzero projective coefficient row: proportional rows are a single physical coordinate. Let N=p^r≥19 and let ℓ=(3N−3)/2 for p≥5 or (3N−7)/2 for p=3. For 1≤s≤N/4 write

    B_s = sℓ − 3 binom(s,2).

If 2B_s+(N−1)·1_{p=3}<N²/6, the s-th generalized erasure weight of this merged bank is **B_s**. The minimizing subspaces are exactly the spans of single-site changes at s named nonzero points S with:
1. no x,y∈S distinct and with x+y∈S;
2. additionally for p=3, no antipodal pair in S.

Doubling x→2x is not prohibited for p≥5, unlike the ordered theorem. In the physical ternary rank-four phase bank (N=81), the first four thresholds are **118, 233, 345, 454**, rather than **238, 470, 696, 916** ordered reads. The fourth value is not half of 916.

## Exact physical row inventory and common gauge

After deleting reports involving a zero input, a row has two or three effective terms. A distinct-three row has coefficient pattern 1,1,−1; its projective class has exactly two ordered reads (input reversal). This uses p odd: multiplying by −1 cannot turn the two-plus pattern back into itself with another named output. The two-term rows come from antipodes or a diagonal; for p≥5 antipodes reverse and diagonals are singletons, with no proportional-class collision involving a different rule. For p=3 the two diagonals and two antipodal input orders on {x,−x} all belong to one projective row. Thus physical row multiplicities are 1 or 2 for p≥5, and 2 or 4 for p=3, with exactly (N−1)/2 classes of size four.

Now fix a report subspace whose erased physical support D≤B_s. Stack its phases into one column vector λ. Its expanded ordered support is ≤2D for p≥5, and ≤2D+(N−1) for p=3, since the only extra copies are in the antipodal classes. The threshold gives ordered failure fraction <1/6. Apply vector majority as in the ordered theorem, obtaining one linear gauge for the whole subspace and active column count m<N/4. The nonzero columns span F_p^s, so there are at least s projective coefficient classes.

## The cancellation budget

Each active point touches ℓ physical rows. Any pair touches three shared rows, except a ternary antipodal pair, which touches just one. For p≥5 this remains true at doubling pairs: the overlapping diagonal that had no reversed copy exactly repays the missing ordered pair incidence. If A counts ternary antipodal pairs in the active support (zero for p≥5), and T_live is the number of noncanceling all-active rows with three effective distinct points, the exact support identity is

    D = mℓ − 3 binom(m,2) + 2A − E_2 + T_live.

Here E_2 counts canceled physical rows with exactly two active effective terms. Indeed point-star inclusion–exclusion adds back all fully active three-point rows, then zero-sum rows subtract their own contribution. A two-term cancellation requires two collinear nonzero vectors λ(x),λ(y), and every such pair has physical codegree at most three. Hence E_2≤3 binom(m−s+1,2) by concentrating duplicate projective classes. Writing j=m−s gives

    D ≥ B_s + j(ℓ−3m).

Since N≥19 and m<N/4, ℓ−3m>0, so equality requires m=s. The columns are then independent, E_2=0, and no fully active distinct-three row can cancel. Equality becomes A=T_live=0, exactly the two conditions above. Their constructions exist in the stated range: in p≥5 pull back the middle-third sum-free interval under a nonzero functional; in p=3 take the affine fiber with functional value 1. Both provide ≥N/4 points, with no antipodal pairs in the latter case. Each nontrivial linear phase is supported on (1−1/p)N sites, so these small point spans inject into the report code. For p≥5, {x,2x} itself satisfies the extremal condition at s=2, even though it is not sum-free in the ordered sense.

## Archive transfers and replay

- [Exact vs noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): fix what counts as an actual read *before* pricing lost symbols. Here moving a row from multiplicity two to four changes the common-gauge expansion bound and the pair incidence, not just a normalization.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): keep the diagonal outside the reversed pair. The surviving unordered pair incidence at x,2x is a direct example of this seam accounting.
- [Across-fold seams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md): the antipodal class is a characteristic-three overlap of diagonal and input reversal. It changes the allowable extremizers. In the labelled four-vertex tournament analogy, named XOR supports describe the edited arcs but not which report rules have coalesced after projection.

The replay merges by normalized coefficient vectors and checks every pair incidence in three representative banks, plus the higher-weight extremizers.

```js
function check(p,r){
 const N=p**r, pts=Array.from({length:N},(_,i)=>i), nz=pts.slice(1);
 function add(x,y){let z=0,m=1;while(x||y){z+=m*((x%p+y%p)%p);x=Math.floor(x/p);y=Math.floor(y/p);m*=p;}return z;}
 function neg(x){let z=0,m=1;while(x){z+=m*((p-x%p)%p);x=Math.floor(x/p);m*=p;}return z;}
 const inv=pts.slice(0,p).map(i=>pts.slice(0,p).find(j=>i*j%p===1));
 const rows=new Map;
 for(const x of nz)for(const y of nz){
  const v=new Map;
  for(const [u,c] of [[x,1],[y,1],[add(x,y),p-1]])if(u)v.set(u,((v.get(u)??0)+c)%p);
  const R=[...v].filter(([,c])=>c).sort((a,b)=>a[0]-b[0]);
  const key=R.map(([x,c])=>x+':'+c*inv[R[0][1]]%p).join(',');
  const prev=rows.get(key);
  if(prev)prev.mult++;
  else rows.set(key,{R:R.map(([x])=>x),mult:1});
 }
 const sets=nz.map(()=>new Set), dup={};
 let i=0;for(const {R,mult} of rows.values()){
  dup[mult]=(dup[mult]??0)+1;
  for(const x of R)sets[x-1].add(i);
  i++;
 }
 const ell=(3*N-(p===3?7:3))/2;
 if(sets.some(s=>s.size!==ell))throw Error('degree');
 if(p===3?(dup[4]??0)!==(N-1)/2:Object.keys(dup).some(k=>+k>2))throw Error('merge weight');
 for(const x of nz)for(const y of nz)if(x<y){
  const shared=[...sets[x-1]].filter(a=>sets[y-1].has(a)).length;
  if(shared!==(p===3&&y===neg(x)?1:3))throw Error('co-degree');
 }
 const out=[];
 for(let s=1;s<=4;s++){
  const S=nz.filter(x=>x%p===1).slice(0,s);
  if(S.length<s)break;
  const n=new Set(S.flatMap(x=>[...sets[x-1]])).size;
  if(n!==s*ell-3*s*(s-1)/2)throw Error('extremizer');
  out.push(n);
 }
 if(p>=5&&new Set([...sets[0],...sets[1]]).size!==2*ell-3)throw Error('doubling case');
 return {p,N,ell,dup,out};
}
const actual=[check(3,4),check(5,2),check(7,2)];
if(actual[0].out[3]!==454)throw Error('ternary fourth');
console.log(actual);
```

This proves finite physical-report erasure thresholds in the stated range, not descent between arithmetic primes.

## Ternary improvement: charge antipodal aliases to actual failing rows

The sufficient ternary range above improves to **B_s<N(N−2)/12**, without changing the weight or equality sites. Let W be the ordered nonzero-report count of the vector phase and q the number of nonzero antipodal projective rows. Exact multiplicities give W=2D+2q. For a bad antipodal pair {x,−x} write its vector report as u=λ(x)+λ(−x)≠0. For every y,

    δλ(x,y) + δλ(−x,x+y) = u.

The N pairs of ordered rows in this display are disjoint (one row begins at x, the other at −x); pairs for different antipodal classes are also disjoint. At least one row in each pair fails, so W≥Nq. Hence W(1−2/N)≤2D, and D≤B_s<N(N−2)/12 implies W<N²/6. The rest of the vector-gauge argument is unchanged. This charges repeated physical reports to actual failing rows, rather than paying for all (N−1)/2 antipodal classes even when most are zero.

The improved cutoff is genuinely stronger: at N=729, s=43 has B_s=44,161, which is below N(N−2)/12=44,165.25 but above the previous cutoff 43,922.75. For p≥5 the same formula and original range remain in force.
