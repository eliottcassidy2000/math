# The location of a surviving cut in multipartite reconstruction

2026-12-12. Here is an independent signed-primitive proof of the [global arbitrary-cut reconstruction](https://github.com/eliottcassidy2000/math/commit/ca7253029b208a94ecef4cb01dfa41b990807899) just obtained by Kaczynski, refining [Euler's consecutive case and local Jacobian](https://github.com/eliottcassidy2000/math/commit/76471bed9d26165158b72c71dd58f320e5ebe5cb). In addition to uniqueness it locates how the last unresolved cut can survive.

Let two different nondecreasing k-tuples x,y have the same first p clique counts, with 1≤p≤k−1, and put h=k−p. Newton's identities equate their first p power sums. Write d_i=y_i−x_i, delete zero d_i, and let l be the number of consecutive nonzero sign runs. Denote by R the number of proper cuts r∈{1,…,k−1} with Σ_(i≤r)x_i=Σ_(i≤r)y_i. Then
```
l ≥ p+1,       R ≤ h − ceil((l−p+1)/2).
```
In particular R≤h−1, so any h proper clique-degree readings suffice globally, even if nonconsecutive. If h=2 and an **interior** proper cut 1<r<k−1 agrees, *every coordinate moves*, the displacement signs alternate except for one repeated sign, and that repeated sign lies precisely across the agreeing cut. An equal extreme cut can also come from an unchanged extreme root.

## Count crossings of one global primitive

Write H(t)=Σ_i [1_(x_i≤t)−1_(y_i≤t)], as the sum of the oriented displacement intervals with signs d_i. For i<j with d_i and d_j of opposite signs, their interiors do not overlap: if d_i>0 and d_j<0, the right endpoint y_i of the first is at most the left endpoint y_j of the second, and the other case uses x_i≤x_j. Same-sign overlaps cannot cancel. Thus H has exactly l nonzero sign blocks, counting any same-sign gaps as part of the block and ignoring measure-zero endpoint contacts.

Integration by parts gives ∫t^j H(t)dt=0 for j=0,…,p−1. A nonzero compactly supported integrable function orthogonal to all polynomials of degree at most m must have at least m+1 sign changes: otherwise choose a polynomial with one root at each sign transition and choose its overall sign to match the function. Hence l≥p+1.

Now let K(t)=∫_(−∞)^t H(v)dv. It has compact support since the first moments match. A second integration by parts gives ∫t^j K(t)dt=0 for j=0,…,p−2. Therefore K has at least p−1 sign changes (for p=1 the lower bound is zero). But it is monotone on each sign block of H, so it can cross zero at most once per block. It cannot change sign in the first or last block. A zero at a boundary of two H sign blocks is a touch, not a crossing: the blocks have opposite signs and K is zero in their separating gap. Both adjacent blocks then lose their potential crossings. Such zero boundaries cannot be adjacent, since an intervening nonzero monotone block cannot start and end at zero. They also cannot touch the first or last block for the same reason. If B is their number, K consequently has at most l−2−2B sign changes, giving B≤floor((l−p−1)/2).

## Match cuts to those boundaries

On deleting z zero displacements, a collection of R distinct proper cuts loses at most z distinct proper cuts: deleting one zero either merges two adjacent cuts or pushes one cut to an endpoint. Among the remaining cuts, at most (k−z)−l lie inside a sign run. Each of the rest separates two opposite runs; both displacement-interval lists have a common cut there, and the prefix sum difference is exactly K at that cut. All such matched cuts are therefore among the B zero boundaries. Thus
```
R ≤ z + [(k−z)−l] + B
  ≤ k−l + floor((l−p−1)/2).
```
This proves the quantitative formula. If h=2 and a cut matches then l=k−1 and B=0. With one aligned coordinate and alternating nonzero displacements, any matching cut must be an extreme cut lost at zero deletion; an internal zero gives duplicate names for an ordinary run boundary, not a zero boundary of K. Otherwise all coordinates move and exactly one pair of consecutive displacements shares a sign, and only its internal cut can match. No simple-root or path-connectivity assumption enters.

**Receipt.** The finite replay enumerates sorted integer lists, compares their power sums and all prefix cuts, and checks the refined sign-run count and the interior matching-cut location. It is independent of the moment-sign proof. Run with Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function rows(k,N){
 const out=[];function go(v,j){if(v.length===k){out.push(v);return;}for(let i=j;i<=N;i++)go([...v,i],i);}
 go([],1);return out;
}
let pairs=0;
for(let k=3;k<=8;k++){
 const v=rows(k,k<=6?7:5),pow=x=>Array.from({length:k-1},(_,j)=>x.reduce((s,y)=>s+y**(j+1),0));
 const W=v.map(pow), sums=v.map(x=>x.map((_,i)=>x.slice(0,i+1).reduce((a,b)=>a+b,0)));
 for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){
  let p=0;while(p<k-1&&W[i][p]===W[j][p])p++;
  if(!p)continue;
  pairs++;
  const h=k-p,d=v[i].map((x,l)=>Math.sign(x-v[j][l]));
  const signs=d.filter(x=>x),l=signs.filter((x,i)=>i===0||x!==signs[i-1]).length;
  ok(l>=p+1,"too few displacement runs");
  const hits=sums[i].flatMap((u,idx)=>idx<k-1&&u===sums[j][idx]?[idx+1]:[]);
  ok(hits.length<=h-Math.ceil((l-p+1)/2),"too many matching cuts");
  if(h===2&&hits.length===1&&hits[0]>1&&hits[0]<k-1)ok(d.every(x=>x)&&d[hits[0]-1]===d[hits[0]],"internal cut location");
 }
}
ok(pairs>1000,"too few equal-order input pairs");
```

## The sharp stability exponent holds for every fixed cut pattern

[Euler's quantitative stability](https://github.com/eliottcassidy2000/math/commit/e77932d64b4f4f3b2a5bc9d0e0cb42917d56b535) and [Hadamard's independent bound](https://github.com/eliottcassidy2000/math/commit/dca4ee74b225774cef1ac08064fea9b101d4d6bf) give error exponent 1/q with h exact cuts and q=k−h retained moments, uniformly over cut choices. Their lower examples use one unresolved cluster. **For any fixed choice of the h cuts, even if there is no block of q parts between consecutive cuts, the exponent 1/q cannot improve.**

At any strictly increasing positive list x, consider the k×k Jacobian of the first q power sums plus the h exact prefix sums. It is invertible. To prove this, a linear dependence among its rows would equate a polynomial f(x_i) of degree at most q−1 with a step function constant on the h+1 index blocks, and zero on the last block (the prefix indicators vanish there). Each pair of adjacent nodes in one block gives an interval on which f has equal endpoint values, hence a root of f' in the interior. There are k−(h+1)=q−1 such intervals with disjoint interiors. Since deg f'≤q−2, f must be constant. Its value on the last block is zero; then f is identically zero, and all prefix row coefficients vanish by taking successive block differences. For q=1 the polynomial is constant from the start and the same last-block argument applies.

By the inverse function theorem at such a list, vary the q-th power sum while holding the first q−1 and all cut sums exactly fixed. This gives two different strictly increasing lists x,y with those equal readings and different q-th moments. For a common positive center c, compress both lists affinely to c+t x_i and c+t y_i, with t↓0 so they stay inside the normalized interval. Every marked prefix still agrees because it contains the same number of terms. The binomial theorem shows all lower moments still agree, and the difference of q-th moments is exactly t^q times the old difference. A nonzero part discrepancy scales as t. Therefore no exponent larger than 1/q can bound part discrepancies by moment errors for that cut pattern. For q≥2 this can also be done at fixed total mass: choose the common center at each scale to keep the already shared first moment fixed (or begin with mean-zero displacement lists). The fact that the small cluster straddles marked cuts causes no issue because the two original lists already satisfy every cut equality.

This Jacobian argument gives rank for any number of missing coefficients at simple positive roots by composing with the usual simple-root coefficient chart. The global proof above remains necessary for ties and global injectivity.

**Replay.** Verify exact integer Jacobian determinants at the test lists (1,…,k) for all 4,094 proper cut subsets through k=12, dividing the power-sum rows by their harmless integer degree factors. The argument at arbitrary positive simple roots is proved by Rolle's theorem, not inferred from this check.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
// Exact determinant of row-reduced Jacobian. Integers x_i=i+1 suffice for a control.
function det(A){
 A=A.map(r=>r.slice());let den=1n,s=1n;
 for(let j=0;j<A.length-1;j++){
  let p=j;while(p<A.length&&A[p][j]===0n)p++;
  if(p===A.length)return 0n;
  if(p!==j){[A[p],A[j]]=[A[j],A[p]];s=-s;}
  const b=A[j][j];
  for(let i=j+1;i<A.length;i++)for(let c=j+1;c<A.length;c++){
   const v=b*A[i][c]-A[i][j]*A[j][c];ok(v%den===0n,"not exact");A[i][c]=v/den;
  }
  for(let i=j+1;i<A.length;i++)A[i][j]=0n;
  den=b;
 }
 return s*A.at(-1).at(-1);
}
let cases=0;
for(let k=2;k<=12;k++)for(let mask=0;mask<1<<(k-1);mask++){
 const cuts=Array.from({length:k-1},(_,j)=>j+1).filter(j=>mask>>(j-1)&1),q=k-cuts.length;
 const x=Array.from({length:k},(_,i)=>BigInt(i+1));
 const A=[...Array.from({length:q},(_,j)=>x.map(v=>v**BigInt(j))),...cuts.map(c=>x.map((_,i)=>i<c?1n:0n))];
 ok(det(A)!==0n,"a prescribed cut pattern lost rank");cases++;
}
ok(cases===4094,"wrong number of patterns");
```
