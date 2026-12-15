# The first low-rank four-moment fold collision after two periods

Continue the [low-rank one-period reduction](https://github.com/eliottcassidy2000/math/blob/9e42374a623124d9829cae56b78d83d601c1c52e/research/ramanujan_folded_smith_low_rank_moments_one_period_trade.md). Let P>=6 be the CRT period and assume the relevant ambient rank is below the box rank, so all folded packets together force equality mod x^P−1. Keep raw moments 0,1,2,3.

**Rank 4 first collides at width 2P+1 if P is odd, and 2P+2 if P is even. Rank 5 has the same first width except when P is even and P+1 is composite: then it first collides at 2P+1.** Thus for the actual bank (30,42,70,105), P=210, ranks 4 and 5 both first collide at width 422. This result is about ambient rank, so the four-point witness pads to five.

## Match residue classes and retain the displacement

Cancel common points, and match the two lists arbitrarily within each residue class modulo P. No displacement is zero after cancellation. Below 3P, its signed size is ±P or ±2P. For one directed pair x→y write u=x+y and y−x=λP. The first three moment equalities become
```
Σ λ = 0,    Σ λu = 0,    3Σ λu² + P² Σ λ³ = 0.
```
This resembles the [single marked Farey determinant](https://github.com/eliottcassidy2000/math/blob/9f80e754ded6c63b4ecaf569dac90d565cfb2f8d/05-knowledge/results/chanpak_decimal_kernel_20261122/E15-FAREY.md): separate integer coordinates survive across comparisons, rather than comparing unordered margins.

With four pairs, both signs have the same displacement lengths. Equal lengths for all four yield equal two-element midpoint multisets by the sum and square equations, hence cancellation. In the mixed case the positive side has midpoint-sums u=μ+t (long), v=μ−2t (short); the negative side has u'=μ−t, v'=μ+2t. These are the only nontrivial same-mean same-variance solutions for two atoms of weights 2 and 1. The long pair sums are even, while the short pair sums have parity P. Thus t is a nonzero integer with t≡P mod 2. The long pairs need span 2P+|t|. This span accommodates the short pairs whenever |t|<=P, so the least admissible t attains the bound. For P=210 one witness is
```
positive: 0,108,314,422
negative: 2,104,318,420.
```

## What the fifth pair reveals

For widths 2P or 2P+1 there can be one or three double displacements among five (parity forces an odd count; five cannot balance). With three doubles and excess at most one, the two same-sign long pairs must use one starting residue and the opposite long pair the other; equality of residues across opposite signs would cancel an endpoint. After reflection and global sign, their midpoints are 2P,2P against 2P+2. The two short midpoint-sums are then 2P−2±w, and the cube equation gives w²=P²−8. This is strictly between neighboring squares for P>=6, hence impossible.

With one double, orient it positively, and at width 2P+1 reflect so it starts at 0. There is one positive short pair, three negative short pairs. At width 2P the same center normalization holds without reflection. Write the three negative short midpoint-sums as 2P+B_i and the positive one as 2P+V. Then V=ΣB_i and −Σ_(i<j) B_iB_j=P². The B_i cannot equal ±P because that would share an endpoint with the long pair. At width 2P this leaves |B_i|<=P−2 by parity; the multiaffine expression −Σ B_iB_j is bounded by (P−2)² on that cube. Thus no five-pair solution exists at 2P.

Now let P=2N and width 2P+1; for odd P the rank-four witness already suffices. Divide the B_i by two. Each lies in [−N+1,N−1] or equals U=N+1. To reach −Σpair=N² exactly one must equal U: with none the maximum is (N−1)², with two the maximum is N²−2N−3, and with three the expression is negative. If the other two are b,c, the equation reads
```
(U+b)(U+c)=2N+1=P+1.
```
Both factors are at least 2. Conversely every proper factorization provides such b,c: the odd factors are at least 3 and at most N, hence both b,c are negative in the allowed interval. The positive midpoint offset U+b+c is allowed. All centers are in range, and the short pairs on opposite sides neither share midpoints nor differ by the full displacement: their offset differences in the scaled coordinates are the factors or 2U minus their sum, each strictly between 0 and 2N. The long pair shares no endpoint with the negative shorts because their offsets avoid ±N. This gives a disjoint five-pair witness, proving sharpness.

The one-period reduction rules out widths below 2P. The replay independently tests both nonzero-length patterns for the fifth pair; the P=210 obstruction is now the primality of 211 rather than a search horizon. This does not recover the full marked order or assert that a source quotient has these moments.

```js

function census(P,delta){
 const W=2*P+delta,scan=[];
 function test(plus,minus){
  const a=[],b=[];
  for(const [x,k] of plus){a.push(x+k*P);b.push(x);}
  for(const [x,k] of minus){a.push(x);b.push(x+k*P);}
  if(a.some(x=>b.includes(x)))return;
  if(a.some(x=>x<0||x>W)||b.some(x=>x<0||x>W))throw Error('range');
  for(let h=1;h<=3;h++)if(a.reduce((s,x)=>s+x**h,0)!==b.reduce((s,x)=>s+x**h,0))throw Error('moments');
  scan.push([a,b]);
 }
 for(let r=0;r<=delta;r++){
  const u=2*P+2*r,lo=P-u,hi=2*W-P-u;
  for(let B=lo;B<=hi;B+=2)for(let C=B;C<=hi;C+=2){
   const N=-P*P-B*C,S=B+C;
   if(S){
    if(N%S)continue;const D=N/S,V=B+C+D;
    if(D<lo||D>hi||V<lo||V>hi||(D-lo)%2||(V-lo)%2)continue;
    test([[r,2],[(u+V-P)/2,1]],[[ (u+B-P)/2,1],[(u+C-P)/2,1],[(u+D-P)/2,1]]);
   }else if(N===0){
    for(let D=lo;D<=hi;D+=2)test([[r,2],[(u+D-P)/2,1]],[[ (u+B-P)/2,1],[(u+C-P)/2,1],[(u+D-P)/2,1]]);
   }
  }
 }
 for(let r=0;r<=delta;r++)for(let s=r;s<=delta;s++)for(let t=0;t<=delta;t++){
  if(t===r||t===s)continue;
  const U=2*P+2*r,V=2*P+2*s,T=2*P+2*t,S=2*(U+V-T);
  const sq=2*(U*U+V*V-T*T)+2*P*P;
  for(let u=P;u<=2*W-P;u+=2){const v=S-u;if(v<P||v>2*W-P||(v-P)%2||u*u+v*v!==sq)continue;
   test([[r,2],[s,2]],[[t,2],[(u-P)/2,1],[(v-P)/2,1]]);
  }
 }
 return scan;
}
for(const P of [6,10,14,20,24,30,34,38,46,105,210,330]){
 console.log([P,...[0,1,2].map(d=>{const c=census(P,d);return [c.length,c[0]]})]);
}
```
