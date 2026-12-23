# All radices, all lanes: alternating-repunit first-excess maximizers

2026-12-23. The first-excess location problem at fold m=2b−1 is now settled for **every integer radix b>=2 and lane count r>=2**. For b>=3 the maxima are exactly the two alternating central words for odd r and the 2r one-defect words for even r (defects count the reflected seam). For b=2 all 2^r central words tie, by Euler's exact binary convolution formula. This is a weighted residue-fiber theorem, not a claim about digits of pi.

Previously radices 3 through 20 were closed by the convex seam repairs and ternary cone (72c7e53e4353ebb9cda86997026f1672f127a101, a7bcce32a10a8647a90e7cdf503e7d9cacb2ec5e, c69c94b185352d603eb4c4eeefd8ba4beb157ba5), and b=2 by 3b9f1d558ade85dec5e18fdc13547d74503de0fe. This paper proves the full remaining infinite radix tail by a direct positive convex mixture, with a finite exact bridge b=21,...,35.

## Setup and local lemma (recall)

Let m=2b−1, C=binom(m,b), and write B_j=binom(m,j), zero out of range. The two-position weighted sum is
  f(s)=sum_(u+bv=s) B_u B_v.
The interface P_D(c,e)=f(D+b²e−c) uses c,e∈[-2,2]. A forbidden D has no solution D+b²e−c with u,v both central (b−1 or b). For b>=6 every noncentral target has such a named pair, including possibly a reflected seam, by primary-output uniqueness. All pair sums needing inspection lie in [-1,2b²+b−1]. An entrywise strict-on-positive-entries convex mixture of replacement matrices strictly improves the full fiber, since the unchanged arbitrary exterior pairs nonnegatively with that matrix. The proof and unique carry-lift counting are in 60ad3b0bd8c6349425c94723cd2b7ef8e79d8190.

## A direct all-radix tail: b>=36

Let g_d=B_(b−1−d)/C for 0<=d<=b−1, and g_d=0 beyond the valid range. By binomial symmetry this is the relative weight at distance d from the two central indices. The formula
  g_d = product_(j=1)^d (b−j)/(b+j)
implies g_d<=exp(−d(d+1)/b). Put h=floor(b/2)−3 and T=g_h. Since h>=b/2−3.5,
  T <= exp(3−b/4).
Also g_2>=4/5 and g_6>3/10 for b>=36, by monotonicity in b and exact checking the products at 36. Since exp(−6)<1/400, and (b+1)exp(3−b/4) and (b+3)exp(3−b/4) decrease for b>=36,
  (b+1)T < 37/400, (b+3)T < 39/400.
In particular we have the two strict inequalities
  g_3+6T < g_2,
  T(1+4/g_2) < g_6(1−g_1).
For the first, g_2−g_3=6g_2/(b+3). For the second, multiply by b+1 and compare 6*37/400 < 2*(3/10). Every constant is exact (exp(6)>400 follows, for example, by a finite Taylor lower sum for exp(3)>20 and squaring).

### Choose one common main product, separate the tails

Choose a representative u_0 congruent to D modulo b in the b-consecutive integer interval
  J=[b−floor(b/2), b+ceil(b/2)−1].
Then choose an integer e_* so that v=(D−u_0)/b+b e_* also belongs to J. For each row c∈[-2,2], put u_c=u_0−c. Its main decomposition in column e_* has product B_(u_c) B_v, with u_c,v in valid range. Every decomposition in any column e has the form
  u=u_c+j b,  v'=v+b(e−e_*)−j.
There are at most two valid choices j. Since u_c is in J expanded by at most 2, every valid j≠0 has distance at least h from the central indices. When e≠e_* and j=0, v' likewise has distance at least h from the central indices. Thus all non-main products are bounded by T C²; on the main column there is at most one such secondary product and on other columns at most two. The entire support in e occupies at most three columns, since f(s)=0 outside [0,2b²+b−1], and varying c enlarges the interval by only 4, less than 3b². If e_* is outside our five-state interface, there is simply no main column.

We have a useful replacement for ANY specified column e: choose
  D'_e=b²−b²e.
In that column every row c has the decomposition u=b−c,v=b−1, so its contribution is at least g_2 C². No upper bound on other columns is needed.

### Case I: no large main product

Let H_e=max_(c∈[-2,2]) P_D(c,e). If the main column is absent, or all its main products are <=g_3 C², the sum of column maxima satisfies
  sum_e H_e <= (g_3+6T) C² < g_2 C².
(The slack covers the case of no main column as well.) Assign each nonempty column a weight strictly greater than H_e/(g_2 C²), with total at most one, and assign any leftover weight arbitrarily. Use the replacement D'_e for that portion. Its convex mixture strictly dominates every positive entry of P_D. This solves the entire far-from-central regime without any digit case split.

### Case II: one large main product

Otherwise one row's main product exceeds g_3 C², which forces both its indices to have distance <=2 from the central indices. For every row c, the main u_c therefore has distance <=6 (all rows differ by at most four); v has distance <=2.

If v is noncentral, shift it to a central index, changing D by b times that shift, and retain every u_c. The primary product gain in every row is at least
  Delta = g_6(1−g_1) C².
If v is central, local forbiddenness says no u_c in the contiguous five-row interval is central. They all lie on one side of the central pair. Shift all u_c one step toward center, changing D by that step and retaining v. The gain is again at least Delta: at distance d>=1 up to 6, the binomial increase is B_(b−1−d)*2d/(b−d), which is >=g_6 C(1−g_1). All these replacements preserve the main column e_* and the five named row labels. Denote one such replacement by D'_main.

The other at most two columns have H_e<=2T C². Assign them weights strictly larger than H_e/(g_2 C²), with total epsilon arbitrarily close to at most 4T/g_2. Give the main replacement the remaining weight. The main primary product after repair is <=C², and the old secondary product is <=T C²; hence the main entry gain is at least
  Delta − (T+epsilon) C² >0,
by the second numerical inequality. All other positive entries are strictly improved by their own replacement portions. This proves convex domination for every forbidden D and every b>=36; all weights can be chosen rational by the strict slack. The mix uses at most three nonempty-column replacements, not an estimate of the global tape.

## Exact finite bridge b=21,...,35

Use the earlier two-replacement search with W=16b². All 24,050 forbidden pair values in these fifteen radices were certified with exact arithmetic and each 25-entry inequality replayed; counts are 2b²+b−30 per radix.

```js
function run(b){
 let m=2*b-1,bin=[1n];for(let i=1;i<=m;i++)bin.push(bin[i-1]*BigInt(m-i+1)/BigInt(i));
 let f=Array(m*(b+1)+1).fill(0n);for(let i=0;i<=m;i++)for(let j=0;j<=m;j++)f[i+b*j]+=bin[i]*bin[j];
 const bb=b*b,P=D=>Array.from({length:25},(_,i)=>f[D+bb*(Math.floor(i/5)-2)-(i%5-2)]||0n);
 const cs=new Set;for(let s of [bb-1,bb,bb+b-1,bb+b])for(let c=-2;c<=2;c++)for(let e=-2;e<=2;e++)cs.add(s-bb*e+c);
 const v=[...cs].sort((a,b)=>a-b).map(d=>[d,P(d)]),W=BigInt(16*b*b);let count=0;
 for(let D=-1;D<=2*bb+b-1;D++)if(!cs.has(D)){
  count++;let A=P(D),best=null;
  for(let i=0;i<v.length&&!best;i++)for(let j=i;j<v.length&&!best;j++){
   let lo=0n,hi=W;
   for(let k=0;k<25;k++){
    let p=v[i][1][k]-v[j][1][k],q=A[k]*(W+1n)-W*v[j][1][k];
    if(p>0n){if(q>0n){let l=(q+p-1n)/p;if(l>lo)lo=l}}
    else if(p<0n){if(q>0n){lo=W+1n;break}let h=(-q)/(-p);if(h<hi)hi=h}
    else if(q>0n){lo=W+1n;break}
   }
   if(lo<=hi)best=[v[i][0],v[j][0],lo];
  }
  if(!best)throw Error("missing "+b+" "+D);
  const [x,y,w]=best,p=P(x),q=P(y);
  if(A.some((z,k)=>w*p[k]+(W-w)*q[k]<(W+1n)*z))throw Error("replay");
 }
 if(count!==2*b*b+b-30)throw Error("count");
 return count;
}
let total=0;for(let b=21;b<=35;b++)total+=run(b);if(total!==24050)throw Error("range");
```

## Conclusion and structural dictionary

Combine the noncentral repairs in every base with the all-r central polymer-switch theorem b>=4 (5c3d29c288bc6f733b9584b4cc4db4102c66c44b), the ternary invariant cone (72c7e53e4353ebb9cda86997026f1672f127a101), and Euler's b=2 identity. The first-excess maximizing locations are now fully classified across both unbounded axes b and r. Earlier billion-lane windows and finite-radix windows are superseded.

Three old mechanisms acquire exact roles: prime-table first-crossing marks (the common main pair and actual column, not a locally chosen residue); generalized Ferrers staircases (the two binomial factors fit an explicit main/tail separation); and mixed comparison-algebra traces (the convex mixture dominates the original operator for EVERY nonnegative exterior linear functional). The construction never discards the exterior, so neither its height nor its length enters the proof. The same style of positive operator gluing might be tested in other marked arithmetic models, but it does not establish absolute shtuka existence, Collatz, Gilbreath, or pi digit frequency.
