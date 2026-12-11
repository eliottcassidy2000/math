# Identical wall block profiles do not determine marked Lonely Runner safety at 14

2026-12-11. The [S510 marked chamber walk](../../07-reflections/lrc-a000568-marked-chamber-walk-s510.md) says to retain an observer and endpoint information. Here even the **entire time-indexed unmarked partition of simultaneous collision block sizes** fails to determine the safe set. Both examples have fourteen speeds including the observer 0, both are primitive, and they are not related by translation or reflection:

```text
A = {0,1,4,5,7,8,11,12,13,14,15,16,17,19}
B = {0,3,4,6,7,10,11,12,14,15,16,17,18,19}
```

We use the half-turn comparator: away from a wall put the edge i→j when 0 < {t(v_j−v_i)} < 1/2. A wall joins a pair when 2t(v_j−v_i) is integral. A time for the marked zero runner is safe when min_(v≠0) ||tv|| ≥ 1/14.

## 1. The full unmarked wall collision partition agrees at every time

At rational t with 2t=p/q in lowest terms, the collision components are the residue classes of speeds mod q. Thus the unsigned collision graph is a union of cliques. Equality of its isomorphism class at each t is stronger than equality of the number of arcs flipped at each wall. Irrational t produces only singletons. For q=1 both have one block of size fourteen. At q=2 through 9 their non-singleton blocks match as follows, with the number of singletons determined by fourteen:

| q | Non-singleton block sizes in both |
|--:|:--|
| 2 | 8,6 |
| 3 | 6,5,3 |
| 4 | 5,4,4 |
| 5 | 3,3,3,3,2 |
| 6 | 4,3,2,2,2 |
| 7 | 3,3,3,2 |
| 8 | 3,2,2,2,2,2 |
| 9 | 2,2,2,2,2 |

For q≥10 the diameter 19 means blocks have size at most two, so the number of doubletons is exactly the multiplicity of difference q. All difference multiplicities agree. To see this without a search, use the signed factors
`U=1+x⁴+x¹²−x², V=1+x+x²+x³+x⁴+x⁵+x⁷`.
The two indicator polynomials are UV and U x⁷V(x⁻¹), both with 0/1 coefficients. Their products with their Laurent reversals are the same. This is a direct instance of the [Rosenblatt–Seymour homometric factor reversal](https://epubs.siam.org/doi/10.1137/0603035). The positive-difference multiplicities from one through nineteen are
`9,7,9,9,6,6,7,6,4,4,5,5,3,3,3,2,1,1,1`.

There is also a converse for **pair counts alone**: the number of colliding pairs at t=1/(2q) is Σ_(q|d) H(d), so Möbius inversion or descending subtraction recovers the exact difference histogram H. Collecting all pair counts at arbitrarily fine clock times cannot break this homometry. Even collecting all unmarked block sizes cannot break the exhibited pair.

## 2. Marked safety and its maxima differ

On t∈[0,1/2] the complete safe components are:

- A: [15/154, 27/266], [29/266, 27/238], [43/196, 41/182], [71/238, 55/182], [85/266, 55/168], [19/56, 83/238], [99/224, 69/154], [127/266, 27/56].
- B: [1/42, 13/266], [15/196, 13/168], [15/98, 41/266], [43/224, 27/140], [19/84, 55/238], [43/140, 69/224], [85/224, 97/252], [11/28, 11/28], [57/140, 97/238], [71/154, 97/210], [127/266, 27/56].

Thus A has eight intervals, and B has ten intervals and one isolated safe time. Reflect these about 1/2 to obtain the safe set in one unit period. The exact period measures are 10073257/108636528 and 2262131/25069968, respectively. The isolated time is counted as safe because the target inequality is closed.

The maximal centered distances are 4/29 for A at t=10/29 in the half period, and 3/22 for B at t=1/22. In particular t=1/22 is unsafe for A (its speed 1 is too close), while t=10/29 is unsafe for B (its speed 3 is at distance 1/29). Both lists satisfy their LRC target, so this does not show that unmarked data cannot certify the *existence* of a safe witness. It shows those data cannot recover the actual safe times, their measure, or the optimum.

For the exact check, intersect the sorted closed intervals [(14k+1)/(14v),(14k+13)/(14v)] for every positive v. For maxima it is enough to evaluate the knots of the lower envelope of the distance tents: tent corners have denominators 2v, and any intersection of two nonparallel tent segments has denominator v+w or |v−w|. All nonzero segment slopes are ±v, so no interior maximum can be missed. Test fractions by integer cross multiplication.

## 3. What an observer or a switch changes

At a generic time write θ_i=tv_i mod 1 as (x_i+b_i)/2, with x_i=2θ_i mod 1 and b_i∈{0,1}. The half-turn comparator is the transitive order of the folded coordinates x_i, with a cut switch whose vertex signs are (-1)^b_i. This follows because changing one endpoint by a half turn reverses its comparisons. In particular **all** generic phases of any such clock map to the same transitive class under unmarked cut switching and relabeling. The ordinary A000568 chamber can still vary. The pointed safety test uses x and b together: for b_i=0 require x_i≥2/14, and for b_i=1 require x_i≤1−2/14. This is why retaining the cut matters even if the folded order is exact.

One simple sidecar for the wall data is the observer's own collision block size r(q), including itself. At q=2 this is six for A and eight for B, and at q=3 it is three versus six. In general r(q)−1 counts positive speeds divisible by q if the observer is the minimum, and these marked counts for all q reconstruct the positive speed multiset by descending subtraction. If the observer is not an endpoint, they reconstruct the absolute offsets to it, which already suffice for the same safety problem. No full tournament or chamber census is necessary for that recovery.

The dictionary entry is an exact separation: pair counts retain autocorrelation, block shapes retain simultaneous multiplicity, and marked blocks retain enough divisor data to recover the distances that matter for LRC. Compare the [Tor rotation polygon](kaczynski_habiro_bigraded_tor_exact_rotation_polygon_20261211.md), where two-cycle means really do determine the support polygon. Here even complete unmarked collision components do not determine the marked target. The [cut switching syndrome](riemann_tournament_signed_switching_cycle_syndrome_artin_20261211.md) gives a different example where forgetting the representative changes the relevant observer.

## Exact replay

```js
const A=[0,1,4,5,7,8,11,12,13,14,15,16,17,19],B=[0,3,4,6,7,10,11,12,14,15,16,17,18,19];
const gcd=(a,b)=>b?gcd(b,a%b):a,frac=(a,b)=>{const g=gcd(a,b);return [a/g,b/g]},cmp=([a,b],[c,d])=>a*d-c*b;
const lo=(a,b)=>cmp(a,b)<=0?a:b,hi=(a,b)=>cmp(a,b)>=0?a:b;
function safe(V,n=V.length){
 let I=[[[0,1],[1,2]]];
 for(const v of V.filter(x=>x)){
  const J=[];
  for(const [a,b] of I)for(let k=0;k<v;k++){
   const l=hi(a,frac(n*k+1,n*v)),r=lo(b,frac(n*k+n-1,n*v));
   if(cmp(l,r)<=0)J.push([l,r]);
  }
  I=J;
 }
 return I
}
function opt(V){
 const v=V.filter(x=>x),D=new Set(v.map(x=>2*x));
 for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){D.add(v[i]+v[j]);D.add(v[i]-v[j])}
 let best=[0,1],pts=new Map();
 for(const d of D)for(let p=0;2*p<=d;p++){
  const r=v.reduce((a,w)=>{const k=p*w%d;return Math.min(a,k,d-k)},d),q=frac(r,d),c=cmp(q,best);
  if(c>0){best=q;pts.clear()}
  if(c>=0){const t=frac(p,d);pts.set(t.join('/'),t)}
 }
 return [best,[...pts.values()].sort(cmp)]
}
function dist(V){
 const h=Array(V.at(-1)-V[0]+1).fill(0);
 for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)h[V[i]-V[j]]++;
 return h.slice(1)
}
function profile(V,q){
 const m=Array(q).fill(0);for(const v of V)m[v%q]++;
 return m.sort((a,b)=>a-b).join();
}
if(dist(A).join()!==dist(B).join())throw Error('not homometric');
for(let q=1;q<=20;q++)if(profile(A,q)!==profile(B,q))throw Error('profile '+q);
const summaries=[A,B].map(V=>[safe(V),opt(V)]);
if(JSON.stringify(summaries)!=="[[[[[15,154],[27,266]],[[29,266],[27,238]],[[43,196],[41,182]],[[71,238],[55,182]],[[85,266],[55,168]],[[19,56],[83,238]],[[99,224],[69,154]],[[127,266],[27,56]]],[[4,29],[[10,29]]]],[[[[1,42],[13,266]],[[15,196],[13,168]],[[15,98],[41,266]],[[43,224],[27,140]],[[19,84],[55,238]],[[43,140],[69,224]],[[85,224],[97,252]],[[11,28],[11,28]],[[57,140],[97,238]],[[71,154],[97,210]],[[127,266],[27,56]]],[[3,22],[[1,22]]]]]")throw Error('marked safety replay');
console.log(summaries);
```
