# One missing puncture forces a unique completion at higher projective load

A distinct line bank in a projective plane of order q is obtained by omitting a dual point set S. If every primal point must retain at least q+1−r lines, the dual set has at most r points per line. This extends the [near-full r=2 calculation](https://github.com/eliottcassidy2000/math/blob/f560bfac029b320b42f2bd03ca41f3c431c49934/research/project11-witt-projective-plane-near-full-distinct-punctures.md). Here is the degree r≥3 translation of classical Barlotti completion, with a short incidence count; see also [Alderson's higher-dimensional version](https://arxiv.org/abs/2511.06193).

Fix 3≤r≤q and write M=q(r−1)+r. Counting through a point of S gives |S|≤M. If |S|=M−1, then r divides q and S completes uniquely to size M. In particular, if a degree-r maximal arc does not exist, the distinct bank pays at least two more lines than the hypothetical maximal-arc price q²+q+1−M. For PG(2,q) with q odd and 3≤r<q, nonexistence is the [Ball–Blokhuis–Mazzocca theorem, with a shorter proof by Ball and Blokhuis](https://web.mat.upc.edu/simeon.michael.ball/finalsimplemax.pdf). For r not dividing q the conclusion is elementary.

## Incidence proof

Through every S-point the total deficit relative to r points per line is one. Thus every nonempty line has r or r−1 S-points and each S-point belongs to exactly one short secant (a line meeting S in r−1 points). The short secants partition S, so there are q+1. Their pairwise intersections are external. Let a(X) count short secants through an external point X. Counting S along the lines through X gives a(X) ≡ −|S| ≡ q+1 modulo r.

There are E=(q+1)(q−r+1)+1 external points and the sum of a(X) is (q+1)(q−r+2). The mean is strictly less than two, so the common least residue can only be zero or one.

* If the residue is zero, each nonzero a is at least r. But then counting pairs of short secants yields q(q+1) = Σ a(a−1) ≥ (r−1)(q+1)(q−r+2). This implies q≤r−1 for r≥3, a contradiction.
* Thus the residue is one and r divides q. Write a(X)=1+r b(X). The first moment gives Σ b=q/r. The pair count gives Σ[b(X)(1+r b(X))]=q(q+1)/r. The latter is the maximum possible at this first moment, attained only if exactly one b is nonzero: equivalently, all q+1 short secants pass through one X. Adding X repairs every deficient line and touches no saturated line. Any legal completion must use precisely that X.

For q=4 and r=3, M=11 and 10 is ruled out, while a 9-set exists. The optimal distinct bank therefore has 21−9=12 lines at load q+1−r=2. Full replay gives 11,480 marked 9-sets; none of size 10 or 11. This is the next lower load after the q−1 example in PG(2,4).

## Replay (Node.js)

~~~js
let p=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)p.push([1,a,b]);
for(let b=0;b<4;b++)p.push([0,1,b]);p.push([0,0,1]);
function mul(a,b){const x=((b&1)*a)^((b>>1)*(a<<1));return x&4?x^7:x;}
const lines=p.map(v=>p.reduce((s,w,i)=>s|
  ((v.reduce((d,a,j)=>d^mul(a,w[j]),0)===0?1:0)<<i),0));
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
const h=Array(22).fill(0);
for(let x=0;x<(1<<21);x++)if(lines.every(l=>pc(x&l)<=3))h[pc(x)]++;
if(h[9]!==11480||h.slice(10).some(Boolean))throw Error('PG(2,4) census');
console.log({histogram:h});
~~~

## Marked-chart interface

In the [Witt valuation threshold](https://github.com/eliottcassidy2000/math/blob/c1417f66b79d9f22367f3690c30a1c41a9c1fbb6/research/project11_witt_multiplier_bank_sharp_projective_threshold.md), projectivized normals of leading tests govern whether a coefficient bank preserves every valuation. For a rank-three chart in which the full projective line bank is actually available, short secants give an address for the only legal final puncture; cardinality alone does not specify it. This complements the [prime-degree Fano and Vandermonde separation](https://github.com/eliottcassidy2000/math/blob/8df56f561905fe0a29747d7bcc5352d4e4eb0c07/research/ramanujan_project11_rank_three_fano_erasure_obstruction_20261215.md). Neither result implies that the forced point is in a prescribed non-full Frobenius orbit, nor does it resolve an integral source lift.
