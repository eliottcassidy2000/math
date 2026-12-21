# Near-dyadic Pascal charges are residue paths with a small seam syndrome

[Gauss's Mersenne path decoder](https://github.com/eliottcassidy2000/math/blob/c265d8d81104a81bb76f594cfda70b8acb581922/research/gauss-gilbreath-mersenne-distance-parallel-path-charge.md) covers distance M−1 with M a power of two. For every distance **j=M−c** the same path reduction works, with only **min(c,s)** coupled bits when the local source contains s bits. This gives exact weighted minimum charge in time linear in the physical window length for every fixed c, even when j is very large.

Write x for the s+j report bits and z_i=Σ_{k=0}^j binom(j,k)x_(i+k) mod 2 for the s source equations. For every c≤i<s let d_i=Σ_{u=0}^c binom(c,u)z_(i−u). In characteristic two, (1+X)^c(1+X)^j=(1+X)^M=1+X^M. Reversing the c indices (binomial coefficients are symmetric) shows that the differentiated equation is exactly
```text
x_(i−c) XOR x_(i−c+M) = d_i .
```
These are *all* the step-M pairs on the report window: their smaller endpoint runs from 0 to s−c−1. They form independent paths by residue mod M, each with exactly two complementary assignments after fixing its initial bit.

One does not need two boundary collars of c separate parity constraints. The differentiated equations and the first h=min(c,s) original source bits determine every later z_i recursively, since d_i contains z_i with coefficient one. If s≤c there are no interior equations and h=s directly. Hence each residue path supplies one toggle with an h-bit syndrome: its contribution to these first h original equations. Start every path at zero, compute the discrepancy on the first h bits, then use the ordinary two-choice XOR dynamic program over 2^h states to choose the cheapest set of path complements. This satisfies exactly the original syndrome, not an outer approximation. Arbitrary nonnegative physical report costs are allowed. The signature vectors span all h bits: the original upper-triangular Pascal map is surjective, and one can vary the initial h source bits with all differentiated equations fixed.

The work is O((s+j)c+min(M,s+j)·2^h) using the straightforward boundary construction, and memory O(s+j+2^h). At c=1 there are only the two parity states of the Mersenne formula. At c=3 this keeps an eight-state seam no matter how large M is. This is a local weighted decoder for the restarted source, not a proof of cooling for arbitrary prime histories.

## Small weighted replay

The replay tests all 15,810 syndromes across M=1,2,4,8,16, all 1≤c≤M, source lengths 1–8, and deterministic nonuniform physical costs, against a direct XOR minimization over original columns. The bit-packed replay is for these small seam widths; the algebra is independent of machine bit width.

```js

const bit=(n,k)=>k>=0&&k<=n&&(k&~n)===0;
function solve(M,c,z,w){
 const s=z.length,j=M-c,T=s+j,p=Math.min(M,T),h=Math.min(c,s);
 const D=new Uint8Array(T), x=new Uint8Array(T), base=Array(p).fill(0),alt=base.slice(),req=new Int32Array(p);
 for(let r=c;r<s;r++){let v=0;for(let k=0;k<=c;k++)if(bit(c,k))v^=z[r-k];D[r-c]=v;}
 let target=0;for(let r=0;r<h;r++)target|=z[r]<<r;
 for(let i=0;i<T;i++){
  const q=i%M;if(i>=M)x[i]=x[i-M]^D[i-M];
  if(x[i])base[q]+=w[i];else alt[q]+=w[i];
  let a=0;for(let r=0;r<h;r++)if(bit(j,i-r))a|=1<<r;
  if(x[i])target^=a;req[q]^=a;
 }
 let v=new Float64Array(1<<h).fill(Infinity);v[0]=0;
 for(let q=0;q<p;q++){let t=v.slice();for(let m=0;m<t.length;m++)t[m]=Math.min(v[m]+base[q],v[m^req[q]]+alt[q]);v=t;}
 return v[target];
}
function brute(M,c,s,w){const j=M-c,T=j+s,L=1<<s;let v=new Float64Array(L).fill(Infinity);v[0]=0;
 for(let i=0;i<T;i++){let a=0;for(let r=0;r<s;r++)if(bit(j,i-r))a|=1<<r;let q=v.slice();for(let k=0;k<L;k++)q[k]=Math.min(v[k],v[k^a]+w[i]);v=q;}return v;
}
let checked=0;for(const M of [1,2,4,8,16])for(let c=1;c<=M;c++)for(let s=1;s<=8;s++){
 const w=Array.from({length:M-c+s},(_,i)=>(7*i*i+2*c*i+3*s+1)%11);
 const v=brute(M,c,s,w);for(let z=0;z<v.length;z++){
  const bits=Array.from({length:s},(_,i)=>z>>i&1);
  if(solve(M,c,bits,w)!==v[z])throw Error([M,c,s,z]);checked++;
 }
}

if(checked!==15810)throw Error(checked);
```


## Exact optimistic charge at Mersenne distances and all their dyadic scalings

The **maximum** of the minimum unit charge over all s-bit source words is the covering radius of the restarted code. It is the optimistic charge available to a best-possible source, not a claim about the actual prime source.

For j=M−1 and s≥1 write T=M+s−1=Mℓ+r, 0≤r<M. The radius is
```text
s,                                                       if M=1;
(M−r) floor(ℓ/2) + r floor((ℓ+1)/2) + 1[r=0 and ℓ odd], if M≥2.
```
To see it, use Gauss's differentiated graph of parallel paths. Keeping duplicate direct edges as separate length-one paths, there are M paths and their edge lengths are ℓ or ℓ+1 with multiplicities M−r,r. Indeed report edge k lies on the path indexed by (k+1) mod M; if both boundary endpoints coincide with the two boundary marks, this indexes one of the direct copies. The smallest path option uses floor(length/2)−d edges, where d≥0 is its deficit from a balanced path; changing the option costs (length mod 2)+2d. The external parity can force the cheapest change, and either external parity is permitted. Interior patterns and the boundary parities are free except for the even boundary sum, since a source word is in bijection with its even-sum differentiated syndrome.

If the minimum change cost is p, any two paths contribute at least p−1 total deficit, and if one of the two has even length they contribute at least p. So the overall radius is at most the balanced sum, or that sum plus one if all lengths are odd. Balanced paths and the hard external parity attain the formula. When M=1 there is one path with no cycle and the all-one report is forced for one syndrome, giving radius s.

More generally let Q be a power of two dividing M and take j=M−Q. The Lucas support of (1+X)^j is exactly 0,Q,2Q,…,M−Q, so the restarted problem splits into Q independent residue lanes. If lane a has s_a positive source sites, use the displayed radius with M replaced by M/Q and s by s_a, and sum; lanes with no source sites add zero. This gives the optimistic charge at every window length, not just an asymptotic half-rate. Direct XOR replay matched every M≤32, all dyadic Q dividing M, and 1≤s≤12.


## The exponential work is independent of the large dyadic scale

Every first-h source equation involves only report indices below M, because j+h−1≤M−1. Thus a path's seam signature is just the column of its **first** report bit. Put P equal to the next power of two at least c; P divides M. The identity
```text
(1+X)^(M−c) = (1+X)^(M−P)(1+X)^(P−c)
```
makes the coefficient word on [0,M−1] a repetition of the length-P row for P−c, padded by c−1 terminal zeros. Consequently the first-h column signature of report index i depends only on i mod P: if i−r<0 for a marked row r<h, the cyclicly wrapped positions are among those zero entries, so the truncation does not break periodicity.

Choose the cheaper complementary assignment on each path first. The remaining problem is to correct an h-bit discrepancy with nonnegative toggle penalties. For paths with the same signature, either toggle none, or toggle just the cheapest one: two toggles of the same signature cancel and cannot improve cost. Thus at most P≤2c signature classes remain, regardless of M or s. This improves the dynamic-programming term to O(P·2^h), after linear scanning at fixed c. It also lets a weighted implementation reuse the same seam table across all larger dyadic M with the same c.


## Exact covering radius beyond Mersenne distances

For s≥c and M≥2P, **balanced paths attain the exact unit-cost covering radius**, even with the coupled seam. Write ℓ_i for a path length, ε_i for its parity, and floor(ℓ_i/2)−d_i for the cost of its cheaper assignment. Let w_g=min ε_i over paths having a given nonzero signature g. The radius equals the sum of floor(ℓ_i/2) plus the covering radius of the small seam with toggle costs w_g: maximize over h-bit discrepancies the minimum cost of signatures whose XOR is that discrepancy.

Indeed, every signature has at least two representatives because all M residue paths occur and signatures repeat every P. An unbalanced path has toggle penalty ε_i+2d_i. If two paths have the same minimal parity in a signature group, the group's cheapest-toggle increase is at most min(2d_i,2d_j)≤d_i+d_j. If there is just one even path and another is odd, the increase is at most min(2d_i,1+2d_j)≤d_i+d_j, using integer deficits. So any optimal balanced seam menu, evaluated on unbalanced paths, gains at most the deficits already subtracted from its baseline. Conversely one can make all paths balanced and choose any seam discrepancy, since the first c source bits are free once the interior differences are prescribed. This proves equality.

If there are at least P even-length paths they occupy a consecutive block of residues (path lengths split at the remainder of s+j modulo M). Every seam signature then has a free representative and the radius is just the sum of the half-lengths. Direct XOR minimization matched all 251 fixtures with M≤32 and s≤13 in the stated range. This is the best local baseline in a restarted window, not attainment on the prime tape.


## With all paths odd, the entire seam surcharge is explicit

Under the repeated-seam hypotheses above, suppose every physical path has odd length. Then every seam signature costs one. If c=P, the seam matrix is the identity and its covering radius is P. If P/2<c<P, the seam covering radius is exactly **P/2 for every c**, not just the example c=P−1.

In the cyclic P-register the seam map is convolution by (1+X)^(P−c), followed by keeping c consecutive coordinates (transpose or reflection just relabels). Its full cyclic output already has dimension c and is determined by those c coordinates: applying (1+X)^c kills it cyclically, and the first c entries determine the rest. Consequently its kernel is the cyclic ideal generated by (1+X)^c in F₂[X]/(X^P−1). Since X^P−1=(1+X)^P, this follows directly by divisibility. Because c>P/2, every kernel word has identical halves: it is divisible by (1+X)^(P/2)=1+X^(P/2). A word with complementary halves is at Hamming distance exactly P/2 from every such kernel word. Conversely the kernel includes the all-one word (since c≤P−1), so comparison with zero and all-one bounds every coset distance by P/2. This proves the exact surcharge.

In particular there is a jump at the exact dyadic deficit c=P: with identical all-odd path lengths the seam cost doubles from P/2 to P. The quotient seam dimension alone would not predict that jump.
