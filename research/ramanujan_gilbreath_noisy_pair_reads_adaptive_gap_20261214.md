# A sharp adaptive gap for noisy Gilbreath pair reads

Take any fixed binary stencil P(z) with constant coefficient 1, Hamming weight w, and degree r. Raw tapes y of length n have contact tape x=P y truncated to its first n coefficients. Reads are individual raw bits or XORs of two raw bits. Let t≥w be fixed; detect zero versus 1≤|x|≤t under at most s false, adversarial answers and e announced erasures, with s,e fixed.

**Exact limiting densities (worst case, deterministic, zero error):**
```
fixed detection:        (2s+e+1)/2       if 2s+e≥1;
adaptive detection:     (s+1)/2          if s≥1.
```
Fixed recovery of an unknown contact tape of weight ≤q has the same fixed formula when 2q≥w. Adaptive detection with erasures alone uses any clean adaptive detector plus at most e retried reads; it therefore has the clean adaptive limit wherever one is known. In particular a single wrong answer at width nine costs 3/2 reads per site with a fixed bank but only 1 per site adaptively, for every fixed t≥4. Reads may be retried in the adaptive model. These are abstract tape results, with no assumption on real prime-gap sparsity.

## A uniformly sparse comparison bank of distance d≥2

For any d≥2, construct a fixed bank with at most dn/2+O_{P,t,d}(1) reads such that every nonzero contact tape of weight ≤t gives at least d ones in the response. No repeated reads are needed.

Use the simple d-regular graph Γ=Q_(d−2) □ C_L for L≥3 so that h=2^(d−2)L>t. Its edge connectivity is d: a cycle has it for d=2, and taking a Cartesian product with a two-vertex edge duplicates the graph and adds a perfect matching between the copies. A cut partial on both copies costs at least twice the old degree; partial on exactly one costs the old degree and at least one matching edge; separating whole copies costs the old graph order, at least old degree plus one. This proves the claim by induction. The vertex degree gives the reverse bound.

Use h equal rails, each with a payload of length ℓ and g=max(1,r) guard positions at the end. For every payload coordinate, query the XORs along Γ on its h copies. Compare all hg guard positions using a separate Q_(d−2) □ C_(Lg) and pin d different guards by raw reads. Any tape yielding fewer than d ones must have a constant guard assignment (edge connectivity), and that constant must be zero (d pins). Each payload coordinate must then agree across its h copies. If the common payload f is nonzero, P f is a nonzero polynomial; its full contact output is contained in one rail including its guards. Thus its h separated copies give at least h>t contacts. This leaves zero as the only sparse tape producing fewer than d ones. For lengths divisible by h and with ℓ≥1 the cost is exactly dn/2+d. Any final <h extra positions can each be compared to d different guards, contributing only O_{t,d}(1) to cost. Positional truncation is accounted for by the end guards.

## Fixed and adaptive converses and algorithms

For a fixed bank, relative to the zero response, every sparse nonzero input must have distance at least 2s+e+1. If it differs in at most 2s+e places, erase up to e of them and split the rest into two sets of size at most s to make an identical transcript plausible for both inputs. In particular toggling any one raw bit is an admissible nonzero input because it makes at most w contacts and P(0)=1. Hence each raw position must participate in at least 2s+e+1 reads. A read covers at most two positions. Conversely the bank above with d=2s+e+1 separates all zero/sparse pairs. For fixed recovery of q-sparse contacts, any difference of two such inputs has weight ≤2q, and any ≤2q-contact vector splits into two ≤q-contact vectors. Apply the same proof at t=2q, with pairwise separation.

On an adaptive detector's all-zero honest transcript, any singleton participating in at most s tests could forge that entire transcript using s lies. With no erasures on this branch at least (s+1)n/2 tests are required. For the matching upper bound first read the bank with distance d=s+1; retry any erasures, at most e additional reads across the whole algorithm. If there are more than s recorded ones, return nonzero. Otherwise verify only those at most s positive tests, each by 2s+1 fresh non-erased repeats and majority vote. A genuine one certifies nonzero. If every positive was false, the truthful bank response is zero: any hypothetical genuine nonzero response with all its ones outside the recorded positive positions would have hidden at least s+1 ones, exceeding the lie budget. The verification costs at most s(2s+1) further non-erased reads. With s=0, visible erasures are bypassed by retrying each query in the original clean algorithm. No claim for adaptive recovery with unannounced lies is made here.

## Archive bridge and replay

[The two-bit rail proof](https://github.com/eliottcassidy2000/math/blob/4b7c8d7fdbcb36be707fb24e6a3d2dc465fea1ad/05-knowledge/results/kaczynski_gilbreath_twisted_rails_two_digit_and_width9_seven_20261214.md) forces hidden equality components to grow by separating weight-two inverse supports using permutations. [The exact asymmetric return](https://github.com/eliottcassidy2000/math/commit/dd67ee6ffb39072533c912a1d672eebebc0fe7d8) gives the sharp clean thresholds with few rails. Noisy banks can use more rails without increasing their limiting degree cost; a cut of the comparison graph replaces the clean proof's fine inverse-weight threshold. [Wolfram's polynomial rule](https://wolframscience.com/nks/notes-10-11--algebraic-computation-of-additive-cellular-automata/) uses multiplication to evolve additive configurations; we use a single truncated product to define the syndrome, not the time evolution of Rule 30. The [older integer amplitude lattice replay](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/04-computation/rule30_all_period_amplitude_lattice_thm3804.py#L1-L52) audits images and Smith forms across periods; here exact rank cannot replace cut distance under lies.

The exact small replay checks 4,186 nontrivial graph cuts, 21,691 nonzero sparse-bank distances, and 552 one-lie adaptive outcomes (majority reconstruction of a queried bit is exact under one lie).

```js
const bit=(x,i)=>(x>>i)&1;
const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t};
function graph(d,L){
 const a=2**(d-2),g=[];
 for(let u=0;u<a;u++)for(let i=0;i<L;i++){
  let x=u*L+i;g.push([x,u*L+(i+1)%L]);
  for(let b=1;b<a;b*=2)if((u&b)===0)g.push([x,(u^b)*L+i]);
 }
 return [a*L,g];
}
function bank(d,L,payload,r){
 const [h,g]=graph(d,L),l=payload+r,rows=[];
 if(r){
  const [q,guard]=graph(d,L*r);if(q!==h*r)throw Error('bank');
  const G=i=>Math.floor(i/r)*l+payload+i%r;
  for(const [a,b] of guard)rows.push((1<<G(a))|(1<<G(b)));
  for(let j=0;j<d;j++)rows.push(1<<G(j));
 }
 for(let j=0;j<payload;j++)for(const [a,b] of g)rows.push((1<<(a*l+j))|(1<<(b*l+j)));
 if(new Set(rows).size!==rows.length)throw Error('repeated');
 return [h*l,rows];
}
function raw(x,n,P){
 let y=0;
 for(let i=0;i<n;i++){
  let a=bit(x,i);
  for(const j of P)if(j&&j<=i)a^=bit(y,i-j);
  if(a)y|=1<<i;
 }
 return y;
}
function subsets(n,t,f,x=0,j=0){
 f(x);
 if(t>0)for(let i=j;i<n;i++)subsets(n,t-1,f,x|(1<<i),i+1);
}
let distances=0,cuts=0,adaptive=0;
for(const [d,L] of [[2,5],[3,3],[4,3],[5,3]]){
 const [h,g]=graph(d,L);
 if(h<=16)for(let x=1;x<(1<<h)-1;x++){
  const c=g.filter(([a,b])=>bit(x,a)!==bit(x,b)).length;
  if(c<d)throw Error('cut');cuts++;
 }
}
for(const [d,L,p,P,t] of [[2,3,2,[0,1],2],[3,3,2,[0,1],4],[2,5,2,[0,1,2,3],4],[4,3,1,[0,1],3]]){
 const [n,rows]=bank(d,L,p,P.at(-1));
 subsets(n,t,x=>{if(!x)return;const y=raw(x,n,P),dist=rows.reduce((c,r)=>c+(pop(y&r)&1),0);
 if(dist<d)throw Error('distance');distances++;});
}
const [n,rows]=bank(2,3,2,1);
subsets(n,2,x=>{
 const y=raw(x,n,[0,1]);
 for(let wrong=-1;wrong<rows.length;wrong++){
  const trueBits=rows.map(r=>pop(y&r)&1);
  const observed=trueBits.map((a,i)=>a^Number(i===wrong));
  const positives=observed.flatMap((a,i)=>a?[i]:[]);
  const detect=positives.length>1||positives.some(i=>trueBits[i]===1);
  if(detect!==Boolean(x))throw Error('adaptive');adaptive++;
 }
});
console.log({cuts,distances,adaptive});
```
