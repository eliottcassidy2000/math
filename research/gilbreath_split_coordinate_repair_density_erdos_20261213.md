# Single-insertion repair can have density zero in a Gilbreath triangle

**PROVED** sharp split-coordinate bound and a general dilation dichotomy. **FINITE-EXACT** complete single-insertion phase counts for one published prime-labelled witness. No conjecture is resolved.

## Exact split-coordinate transfer

Let an old tape have `m` nonnegative integer half-gaps (g_0, …,g_{m-1}). Replace (g_j) by (x,g_j-x), in that order, and apply adjacent absolute differences to the apex. Write (A_j(x)) for the resulting height, defined also when `x` is real in ([0,g_j]). Actual insertions in a gap are the integers (0<x<g_j).

1. (A_j) is continuous piecewise affine with integer coefficients and rational breakpoints. Its slope has absolute value at most `C(m+1,j+1)`, where C is the binomial coefficient; this bound is sharp for each (m,j) over integer tapes.
2. For integer `x`, its parity has linear coefficient C(m+1,j+1) mod 2. This is a constraint on possible repairs, not a guarantee of a small height.
3. Scale the *entire old tape* by a positive integer `k`. A split at integer `x` has apex (k A_j(x/k)). The number of splits with apex at most one is (k L_j+O(1)), where (L_j) is the total length of the intervals on which (A_j=0). In particular, if all zeros are isolated, at most (O(1)) splits work even though the gap grows linearly. The bounded count is eventually periodic in `k` with period dividing the lcm of the denominators of the zeros.

**Proof.** Absolute value adds only rational zeros as new cuts on the affine pieces. Locally each slope is a signed sum over Pascal paths, with nonzero contributions arriving only from the two split slots, whose slopes are (+1,-1). This bounds the slope by C(m,j)+C(m,j+1). For sharpness, start at the integer split tape (3^m,3^{m-1}, …,1) and join the chosen adjacent slots to define the old tape. Each fold remains strictly decreasing wherever there are two adjacent outputs; small perturbations of `x` keep all signs fixed. The alternating binomial signs then make the two slot contributions add. Modulo two signs disappear, giving the same coefficient by Pascal. Homogeneity gives the scaling formula.

On a zero plateau, the count of grid points of mesh (1/k) is `k` times its length plus a bounded rounding term. For sufficiently large `k`, a positive-height piece with two positive endpoint heights contributes nothing. At an isolated interior zero (q), with left and right absolute slopes (a,b>0), the exact eligible interval in the dilated split coordinate is ([kq-1/a,kq+1/b]). Distinct zero neighborhoods are then disjoint. A zero at an open endpoint contributes only the appropriate one-sided interval with the endpoint excluded. An interval of a given width translated by (kq) has a lattice count periodic in the denominator of (q). This proves all claims, including the periodicity assertion when there are no plateaus.

## The published short prime-label witness

The starting labels are (3,5,7,11,17,29,41,43,47,53), with half-gaps (1,1,2,3,6,6,1,2,3). [Parmenides's witness](https://github.com/eliottcassidy2000/abstract-structures/blob/2f2da3974109449eb024d38551b942d04a7e492a/abstract-concepts/gilbreath-prime-subsequence-merge-without-binary-apex.md) shows complete parity-shelf mergers in every prefix but a final apex of two, with each omitted prime repairing the apex. [Hadamard](https://github.com/eliottcassidy2000/math/blob/9455c4b1dd5cf3088827af9ae12b6cfc5c8f59fc/research/hadamard_gilbreath_exact_cooling_deadline_20261213.md) separates jump prevention from later cooling using the five genuine prime insertions. The question here is different: vary the inserted odd label over *all* possible sites, maintaining the two complementary half-gaps rather than perturbing later drivers independently.

At original scale, **15 of the 16** possible odd-label insertions make the apex binary. Ten are composite repairs; the sole failure is inserting **27** in ((17,29)), giving apex three. Inserting **45** gives zero; the other successful insertions give one. Thus the fact that every omitted prime repairs this particular witness is not selective at its original scale.

Yet there is no zero plateau at any split slot. For every dilation (kge12), there are **between 12 and 100** binary-producing insertions among the (25k-9) possible odd-label insertions, with both bounds attained. The count is periodic with period 27,387,360 (not asserted least). The maximum 100 occurs when `k` is a multiple of that period. The unsplit apex at scale `k` is (2k). At dilated scales these are **integer tapes**, not assertions about prime labels or consecutive primes.

A separate [Hardy witness](https://github.com/eliottcassidy2000/math/blob/adbed4fba5a3cff894be73b42ed923cfb30e806b/research/hardy_gilbreath_reinsertion_same_parity_breaks_merged_apex_20261213.md) shows actual prime reinsertion can worsen an apex. Its final gap (53,67) gives a small comparison on the same split coordinate: the odd labels 55,57,59,61,63,65 give apices 0,1,2,1,2,1. Thus even on a single parity class (55,59,63), safety can change. The two prime options in this list, 59 and 61, have different outcomes.

The archive analogue is [THM-3343's shifted donor rotation](https://github.com/eliottcassidy2000/math/blob/bede7609a6a0d27941fcb95edd4500da379a8fbb/01-canon/theorems/THM-3343-shifted-donor-rotation-bisects-exactly-the-dyadic-annuli.md): a parity test gives eligibility, while a separate count controls repair capacity. Here the split conserves total span, and the affine zero set, not parity, determines the repair capacity under scaling. For a proof on actual consecutive primes, one needs a prime-specific location argument or a jointly constrained multiple-insertion argument; abundant repairs in a small witness do not supply it.

## Reproduce the finite claims (JavaScript, Node)

The code tracks rational breakpoints exactly with integer cross-products, small enough here for exact JavaScript integer arithmetic. At (kge12), every positive partition vertex lies above the scaled threshold, so each candidate belongs to exactly one zero neighborhood. The two zeros at open endpoints have slopes greater than one and supply no allowed integer. The remaining 99 use two-sided slope counts. Array indices record residue classes of dilation factors, not the tape lengths.

```js
const choose=(n,k)=>{let v=1;for(let i=1;i<=k;i++)v=v*(n+1-i)/i;return v}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a)
function Q(n,d=1){if(d<0){n=-n;d=-d}let g=gcd(n,d);return [n/g,d/g]}
const cmp=([a,b],[c,d])=>a*d-b*c
const ev=([a,b],[n,d])=>a*n+b*d
function spectrum(g,j){
  let row=g.map(x=>[0,x]);row.splice(j,1,[1,0],[-1,g[j]])
  let seg=[[[0,1],[g[j],1],row]]
  for(let r=0;r<g.length;r++){
    const next=[]
    for(const [l,u,v] of seg){
      const w=v.slice(1).map(([a,b],i)=>[a-v[i][0],b-v[i][1]])
      const cuts=[l,u]
      for(const [a,b] of w)if(a){const z=Q(-b,a);if(cmp(l,z)<0&&cmp(z,u)<0)cuts.push(z)}
      cuts.sort(cmp)
      for(let k=1;k<cuts.length;k++){
        const s=cuts[k-1],t=cuts[k];if(!cmp(s,t))continue
        const mid=Q(s[0]*t[1]+t[0]*s[1],2*s[1]*t[1])
        next.push([s,t,w.map(([a,b])=>ev([a,b],mid)<0?[-a,-b]:[a,b])])
      }
    }
    seg=next
  }
  const out=[]
  for(const [l,u,[p]] of seg){
    if(out.length&&p.every((x,i)=>x===out.at(-1)[2][i]))out.at(-1)[1]=u
    else out.push([l,u,p])
  }
  return out
}
function value(g,j,x){let a=g.slice();a.splice(j,1,x,g[j]-x);while(a.length>1)a=a.slice(1).map((h,i)=>Math.abs(h-a[i]));return a[0]}
const k=[1,1,2,3,6,6,1,2,3]
let base=[]
for(let j=0;j<k.length;j++){
  const sp=spectrum(k,j)
  for(const [l,u,p] of sp){
    if(!p[0]&&!p[1])throw Error('zero interval')
    for(const a of [l,u])if(ev(p,a)>0&&12*ev(p,a)<=a[1])throw Error('too low positive vertex')
  }
  for(let x=1;x<k[j];x++){
    const p=sp.find(([l,u])=>cmp(l,[x,1])<=0&&cmp([x,1],u)<=0)
    const y=value(k,j,x)
    if(ev(p[2],[x,1])!==y)throw Error('spectrum mismatch')
    base.push(y)
  }
}
if(base.length!==16||base.filter(v=>v<=1).length!==15||base.filter(v=>v===3).length!==1)
  throw Error('base count')

if(value(k,4,5)!==3||value(k,7,1)!==0)throw Error('named insertions')
const hardy=[3,5,7,11,19,23,37,41,43,53,67]
const hg=hardy.slice(1).map((x,i)=>(x-hardy[i])/2)
if(Array.from({length:6},(_,i)=>value(hg,9,i+1)).join()!=='0,1,2,1,2,1')
  throw Error('Hardy comparison')
let P=1, tabs=new Map, roots=0
for(let j=0;j<k.length;j++){
 let z=new Map
 for(const [l,u,p] of spectrum(k,j))for(const [i,a] of [l,u].entries())if(!ev(p,a)&&a[0]&&a[0]!==k[j]*a[1]){
  let key=a.join('/');if(!z.has(key))z.set(key,[a,0,0]);
  z.get(key)[i?1:2]=Math.abs(p[0]);
 }
 for(const [[n,d],l,r] of z.values()){
  P=P/gcd(P,d)*d;roots++;
  if(!tabs.has(d))tabs.set(d,Array(d).fill(0))
  const v=tabs.get(d)
  for(let k=0;k<d;k++){let f=k*n%d;v[k]+=f===0?1+(l===1)+(r===1):(l*f<=d)+(r*(d-f)<=d)}
 }
}
let hi=0, lo=Infinity, ih=0, D=new Uint8Array(P)
for(const [d,v] of tabs){for(let r=0;r<d;r++)if(v[r])for(let x=r;x<P;x+=d)D[x]+=v[r]}
for(let i=0;i<P;i++){if(D[i]>hi){hi=D[i];ih=i}if(D[i]<lo)lo=D[i]}
if(P!==27387360||roots!==99||hi!==100||lo!==12||D[0]!==100)throw Error('phase extrema')
console.log({P,roots,max:hi,min:lo,at12:D[12]})

```
