# Matching on the old edge certifies the next two Gilbreath appends

This strengthens the *test* in [Neményi's exact gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md): it asks whether **every** first append below the old ceiling also preserves the whole safe interval for a second append. It does not assume the first append is the actual next prime.

Let a=(a₀,…,a_(L−1)) be the old half-gap right edge, z₀=x, z_(j+1)=|z_j−a_j|. If x preserves the leading 1, then z_L≤1 and the new half-gap right edge is b=(z₀,…,z_L). Let M_i be the maximum weight of a matching on the path of orbit positions i,…,L, whose edge (j,j+1) has weight a_j. Put M_L=M_(L+1)=0 and use M_i=max(M_(i+1),a_i+M_(i+2)).

**Uniform matching veto.** If a_i≤1+M_(i+2) for every i, then every append x∈[0,1+sum(a)] preserves the leading 1 *and* produces a new hole-free right edge. In fact a_i≤1+M_(i+2) implies the old interval is hole-free because M_(i+2)≤sum_(j>i)a_j. For the new interval, z_i−z_(i+1)≤a_i, and each disjoint pair z_j+z_(j+1)≥a_j. Thus
`z_i − sum_(j>i) z_j ≤ a_i − M_(i+2) ≤ 1`.
The final entry z_L is ≤1. This proves exactly the new dominance inequalities. The matching can be chosen separately for each old depth, but its weights never inspect x.

**Exact converse with the true orbit minimum.** Assume the old interval is hole-free. Fix i and let y range from zero to U_i=1+sum_(j>i)a_j. Start the tail at z_(i+1)=y and minimize sum_(j≥i+2) z_j over these y. Replace M_(i+2) in the veto by this minimum: the resulting inequalities are now necessary and sufficient. For necessity, choose z_i=a_i+y, which lifts to the actual initial x by adding the previous a_j along their positive branches. Then x≤the old ceiling, z_(i+1)=y, and z_i−z_(i+1)=a_i, so any failed inequality constructs a specific dangerous x. This is an exact two-append criterion, not a claim that the cheaper matching always attains the tail minimum.

**Actual finite corpus.** On all 13,847 odd-prime endpoints ≤150,000, the cheaper matching veto fails only at q=29. At that endpoint U=6 and x=4 is the unique subceiling append that creates a new hole. The actual successor 31 uses x=1; the hypothetical append 37 is exactly Euler's skip example. This certifies a much larger set of hypothetical first appends than testing the actual next prime only. It is still finite.

**Transfer to the later-prime rank certificate.** From [Kaczynski's root-aligned parity floor](https://github.com/eliottcassidy2000/math/blob/401ea0161e313fb06e56e8e5883113570c5208dd/research/gilbreath-prime2-every-later-edge-2048-parity-budget.md), there are at least 2048−(i+2) odd old drivers in the suffix starting at i+2 after its prime anchor. One of the two alternating matchings takes at least half (rounded up) of them. Thus each old driver with i+2a_i≤2048 cannot cause a hole on the *next* edge for any subceiling append, independently of the other drivers (provided the current append did preserve the leading 1). This is a two-append fence; the deeper/higher drivers and actual gap ceiling remain uncontrolled.

**Stronger after a fixed anchor.** The parity-rank proof in the cited source uses only its finite raw-prefix bits. Therefore it also applies to every synthetic extension of that same prefix, at every later endpoint. In particular apply its tail count directly to the new z-edge at depth i+2, without the loss of two from choosing a matching. For old drivers satisfying i+a_i≤2047, the one-step excess z_i−sum_(j>i)z_j≤a_i−sum_(j≥i+2)z_j≤1 follows for **every** proposed append. This still requires z_L≤1 for the terminal driver and says nothing about old drivers outside that fence. The unanchored matching and exact tail-minimum statements above require no fixed prime prefix.

**Deep block version.** [Lagrange's projected block-rank bound](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md) also uses only the unchanged initial bits and therefore applies after every synthetic append. With T=i+2 in the projected rank, the sufficient old-driver bound becomes a_i≤1+max(0,2048−ceil((i+2)/2048)). In particular every old driver through depth 1,048,574 and of height at most 1537 is harmless for formation of a new hole after *any* append that retains the leading 1. Compare the original one-edge bound at depth 1,048,575: the index shift is exactly one, not another order of depth. This also certifies safety of all bounded-gap synthetic extensions at every anchored depth where the raw gap cap fits this staircase, but it does not control drivers outside that range.

## Deterministic replay (Node.js)

```js
function scan(Y){
const S=new Uint8Array(Y+1),P=[];for(let p=2;p<=Y;p++)if(!S[p]){P.push(p);for(let q=p*p;q<=Y;q+=p)S[q]=1}
let a=[],broad=[],near=[];
function step(a,z){const b=[];for(const v of a){b.push(z);z=Math.abs(z-v)}return [...b,z]}
function bad(b){let R=1;for(let i=b.length-1;i>=0;i--){if(b[i]>R)return i;R+=b[i]}return -1}
for(let i=1;i<P.length;i++){
let L1=0,L2=0,S0=0,trigger=[];
for(let j=a.length-1;j>=0;j--){if(a[j]>1+L2)trigger.push(j);[L1,L2]=[Math.max(L1,a[j]+L2),L1];S0+=a[j];}
if(trigger.length){broad.push([P[i],S0+1,trigger]);let broken=[];for(let x=0;x<=S0+1;x++){let k=bad(step(a,x));if(k>=0)broken.push([x,k]);}if(broken.length)near.push([P[i],S0+1,broken]);}
if(i<P.length-1)a=step(a,(P[i+1]-P[i])/2);
}
return [P.length,broad,near]
}
const assert=require("node:assert/strict");
assert.deepEqual(scan(150000),[13848,[[29,6,[0]]],[[29,6,[[4,0]]]]]);
```
