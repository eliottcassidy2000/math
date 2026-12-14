# The exact height-one gap radius is a single backward chart

The [diameter cap](https://github.com/eliottcassidy2000/math/blob/ba0b895de7aff7fd1bcd1c678575f236b540334f/research/gilbreath_prefix_fold_diameter_gap_cap_8192_20261214.md) used a second residue read. A local component calculation computes the actual unit-height radius without either binary search or residue reads. Compare the [terminal-gap contraction](https://github.com/eliottcassidy2000/math/blob/3741c177d87eba6a088d2a25aa646c2e428824b7/research/gilbreath_last_prime_minimal_displacement_contraction_20261214.md), which controls a pair of competing endpoints, and the [growing-wheel countermodel](https://github.com/eliottcassidy2000/abstract-structures/blob/f6c4e8611fb3438c3cf69e4d6a007fcb3f94c2f5/cards/marked-ray-escape/gilbreath-growing-modulus-prime-subsequence.md), which makes a separate cap necessary.

Fix the old prefix's drivers D=(d_0,...,d_(n−1)), and let F be their sequential absolute-difference map. First trace the virtual zero-gap seed: r_0=0 and r_(t+1)=|r_t−d_t|. The parity at each depth is uniform over all even starting gaps. At output choose a safe interval [L,U] of that parity containing r_n. Working backward, pull the current safe interval through the fold at d:

    [d−U,d−L] union [d+L,d+U].

Intersect with the current nonnegative parity lattice. Merge the resulting intervals if they overlap or are adjacent on that lattice. If disjoint, retain only the component containing the reference value r_t. The final component starting at zero gives the exact largest even B with F(0),F(2),...,F(B) all in [L,U]. If r_n is outside the target, there is no such cap.

**Why pruning is exact.** On a fixed parity lattice the map z→|z−d| sends adjacent sites to equal or adjacent sites in the next parity lattice. The image of any connected set containing r_t is therefore connected and contains r_(t+1). It stays safe iff it lies entirely in the safe component of r_(t+1). This proves the component recursion and also explains why a large safe preimage outside the anchored component is irrelevant to a gap-cap theorem. Contiguity is tested in the parity lattice, not the real line: for target {1}, the preimages d−1 and d+1 are adjacent when nonnegative even. Missing this join gives the wrong radius.

Taking [L,U]=[1,1] returns the exact prefix-only largest gap cap forcing height one with **no** mod-four test. Two other runs with [max(1,r_n−2),r_n] and [r_n,r_n+2] return the exact largest cap where the even input image has diameter <=2. Both algorithms cost O(n) arithmetic and O(n) storage for the reference trace, and the proof is for arbitrary nonnegative driver vectors of the indicated parity.

## Actual prefix test

In the same 8192-depth prime corpus as the earlier diameter scan (last prime 84053), the zero-gap reference has apex 1 at every depth, and the unit-height radius C_n covers the actual gap at **all** depths. Thus every even trial gap between zero and the actual next gap gives apex 1, not merely the ones with the correct apex residue. The smallest observed unit radius after depth 100 was 100 at depth 105 (prefix ends at 577, actual gap 10). The finite replay also checks the backward component against brute forward scanning on the first 39 prefixes. This isolates a clean all-depth target: prove the prefix-specific zero reference and show the least prime comes within its component cap, without asserting either is known.

```js
function radius(D,L,U,step=2,ref=null,length=D.length) {
 if(!ref){ref=[0];for(let i=0;i<length;i++)ref.push(Math.abs(ref[i]-D[i]));}
 if(ref[length]<L||ref[length]>U)return -1;
 for(let i=length-1;i>=0;i--){
  const d=D[i], a=Math.max(step===2?(ref[i]&1):0,d-U), b=d-L, c=d+L, e=d+U;
  if(a<=b&&b+step>=c){L=a;U=e;}
  else if(a<=ref[i]&&ref[i]<=b){L=a;U=b;}
  else if(c<=ref[i]&&ref[i]<=e){L=c;U=e;}
  else throw Error("component");
 }
 return U;
}
function audit(N){
 let c=new Uint8Array(300000),p=[];for(let n=2;n<c.length&&p.length<N+2;n++)if(!c[n]){p.push(n);for(let j=n*n;j<c.length;j+=n)c[j]=1;}
 let D=[1],r1fail=[],r2fail=[],zero={}, record=0,min=Infinity, witnesses=[];
 for(let n=1;n<=N;n++){
  const g=p[n+1]-p[n],ref=[0],a=[g];for(const d of D){ref.push(Math.abs(ref.at(-1)-d));a.push(Math.abs(a.at(-1)-d));}
  const w=ref.at(-1);zero[w]=(zero[w]??0)+1;
  const R1=radius(D,1,1,2,ref),R2=Math.max(radius(D,Math.max(1,w-2),w,2,ref),radius(D,w,w+2,2,ref));
  if(R1<g)r1fail.push([n,g,R1,w,a.at(-1),R2]);
  if(R2<g)r2fail.push(n);
  if(n>100&&R1<min){min=R1;witnesses.push([n, g, R1, p[n]]);}
  if(n<40){for(const [l,u] of [[1,1],[w,w+2],[Math.max(1,w-2),w]]){
    let q=0;for(;;q+=2){const v=D.reduce((x,d)=>Math.abs(x-d),q);if(v<l||v>u)break;}
    if(radius(D,l,u,2,ref)!==(q?q-2:-1))throw Error("naive");
  }}
  D=a;
 }
 return {N,p:p.at(-1),zero,r1fail:r1fail.slice(0,24),nf:r1fail.length,r2fail,min,witnesses};
}
const a=audit(8192);
if(a.p!==84053 || a.zero[1]!==8192 || a.nf || a.r2fail.length || a.min!==100)throw Error("prime fixture");
```
