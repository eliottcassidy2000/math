# A twelfth phase and a 22-step transient force 42 hidden states

2026-12-11. **FINITE-EXACT witnesses and PROVED representation lower bounds.** We use 0 for a quiet flag and 1 for a flip. On fair input, the same-foot Rule 30 flag process needs at least **38 signed real linear dimensions**, or **42 states in a nonnegative hidden Markov representation**, if such a finite representation exists. This extends [the six/eight-phase lower bound](rule30_same_foot_six_eight_phase_29_hidden_states_20261211.md) using the two-sided boundary transfer from [the quadratic-fit law](heraclitus_rule30_same_foot_quadratic_fit_mod_six_20261211.md).

## Primitive twelfth roots from one fixed sandwich

For the event `01 0^r 11100` the joint probability is 4^(−r−7) times an integer count. For r≥24 this count has the following exact cycle, starting at r=24:
```
295 292 131 231 0 547 89 220 381 153 0 733.
```
The certificate propagates the full boundary histogram, not just the summed count. It compares the histograms at r=24 and r=36; equality forces the repeat forever. The count polynomial of this block has remainder 206+258x−250x²−108x³ modulo the twelfth cyclotomic polynomial x⁴−x²+1. Thus it forces all four primitive twelfth eigenvalues at modulus 1/4 in the quiet matrix A: the sequence is u M_0 M_1 A^r M_(11100) v, and its generating function has the corresponding four distinct poles. These are new relative to the eight eighth-root modes and the four additional third/sixth modes already proved.

## A later extinction of a packet

The 14-flag packet `10101110101111` is possible after 21 quiet flags, impossible after 22. For this test take w=28 tail bits, use the deterministic boundary clock T from the linked quadratic-fit proof, and push its full support forward, starting with all 2^28 states. After 21 iterations precisely 23 distinct width-28 states in the image give the stated packet; after 22 there are none. The support replay stores a bitset, so it does not need to count fibers or sample any tails. This is an all-tape exclusion: starting an even longer quiet prefix at its last 22 quiet flags gives the same forbidden word. On fair tape the positive witness after 21 has positive probability.

Therefore a sequence u A^r v_(packet) is nonzero at 21 and vanishes for all r≥22. Restriction to the nonzero spectral subspace has an invertible recurrence and cannot contribute a nonzero last term before an identically zero tail. The nilpotent part must have a block of length at least 22. Together with 16 distinct nonzero eigenvalues the real dimension is at least 38.

For a nonnegative model the existing stationarity bound on accessible quiet states gives spectral radius at most 1/4. The primitive eighth and twelfth phases are therefore peripheral in their irreducible blocks. If distinct blocks carry them, the periods cost at least 8+12=20 dimensions; if one block carries both, its period is at least lcm(8,12)=24. In either case these nonzero eigenvalues are disjoint from the length-22 nilpotent block. This yields 42 states. No existence or upper bound is asserted.

## Exact Node replay

The sandwich check is small. The support computation for extinction scans up to 2^28 initial tails and uses two 32 MiB bitsets. It counts distinct final states, not initial preimages.

```js
const F=x=>x^(x>>1|x>>2),T=(x,k)=>((x<<2)^(x|(x<<1)))&((1<<(2*k))-1);
const word=(x,k)=>{let w=0;for(let i=0;i<k;i++){if(x&3)w|=1<<i;x=F(x)}return w};
const step=(s,j)=>{let v=0,ns=0;for(let t=j-1;t>=0;t--){let q=(s>>(2*t))&3;v^=+(q>0);ns|=(v+2*(q&1))<<(2*t);}return ns;};
const make=(pre,post)=>{
  let j=pre.length,k=post.length;
  let a=[];let p=0,z=0;
  [...pre].forEach((c,i)=>p|=(+(c==="1"))<<i);
  [...post].forEach((c,i)=>z|=(+(c==="1"))<<i);
  for(let y=0;y<1<<(2*k);y++)for(let free=0;free<1<<(2*j);free++){
    let h=2*k,word=y,st=0;
    for(let t=j-1;t>=0;t--){
      let b=((free>>(2*t))&3)<<h;
      for(let i=h-1;i>=0;i--)b|=(((word>>i)&1)^+Boolean((b>>(i+1))&3))<<i;
      st|=(b&3)<<(2*t);word=b;h+=2;
    } a.push([st,y]);
  }
  return {a,j,k,p,z};
};
const types=[];
types.push(["11",""],["","11"]);
for(let c=0;c<=4;c++) types.push(["","101"+"0".repeat(c)]);
for(let a=0;a<=1;a++) types.push(["0".repeat(a)+"101",""]);
for(let a=0;a<=1;a++)for(let c=0;c<=1;c++) types.push(["0".repeat(a)+"1","1"+"0".repeat(c)]);
let {a,j,k,p,z}=make("01","11100"), old,counts=[];
for(let r=0;r<=36;r++){
 let h=new Uint32Array(1<<(2*(j+k))),cnt=0;
 for(let i=0;i<a.length;i++){
   const [s,y]=a[i];h[s+(y<<(2*j))]++;
   let v=0;for(let t=0;t<j;t++)v|=+Boolean((s>>(2*t))&3)<<t;
   if(v===p&&word(y,k)===z)cnt++;
   a[i]=[step(step(s,j),j),T(y,k)];
 }
 if(r===24)old=h;
 if(r>=24&&r<36)counts.push(cnt);
 if(r===36&&!old.every((v,i)=>h[i]===v))throw Error("full histogram");
}
if(counts.join()!=="295,292,131,231,0,547,89,220,381,153,0,733")throw Error("cycle");
for(let i=11;i>=4;i--){counts[i-2]+=counts[i];counts[i-4]-=counts[i]}
if(counts.slice(0,4).join()!=="206,258,-250,-108")throw Error("remainder");
const W=28,N=1<<W,M=N-1;
let image=new Uint32Array(N>>>5), next=new Uint32Array(N>>>5);
image.fill(0xffffffff);
for(let r=0;r<=22;r++){
 let hits=0;
 for(let i=0;i<image.length;i++){
  let v=image[i];
  while(v){
   const lb=v&-v,x=(i<<5)+31-Math.clz32(lb);v^=lb;
   if(r>=21&&word(x,14)===15733)hits++;
   if(r<22){const y=((x<<2)^(x|(x<<1)))&M;next[y>>>5]|=1<<(y&31);}
  }
 }
 if((r===21&&hits!==23)||(r===22&&hits!==0))throw Error([r,hits]);
 [image,next]=[next,image];next.fill(0);
}
```
