# Mixed parity extends the finite prime-2 wall to 286 terminal gaps

Freeze the actual odd-prime half-gap tape through **80,420,113**, and bound every appended positive integer half-gap by **8,192**. Here is a mixed-parity continuation of [Shannon's original-wall certificate](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md) and [Littlewood's 266 arbitrary-gap result](https://github.com/eliottcassidy2000/math/blob/60262018c9204991cc5aa5668f6379ae91b75c4d/research/littlewood-gilbreath-exact-pascal-lanes-266-free-gaps.md).

| Total synthetic half-gaps | Required even prefix | Arbitrary-parity suffix | Binary by depth | Normalized apex |
|---:|---:|---:|---:|---|
| 285 | 256 | 29 | **4,684,534** | 1 XOR parities 282, 283, 284, 285 |
| 286 | 280 | 6 | **4,689,616** | parity 282 XOR parity 286 |

For each row of the table the **original prime-2 wall is all ones through the extended apex**, independent of the unrestricted suffix's parity. The normalized apex is a different observer. At width 285, the four selected last parities can also be read from just the two endpoints bracketing those four gaps, mod 4. The left ancestry is frozen, the new endpoints are synthetic, and none of these bounds is asserted optimal.

## Why the even prefix buys room

Number appended sites starting at zero. When cooling site j, the predecessor is already binary forever. Before site j itself reaches 0 or 1, every predecessor 1 lowers its current magnitude by one. Thus 8,191 guaranteed ones suffice from its predecessor's clearing depth, since absolute differences on the normalized row never exceed the original cap.

On the predecessor's time tape, the parity difference from the all-even baseline is a sum of binomial parities with lower indices at most j−1−f, where f is the number of initially even appended sites. If j≤f, there is no correction. Otherwise it is periodic modulo the least power of two ≥j−f. In any time window, each lane may be complemented by that correction. Charging the smaller of its baseline zero and one counts gives a rigorous lower bound, without enumeration of appended parities. The period is controlled by the number of still-unconstrained parities, not the full tape width. Treating the lanes independently can lose charges, so a failed scan is not a counterexample.

The computed cooling depths are before the old normalized apex. Before cooling, the leading cell still uses the old prefix, whose wall is checked in Shannon's transfer; afterward, the normalized row is binary and stays binary. The original first cell then stays 1 by c_{t+1}=|2H_t−c_t|, where H_t∈{0,1}. Absolute differences reduce to XOR mod 2 at every row, so Lucas submasks at the extended normalized apex give the listed final parity reads.

## Replay

The first 16 moments of the old diagonal use only their parity here, and the old right edge is checked from depth 16 through 173. The binary old row at 174 is inherited by prefix from [Littlewood's full replay ending at the next prime 80,420,117](https://github.com/eliottcassidy2000/math/blob/244cd4cf245798f332b82dad9e79a56f99f75536/research/littlewood-gilbreath-row129-witness-full-apex-ramp-pascal.md). Thus the old edge's parity is its actual binary charge whenever needed. The packed prefix-XOR step propagates the cumulative carry across words.

```js
const N=4692519,Z=80420113,D=174,H=N,K=286;
const S=new Uint8Array((Z>>1)+1);S[0]=1;
for(let p=3;p*p<=Z;p+=2)if(!S[p>>1])for(let n=p*p;n<=Z;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(N),n=0,last=3,max=0;
for(let p=5;p<=Z;p+=2)if(!S[p>>1]){let h=(p-last)/2;if(h>255)throw Error(h);g[n++]=h;last=p;max=Math.max(max,h)}
if(n!==N||last!==Z||max!==110)throw Error("anchor");
const parity=new Uint8Array(N+K);
for(let i=0;i<N;i++)parity[i]=g[i]&1;
for(let k=1;k<parity.length;k*=2)for(let j=k;j<parity.length;j+=2*k)for(let i=j;i<Math.min(j+k,parity.length);i++)parity[i]^=parity[i-k];

const collar=g.slice(-D);let q=D;
for(let d=0;d<D;d++){if(d>=16&&collar[q-1]>1)throw Error("collar");for(let i=0;i<q-1;i++)collar[i]=Math.abs(collar[i]-collar[i+1]);q--;}
const E=g.reverse();for(let i=0;i<H;i++)E[i]&=1;
for(let k=1;k<H;k*=2)for(let j=k;j<H;j+=k*2)for(let i=j;i<Math.min(j+k,H);i++)E[i]^=E[i-k];
const P=new Uint32Array(Math.ceil(H/32)),Q=new Uint32Array(P.length);
for(let i=0;i<H;i++)P[i>>5]|=E[i]<<(i&31);

let tests=[256,280].map(fixed=>({fixed,t:16,r:[]}));
for(let j=0;j<K;j++){
 for(const z of tests)if(z.t<H){
   let x=Math.max(0,j-z.fixed),R=x<=1?1:2**Math.ceil(Math.log2(x));
   let charge=0,t=z.t,a=new Int32Array(R),b=new Int32Array(R);
   for(;t<H&&charge<8191;){
      let k=t&(R-1),v=P[t>>5]>>>(t&31)&1;t++;
      if(!x)charge+=v;else if(v){if(a[k]++<b[k])charge++}else if(b[k]++<a[k])charge++;
   }
   z.t=t;if(charge>=8191)z.r.push(t);
 }
 let carry=0;
 for(let i=0;i<P.length;i++){let w=P[i];w^=w<<1;w^=w<<2;w^=w<<4;w^=w<<8;w^=w<<16;Q[i]=(w<<1)^carry;carry^=-(w>>>31);}
 P.set(Q);
}
const out=tests.map(({fixed,r})=>({fixed,m:r.length,at:r.at(-1),yes:parity[N+r.length-1],marks:[264,265,280,285,286].map(m=>r[m-1]??null)}));
if(JSON.stringify(out.map(x=>[x.fixed,x.m,x.at,x.yes]))!=="[[256,285,4684534,1],[280,286,4689616,0]]")throw Error(JSON.stringify(out));
for(const [m,expect] of [[285,[282,283,284,285]],[286,[282,286]]]){
 const fixed=m===285?256:280, selected=[];
 for(let i=fixed+1;i<=m;i++)if(((N+i-1)&(N+m-1))===N+i-1)selected.push(i);
 if(String(selected)!==String(expect))throw Error("apex support");
}

```
