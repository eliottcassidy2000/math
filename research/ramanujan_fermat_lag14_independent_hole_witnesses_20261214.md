# Two exact large-prime omission witnesses near the Fermat ceiling

Keep the twelve marked large-prime slots at 274177. We use the [named critical lag-14 packing](https://github.com/eliottcassidy2000/math/blob/c5be5805192f8b6651631b6403877aa495f537a3/research/ramanujan_fermat_quotient_endpoint_and_flagged_erasure_20261214.md) and the [capacity-two seven-hole obstruction](https://github.com/eliottcassidy2000/math/blob/67d19f8f90cb7bc2cd3367bdaacc2a618152d0bb/research/fermat_phase_lag14_capacity_two_endpoint_ladder_20261214.md). Only the large prime is in play; either the local phase or its quotient can be decoded.

- For 68,359 wrong replies plus one flagged erasure, the critical capacity is two. One can omit the six nonzero slots 197643, 65792, 78287, 43806, 178804, 106204. Seven are impossible by the cited parity/XOR obstruction. This proves the exact addition count 274,158 and independently matches [the simultaneous six-slot result](https://github.com/eliottcassidy2000/math/blob/f57e06d16f25e1a8ff4fe1489a9c1abf592921cf/research/fermat_phase_one_erasure_exact_six_nonzero_20261214.md).
- For 68,358 wrong replies without erasures, the critical capacity is five. The following **sixteen** nonzero omissions are feasible: 155884, 257057, 198995, 176144, 107315, 260340, 55476, 166862, 205697, 88116, 219237, 219760, 117618, 263168, 218829, 166493. As every nonzero cut spends at least 18, at most floor(64·5/18)=17 nonzero omissions are possible. The addition count is thus **274,147–274,148**; seventeen feasible omissions are not known here. Since other lags start at least 36 higher, omitting only 16 does not threaten them.

Slot 0 is constant and is discarded independently. The method is an integer capacity problem on two named 32-cycles, not an unmarked cut-volume bound. The witnesses were found by a finite randomized local search; the following replay verifies the resulting lists deterministically.

```js
const {p,w}=(()=>{
const p=274177,P=new Uint8Array(p);for(let i=0;i<p;i++)P[i*i%p]=1;
let c=1;for(let i=0;i<19;i++)c=c*2%p;let L=new Uint32Array(p),H=new Uint32Array(p);
for(let t=0,q=c;t<64;t++,q=q*4%p)for(let k=0,x=2;k<p;k++,x=(x+q)%p)if(P[(x*x+p-2)%p]) (t<32?L:H)[k]|=1<<(t&31);
const pc=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4],a=new Int16Array(p),b=new Int16Array(p),near=new Uint8Array(p),anti=new Uint8Array(p);
const w=(k,t)=>((t<32?L:H)[k]>>>(t&31))&1;let hist={},best=[];
for(let k=0;k<p;k++){let W=0,C=0;for(let j=0;j<16;j++){
 let z=pc[((j<8?L:H)[k]>>>((j&7)*4))&15]; W+=z;C+=z*(4-z);
 near[k]+=w(k,j*4+3)^w(k,(j*4+4)%64);
 for(let z=0;z<4;z++)if(j<8)anti[k]+=w(k,j*4+z)^w(k,(j+8)*4+z);
}
a[k]=W*(64-W)-C;b[k]=C;hist[a[k]]=(hist[a[k]]||0)+1;}
let top=Math.max(...new Set(a));return {p,L,H,a,b,w,near,anti,hist,top};
})();
const retained=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const checks=[[2,[197643,65792,78287,43806,178804,106204]],[5,[155884,257057,198995,176144,107315,260340,55476,166862,205697,88116,219237,219760,117618,263168,218829,166493]]];
for(const [cap,S] of checks){
 if(S.some(k=>k<=0||k>=p||retained.has(k))||new Set(S).size!==S.length)throw Error("invalid slots");
 const d=Array.from({length:64},(_,t)=>S.reduce((n,k)=>n+(w(k,t)^w(k,(t+14)%64)),0));
 if(Math.max(...d)!==cap)throw Error("bad lag-14 capacity");
 console.log({cap,holes:S.length,nonzeroRetained:p-1-S.length});
}
```
