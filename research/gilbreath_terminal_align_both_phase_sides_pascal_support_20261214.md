# Use both sides of the borrow cut in the terminal Pascal support test

The [one-pulse terminal certificate](https://github.com/eliottcassidy2000/math/blob/6c8ebf237ae8a564eba3c805cfd766a25e0e7af7/research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md) retains the larger of two phase blocks to avoid a borrow mismatch. The [shared-borrow stripe atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2337c5a1ec47989e106467d9a58bd2cc333b4273/cards/marked-ray-escape/gilbreath-terminal-rank-shared-borrow-stripe.md) suggests instead synchronizing the two blocks. Changing the sample window by exactly one row on one side makes their transformed addresses agree. Thus the support test can use **all P−r good phases**, not just ceil((P−r)/2), without paying twice for any pulse.

## Align the high address, not the observation row

For a wall path ending at one of the last r+1 gaps with H odd skipped siblings, use the cited pulse synthesis: on i≤n−r−1 the labels are an XOR of at most H+r+1 columns 1[j subset of n−e−i], with 1≤e≤r+1. Let P,M be powers of two, r<P, and n≥2PM+r. Set B=floor(n/P), z=n mod P. In phase a (i=a+Pt), put

    u_a = floor((z−a−1)/P),   v_a = floor((z−a−r−1)/P).

There are exactly P−r phases with u_a=v_a, because the other r phases are the residues z−r,…,z−1 mod P. On a retained phase the high part of n−e−i is B+u_a−t for every allowed e. The low part depends on a and e but not t. Let J=B mod M and set the first read index in each phase to t_a=1+J+u_a. Since u_a is 0 or −1, t_a is in [0,M]; the length-M window fits within the first 2M labels of the phase. Its high addresses, in decreasing order, are

    B−1−J, B−2−J, …, B−M−J.

This is the **same aligned M-block** for every retained phase, irrespective of the borrow. A moving Lucas column in Pascal-inverted coordinates therefore has at most one nonzero low mask, the same mask in every phase it activates. Taking the union of the supports over all retained phase windows cannot require more than H+r+1 columns.

Thus take U to be the minimum support-union size over z in [0,P−1] and J in [0,M−1], with phase windows at t_a as above. Then H≥U−r−1 at every n≥2PM+r. A common sample window across both phase groups would be incorrect: the common *address* block is why their supports can be unioned.

## Verified improvements to the phase-union test

| P | M | r | U | Guaranteed toll |
|---:|---:|---:|---:|---:|
| 64 | 512 | 31 | 512 | 480 |
| 64 | 1024 | 31 | 1024 | 992 |
| 32 | 1024 | 15 | 1023 | 1007 |
| 128 | 512 | 63 | 512 | 448 |
| 64 | 1024 | 23 | 1024 | 1000 |

The first, second and third rows were 479, 991 and 998 in the earlier phase-union calculation. This is a local improvement to that certificate, not a claim to beat the separate [Lucas antichain bound of 1,048 for the newest 32 gaps](https://github.com/eliottcassidy2000/math/blob/02b638c6af2a6633cc8c27aaa0c1aec9e0e802de/research/gilbreath_terminal_lucas_antichain_permanent_budget_20261214.md), which reads a different decomposition of the same-sized prefix. The [top degree shell test](https://github.com/eliottcassidy2000/abstract-structures/blob/a79b2772f02a9f6a908855fc7ba3b8b9f49c8070/abstract-concepts/gilbreath-top-degree-prime-label-shell-budget.md) supplies the analogous distinction between physical location and the logical read coordinate. Neither method settles the moving middle.

```js
function calc(P,M,r){
 const N=5000000,s=new Uint8Array((N>>1)+1),bits=[];
 for(let p=3;p*p<N;p+=2)if(!s[p>>1])for(let j=p*p;j<N;j+=2*p)s[j>>1]=1;
 for(let p=3;p<N&&bits.length<2*P*M;p+=2)if(!s[p>>1])bits.push((p>>1)&1);
 if(bits.length<2*P*M)throw Error("short sieve");
 const mask=(1n<<BigInt(M))-1n,cols=[],ds=[];
 for(let d=1;d<M;d*=2)ds.push(BigInt(d));
 for(let a=0;a<P;a++){let x=0n;cols[a]=[];
  for(let t=0;t<2*M;t++){x=((x<<1n)|BigInt(bits[a+P*t]))&mask;
   if(t>=M-1){let c=x;for(const d of ds)c=(c^(c<<d))&mask;cols[a].push(c);}
  }
 }
 const pop=new Uint8Array(65536);for(let i=1;i<65536;i++)pop[i]=pop[i>>1]+(i&1);
 let W=M, arg=null, q;
 for(let z=0;z<P;z++){
   const good=[];
   for(let a=0;a<P;a++){
    const u=Math.floor((z-a-1)/P),v=Math.floor((z-a-r-1)/P);
    if(u===v)good.push([a,u]);
   }
   if(good.length!==P-r)throw Error("bad phases");
   for(let j=0;j<M;j++){
    let x=0n;
    for(const [a,u] of good)x|=cols[a][j+1+u];
    let n=0;while(x){n+=pop[Number(x&65535n)];x>>=16n;}
    if(n<W){W=n;arg=[z,j];}
   }
 }
 return [P,M,r,W,W-r-1,arg];
}
const got=[[64,512,31],[64,1024,31],[32,1024,15],[128,512,63],[64,1024,23]].map(z=>calc(...z));
if(got.map(x=>x[4]).join()!=="480,992,1007,448,1000")throw Error(JSON.stringify(got));
```
