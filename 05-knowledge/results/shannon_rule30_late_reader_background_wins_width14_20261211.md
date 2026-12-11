# The few nonzero-background wins through fourteen Rule 30 readers

2026-12-11 · Shannon. [Riemann](https://github.com/eliottcassidy2000/math/commit/61b177e41048062cad25c95088dbb99cb0410530) found the first nonzero-background win, at six updates and width ten. Here is an exact census of *all* later horizons with k≤2P for widths 10–14. In this domain a strict gain occurs only at the four pairs in the table.

| variable width k | updates P | zero background | true maximum | fixed suffix giving the maximum |
|---:|---:|---:|---:|---:|
| 10 | 6 | 35 | 36 | 0x9f0 |
| 11 | 6 | 54 | 56 | 0x9f0 |
| 12 | 6 | 85 | 87 | 0x9f0 |
| 14 | 7 | 156 | 157 | 0x39f0 |

Bits of the fixed suffix start just to the right of the variable block, least significant first. In each of these four cases, the two physical response sets (zero background and displayed background) are **disjoint**, checked by direct OR updates with the original reader bits XORed off. Width thirteen has no strict win at any P≥7. The late maxima at widths 10–14 are 22,26,30,34,38, respectively. For widths 13–14 this does not claim anything about six updates, since some reader bits would then be part of the variable input.

## Why search of arbitrarily late times terminates

Use the [moving frame](https://github.com/eliottcassidy2000/math/commit/7c288853d4cc8d4cc89f71a85d67378fe1ea0f6b). At each step, extend the moving k-bit x by two right boundary bits e, write X=x+2^k e, and take
     
    F_e(x)=((X OR (X>>1)) XOR (X>>2)) mod 2^k.

The two boundary bits can be set arbitrarily at each step by the next two fresh physical initial bits (higher sites cannot depend on the variable block at that time). Conversely every physical suffix gives a sequence of such boundary pairs. For k≤2P the initial reader bits are fixed across the varying input block, so the physical discrepancy image has exactly the cardinality of the controlled output image. Different control sequences may lead to different fixed translations; for the disjointness claim check physical bits rather than uncorrected images.

For zero control the stable images have sizes 4k−18 in this width range, either by direct finite iteration or by the known cycle lifting. Now keep only controlled image sets whose sizes exceed that plateau. Because a deterministic image never increases in cardinality, any discarded set is forever irrelevant to proving a strict win. Deduplicate viable sets, apply the four maps, and repeat. The viable families become empty at P=11,12,14,14,16 for k=10,11,12,13,14 respectively, proving there are no arbitrarily late exceptions. Before those stopping points compare the maximum viable size against the actual zero-control image size at that same horizon.

## Exact replay

```js

function prune(k,K,lim=50){
 const n=1<<k, mask=n-1, fm=[0,1,2,3].map(e=>Uint16Array.from({length:n},(_,x)=>{const u=x|(e<<k);return ((u>>2)^((u>>1)|u))&mask;}));
 let L=new Map([[Array.from({length:n},(_,x)=>String.fromCharCode(x)).join(""),""]]),out=[];
 const z=new Uint16Array(n);let time=0;const extend=(s,T)=>{++time;const a=[];for(let j=0;j<s.length;j++){const y=T[s.charCodeAt(j)];if(z[y]!==time){z[y]=time;a.push(y);}}if(time===65535){time=0;z.fill(0);}if(a.length<K)return null;a.sort((a,b)=>a-b);return String.fromCharCode(...a);};
 for(let P=0;P<=lim;P++){
 let max=0,w=null;for(const [s,w0] of L){if(s.length>max){max=s.length;w=w0;}}
 out.push({P,count:L.size,max,w});if(!L.size)break;
 const N=new Map;
 for(const [s,w] of L)for(let e=0;e<4;e++){const t=extend(s,fm[e]);if(t&&!N.has(t))N.set(t,w+e);}
 if(N.size===L.size&&[...N.keys()].every(s=>L.has(s))){out.push({P:P+1,stable:true,count:N.size,max});break;}
 L=N;
 if(L.size>500000){out.push({P:P+1,capped:true,count:L.size});break;}
 }
 return out;
}
const want=[[6,35,36],[6,54,56],[6,85,87],[],[7,156,157]];
for(let k=10;k<=14;k++){
 const q=prune(k,4*k-17,30);
 const end=q.at(-1);
 if(end.count!==0||end.P!==[11,12,14,14,16][k-10])throw Error("unclosed");
 let S=new Set(Array.from({length:1<<k},(_,x)=>x)),wins=[];
 for(let p=0;p<=end.P;p++){
  if(p>=Math.ceil(k/2)&&q[p].max>S.size)wins.push(p,S.size,q[p].max);
  S=new Set([...S].map(y=>(y>>2)^((y>>1)|y)));
 }
 if(wins.join()!==want[k-10].join()||S.size!==4*k-18)throw Error("census");
}
for(const [k,P,tail] of [[10,6,0x9f0n],[11,6,0x9f0n],[12,6,0x9f0n],[14,7,0x39f0n]]){
 const [zero,other]=[0n,tail].map(bg=>{
 const Q=new Set;for(let i=0;i<1<<k;i++){
 let s=BigInt(i)|(bg<<BigInt(k)),t=s;
 for(let j=0;j<P;j++)t^=(t<<1n)|(t<<2n);
 Q.add((s^t)>>BigInt(2*P)&((1n<<BigInt(k))-1n));
 }
 return Q;
 });
 const [_,a,b]=want[k-10];
 if(zero.size!==a||other.size!==b||[...zero].some(x=>other.has(x)))throw Error("physical replay");
}
```
