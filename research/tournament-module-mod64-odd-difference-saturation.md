# Mod 64 actual single-pair saturation begins at seven

The [mod-32 two-probe saturation](https://github.com/eliottcassidy2000/math/blob/b60fb17be9d85b9f4f8e7cd9c56ed1eb9abfa673/research/tournament-module-mod32-single-pair-saturation-all-sizes.md) extends one dyadic step at sizes **7–10**, including the new independent third reading. The exact numbers of contextual differences realized by one equal-size module pair, at sizes 1–10, are
```
1, 1, 3, 5, 35, 162, 1024, 512, 1024, 512.
```
At sizes 7 and 9 these are all 1,024 generated differences; at 8 and 10 they are all 512. Size 6 realizes only 162 of the 256 generated differences. This is a finite-order result; it does not claim stable saturation for all larger sizes.

## Upper bound and coordinates

Write P_j for unordered j-path covers. The contextual coordinates at fixed size are P₁ mod 64, P₂ mod 32, P₃ mod 16. The fourth coordinate is redundant, by the [mod-64 cycle-bit derivation](https://github.com/eliottcassidy2000/math/blob/e4ad3dc5596d3c0577c2fcb162b885045b2208fd/research/tournament-module-mod32-two-reads-mod64-new-cycle-bit.md). The [Smith factors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-module-probe-lattice-exact-smith-factors.md) start with 2,12,480 for odd size and 2,24,1440 for even size. Subsequent factors are divisible by 64, yielding group sizes 1024 and 512 respectively whenever the first three indices are present (n≥7 odd, n≥8 even). At n=6 the even group still has size 256, not 512, because the index-three generator is absent. Thus the size-six comparison is 162 of **256**.

At n≤6 the replay enumerates all tournaments up to relabeling. At seven it exhausts the 56 six-vertex types with every choice of arcs on an added vertex. At 8–10 it uses a deterministic finite bank of 2,048 witnesses per size; since their differences already attain the rigorous group upper bound, there is no need to enumerate the remaining tournaments. Hamilton path counts on subsets can be computed mod 256: all subsequent operations are additions and products, so the lower bits of the covers are preserved.

## Replay

```js
function probe(n,id){
const N=1<<n,E=Array(n).fill(0);let z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)if(Math.floor(id/2**z)%2===1)E[i]|=1<<j;else E[j]|=1<<i;
let pt=new Uint8Array(N*n),H=new Uint8Array(N);
for(let S=1;S<N;S++)for(let a=0;a<n;a++)if(S>>a&1){const T=S^(1<<a);let v=0;if(!T)v=1;else for(let b=0;b<n;b++)if(T>>b&1&&E[b]>>a&1)v+=pt[T*n+b];pt[S*n+a]=v;H[S]+=v;}
const two=(S)=>{let q=0;const g=S&-S;for(let T=(S-1)&S;T;T=(T-1)&S)if(T&g)q+=H[T]*H[S^T];return q;};
const a=H[N-1],b=two(N-1);let c=0;for(let T=N-2;T;T--)if(T&1)c+=H[T]*two((N-1)^T);
return [a&63,b&31,c&15];
}
function extend(n,u,e){let p=0,r=0,k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){p|=(j===n-1?e>>r++&1:u>>k++&1)<<((i*(2*n-i-1)/2)+j-i-1);}return p;}
function canon(n){
 const ps=[];function perm(a,b){if(!b.length){ps.push(a);return;}for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>i!==j));}perm([],Array.from({length:n},(_,i)=>i));
 const I=Array.from({length:n},()=>Array(n).fill(0));let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)I[i][j]=I[j][i]=t++;
 const seen=new Uint8Array(1<<t),out=[];
 for(let u=0;u<seen.length;u++)if(!seen[u]){out.push(u);for(const p of ps){let w=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const a=p[i],b=p[j];if((u>>I[a][b]&1)^(a>b?1:0))w|=1<<I[i][j];}seen[w]=1;}}
 return out;
}
function expand6(u,e){let s=0,p=0,r=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++,s++){if(j===6){if(e>>r++&1)p|=1<<s;}else if(u&1<<((i*(11-i))/2+j-i-1))p|=1<<s;}return p;}

let state=0x51719522;
function rng(){state^=state<<13;state^=state>>>17;state^=state<<5;return state>>>0;}
const Q=canon(6);let stats=[];
for(let n=1;n<=10;n++){
 let A=n<=6?canon(n):n===7?Q.flatMap(u=>Array.from({length:64},(_,e)=>extend(n,u,e))):Array.from({length:2048},()=>((rng()&65535)*2**32+rng())%2**(n*(n-1)/2));
 const S=new Map,D=new Set;for(const u of A){const z=probe(n,u);S.set(z.join(),z);}
 for(const x of S.values())for(const y of S.values())D.add(x.map((v,j)=>(v-y[j])&[63,31,15][j]).join());
 stats.push([n,S.size,D.size]);
}
if(stats.map(x=>x[2]).join()!=="1,1,3,5,35,162,1024,512,1024,512")throw Error(JSON.stringify(stats));

console.log(stats);
```

The distinction is between a generated lattice and a physical difference from just one pair. Here a short witness bank fills the lattice, while at six a full census genuinely misses part of it. No Hamilton spectrum or Chan–Pak assertion follows.
