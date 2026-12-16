# Exact crop for the known fourteen-row quarter-phase bank

The [fourteen distinct-product bank at T=1](https://github.com/eliottcassidy2000/math/blob/faa7e9c829414661b21b1ff24b139736a4b915c6/research/ramanujan_collatz_quarter_phase_fourteen_distinct_product_owners.md) fits the original square on both rails. Keeping its ten named constant-quotient windows and their multiplicities fixed, its exact minimum square radius is now **12,932,726 plus and 12,871,582 minus**. The original square radii were 13,054,771 and 13,054,104 in these parameter conventions. Both new banks still separate every one of the 190 candidate pairs at least three times with distinct products. This is an exact crop for this particular menu, not a minimum over alternative raw signatures.

The single binding window on both rails is phase **8256**, not either of the two scale-0 stock windows. On plus its half-open product range is [165577315928640,165577315929408), with optimal cell (12802971,12932726), at offset 306. On minus it is [165530565358272,165530565359040), with optimal cell (12860157,12871582), at offset 102. Optimizing the bottleneck is therefore a different question from supplying enough products in repeated windows.

| phase | required copies | plus minimum radius | minus minimum radius |
|---:|---:|---:|---:|
| 2392 | 1 | 6951334 | 6945223 |
| 3612 | 1 | 8552722 | 8511019 |
| 3864 | 1 | 8890397 | 8849656 |
| 6768 | 1 | 11658372 | 11726525 |
| 7224 | 1 | 12039684 | 12063674 |
| 7316 | 3 | 12180830 | 12151788 |
| 7488 | 2 | 12289359 | 12272584 |
| 7544 | 1 | 12311199 | 12327715 |
| 7708 | 2 | 12454183 | 12439265 |
| 8256 | 1 | 12932726 | 12871582 |

For each window take the intersection of the half-open integer quotient intervals of all twenty orders. A window [L,H) can be scanned without missing any physical factor pair: by symmetry require x<=y, and for each ceil(L/R)<=x<=min(R,floor(sqrt(H-1))) check y in [max(x,ceil(L/x)), min(R,floor((H-1)/x))]. Count products rather than pairs, as one product owns one potential error. The property of supplying the required multiplicity increases with R, so binary search and the explicit test at radius one smaller certify the minimum. Different exact quotient windows are disjoint. Full distance is replayed using actual remainder bits, not assumed from floor transport.

```js
const a=[164,184,84,124,94,144,104,129,59,64];
const mod=(x,y)=>(x%y+y)%y;
for(const [r,j,T,cells] of [[297,4915,1,[[10397340,13054771],[11239205,13054771],[11270175,13018897],[11298219,12986582],[11503440,13054771],[11533904,13020290],[11589470,13054771],[11841415,13054771],[11853363,13041612],[12683280,13054771],[5548935,13054771],[11097870,13054771],[5936070,13054771],[3674710,13054771]]],[1227,1229,1,[[10395817,13052997],[11239205,13051085],[11252588,13035563],[11270150,13015250],[11501236,13053586],[11502185,13052509],[11589470,13051085],[11841415,13051085],[11981182,12898837],[12683280,13051085],[5548935,13051085],[11097870,13051085],[5936070,13051085],[3674710,13051085]]]]){
 const U=6144*2124*T+j,V=6144*T+1,N=U*V,R=Math.max(U,2124*(V+1));
 const m=a.map(v=>(v*N-mod(v*j-4*r,6144))/4);
 const words=[...m,...m.map(x=>x+12)],C=cells.map(([x,y])=>x*y);
 if(m[8]!==Math.min(...m)||R*R>=145*m[8]||R>=m[8]||
    new Set(C).size!==14||m.some(x=>x%1536!==r)||
    cells.some(z=>z.some(x=>x<1||x>R))||
    [...C,R*R].some(x=>!Number.isSafeInteger(x)))throw Error('square or phase');

 const intervals=new Map();
 for(const P of C){
  const [l,h]=words.reduce(([l,h],m)=>[Math.max(l,P-P%m),Math.min(h,P-P%m+m)],[1,Number.MAX_SAFE_INTEGER]);
  const key=l+"/"+h,v=intervals.get(key)??{l,h,k:0};v.k++;intervals.set(key,v);
 }
 function gets(l,h,k,R){
  const seen=new Map(),Z=Math.min(R,Math.floor(Math.sqrt(h-1)));
  for(let x=Math.max(1,Math.ceil(l/R));x<=Z;x++){
   const b=Math.min(R,Math.floor((h-1)/x)),a=Math.max(x,Math.ceil(l/x));
   for(let y=a;y<=b;y++){seen.set(x*y,[x,y]);if(seen.size>=k)return [...seen];}
  }
  return null;
 }
 let max=0,out=[];
 for(const {l,h,k} of intervals.values()){
  let lo=Math.floor(Math.sqrt(l-1)),hi=R;
  while(lo+1<hi){let d=(lo+hi)>>1;if(gets(l,h,k,d))hi=d;else lo=d;}
  let rs=gets(l,h,k,hi);if(!rs||gets(l,h,k,hi-1))throw Error("threshold");
  out.push({l,h,k,R:hi,phase:Math.round(4*l/N),reads:rs});max=Math.max(max,hi);
 }
 const chosen=out.flatMap(t=>gets(t.l,t.h,t.k,max));
 let distance=14;for(let i=0;i<words.length;i++)for(let j=0;j<i;j++)distance=Math.min(distance,chosen.reduce((u,[P])=>u+(((P%words[i])^(P%words[j]))&1),0));
 if(distance!==3||new Set(chosen.map(([P])=>P)).size!==14)throw Error("bank");
 console.log({r,R,max,maxrow:out.filter(t=>t.R===max),phases:out.map(t=>[t.phase,t.k,t.R])});
}

```
