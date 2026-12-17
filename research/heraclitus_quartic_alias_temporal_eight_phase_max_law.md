# Quartic alias waits decouple by strongest request, and eight intercepts certify all maxima

For the 81 maximal settings of the [four-conflict alias switch](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md), extend the [exact waiting-time census](https://github.com/eliottcassidy2000/math/blob/452fb5d48fcaed01bce634019652b8c089512b5f/research/gilbreath-quartic-alias-sharp-checkpoint-waiting-times.md). As in that census, all unrequested owners are duplicated and a horizon is the largest cyclic gap **between** kills, so the longest live run is one less.

**Max law.** The horizon of any nonempty request set is the maximum of its one-request horizons. The address pairs (62,−28), (68,−22), (60,−30), (66,−24), in increasing order, have horizons 7,007, 10,010, 12,012, 15,015. With no request the horizon is 1,155. This is an exact finite identity, not a general principle about adding offsets; adding a request also removes its owner's duplication.

**Stronger address law.** For any nonempty setting, the entire set of full CRT intercepts that attain its worst wait equals the set for its **unique strongest requested address**. Each address set has size 112, and all eight are disjoint. The unrequested setting attains its horizon at 364 intercepts; these meet only the +66 and −24 address sets, at exactly 56 phases each. One maximizing intercept can therefore witness the horizon simultaneously for every setting with a given strongest address.

The smallest common witness bank for the 81 horizon maxima has **eight full intercepts**, one per address. To also witness the empty setting, at least one of the choices for +66 or −24 must be in the corresponding 56-intercept overlap. There are exactly (112^8-112^6·56^2=3·112^8/4) minimum banks, treating them as unordered sets. For example {2,4,56,62,64,86,88,343} works. This counts worst-wait witnesses, not legality reads: the other eight-read result uses effective phases and a different output. If a phase covers one strongest-address class, it need not explain the location of the individual maximizing gap.

## Exact replay

Enumerate the 224 core-covering shifts, and mark which of the 81 settings are covered at each. Precompute roots of each quartic value mod 15,015; the square is reduced before squaring to stay in exact JavaScript integer range. For each intercept, obtain all labelled kill addresses by translating the shift and looking up its roots. Sort those addresses and keep the largest gap including wraparound for every setting. No phase is sampled or discarded. Verify both the max law and the stronger equality of the named maximizing-intercept sets.

```js
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15)),mod=x=>(x%Q+Q)%Q,hit=(x,i)=>P.slice(0,i).some(p=>x%p===0),pow=j=>mod((j*j%Q)**2+3*j),roots=Array.from({length:Q},()=>[]),H=[];
for(let j=0;j<Q;j++)roots[pow(j)].push(j);
for(let h=0;h<Q;h++)if(D.every(d=>hit(h+d,5))){
 let x=0,y=0;for(let i=0;i<8;i++){if(hit(h+D[i],4))x|=1<<i;if(hit(h+N[i],5))y|=1<<i;}
 H.push([h,E.map((e,i)=> ((((255^e)&x)===(255^e))&&((e&y)===e))?i:-1).filter(i=>i>=0)]);
}
const cl=[12012,7007,15015,10010],target=E.map(e=>Math.max(1155,...cl.filter((_,i)=>((e|e>>4)>>i)&1)));
const max=new Uint16Array(E.length),at=E.map(()=>[]),gapData=E.map(()=>new Map()),S=E.map(()=>[]),B=[];
for(let b=0;b<Q;b++){
 const sorted=[]; for(const [h,L] of H)for(const j of roots[mod(h-b)])sorted.push([j,L]);
 sorted.sort((a,b)=>a[0]-b[0]);
 const last=new Int16Array(E.length).fill(-1),first=new Int16Array(E.length).fill(-1),
 gaps=new Uint16Array(E.length),cnt=new Uint16Array(E.length);
 for(const [j,L] of sorted)for(const i of L){if(first[i]<0)first[i]=j; else if(j-last[i]>gaps[i])gaps[i]=j-last[i]; last[i]=j;cnt[i]++;}
 let bits=0n;
 for(let i=0;i<E.length;i++){
  if(first[i]<0)throw Error("no hit");
  const h=Math.max(gaps[i],Q+first[i]-last[i]);if(h>max[i])max[i]=h;
  if(h===target[i]){at[i].push(b);bits|=1n<<BigInt(i);if(b%1000===0)gapData[i].set(b,cnt[i]);}
 }
 B.push(bits);
}
const failures=E.map((e,i)=>[e,max[i],target[i]]).filter(a=>a[1]!==a[2]);
const classData=[1155,7007,10010,12012,15015].map(h=>{
 const j=E.map((e,i)=>target[i]===h?i:-1).filter(i=>i>=0);let g=(1n<<BigInt(E.length))-1n;
 const inter=Array.from({length:Q},(_,b)=>b).filter(b=>j.every(i=> (B[b]>>BigInt(i))&1n));
 return [h,j.length,inter.length,inter.slice(0,15),j.map(i=>at[i].length)];
});

if(failures.length||H.length!==224||E.length!==81)throw Error("max law");
const S=[1,2,4,8,16,32,64,128].map(e=>E.indexOf(e));
const same=(a,b)=>a.length===b.length&&a.every((x,i)=>x===b[i]);
for(let i=1;i<E.length;i++){
 const owner=S.filter(j=>E[i]&E[j]).find(j=>target[j]===target[i]);
 if(owner===undefined||!same(at[i],at[owner]))throw Error("address law");
}
const empty=new Set(at[0]), intersections=S.map(j=>at[j].filter(b=>empty.has(b)).length);
if(at[0].length!==364||S.some(j=>at[j].length!==112)||
 intersections.join()!=="0,0,56,0,0,0,56,0"||
 new Set(S.flatMap(j=>at[j])).size!==896)throw Error("address sets");
if(E.some((_,i)=>![2,4,56,62,64,86,88,343].some(b=>at[i].includes(b))))throw Error("bank");
```

This retains the temporal order that the mod-7 existence simplification loses. It gives no guarantee about actual prime occurrence at live modular checkpoints.
