# Exact first-stop reads recover the legal quartic palette

Use the actual first stopping index of the quartic wheel from j=1, not the number of stops in a lap or a Boolean legality outcome. Restrict the unknown marking to one of the 81 legal maximal palettes. The [eight mandatory fixed-origin maximizers](https://github.com/eliottcassidy2000/math/commit/3c48a6a243b08ad77542781a214d9af3d5da924a) have an additional use: **four of their first-stop readings identify the entire palette**, so no extra addresses are needed in the joint bank to recover it.

Among these eight addresses the exact best number of distinguishable outputs for one, two, three and four reads is 3,9,27,81. Exactly four four-read banks achieve all 81:
```
4286, 4633, 6364, 6947
4286, 4633, 6394, 6947
4286, 4633, 6364, 6977
4286, 4633, 6394, 6977
```
The three-outcome ceiling per address also rules out three adaptive reads drawn only from these eight, because such a tree has at most 27 leaves.

Allowing all 15,015 intercepts, **two adaptive first-stop reads still cannot work**. Each address has at most nine distinct outcomes. If the initial address has fewer than nine, fewer than 81 leaves are possible. If it has nine, the exact phase census shows its largest outcome bucket contains at least 27 settings, which a single later address cannot distinguish. This leaves an unrestricted three-versus-four question; the exact value proved here is four on the mandatory address set.

The argument is about marked observation alphabets. Compare the [two full-lap count decoder](https://github.com/eliottcassidy2000/math/commit/13494f96cfa567ef765d3bf14afbd2e7c4b80eda), which really does distinguish all settings in two reads: it keeps multiplicities rather than the first index. Also the compulsory fixed-origin argmax addresses [witness the arbitrary-start worst waits](https://github.com/eliottcassidy2000/math/commit/a682362bbdddf1a7a927ee71ea1f3cdbd2381f7b), which is a different preservation property from decoding the hidden palette. None of these readouts proves actual prime occurrence or a property at the Gilbreath wall.

## Replay

Reduce the quartic before squaring, store the first positive root for every value, and examine every core-covering shift at every intercept. Encode each column by its equality partition, then enumerate the 255 nonempty subsets of the eight named addresses.
```js


const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015,mod=(a,p)=>(a%p+p)%p;
let marks=[];for(let e=0;e<256;e++)if(((e>>4)&(e&15))===0)marks.push((255^e)|(e<<8));
const roots=new Int32Array(W).fill(-1);
for(let j=1;j<=W;j++){const t=(((j*j)%W)**2+3*j)%W;if(roots[t]<0)roots[t]=j;}
const good=[];
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let I=0;for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>(s+D[i])%p===0))I|=1<<i;
  if(P.some(p=>(s+N[i])%p===0))I|=1<<(8+i);
 }
 good.push([s,marks.flatMap((e,k)=>(e&I)===e?[k]:[])]);
}


let peak=0,pretty=[],all=[];
for(let b=0;b<W;b++){
 const best=new Int32Array(marks.length).fill(W+1);
 for(const [s,owners] of good){const j=roots[mod(s-b,W)];if(j>0)for(const k of owners)if(j<best[k])best[k]=j;}
 let tab=new Map(),v=Uint8Array.from(best,x=>{if(!tab.has(x))tab.set(x,tab.size);return tab.get(x)});
 if(tab.size>peak){peak=tab.size;pretty=[];}if(tab.size===peak)pretty.push(b);
 all.push([b,tab.size,v]);
}


const forced=[4256,4286,4633,4663,6364,6394,6947,6977];
const table=forced.map(i=>all[i][2]), peaks=[0,0,0,0,0,0,0,0,0],banks=[];
for(let m=1;m<256;m++){
 const k=forced.map((_,i)=>i).filter(i=>m>>i&1),q=new Set(table[0].map((_,s)=>k.map(i=>table[i][s]).join())).size;
 peaks[k.length]=Math.max(peaks[k.length],q);
 if(q===81&&k.length===4)banks.push(k.map(i=>forced[i]));
}
if(peak!==9 || peaks.slice(1,5).join()!=="3,9,27,81" || banks.length!==4)throw Error("census");
for(const [b,n,x] of all)if(n===9){
 const f=Array(9).fill(0);x.forEach(a=>f[a]++);
 if(Math.max(...f)<27)throw Error("balanced first question");
}
console.log(banks);

```
