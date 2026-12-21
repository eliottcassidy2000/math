# The full 1155 half-span has an admissible crossing at sharp cap eight

**FINITE-EXACT.** [Weil's carrier obstruction](https://github.com/eliottcassidy2000/math/blob/ec29b503fb926828d6cba18700267701e5beb439/research/weil-gilbreath-growing-wheel-kills-the-cap-seven-period.md) rules out half-gap cap seven for a single 1155-wide crossing as soon as 13 is added. Cap eight is enough even to choose a **fully admissible prime tuple** with the original endpoints modulo 1155. It takes 184 selected positions in the witness below, not necessarily the minimum. Admissibility means the selected offsets miss a residue modulo every prime. It is not a run of actual primes.

Let the half-position be s and the translated physical point be 527+2310t+2s. Pin s=0 and s=1155. The extra wheel phase t is taken modulo the product of the primes added above 11. The exact phase counts at cap eight are:

```
largest wheel prime   13  17  19  23  29  31  37  41   43   47    53     59
legal root phases       4  11  11  11   9  19  37  60  154  409  2229  11289
old phases with child   1   4   7   8   7   8  15  35   57  154   409   2229
```

The 11-phase plateau at 17–23 is not a fixed collection of threads: some parent phases die while others split. The phase search needs only the surviving parent offsets, not a scan of the enormous expanded wheel. A lift can delete points but cannot heal an old gap exceeding eight. For each surviving phase and additional prime p, try all p CRT children, delete new forbidden points, and check the pinned endpoints and consecutive survivor gaps. This proves exactness by induction. A path can be chosen by taking the furthest remaining point within eight at every step.

At prime 59, 6,353 of the 11,289 greedy paths also pass the unrestricted admissibility test, i.e. their selected offsets omit at least one residue for every prime. One explicit witness has t=227470925806124352 and half-positions:

```
0,7,15,21,25,30,37,43,51,58,66,73,81,88,93,100,108,115,123,130,136,142,150,156,162,168,175,180,186,192,198,201,208,211,217,225,232,238,246,253,255,262,268,276,283,288,295,301,306,313,315,322,327,333,340,348,355,361,366,373,381,387,393,400,406,411,418,423,430,438,442,450,456,463,466,472,478,481,487,495,502,507,513,520,526,532,540,547,555,561,568,576,583,588,595,598,606,612,618,625,631,637,645,652,658,663,670,676,682,690,697,705,711,718,723,730,738,745,753,760,768,775,780,786,792,796,801,807,813,816,823,828,835,843,847,855,862,865,871,877,883,891,898,903,910,913,921,925,933,940,948,955,961,966,973,981,982,990,997,1003,1008,1015,1023,1027,1033,1041,1048,1053,1060,1068,1075,1083,1090,1096,1102,1108,1113,1120,1125,1132,1138,1146,1153,1155
```

For each odd prime at most 184, check the offset residue set (doubling preserves its cardinality); larger primes cannot be covered. At prime two all physical offsets have the same parity. The replay checks this directly and checks the chosen t on the finite wheel through 59.

**Scope.** This certifies a *single* full-span crossing. It does not produce an infinite cap-eight periodic tape: repeating these offsets after only 1155 shifts would change the added-prime phases. It does not preserve a specific fourth-row word or any quartet. If desired, the standard conditional consecutive-prime interpretation is available: assign each skipped odd position a different prime larger than 2310 and use CRT to make that position composite. No selected offset is then forced composite. The selected affine forms remain admissible on the combined progression, so Dickson's conjecture would give a consecutive-prime occurrence. No such occurrence is asserted.

## Replay

```js
function lift(P){
 const A=Array.from({length:1156},(_,x)=>x).filter(x=>[3,5,7,11].every(p=>(527+2*x)%p));
 let V=[[0n,A]],M=1n,out=[];
 for(let p of P){let U=[],parents=new Set,q=BigInt(p);
   for(let [v,L] of V)for(let d=0;d<p;d++){let w=v+BigInt(d)*M,z=527+2310*Number(w%q),I=L.filter(x=>(z+2*x)%p);
    if(I[0]===0&&I.at(-1)===1155&&I.every((x,j)=>!j||x-I[j-1]<=8)){U.push([w,I]);parents.add(String(v));}
   }
   M*=q;V=U;out.push([p,V.length,parents.size,V.length<=12?V.map(x=>String(x[0])):null]);if(!V.length||V.length>10000)break;
 }
 return {out,V};
}
const P=[13,17,19,23,29,31,37,41,43,47,53,59],{out,V}=lift(P);
if(out.map(x=>x[1]).join()!=="4,11,11,11,9,19,37,60,154,409,2229,11289")throw Error("phase count");
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,i)=>i+2).every(q=>p%q);
let good=0, witness=null;
for(const [t,L] of V){
 const a=[0];let j=0;
 while(L[j]!==1155){let k=j+1;while(k+1<L.length&&L[k+1]-L[j]<=8)k++;
  if(L[k]-L[j]>8)throw Error("greedy gap");j=k;a.push(L[j]);}
 if(Array.from({length:a.length-2},(_,i)=>i+3).every(p=>!prime(p)||new Set(a.map(x=>x%p)).size<p)){
  good++;if(t===227470925806124352n)witness=a;
 }
}
if(good!==6353||!witness||witness.join()!=="0,7,15,21,25,30,37,43,51,58,66,73,81,88,93,100,108,115,123,130,136,142,150,156,162,168,175,180,186,192,198,201,208,211,217,225,232,238,246,253,255,262,268,276,283,288,295,301,306,313,315,322,327,333,340,348,355,361,366,373,381,387,393,400,406,411,418,423,430,438,442,450,456,463,466,472,478,481,487,495,502,507,513,520,526,532,540,547,555,561,568,576,583,588,595,598,606,612,618,625,631,637,645,652,658,663,670,676,682,690,697,705,711,718,723,730,738,745,753,760,768,775,780,786,792,796,801,807,813,816,823,828,835,843,847,855,862,865,871,877,883,891,898,903,910,913,921,925,933,940,948,955,961,966,973,981,982,990,997,1003,1008,1015,1023,1027,1033,1041,1048,1053,1060,1068,1075,1083,1090,1096,1102,1108,1113,1120,1125,1132,1138,1146,1153,1155")throw Error("admissibility");
```
