# Exact onset of the mod-five torsion-tent scale law

The [two-slope law](https://github.com/eliottcassidy2000/math/blob/52f5588b54dda9aa81c4d32a224a393ca96c7d61/research/gilbreath-mod-five-sharp-width-eventual-all-scale-span-law.md) gives a sufficient cutoff of 195,195. The **least valid cutoff is 16,017**: there are just 50 exceptional positive scales, the last at 16,016. The periodic correction really has least period 15,015. These are prime-admissible spans, not sightings of consecutive primes.

## Search breakpoints, not scales

For each residue class (r\bmod P), (P=15015), use its least positive representative (r=1,\dots,P). Write (T_0,m_0) for the shape sum and least positive shift of the predicted word (87 for (3\nmid r), 155 otherwise). The exact wheel tests use only this scale class, so each competing template (v) has a fixed least shift (m_v) and a fixed shape sum (T_v) on the class, or is inadmissible on the entire class. The wheel test comes from the [all-scale census](https://github.com/eliottcassidy2000/math/blob/173887dae8742b45813cc5c68f849f4e273dc859/research/gilbreath-mod-five-sharp-width-all-scales-span.md).

By the unique smallest admissible shape sum, Δ=T_v−T_0>0 for any competitor. Its span difference is (2s\Delta+26(m_v-m_0)), an increasing affine function in this progression. An entire residue class can be skipped if (r>13(m_0-1)). In the remaining 671 classes, a competitor can tie or win only if its least shift is at most (m_0-\lceil r\Delta/13\rceil). Search only to that shift; if it is found, the possible ties and exceptions are exactly the scales in the same residue class up to (\lfloor13(m_0-m_v)/\Delta\rfloor), evaluated with the signed difference above. This avoids extrapolating a numerical scan.

At 16,016 the winning word is 812, with shape sum 38 and shift 3,003; the span is 1,295,294. Word 87 has sum 31 and shift 12,012 and gives 1,305,304. There are no equal spans between the lowest-slope word and a competing word at the crossover scales. The exact exceptions are:

```
1, 5, 7, 9, 11, 13, 14, 18, 19, 21, 25, 33, 45, 55, 65, 77, 91, 99, 112, 117, 121, 143, 154, 182, 198, 209, 231, 234, 247, 273, 275, 325, 429, 495, 585, 715, 847, 1001, 1232, 1287, 1456, 1573, 2002, 2574, 2717, 3003, 3575, 6435, 11011, 16016
```

The least-period check needs only test (P/p) for each prime divisor (p) of (P), since any proper least period dividing (P) would divide some (P/p). For (p=3) the two corrections at (s=2) and (s+P/3) are (9) and (6) in shift units. For (p=5,7,11,13) use (s=0mod P): its shift is 15,015, whereas the shifts at (P/p) are 6,006, 2,145, 1,365, and 1,155 respectively. Multiplication by 26 leaves the least period unchanged.

## Exact replay

```js
const result=(()=>{
const ps=[3,5,7,11,13], P=15015;
const inc=[0,1,2,3,4,5,5,4,3,2,1,0];
const forms=Array.from({length:1024},(_,w)=>{
  let z=[0],i=0;
  for(const t of inc)z.push(z.at(-1)+(t?((w>>i++&1)?t:-t):0));
  let b=Math.min(...z);z=z.map(x=>x-b);
  return [z.reduce((s,x)=>s+x,0),ps.map(p=>Array.from({length:p},(_,m)=>{
    let v=0,bits=1;for(const x of z){v=(v+2*(m+x))%p;bits|=1<<v;}
    return bits!==(1<<p)-1;
  }))];
});
const quick=(wheel,s)=>{
 const masks=ps.map((p,j)=>{
  if(s%p===0)return 1;
  let bits=0;for(let m=0;m<p;m++)if(wheel[j][m])bits|=1<<(s*m%p);
  return bits;
 });
 return m=>masks.every((b,j)=>b&(1<<(m%ps[j])));
};
let baseM=[],exceptions=[],maxm=0,mres=[],lastTie=0,nTies=0, eligible=0;
for(let r=1;r<=P;r++){
 let w=r%3===0?155:87,[T,U]=forms[w],check=quick(U,r),m0=1;
 while(!check(m0))m0++;
 baseM[r%P]=m0;
 if(m0>maxm){maxm=m0;mres=[r,w];}
 if(r>13*(m0-1))continue;
 eligible++;
 for(let v=0;v<forms.length;v++){
   if(v===w)continue;
   let [B,V]=forms[v];
   let chk=quick(V,r), delta=B-T;
   if(delta<=0){let ok=false;for(let m=1;m<=P;m++){if(chk(m)){ok=true;break;}}if(ok)throw Error([r,v,B,T]);continue;}
   let top=m0-Math.ceil(r*delta/13);
   if(top<1)continue;
   let m=1;while(m<=top&&!chk(m))m++;
   if(m>top)continue;
   let limit=Math.floor(13*(m0-m)/delta);
   for(let s=r;s<=limit;s+=P){
    let diff=2*s*delta+26*(m-m0);
    if(diff===0){nTies++;lastTie=Math.max(lastTie,s);}
    else exceptions.push({s,w,v,m,m0,diff,alt:2*s*B+26*m,base:2*s*T+26*m0});
   }
 }
}
let best={};for(const e of exceptions){if(!(e.s in best)||best[e.s].diff>e.diff)best[e.s]=e;}
const period=ps.map(p=>{const s=baseM.findIndex((m,i)=>m!==baseM[(i+P/p)%P]);return [p,s,baseM[s],baseM[(s+P/p)%P]];});
return {period,count:Object.keys(best).length,last:Math.max(0,...Object.keys(best)),lastTie,nTies,maxm,mres,eligible,witness:Object.values(best).slice(-15)};
})();
if(result.count!==50 || result.last!==16016 || result.nTies!==0 ||
   result.period.some(([p,s,x,y])=>s<0 || x===y)) throw Error(JSON.stringify(result));
console.log(result);
```

The structural shortcut is to keep each CRT fiber fixed until after taking the lower envelope of its affine spans: no template can lose to the eventual winner and then reappear at a later scale in the same residue class. Compare the [bounded integer-lift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bounded-integer-lift-of-residue-paths.md), where the fiber and the feasible lift similarly have different roles.