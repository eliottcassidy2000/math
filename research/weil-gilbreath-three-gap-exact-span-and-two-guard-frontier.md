> **Provenance correction:** The earlier 266/325 matching comparison was withdrawn. The literal-fold code and exact widths in this note do not use that matching argument.

# Exact three-gap span and ranked wheel frontier at 20,831,299

The [earlier matching replay](https://github.com/eliottcassidy2000/math/blob/7dc9cc449af03e74e76e0f7db8a681101626d5f2/research/weil-gilbreath-sharp-three-box-to-single-span.md) gives sufficient widths 266 and 325 on this edge. Here are the exact widths of *literal truncated-edge cooling*, restricted to widths at least the already certified binary cutoff 161:

| Hypothetical input set | Exact width |
|--|--:|
| Individual caps (12,105,12) | 171 |
| Positive triples of total at most 129 | 236 |
| Larger box [1,127]^3 | 243 |
| Total exactly 129, no wheel | 236 |
| Total exactly 129, best single ranked check at 3,5,7 | 226 |
| Total exactly 129, best two ranked checks | 218 |
| Total exactly 129, all six interior checks | 218 |

One below these first three widths, witnesses are (4,105,1), (4,1,124), and (4,1,127) respectively. A failure of a truncated triangle is not a failure of the actual full right edge. An exact cut succeeds monotonically above 161: a pass at all three terminals permits one more fold into a binary old driver, and then into each new binary terminal. Therefore the maximum over the first successful width of each tape gives exactly the first uniform successful width.

Inspired by the [ranked early-wheel bank](https://github.com/eliottcassidy2000/abstract-structures/blob/074ced508764924d3bd1bbca201533aee2f32c5c/concepts/marked-path-jet-comparison/gilbreath-eight-gap-sixteen-ranked-wheel-tests.md), name the six checks in order: primes 3,5,7 at endpoint 1, then 3,5,7 at endpoint 2. Endpoint 3 is the pinned prime 20,831,557. Either 3 or 7 at endpoint 1 gives 226. To reach 218, add 5 at endpoint 2 to either choice; these are the only two minimum banks. The full-wheel survivor (2,3,124) still forces 218.

The span converts the composition cone into a Ferrers triangle. Once the first two gaps are fixed, the third gap has an exact interval image through all folds: no independent interval approximation across layers. The ranked residues act as an exact separating set on the resulting witnesses. Keeping the maximum width by exact violation mask makes the whole bank test a Boolean down-set maximum (or a max-zeta transform on a larger bank). This differs from a new bound on actual prime gaps.

```js
const p=20831299,seq=[];
for(let x=p-7000;x<=p+270;x++){
 if(x%2===0)continue;
 let prime=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){prime=false;break;}
 if(prime)seq.push(x);
}
const j=seq.indexOf(p),e=[];
for(let i=1;i<=j;i++){
 let h=(seq[i]-seq[i-1])/2;
 for(let k=0;k<e.length;k++){const v=e[k];e[k]=h;h=Math.abs(v-h);}
 e.push(h);
}
const check=(e,w,S,box)=>{
 const U=box??[S-2,S-2,S-2],y=new Int16Array(w+1),z=new Int16Array(w+2);
 for(let a=1;a<=U[0];a++){
  y[0]=a;for(let i=0;i<w;i++)y[i+1]=Math.abs(y[i]-e[i]);
  if(y[w]>1)return {a,b:1,c:1,layer:1};
  for(let b=1;b<=(box?U[1]:S-a-1);b++){
   z[0]=b;for(let i=0;i<=w;i++)z[i+1]=Math.abs(z[i]-y[i]);
   if(z[w+1]>1)return {a,b,c:1,layer:2};
   let l=1,r=box?U[2]:S-a-b;
   for(let i=0;i<=w+1;i++){const v=z[i],m=Math.max(0,l-v,v-r);r=Math.max(Math.abs(v-l),Math.abs(v-r));l=m;}
   if(r>1){const max=box?U[2]:S-a-b;
     for(let c=1;c<=max;c++){let h=c;for(const v of z)h=Math.abs(v-h);if(h>1)return {a,b,c,layer:3,height:h};}
     throw Error("Interval not exact");
   }
  }
 }
 return null;
};
function find(S,b){
 let l=161,r=e.length;if(check(e,r,S,b))throw Error("upper bracket");
 while(l<r){const m=(l+r)>>1;if(check(e,m,S,b))l=m+1;else r=m;}
 return [l,check(e,l-1,S,b)];
}
const S=(seq[j+3]-p)/2,qs=[3,5,7],cost=new Int16Array(64),wit=[];
for(let x=1;x<S-1;x++){
 const y=[x];for(const d of e)y.push(Math.abs(y.at(-1)-d));
 for(let b=1;b<S-x;b++){
  const z=[b];for(const d of y)z.push(Math.abs(z.at(-1)-d));
  const c=S-x-b,f=[c];for(const d of z)f.push(Math.abs(f.at(-1)-d));
  let w=161,mask=0;
  for(let i=161;i<=e.length;i++)if(Math.max(y[i],z[i+1],f[i+2])>1)w=i+1;
  if(w>e.length)throw Error("upper bracket");
  for(let i=0;i<6;i++)if((p+2*(i<3?x:x+b))%qs[i%3]===0)mask|=1<<i;
  if(w>cost[mask]){cost[mask]=w;wit[mask]=[x,b,c];}
 }
}
const widths=Array.from({length:64},(_,bank)=>Math.max(...cost.map((v,m)=>m&bank?0:v)));
const best=[];
for(let k=0;k<=6;k++){
 const options=widths.map((w,i)=>[w,i]).filter(([w,i])=>i.toString(2).replaceAll("0","").length===k);
 const min=Math.min(...options.map(x=>x[0]));best.push([min,options.filter(x=>x[0]===min).map(x=>x[1])]);
}
const exact=[find(S,[12,105,12]),find(S),find(S,[127,127,127])];
if(exact.map(x=>x[0]).join()!=="171,236,243"||best[0][0]!==236||best[1].join()!=="226,1,4"||best[2].join()!=="218,17,20"||best[6][0]!==218||wit[0].join()!=="2,3,124")throw Error("replay");
console.log({exact,best,worstWheelSurvivor:wit[0]});
```
