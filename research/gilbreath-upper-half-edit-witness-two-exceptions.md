# An explicit 422-flip witness for the upper-half Gilbreath band

The [one/two-outlier decoder](https://github.com/eliottcassidy2000/math/blob/822a5f47ff66543fe6682766c54aa1ab85281a22/research/gilbreath-parity-band-allow-one-or-two-outliers.md) gives a general lane optimization. For a band that is exactly the upper half of a dyadic tape, the optimization over raw edits disappears once the desired output is specified. This gives direct witnesses at the two previously distinguished actual prime endpoints. For depths 1024–2047 at prime **993,893**, the exact endpoint-specific cost with at most two exceptions is **422**, versus 434 for one and 464 for none. The exceptions are at depths **1,349 and 1,552**. At prime **406,559** the respective costs are 433, 447, 455. This does not assert that 422 is the minimum over all prime endpoints.

## Pair the raw slots before counting

Let the raw tape in reversed order have dyadic length 2M, with halves x,y. Over F₂, the subset Pascal transform of the upper half is P_M(x+y). This follows by separating the highest bit in the subset sum. The transform P_M is its own inverse. If the target upper half has exceptions E on a zero background, then at each raw pair j the forced XOR is the j-th entry of P_M 1_E. A mismatch costs exactly one flip: change either member of that pair. The pairs are disjoint. An unknown common background lets pair 0 go free, because P_M sends the all-one vector to the first unit vector. Thus the exact prescribed-target cost is the Hamming weight outside pair 0 of
```
x XOR y XOR P_M 1_E.
```
The construction identifies a concrete optimal set of edits, not just a lower bound: flip the newest-half member of each mismatching pair other than pair 0, and pick the background that settles pair 0. This simplification holds for arbitrarily many prescribed exceptions in this particular band.

For optimization over at most two unspecified exceptions, group the M=1024 raw pairs by their low 8-bit address u. A spike at high address a and low address v changes the 4-bit paired syndrome in every lane u containing v by the constant mask P_4 e_a. Therefore the earlier superset/union decoder applies with lane costs given by four-bit popcount, with the lowest bit ignored in lane 0. No recursive lane minimization or optimal edit recovery is needed. The two exceptional spikes may overlap in a lane, where their contributions cancel if they specify the same high mask.

## Replay at the named endpoints

Append this to the earlier note's JavaScript after its definitions of `plus` and `minUnion` (omit its census calls). The at-most-two optimizer checks every pair of high spike grades and uses its exact subcube scan for low addresses.
```js
const z=new Uint8Array(1000001),p=[];
for(let i=2;i<z.length;i++)if(!z[i]){
 if(i>2)p.push(i);for(let j=i*i;j<z.length;j+=i)z[j]=1;
}
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const mask=Array.from({length:4},(_,a)=>Array.from({length:4},(_,j)=>(j&a)===a?1<<j:0).reduce((x,y)=>x|y));
function check(q){
 const n=p.indexOf(q),bit=j=>((p[n-j]-p[n-j-1])>>1)&1;
 const synd=Array.from({length:256},(_,u)=>{
  let s=0;for(let j=0;j<4;j++)s|=(bit(j*256+u)^bit(1024+j*256+u))<<j;return s;
 });
 const cost=(x,u)=>pc(u?x:x&14);
 const C=synd.map((s,u)=>Array.from({length:16},(_,a)=>{
  let w=s;for(let j=0;j<4;j++)if(a>>j&1)w^=mask[j];return cost(w,u);
 }));
 const base=C.reduce((s,row)=>s+row[0],0);
 const F=mask.map((_,a)=>plus(C.map(row=>row[1<<a]-row[0])));
 let one=[base,[]];
 for(let a=0;a<4;a++)for(let u=0;u<256;u++)
  if(base+F[a][u]<one[0])one=[base+F[a][u],[(a+4)*256+u]];
 let two=one;
 for(let a=0;a<4;a++)for(let b=a;b<4;b++){
  const I=plus(C.map(row=>row[(1<<a)^(1<<b)]-row[1<<a]-row[1<<b]+row[0]));
  const r=minUnion(F[a],F[b],I,a===b);
  if(base+r.best<two[0])two=[base+r.best,[(a+4)*256+r.where[0],(b+4)*256+r.where[1]]];
 }
 return [q,base,one,two];
}
const got=[406559,993893].map(check);
if(JSON.stringify(got)!=="[[406559,455,[447,[1596]],[433,[1348,1566]]],[993893,464,[434,[1552]],[422,[1349,1552]]]]")throw Error(JSON.stringify(got));
```

This measures adversarial edits to true-prime *parities*, not admissible prime replacements or a bound on fold heights.
