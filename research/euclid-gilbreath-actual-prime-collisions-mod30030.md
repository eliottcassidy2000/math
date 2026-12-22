# Actual consecutive-prime apex ambiguity modulo 30030

Starting point: [the mod-30 actual cube](https://github.com/eliottcassidy2000/abstract-structures/blob/b2912b96d0f13e03ba4ddebdd7aa4e51f255d913/abstract-concepts/gilbreath-actual-prime-three-switch-cube-shared-mod-30.md).

The starts **1,421,961,839** and **6,876,370,799** are both **11,309 mod 30,030**, but their consecutive gaps are respectively
```
12 18 18 12 18 12 12   (mask 6, apex 0)
12 18 12 18 18 12 12   (mask 4, apex 6)
```
Their common start mark and the five named unchanged gaps do not identify the apex. In fact the starts agree modulo their entire positive difference, 5,454,408,960; this is a fixed pair and not an assertion for arbitrary moduli.

There is also a full **two-switch square at phase 529 mod 2310**, using masks 4,5,6,7 and starts (97,648,415,239; 53,401,344,679; 32,300,134,549; 70,160,725,009) respectively. The two parity classes have identical one-gap marginals at every named position and opposite apexes. That gives a marginal obstruction, not just a pairwise collision. It is not the full three-switch cube at this phase.

The following are the first observed hits per mask at each of the 16 locally viable common phases mod 30030 in a sieve through 100 billion (starts r+2310k with 1≤k<floor(100000000000/2310)). The maximum observed count is four, achieved in two phases; this is not an asymptotic bound.

|phase|mask:start|
|---:|:---|
|991|2:8084347261|
|3301|3:8488313131|
|4379|2:17898515009, 6:11752695329, 7:50869292849|
|6689|6:44442154439, 7:14255187629|
|8999|1:4919493569, 5:89734483829|
|11309|1:64339406429, 2:55618694429, 4:6876370799, 6:1421961839|
|14389|2:22644496249, 4:97648415239, 6:34474094029, 7:70160725009|
|16391|3:32398902911, 6:18404142131|
|16699|5:53401344679, 6:32300134549|
|18701|1:16529551721|
|19009|0:4122477349, 5:93062808829|
|21011|0:94149416351, 3:9968089121|
|21319|3:40547788579|
|23321|2:59061645941, 6:72255506621|
|26401|none|
|28711|4:74635689811|

Trial-division replay verifies all 103 sites for each of the six starts used in the two displayed obstructions. The scan prefiltered the five fixed kept sites at primes through 1000, tested the three selected midpoints and all other sites, then verified listed positives by this exact replay. Search and witness certification are separate.
```js
const X=[[6,1421961839],[4,6876370799],[4,97648415239],[5,53401344679],
         [6,32300134549],[7,70160725009]];
function prime(n){
  if(n%2===0)return n===2;
  for(let p=3;p*p<=n;p+=2)if(n%p===0)return false;
  return n>1;
}
X.forEach(([w,n],j)=>{
  const m=j<2?30030:2310;
  if(n%m!==(j<2?11309:529))throw Error("phase");
  const got=Array.from({length:103},(_,i)=>i).filter(i=>prime(n+i));
  const want=[0];
  for(let j=0;j<3;j++)want.push(30*j+(w>>j&1?18:12),30*(j+1));
  want.push(102);
  if(got.join()!==want.join())throw Error([w,got,want]);
  let g=got.slice(1).map((x,i)=>x-got[i]);
  while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
  const expect=6*(w.toString(2).replaceAll("0","").length%2);
  if(g[0]!==expect)throw Error("apex");
});
```
The next target is a full actual three-switch square-of-squares at one common phase, not just a positive count at nearby phases. None of these bulk windows involves the original leading prime-2 wall.
