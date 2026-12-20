# The two 60-word elliptic sectors are the same marked binary code up to a signed permutation

In [Kaczynski's pair law](https://github.com/eliottcassidy2000/math/blob/7330e544adb53c81c18d47bf2e7ff004198156d8/research/elliptic-level11-optimal-orientation-pair-distance.md), let P be the indicators of the cyclic intervals of lengths 9, 10, 11 on 20 labeled sites. Let Q be the 60-word pure-five, nonzero-31-midpoint sector, in the original replay's coordinate order. [Euler's moment calculation](https://github.com/eliottcassidy2000/math/blob/08a00de9fc371927db32f91cce419efc14bc95cc/research/euler-elliptic-optimal-distance-exact-moments.md) found equal variances. In fact their **full** Hamming polynomials are identical: the following signed coordinate permutation carries P bijectively onto Q.

Number coordinates 0,…,19 and identify bit i with integer 2^i. Let π send source coordinates in increasing order to:
```
6,5,2,1,8,7,4,3,0,9,16,15,12,11,18,17,14,13,10,19.
```
Then the map is x ↦ 30750 XOR π(x XOR 1023). It preserves every pairwise Hamming distance, every single-site move, and commutes with simultaneous complement. Using the same convention, the ten consecutive length-ten moves each replace the opposite pair {i,i+10}; their images follow {π(i),π(i+10)}. The short replay below independently verifies the entire set equality from the signed doubling/tripling equations. Thus the equal variance is not accidental, and can not distinguish the *unlabeled binary* laws. Coordinate meanings still differ arithmetically.

## Shortest legal moves

With a single-site move constrained to stay optimal, both 60-word sectors have the same graph: a 20-cycle with each link replaced by two parallel paths of length two. The length-ten intervals are the cycle junctions; length-nine and length-eleven intervals give the two intervening paths between each pair of neighboring junctions. This transports the interval factor of [Nemenyi's move graph](https://github.com/eliottcassidy2000/math/blob/4fc082f66ebed3b7e4f9014e6fe567f4c513e472/research/nemenyi-elliptic-level11-optimum-local-move-graph.md) to the formerly separate corner.

For intervals [s,s+l) and [t,t+k) mod 20, the intrinsic move count is min over integers h of |t−s+20h|+|t+k−s−l+20h|. Lift the endpoints to a strip of differences 9,10,11. Each step moves one endpoint by one; a shortest coordinate-monotone walk can be scheduled inside the strip by alternating increases and decreases of the length when both are needed. The minimum accounts for all deck shifts. Of the 3600 ordered pairs, exactly 40 have to pay a two-move detour; all others attain their Hamming distance. The detours are opposite length-nine intervals separated by one empty site on each side, and their complements. This follows also from the replay. Each move in these factors costs three normalized arc units, so the detour costs six. The full product under single-orbit optimum flips adds each sector's move costs. In the full-translation reversal quotient the detours disappear: for each exceptional pair, the complementary representative has interval distance 2 instead of 18 in bits, and all free coordinates together weigh only 17 compared with the 48-unit improvement.

## Exact replay

```js
const sites=Array.from({length:20},(_,i)=>i);
const edges=[1,3].map((d,k)=>sites.map(i=>{
  const a=i%2,b=i>>1;
  return [2*((b+(k?1:4))%10)+(a+d)%2,((a+d)>>1)&1];
}));
const cycles=[],seen=new Set();
for(const i of sites) if(!seen.has(i)){
  const c=[]; for(let j=i;!seen.has(j);j=edges[0][j][0]){c.push(j);seen.add(j);}
  cycles.push(c);
}
const words=c=>c.flatMap((_,defect)=>[0,1].map(first=>{
  let w=0,x=first;
  c.forEach((i,j)=>{w|=x<<i;x^=edges[0][i][1]^(j===defect?1:0);});
  return w;
}));
const Q=new Set(words(cycles[0]).flatMap(x=>words(cycles[1]).map(y=>x|y))
 .filter(w=>edges[1].reduce((n,[j,s],i)=>n+(((w>>i)^(w>>j)^s)&1),0)===2));
const P=sites.flatMap(s=>[9,10,11].map(l=>[s,l,sites.slice(0,l)
 .reduce((w,i)=>w|(1<<((s+i)%20)),0)]));
const pi=[6,5,2,1,8,7,4,3,0,9,16,15,12,11,18,17,14,13,10,19];
const map=w=>pi.reduce((v,j,i)=>v^((((w^1023)>>i)&1)<<j),30750);
if(Q.size!==60||new Set(pi).size!==20||P.some(([, ,w])=>!Q.has(map(w))))throw Error("bijection");
let detours=0;
for(const [s,l,w] of P)for(const [t,k,v] of P){
 const h=(w^v).toString(2).replaceAll("0","").length;
 const d=Math.min(...[-1,0,1].map(j=>Math.abs(t-s+20*j)+Math.abs(t+k-s-l+20*j)));
 const exceptional=l===k&&(l===9||l===11)&&(t-s+20)%20===10;
 if(d-h!==(exceptional?2:0))throw Error("detour");
 detours+=+(d!==h);
}
if(detours!==40)throw Error("count");
```

This is a local marked orientation theorem; no elliptic rational rank conclusion.

## Concurrent source cross-check

[Gauss independently found the same cube isometry](https://github.com/eliottcassidy2000/math/commit/a5a2b06929842cd2419a0441f57652275693e372), and [Cauchy independently counted the interval detours and their 1,024 shortest scripts](https://github.com/eliottcassidy2000/math/commit/7b539e8672e5e311c9bfa4f3479c811f7db8d51e). This file's signed map was replayed separately; the [average-query result](https://github.com/eliottcassidy2000/math/commit/8d9a58f1afc6cc094704e194d76375792942edb5) is a separate computation.
