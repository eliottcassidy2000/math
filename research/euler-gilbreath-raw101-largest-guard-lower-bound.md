# The raw101 guard ceiling cannot be below 3,617

Take the [838-guard construction](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-raw101-838-shared-guard-panel-and-exact-wheel-moments.md) with its fixed base phase and 3,961 live holes. Count and largest prime are different optimization targets. For the latter, a capacity sum without overlaps gives only 3,511. Pairing incompatible maximum-capacity choices improves the rigorous bound: **every full panel at this base phase must use a prime at least 3,617**. The displayed 838-guard panel still gives the upper bound 10,753.

For each extra prime p let c_p be the maximum size of one residue class among the live holes, excluding any residue that touches a required form. If p and q have the property that every maximum safe class at p intersects every maximum safe class at q, their jointly usable capacity is at most c_p+c_q−1. This includes the option not to use a prime or to choose below maximum. A matching of such pairs permits subtracting one independent unit from the total capacity for each pair.

Using pair candidates through 3,511 gives 62 disjoint pairs by degree-ordered greedy matching. Every available prime below 3,617 together has total single capacity 4,021; the matching lowers the bound to 3,959 < 3,961. At 3,617 this particular argument ceases to exclude a full panel; it does not show that a full panel exists at 3,617 or that the base phase is optimal.

```js
const a=Array.from("20130200130203103120200131221120230121100221133231120203203120220100100223120121121200201100121120201",Number);
const X=a.map((x,i)=>2*(173*i+x-a[0]));
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101],R=[2,1,5,1,6,6,12,1,9,8,4,12,40,24,40,56,45,1,54,32,9,35,31,50,26];
const H=Array.from({length:17300},(_,i)=>2*i).filter(d=>!X.includes(d)&&P.every((p,i)=>(R[i]+d)%p));
function prime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
const G=[];
for(let p=103;p<3617;p+=2)if(prime(p)){
 const bad=new Set(X.map(d=>d%p)), M=new Map();
 for(let d of H)if(!bad.has(d%p)){
  const r=d%p;if(!M.has(r))M.set(r,[]);M.get(r).push(d);
 }
 const c=Math.max(0,...[...M.values()].map(v=>v.length));
 G.push({p,c,m:[...M.values()].filter(v=>v.length===c)});
}
const by=new Map(G.map(x=>[x.p,x])), pairs=[[1061,1693],[1063,1657],[179,907],[787,1867],[883,2437],[677,743],[1129,1613],[1367,1709],[1877,2591],[233,911],[373,641],[563,1093],[757,1033],[827,1051],[919,1031],[1069,1327],[347,2707],[409,1321],[439,1823],[509,2393],[821,2753],[887,2731],[109,991],[293,2683],[367,1259],[443,1723],[499,1039],[601,863],[167,2207],[211,2659],[449,1663],[683,2621],[709,1193],[929,2081],[349,2351],[397,421],[431,2389],[1303,1619],[313,2789],[617,2609],[701,1291],[239,2531],[547,1753],[569,769],[149,227],[193,1117],[401,733],[307,311],[127,241],[151,1889],[277,1433],[257,691],[541,1153],[181,1609],[197,199],[353,587],[163,1087],[107,2687],[137,139],[157,1373],[103,739],[191,463]];
const used=new Set();
for(const [p,q] of pairs){
 if(used.has(p)||used.has(q))throw Error("not a matching");
 used.add(p);used.add(q);
 if(!by.get(p).m.every(U=>by.get(q).m.every(V=>U.some(x=>V.includes(x)))))throw Error([p,q]);
}
const cap=G.reduce((a,b)=>a+b.c,0);
if(H.length!==3961||cap!==4021||pairs.length!==62||cap-pairs.length!==3959)throw Error("capacity");
```
