# The exact fair Petersen check budget with full S5 symmetry

December 18, 2026. Keep the six old signs of the [Petersen observer](https://github.com/eliottcassidy2000/math/blob/3dcb74190f4f0728ee372f23a72d2dfe4dcec354/research/project-zeros-five-flag-petersen-exact-repair-observer.md). Model each fair Boolean check by its unordered five-versus-five split; complementing one output changes neither distance nor the fault model. Require the entire multiset of splits to be invariant under the full S5 action on the ten two-subsets of five. Repeated reports fail independently. This is signed address covariance, not a requirement that a chosen output polarity stay invariant.

For target distance d, let t=ceil(d/2). The optimum total length is 6 times the smallest positive integer l for which
    [ceil((t−l)/2), 2l−t] intersects {0} ∪ [2,3 floor((l−1)/5)] in an integer.
An interval with upper endpoint less than lower endpoint is empty. E.g. at distance 5, 9, and 10 the symmetric totals are respectively 18,30,30. At every distance 10k with k≥2 the symmetric optimum falls exactly on the unrestricted counting bound 18k. At distance 10k−1 with k≥2 the optimum is still 18k, precisely one more than the [unrestricted fair pinned Paley bank](https://github.com/eliottcassidy2000/math/blob/ef3042db3cd8332413e3ebc2cb0f2662b4e27f46/research/project-zeros-petersen-pinned-paley-fair-distance-ladders.md). This resolves the full-symmetry read price, not a new joint filtration pairing.

## Four cut orbits, only three independent types

The row graph is KG(5,2). Full symmetry has exactly four orbits on the 126 unoriented balanced cuts. Here the two contributions mean additions to the distances of edge pairs and nonedge pairs.

| orbit size | Petersen edges crossed per cut | distance contributions of full orbit |
|---:|---:|---:|
| 6 | 5 | (2,4) |
| 30 | 9 | (18,16) |
| 30 | 11 | (22,14) |
| 60 | 7 | (28,36) |

The replay gives a direct five-letter orbit enumeration. The original six signs are the first orbit. In the six-vertex triangulation the triangles containing a fixed column form a pentagon in Petersen, with complementary triangles the other pentagon. There are just six such partitions (equivalently the six cuts crossing five edges in the table), and the original cuts are distinct, so precisely this orbit is pinned.

The last orbit is interchangeable with five copies of the first and one of the second: both choices have the same two contributions and total size 60. Divide the costs by 6 and the contributions by 2. With a≥1 copies of the first orbit, b copies of the 11-edge orbit and c copies of the 9-edge orbit, l=a+5b+5c, and the contributions to half-distances are l+2u and 2l−u, where u=3b+2c. If b+c≤H=floor((l−1)/5), the possible values of u are exactly 0 and the integers 2 through 3H: fixing b+c=s gives all integers 2s,…,3s, and these intervals touch consecutively. The formula follows. For 10k with k≥2 write k=2c+3b using nonnegative integers, and choose a=c+4b. Both distances are then 10k at length 18k. No shorter length meets the universal pair-count bound 25L≥45d; the same bound rounded to a multiple of six proves the 10k−1 assertion.

```js
const I=[0,1,2,3,4], V=I.flatMap(i=>I.filter(j=>j>i).map(j=>(1<<i)|(1<<j)));
const perm=L=>L.length?L.flatMap((x,i)=>perm(L.filter((_,j)=>j!==i)).map(y=>[x,...y])):[[]];
const pc=x=>x?1+pc(x&(x-1)):0;
const G=perm(I).map(p=>V.map(v=>V.indexOf(I.reduce((s,i)=>s|((v>>i&1)<<p[i]),0))));
const seen=new Set, out=[];
for(let m=0;m<1024;m++)if(pc(m)===5&&!seen.has(m)){
 const O=new Set(G.map(g=>{
  const x=g.reduce((s,j,i)=>s|((m>>i&1)<<j),0);
  return Math.min(x,x^1023);
 }));
 for(const x of O){seen.add(x);seen.add(x^1023);}
 let c=0;for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)
  if(!(V[i]&V[j]))c+=(m>>i^m>>j)&1;
 out.push([O.size,c]);
}
out.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
if(JSON.stringify(out)!=="[[6,5],[30,9],[30,11],[60,7]]")throw Error(out);
function budget(d){
 const t=Math.ceil(d/2);
 for(let l=1;;l++){
  const lo=Math.ceil((t-l)/2),hi=2*l-t,H=Math.floor((l-1)/5);
  if(lo<=0&&hi>=0||Math.max(2,lo)<=Math.min(hi,3*H))return 6*l;
 }
}
if([5,9,10,19,20,29,30].map(budget).join()!=="18,30,30,36,36,54,54")
 throw Error("budget");
```

This extends [rotation-covariant fair checks](https://github.com/eliottcassidy2000/math/blob/94c3c98ce52b582c42ea426548407253fd468e94/research/erdos-petersen-five-flag-one-error-nonlinear-versus-xor.md) from a fivefold subgroup to all distances under the full row group, with the sixth sign included. The [K6 involution bank](https://github.com/eliottcassidy2000/math/blob/4fc04b8de8315212b50e9a8424857726cb47dca2/research/cauchy-icosahedral-involution-bank-k6-exact-distance.md) motivates keeping the named Kneser pair orbits; [quadratic interpolation](https://github.com/eliottcassidy2000/math/blob/126fa94e5690245da1cac8ec392b13acbdc27546/research/cauchy-petersen-fair-xor-collapse-and-quadratic-completeness.md) realizes all the chosen checks at degree at most two in the true five physical flags.
