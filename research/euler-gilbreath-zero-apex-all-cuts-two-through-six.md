# Zero versus positive on every physical cut, two through six prime gaps

All 119 physical cuts at lengths 2 through 6 admit literal pairs of consecutive-prime windows with identical ordered residues modulo 12, one interior half-gap apex zero, the other positive. The longest of these, six gaps, has 63 cuts, with largest prime endpoint 469919 and 7422 integer positions checked, counting multiplicity. This complements [Hadamard's unconditional seven-gap zero-test atlas](https://github.com/eliottcassidy2000/math/blob/b9fa3acbbe73b31ab8f2facccda4f946ee3bca78/research/hadamard-gilbreath-seven-gap-all-cuts-no-span-and-free-span.md) and provides a stricter lower-bound certificate than unequal apices at the short lengths.

The arrays index each cut by the mask m of its side excluding position zero, with its lowest bit denoting position one. Each entry gives the first primes of the zero window and the positive window. Replay divides every integer up to the final consecutive prime, and checks that the coordinatewise difference of the two prime lists has exactly the two values prescribed by the cut. For an arbitrary trusted interval set, take the quotient by its connected components. Every quotient cut lifts to one of the masks; its witness agrees on those trusted intervals, so the binary zero-test distance is exactly the paid quotient min cut. The matching lower bound on distance follows by unique reconstruction across a connected unchanged-edge graph if fewer than min-cut reports differ. If all vertices are fused, the paid bank is unnecessary. This is an interior result, not a statement about the wall from prime 2.

```js
const atlas=[[2,[[20183,5351],[151,1063],[151,523]]],[3,[[1931,839],[1931,107],[13523,3119],[11,107],[21943,10903],[1723,1627],[17,113]]],[4,[[7727,1667],[2207,5711],[1831,7603],[3659,2099],[56827,14563],[4799,1667],[8609,13001],[7,103],[7159,5443],[3371,107],[7159,17923],[11,107],[14033,3797],[13,109],[5,293]]],[5,[[6449,3677],[3011,2243],[2549,4889],[1567,2239],[32213,37313],[16001,17981],[5471,1259],[9431,5651],[63073,58549],[13567,13999],[41453,30389],[857,101],[66553,43969],[6761,821],[8123,11411],[5,101],[5449,1249],[12197,5897],[107,13859],[17921,9341],[196771,169843],[9431,17579],[877,2221],[7211,1619],[9239,25523],[107,3371],[36083,2027],[853,2797],[19181,27017],[2621,797],[293,101]]],[6,[[16427,12983],[35863,35803],[16007,17987],[8627,25307],[56827,14563],[18743,27647],[8231,2819],[17911,13711],[86477,54917],[11491,73303],[91811,147647],[857,101],[104059,134227],[8839,6163],[26423,47543],[18041,821],[92867,65867],[58543,63067],[47351,62603],[179591,171251],[447119,169691],[18341,138389],[6581,54773],[853,97],[51769,3733],[123217,229309],[109159,32119],[27481,3733],[90149,59417],[7841,2777],[8609,3137],[349,3613],[1831,8971],[38669,28409],[114157,70141],[38639,3659],[159287,52103],[28859,90239],[27077,7589],[22721,98621],[266801,469841],[15473,178001],[304789,382801],[60353,3089],[5881,48589],[19139,33347],[8609,25301],[5,101],[5449,1249],[14293,7177],[80449,56197],[823,49363],[81769,57397],[9431,17579],[23143,11551],[4987,13171],[54563,38651],[13513,56197],[28001,42293],[10457,2081],[78121,4969],[3823,811],[3833,821]]]];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function get(x,L){const p=[];for(let y=x;p.length<=L;y++)if(prime(y))p.push(y);
if(p[0]!==x)throw Error("start");
const a=p.slice(1).map((z,i)=>(z-p[i])/2);
for(let k=L-1;k;k--)for(let i=0;i<k;i++)a[i]=Math.abs(a[i+1]-a[i]);
return [p,a[0]];}
for(const [L,A] of atlas){
if(A.length!==(1<<L)-1)throw Error("mask count");
for(let m=1;m<=A.length;m++){
  const [[p,a],[q,b]]=A[m-1].map(x=>get(x,L));
  const d=p.map((x,i)=>x-q[i]), z=d[32-Math.clz32(m&-m)];
  if(a!==0||b<=0||z===d[0]||d.some((x,i)=>x%12||x!==((i&&(m>>(i-1)&1))?z:d[0])))throw Error([L,m]);
}}
```
