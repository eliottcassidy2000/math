# Extra Rule 126 depth reads cannot beat the six cores

The [one-spare result](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md) is the last strict improvement in the leading local weighted error envelope. Fix e≥1, put s=2e−2, and let r be the error-envelope ratio in that result. Even allowing every nonnegative integer offset, the minimum leading cost is

    r^s G(2,3,8),  G(a,b,c)=Σ_{i∈{a,b,c}} r^i / Π_{j≠i}|i−j|.

A finite bank reaches it **iff** it contains all of 0,…,s−1 and a shifted copy of one of the six one-spare banks. Arbitrary additional offsets are allowed, but cannot improve the constant. This is a result on the limiting local envelope, not the realized Rule 126 errors or the Rule 30 center.

## Interpolation triples as a hypergraph

For a cost threshold C, let the hyperedges be precisely triples with G≤C. A selected bank has cost at most C iff its induced hypergraph cannot be covered by 2e vertices. In fact, delete any 2e reads to leave the possible common good set of two explanations. Its cheapest interpolation triple is the local cost, by the dual interpolation argument in the one-spare result. Thus a failing adversary is exactly a vertex cover. This is a direct translation from weighted interpolation to hypergraph deletion, not just a numerical comparison.

At C=G(2,3,8), every strictly cheaper triple meets {0,1}; all weakly cheaper triples meet {0,1,2}. The weak sublevel has 51 triples, and the inclusion-minimal induced vertex sets on which the cover number is at least 3 are exactly the six listed banks. The rational replay checks these statements. It is exhaustive over all offsets: for the largest offset c≥14 its summand alone is at least r^c/c²>G(2,3,8), since r>1.63203 and this bound increases past 14.

Delete 0,…,s−1 and the shifted pair s,s+1; every triple still available costs at least r^s G(2,3,8), even when some of those reads were absent. If any of the s early reads is missing, all early reads actually present together with s,s+1,s+2 make a cover of the weak sublevel using at most (s−1)+3=2e vertices. If all early reads are present, deleting them leaves two adversarial deletions, so the remaining bank must contain one of the six shifted cores. Conversely, those cores with the full prefix achieve the bound by the one-spare result. Adding reads cannot increase cost since it cannot decrease the cover number of an induced sublevel. The universal lower bound is not a finite-bank search: the same small deletion set works against arbitrarily many later reads.

## Exact base certificate (JavaScript)

```js
const B=100000n,L=163203n,U=163205n;
const z=(a,b,c,R)=>{a=BigInt(a);b=BigInt(b);c=BigInt(c);
 const x=b-a,y=c-b,w=c-a;
 return [y*R**a*B**(c-a)+w*R**b*B**(c-b)+x*R**c,x*y*w*B**c];};
const lt=([a,b],[c,d])=>a*d<b*c;
const lo=z(2,3,8,L),hi=z(2,3,8,U),A=[],E=[];
if(!lt(hi,[L**14n,196n*B**14n]))throw Error("tail bound");
for(let c=2;c<14;c++)for(let b=1;b<c;b++)for(let a=0;a<b;a++){
 const mask=(1<<a)|(1<<b)|(1<<c);
 if(a===2&&b===3&&c===8)E.push(mask);
 else if(lt(z(a,b,c,U),lo)) A.push(mask);
 else if(!lt(hi,z(a,b,c,L)))throw Error("threshold overlap");
}
E.push(...A);
if(A.length!==50||E.length!==51||A.some(t=>!(t&3))||E.some(t=>!(t&7)))throw Error("cover");
const covers=[];for(let i=0;i<14;i++)for(let j=i;j<14;j++)covers.push((1<<i)|(1<<j));
const core=[];
for(let m=0;m<1<<14;m++){
 if(core.some(q=>(q&m)===q))continue;
 const edges=E.filter(t=>(t&m)===t);
 if(!covers.some(q=>edges.every(t=>t&q)))core.push(m);
}
const seeds=[[5,8],[6,8],[7,8],[8,9],[8,10],[8,11]].map(([a,b])=>15|(1<<a)|(1<<b));
if(core.length!==seeds.length||!seeds.every(x=>core.includes(x)))throw Error("core list");

```

The twelve-gap [Gilbreath cutoff](https://github.com/eliottcassidy2000/math/blob/45006b6184a5f6354feadb98c27a573563b65b0c/05-knowledge/results/cauchy_gilbreath_cap_six_ternary_cutoff_20261212.md) supplies a nearby but distinct test: a finite wheel restricts admissible histories in each dependency cone. The analogous question there is whether the raw parity/check hypergraph contains a small deletion set that defeats *every* certificate, regardless of how many additional reads are supplied. It would require a valid certificate family on the integer half-gap cones; the Rule 126 obstruction does not give one.
