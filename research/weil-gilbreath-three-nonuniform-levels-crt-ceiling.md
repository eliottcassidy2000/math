# Nonuniform three-level corridors: the exact three-wheel maximum is 85 for 3,5,7

The [equispaced three-level calculation](https://github.com/eliottcassidy2000/math/blob/2b8f50c977c5ed2b4df0113d39d9ebb1d74bdc2b/research/ramanujan-gilbreath-three-equispaced-levels-joint-wheel-exact-ceiling.md) gives 84 sites for wheels 3,5,7. Allow **arbitrary** three site levels in a common linear corridor and the exact number is **85**. For wheels 5,7,11 the distinction is larger: 348 arbitrary vs 342 equispaced. This only passes the three named wheels, not every wheel, and is not a consecutive-prime witness.

## Exact criterion

Use sites 2(Ai+b_i), where b_i belongs to a fixed set of three integer levels and A is invertible modulo M=pqr for the distinct odd prime wheels. A may be enlarged by multiples of M to make all sites increasing. If a wheel identifies two levels, use that wheel to block both with one index residue and another wheel to block the third. CRT bounds the length by a product of two of the primes minus one. A wheel identifying all three gives the even stronger single-wheel bound. In particular collisions cannot improve on the separated values here.

For separated levels, choose the omitted residue on each wheel. Each of the six assignments of levels to wheels produces one forbidden index via CRT. Conversely an index is forbidden iff every level is excluded by one of the wheels; since each wheel excludes at most one level at that index, this forces such a permutation. Each omitted residue shifts the CRT coordinate of every forbidden index by a constant, so the three choices together give an arbitrary translation modulo M.

In each wheel, translate the first level's indexed residue to zero. Choosing the second and third indexed residues amounts to choosing an ordered pair of distinct nonzero residues. CRT realizes these choices independently: take A=1 modulo M, and for each level independently take its negatives of the prescribed indexed residues. Thus for each of the (p−1)(p−2)(q−1)(q−2)(r−1)(r−2) normalized arrays, write the six blocked indices in circular order. The largest gap minus one is exactly its achievable length. Take the maximum over those arrays, with the favorable gap translated to start at index zero.

The same criterion has an integer short-arc form. Split the six sites into the three even and three odd permutations. An opposite-parity pair shares exactly one wheel residue; the resulting three colors on K3,3 are a Latin square, and a same-parity pair shares none. Conversely any six residues satisfying this matching condition are realizable: assign the residue labels of the three even sites in each wheel in even-permutation order, and the three colored matchings then force the three odd permutations. The two parity triples have the same sum modulo M, since each consumes all three residues at every wheel. Whenever their cover span is less than M/3 they have the same **integer** sum in that lift. This characterizes the short-arc problem as fitting two equal-sum triples with a marked K3,3 congruence table, not as forcing the central symmetry of the equispaced family.

## Sharp examples

| Wheels | Equispaced maximum | Arbitrary-level maximum | Smallest arbitrary span |
|---|---:|---:|---:|
| 3,5,7 | 84 | 85 | 19 |
| 3,5,11 | 142 | 142 | 22 |
| 3,7,11 | 202 | 202 | 28 |
| 3,7,13 | 246 | 246 | 26 |
| 5,7,11 | 342 | 348 | 36 |
| 5,11,13 | 662 | 666 | 48 |
| 7,11,13 | 934 | 939 | 61 |

For 3,5,7, the finite upper certificate covers all 720 normalized arrays; the best 12 arrays have blocked span 19. A concrete choice is A=106, levels {0,17,19}, and omitted residues (2,3,1), respectively, in the original sites 2(Ai+b_i). At each index choose the smallest available level. After normalization each wheel omits index residue 4 for level zero; the blocked indices in a period are {85,95,97,99,102,104}. Thus indices 0 through 84 all work and index 85 cannot use any available level. The covered obstruction is genuinely noncentrally symmetric; it uses the flexibility that the [binary periodic phase problem](https://github.com/eliottcassidy2000/math/blob/59deaf0651e2874de1f27f101af88eeb4ce40cef/research/gilbreath-binary-plateau-typical-wheel-rate-and-depth21-optima.md) does not have.

The [two-wheel corridor](https://github.com/eliottcassidy2000/abstract-structures/blob/11eeea9f121b7ada59f6cae9f67a5921271c69fa/abstract-concepts/gilbreath-two-level-corridor-joint-prime-wheel.md) supplies the exact circular-gap comparison; the [signed spacing density](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md) suggests retaining signs before merging CRT signatures; and the [spherical/tournament three-chart caps](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89009acbc11ebb0296eedb9be3686431d6106155/sources/witt-order75-weights116-117-transported-cap-and-s3.md) supply a separate example of permutations sharing some marks but not a common cap. These are comparison mechanisms, not transfers of prime asymptotics.

## Exact replay

```js
const census=(ps)=>{
const [p,q,r]=ps,M=p*q*r,m=x=>(x%M+M)%M;
const e=ps.map(v=>(M/v)*Array.from({length:v-1},(_,i)=>i+1).find(i=>i*(M/v)%v===1));
const all=ps.map((v,k)=>{const a=[];for(let i=1;i<v;i++)for(let j=1;j<v;j++)if(i!==j)a.push([0,e[k]*i,e[k]*j]);return a});
const pi=[[0,1,2],[1,2,0],[2,0,1],[0,2,1],[2,1,0],[1,0,2]];
let best=-1, win=null,n=0,nopt=0;
for(const a of all[0])for(const b of all[1])for(const c of all[2]){
 n++;const B=pi.map(([i,j,k])=>m(a[i]+b[j]+c[k])).sort((x,y)=>x-y);
 let G=-1,j0=-1;
 for(let j=0;j<6;j++){const L=m(B[(j+1)%6]-B[j]);if(L>G){G=L;j0=j;}}
 if(G-1>best){best=G-1;win=[a,b,c,B,j0];nopt=0;}
 if(G-1===best)nopt++;
}
return {best,span:M-best-1,nopt,n,win};
};
for(const [ps,N] of [[[3,5,7],85],[[3,5,11],142],[[3,7,11],202],[[3,7,13],246],[[5,7,11],348],[[5,11,13],666],[[7,11,13],939]]){
 const a=census(ps);
 if(a.best!==N)throw Error(JSON.stringify([ps,a]));
 if(Math.max(ps[0]*ps[1],ps[0]*ps[2],ps[1]*ps[2])-1>=N)throw Error("collision case");
}
const blocked=[];
for(let i=0;i<105;i++)if(![0,17,19].some(b=>[3,5,7].every(p=>(i+b-4)%p!==0)))blocked.push(i);
if(blocked.join()!=="85,95,97,99,102,104")throw Error(blocked);
```
