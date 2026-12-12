# The first Paley quartet collisions at 16- and 32-torsion

[Ramanujan's eight-torsion collision](https://github.com/eliottcassidy2000/math/commit/d7e1936e57525d38f9e3adcb61f159f6e57b79c9) shows that an induced Paley graph, even with the exact elliptic trace, loses rational halving data. The same effect persists after giving the observer the **entire preceding rational torsion layer**. In both examples below the four labeled vertices induce K4, and the two elliptic curves have the same full Frobenius polynomial.

| First lost layer | Field | Branch quartet | Points | Rational group |
|---|---:|---|---:|---|
| 16 | 241 | {0,1,2,60} | 256 | C8 × C32 |
| 16 | 241 | {0,1,3,83} | 256 | C16 × C16 |
| 32 | 2017 | {0,1,2,23} | 2048 | C32 × C64 |
| 32 | 2017 | {0,1,2,786} | 2048 | C16 × C128 |

The fields 241 and 2017 are minimal **among all odd prime powers congruent to one mod four**, when point count and rational 2^(k−1)-torsion type are held fixed and rational 2^k-torsion is required to differ. This is a statement about four-branch elliptic curves, not a construction of an absolute shtuka.

## Why the fields are minimal

Write the rational 2-primary group C_(2^a) × C_(2^b) with 1≤a≤b. If the preceding truncated layer at 2^(k−1) is not full, the smaller exponent is already known, and the group order determines the other. If it is full and the total exponent a+b is at most 2k−1, that exponent determines whether one or zero cyclic factors reach 2^k. At a+b≥2k at least one always reaches it. So a collision requires one side to have both, i.e. full rational E[2^k]; in particular #E is a positive multiple of 4^k and the Weil pairing forces q≡1 mod 2^k.

For k=4, Hasse thus requires q≥225. The only candidate q≡1 mod 16 below 241 is 225, which is not a prime power.

For k=5, attaining 1024 points requires 961≤q≤1089. The candidates at one mod 32 are 961, 993, 1025, 1057, 1089. Only 961=31² is a prime power: 993=3·331, 1025=5²·41, 1057=7·151, 1089=3²·11². At 961 the trace must be −62, so Frobenius is [−31] (the degree of π+[31] equals zero); every curve with that trace has full rational E[32]. The next possible point count is at least 2048, which requires q≥1959 by Hasse. The only candidate q≡1 mod 32 from there to 2016 is 1985=5·397, not a prime power. The examples at 2017 therefore attain the minimum. This argument uses neither a search for isomorphism classes nor a sieve of candidate Paley graphs.

## The missing read at every depth

Assume E[2^(k−1)] is fully rational and fix two independent marked nonzero 2-torsion points T_i. Pick P_i with [2^(k−2)]P_i=T_i. The class of P_i modulo 2E is independent of its choice, because any difference belongs to E[2^(k−2)] and has a rational half. The assignment is linear in T_i. On a monic model with roots e_j, read two of the three square classes of x(P_i)−e_j, using the [Bekker–Zarhin halving criterion](https://arxiv.org/abs/1702.02255). These define the standard marked Kummer map to two bits. The third bit is fixed by the other two. The kernel consists of the rational 2-torsion classes admitting a rational lift to order 2^k, including zero. Consequently the matrix rank r gives C_(2^k)^(2−r) × C_(2^(k−1))^r at the new layer. Only the lifts change with depth, not the number of bits.

Equivalently, on compatible 2-adic bases the next Frobenius obstruction is (π−I)/2^(k−1) mod 2: an arbitrary 2^k torsion lift of T_i differs from its Frobenius image by exactly this obstruction. The marked square classes encode the same rational-halving obstruction in dual coordinates. This adds structure the trace alone cannot recover.

For the first pair, monic Legendre coordinates are λ=135,226. Taking T_i at x=0,1, Kummer rows in three-bit notation are (110,110) and (000,000), respectively. For the second pair, λ=1827,285 give (000,000) and (110,110). The literal group replay below independently counts kernels of consecutive doublings.

## Archive connections and replay

- [The first eight-layer example](https://github.com/eliottcassidy2000/math/commit/d7e1936e57525d38f9e3adcb61f159f6e57b79c9) provides the same trace-versus-halving contrast at q=73. The stronger previous-layer promise is built directly into both new pairs.
- [The cross-ratio and pole chart](https://github.com/eliottcassidy2000/math/commit/77f266ece10faad6c041e69a273540e522c83f96) makes the point-count search a Legendre calculation rather than a quartic enumeration with a count attached to every card.
- [Euler's marked Laplacian](https://github.com/eliottcassidy2000/math/commit/45fdc4eb7ad960e6027e60e4821861198e1ff7e1) reads the first lift from the actual Paley edges. In the examples all those edges and every earlier halving dimension match; the next lift uses square classes on new points.

The replay enumerates normalized clique cards at the three primes, verifies primality by trial division and finds every reported witness by point counts and literal doubling. It also gives the two marked rows on each model.

```js
console.log((() => {
function scan(p,want,k){
 for(let i=2;i*i<=p;i++)if(p%i===0)throw Error('not prime');
 const m=x=>(x%p+p)%p, R=Array(p).fill(-1),I=Array(p).fill(0);
 for(let x=0;x<p;x++)R[x*x%p]=x;
 for(let x=1;x<p;x++)for(let y=1;y<p;y++)if(x*y%p===1){I[x]=y;break;}
 const good=new Map();
 function row(lambda){
  let N=1;const P=[];
  for(let x=0;x<p;x++){const y=R[m(x*(x-1)*(x-lambda))];if(y<0)continue;N+=y?2:1;if(y)P.push([x,y],[x,m(-y)]);else P.push([x,y]);}
  if(N!==want)return null;
  const A=m(-1-lambda),B=lambda,H=[];
  let V=P;
  for(let j=1;j<=k+3;j++){
   V=V.map(v=>{if(!v||!v[1])return null;const [x,y]=v,s=m((3*x*x+2*A*x+B)*I[m(2*y)]),X=m(s*s-A-2*x);return [X,m(s*(x-X)-y)];});
   H.push(1+V.filter(v=>!v).length);
  }
  return H[k-2]===2**(2*(k-1))?H:null;
 }
 for(let l=2;l<p;l++){if(R[l]<0||R[m(l-1)]<0)continue;const h=row(l);if(h)good.set(l,h);}
 const found=new Map();let qCount=0;
 function marked(l){
  const A=m(-1-l),B=l, rows=[];
  const dbl=v=>{if(!v||!v[1])return null;const [x,y]=v,s=m((3*x*x+2*A*x+B)*I[m(2*y)]),X=m(s*s-A-2*x);return [X,m(s*(x-X)-y)];};
  for(const hint of [0,1]){
   let got=null;
   for(let x=0;x<p;x++){const y=R[m(x*(x-1)*(x-l))];if(y<=0)continue;
    let v=[x,y];for(let j=0;j<k-2;j++)v=dbl(v);
    if(v&&v[0]===hint&&v[1]===0){got=[x,y,[0,1,l].map(e=>Number(R[m(x-e)]<0))];break;}
   }
   if(!got)throw Error("no marked lift");rows.push(got);
  }return rows;
 }
 for(let a=2;a<p;a++)for(let b=a+1;b<p;b++){
  const Q=[0,1,a,b];if(Q.some((x,i)=>Q.slice(i+1).some(y=>R[m(y-x)]<0)))continue;
  const d=m(b*(b-1)*(b-a)),e=Q.slice(0,3).map(x=>m(-d*I[b-x])),delta=m(e[1]-e[0]),l=m((e[2]-e[0])*I[delta]);
  if(R[delta]<0)throw Error("twist");
  if(!good.has(l))continue;qCount++;
  const H=good.get(l), key=H.join();if(!found.has(key))found.set(key,{Q,e,l,H,K:marked(l)});
 }
 return [p,want,k,good.size,qCount,[...found.values()]];
}
return [[73,64,3],[241,256,4],[2017,2048,5]].map(row=>scan(...row));
})());
```
