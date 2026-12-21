# A three-error line list recognizes the exceptional order-25 tournament

Use [Euler's two-error line census](https://github.com/eliottcassidy2000/math/blob/fff28bf0d27b240465f5a215208d00e5b7b537e6/research/euler-level11-module-lines-two-error-list-decoding.md), the [triple-line radius theorem](https://github.com/eliottcassidy2000/math/blob/5e092a9d6a6ed6ec67a3709cf451e78b826211ac/research/prime-square-module-line-exact-three-error-threshold.md), and [Shannon's unmarked Sylow transfer](https://github.com/eliottcassidy2000/math/blob/840e8260ea76990bb6e6fcd3f4225e3bd4303bed/research/shannon-prime-p-square-cayley-sylow-unmarked-lift.md).

On elementary translation boards at order 25, count how many different module lines have a board within **three** physical direction flips. This number is preserved by coordinate change: GL2(5) permutes the direction slots, may reverse each slot's representative sign, and carries the entire locus for a line to that for the transported line. The exact orbit census is:

| compatible lines | GL2(5) orbit size | number of orbits | original board |
|---:|---:|---:|---|
| 1 | 96 | 1 | decomposable |
| 3 | 480 | 4 | prime |
| 4 | 480 | 3 | prime |
| 5 | 480 | 1 | prime |
| 6 | 160 | 1 | prime, exceptional |

Thus allowing all six lines does not mean the original is decomposable: it recognizes exactly the unique prime GL orbit with nontrivial stabilizer, of order 3. By the Sylow transfer this prime GL orbit is one ordinary tournament isomorphism class and its full automorphism group has order 75. The 160 boards in this row are one orbit, not 160 isomorphism classes. The orbit-size calculation for the decomposable row is only on marked elementary boards; it does not infer the full automorphism group there. The signature distinguishes the exceptional ordinary automorphism type with only the number of admissible line *loci*, without recovering a labeled board. It uses the finite level-11 translation chart and does not give a formula for all of A000568.

## Exact replay

Choose the lexicographically lesser vector of each antipodal pair. A GL matrix acts by its slot permutation and associated signs. Walk only unvisited representatives to certify the entire orbit table. Module-line distance is a minimum over the sixteen masks built by independent inner and quotient signs.
```js
const p=5,h=2,N=12,mod=x=>(x%p+p)%p; const P=[],idx=new Map();
for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(p*a+b<p*mod(-a)+mod(-b)){idx.set(p*a+b,[P.length,0]);idx.set(p*mod(-a)+mod(-b),[P.length,1]);P.push([a,b]);}
const dirs=[[0,1],...[0,1,2,3,4].map(t=>[1,t])];
const bank=dirs.map(([x,y])=>Array.from({length:16},(_,m)=>P.reduce((v,[a,b],i)=>{let d=mod(x*b-y*a),k=d||(x?a:b);return v|(((((m>>((d?2:0)+Math.min(k,p-k)-1))&1)^+(k>h)))<<i)},0)));
const wt=x=>{let n=0;while(x){n++;x&=x-1}return n;};
const charts=[];for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++)if(mod(a*d-b*c))charts.push(P.map(([x,y])=>idx.get(p*mod(a*x+b*y)+mod(c*x+d*y))));
const D=x=>bank.filter(l=>l.some(t=>wt(t^x)<=3)).length, exact=x=>bank.some(l=>l.includes(x)),seen=new Set(),classes={};let examples=[];
for(let m=0;m<4096;m++){if(seen.has(m))continue;const o=new Set(charts.map(L=>L.reduce((v,[i,s],j)=>v|((((m>>i)&1)^s)<<j),0)));for(const x of o)seen.add(x);const key=[D(m),exact(m)?'module':'prime',o.size].join(":");classes[key]=(classes[key]??0)+1;if(D(m)===6)examples.push([m,o.size]);}
if(JSON.stringify(classes)!=='{"1:module:96":1,"3:prime:480":4,"4:prime:480":3,"5:prime:480":1,"6:prime:160":1}')throw Error("GL orbit census");
if(JSON.stringify(examples)!=='[[157,160]]'||seen.size!==4096)throw Error("exceptional orbit");

```
