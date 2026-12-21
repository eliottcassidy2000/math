# Either actual fixed-phase theta row can be pinned, at sharp ceiling 53

[Littlewood pinned an earlier actual top row](https://github.com/eliottcassidy2000/math/blob/824e29e21afeb3181aa08052c2833c4b8b87bced/research/littlewood-gilbreath-prime-theta-pinned-top-row-common-translation.md), allowing just one common translation to complete the other row. Apply this to either row of [Cauchy’s actual fixed-phase theta](https://github.com/eliottcassidy2000/math/blob/28d2853e511ed74d3a59aee4b91c882fbfd3b7cb/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md), using the six roots actually listed there.

Each direction has the same sharp guard ceiling: **53**. At the ceiling, exactly **nine** additional guard primes are necessary and sufficient. At 47 either direction can cover at most 14 of the 15 holes. The obstructions are structurally different:
- Pin the **top** row. The third column's +40 cannot be guarded by any prime through 47: its residue coincides each time with some retained site's residue.
- Pin the **bottom** row. Each hole is individually guardable. The unique smallest noncoverable subfamily has ten holes, listed in the replay. Its only possible double-guards are 29 and 43, and there are eight useful primes, so both doubles and every singleton are needed. For 29 the double must be column 1 +76 and column 2 +12: its other double uses both choices of 19. Then 43 must use column 2 +76 and column 3 +40. The pair column 3 +46 and +76 now consumes 31 and 41; the two holes column 1 +42 and column 2 +36 are left with only one guard, 19.

For each prime, keep the single translation residue the same across the three new roots. Only residues avoiding all 33 target prime sites are allowed. The mask DP tracks the fewest guards attaining each union. Skipping a usable prime is safe for the lower bound; to build a full CRT progression, choose any safe residue at unused primes through 53, impose translation 0 mod 2310, and combine. Every prime not dividing this modulus exceeds 33, so cannot cover all residue classes of the 33 required forms. This gives a conditional completion under Dickson in either direction. It does not give a translation realized by actual primes.

```js
const R=[[127405557782851,[0,6,10,22,28,36,46,52,60,66,78]],[308138266721941,[0,6,10,22,28,40,42,52,60,66,78]],[118168431421,[0,6,10,22,28,36,42,52,60,66,78]],[93181304641,[0,10,18,22,28,36,46,52,60,66,78]],[93592581661,[0,10,18,22,28,40,42,52,60,66,78]],[328201591681,[0,10,18,22,28,36,42,52,60,66,78]]];
const P=[13,17,19,23,29,31,37,41,43,47,53],
 W=Array.from({length:40},(_,i)=>2*i).filter(o=>[3,5,7,11].every(p=>(271+o)%p));
const pop=x=>x.toString(2).replaceAll("0","").length;
function search(X,T,expect){
 const S=X.flatMap(([x],i)=>T[i][1].map(o=>x+o));
 const O=X.flatMap(([x],i)=>W.filter(o=>!T[i][1].includes(o)).map(o=>[i+1,o,x+o]));
 let D=new Map([[0,[]]]);
 const maxima=[];
 for(const p of P){
  const M=new Map;
  for(let a=0;a<p;a++)if(S.every(o=>(o+a)%p))
   M.set(O.reduce((m,[,,o],k)=>m|((o+a)%p?0:1<<k),0),a);
  if(!M.size)throw Error("no safe phase");
  const L=new Map(D);
  for(const [v,h] of D)for(const [m,a] of M)if(m){
   const z=v|m;if(!L.has(z)||L.get(z).length>h.length+1)L.set(z,[...h,[p,a]]);
  }
  D=L;maxima.push(Math.max(...[...D.keys()].map(pop)));
  if(p!==47)continue;
  const cover=new Uint8Array(32768);for(const z of D.keys())cover[z]=1;
  for(let k=0;k<15;k++)for(let z=0;z<32768;z++)if(!(z>>k&1))cover[z]|=cover[z|(1<<k)];
  let min=16,H=[];
  for(let z=1;z<32768;z++)if(!cover[z]){
   const n=pop(z);if(n<min){min=n;H=[];}if(n===min)H.push(z);
  }
  if(JSON.stringify(H.map(b=>O.filter((_,i)=>b>>i&1).map(([i,o])=>[i,o])))!==JSON.stringify([expect]))
   throw Error("unique smallest obstruction");
 }
 if(maxima[9]!==14||maxima[10]!==15||D.get(32767).length!==9)throw Error("sharp ceiling/cost");
 return {maxima,witness:D.get(32767)};
}
search(R.slice(0,3),R.slice(3),[[3,40]]);
search(R.slice(3),R.slice(0,3),[[1,40],[1,42],[1,76],[2,12],[2,36],[2,76],[3,18],[3,40],[3,46],[3,76]]);
```
