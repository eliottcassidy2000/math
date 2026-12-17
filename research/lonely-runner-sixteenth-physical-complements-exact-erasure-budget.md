# Exact physical complementary-row erasure budgets at one sixteenth

On the full speed-one `68×53` CRT clock at radius exactly `1/16`, retain all 68 bad rows and add named safe complements. The exact minimum numbers to withstand respectively 0,1,2,3 adversarial erasures over **every modulus** are **0,1,24,41**. Four erasures are impossible even with all 68 complements. The single-complement optimum has 55 choices (rows 7 through 61). The two-erasure optimum has 53,248 choices. The three-erasure optimum is unique.

This develops the [physical primitive bank](https://github.com/eliottcassidy2000/math/blob/e518e2d3695a0e7a28d5a9e6c66d6a6e14f8a660/research/lonely-runner-fixed-sixteenth-physical-primitive-bank-no-unit-minor.md) and [one-runner winding carry](https://github.com/eliottcassidy2000/math/blob/5f6b3c3003a39ef99d3c02e2d6954880cbd84ed7/research/lonely-runner-sixteenth-single-runner-unbounded-smith.md) into an exact robustness result. The three borrowings are the [Gilbreath neighbor-edge repair](https://github.com/eliottcassidy2000/math/blob/6e5481dbf5d013f8e2d2e121be1b52c3a0e856b0/research/gilbreath-interior-plateau-compact-lift-and-cyclic-repair.md) (endpoint transform before optimization), [marked access vs reply data](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) (the two copies are physical reads, not the same action), and the [26-row all-modulus erasure certificate](https://github.com/eliottcassidy2000/math/blob/7a38c3903fc66fee8dd4b741f91f3b80f8d0aed0/research/lonely-runner-64-grid-two-errors-optimal-universal-26-bank.md) (full integral span after every deletion, not just binary rank). This is an erasure model, not errors or a lonely-time statement.

## A graph reduction

Orient each bad interval from its start to its end with signed length h. Its safe complement can be given the same endpoint orientation with weight h−53 (algebraically negate the safe row). Thus one intact pair gives winding 1. If more than e complements were added, at least one pair survives any e physical erasures. Under that hypothesis, reconstruction over every modulus is equivalent to (e+1)-edge-connectivity of the duplicated endpoint graph: tree differences generate the integral zero-sum lattice, and the intact pair supplies the missing constant. Conversely a disconnected graph has deficient rational rank regardless of winding. The full unaugmented graph is connected with gcd of windings 1. It has no bridges.

For e=1, windings rather than cuts force a complement. Removing any of rows 0…6 or 62…67 leaves winding index 2; removing either 15 or 53 leaves index 3. All other single bad deletions leave index 1. A complement whose own bad row has not been erased forms an intact pair. In the remaining case, when its own row is erased, the winding is the index of the bank obtained by replacing that one edge's weight h by h−53. The replay finds precisely 7…61 pass the replacement test. Erasing the complement itself leaves the original primitive bank.

For e=2, the 90 two-edge cuts are exactly the two-subsets within these disjoint classes:
```
0,1,2,3,4,5,6,62,63,64,65,66,67
15,53
21,37
22,38
23,39
24,40
25,41
26,42
27,43
28,44
29,45
30,46
31,47
```
At most one edge in each class can be left undoubled. The original graph has no one-edge cut, and every cut of size at least three is already safe. Thus exactly 24 complements suffice, with 13·2^12 choices. The lower bound is independent of the intact-pair principle.

For e=3, every member of the 13 classes must be doubled (37 forced). A cut of original size two then has size four. A size-three cut needs at least one doubled member. The only remaining triples are:
```
16,17,32
17,18,33
18,19,34
19,20,35
33,48,49
34,49,50
35,50,51
36,51,52
```
Odd-numbered triples are mutually disjoint, as are even-numbered triples. A four-row hit must hit each of both groups exactly once. In the bipartite matching of those groups, the first odd triple can match only the first even one (17), and the last even can match only the last odd (51). This forces the other two matches (19 and 49). Therefore the unique augmentation is the 37 forced rows plus 17,19,49,51. The computed graph has vertices of original degree two, so even duplicating all rows leaves a cut of size four.

## Exact replay

```js
const P=68,L=53,B=225;
const E=Array.from({length:P},(_,a)=>{
  let lo=Math.ceil((-B-a)/P), hi=Math.floor((B-a)/P);
  let u=((46*a+lo)%L+L)%L,h=hi-lo+1;
  return [u,(u+h)%L,h];
});
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function check(no=[],safe=[]){
  const G=Array.from({length:L},()=>[]);
  E.forEach(([u,v,h],a)=>{
    function put(w){G[u].push([v,w]);G[v].push([u,-w]);}
    if(!no.includes(a))put(h);
    if(safe.includes(a))put(h-L);
  });
  const Q=[0],p=[0];let d=0;
  for(let i=0;i<Q.length;i++)for(const [v,w] of G[Q[i]]){
    const t=p[Q[i]]+w;
    if(p[v]===undefined){Q.push(v);p[v]=t;}
    else{if((t-p[v])%L)throw Error("winding");d=gcd(d,(t-p[v])/L);}
  }
  return [Q.length,d];
}
const A=E.map((_,i)=>i), ck=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify(x));};
ck(check(),[53,1]);
const h2=[0,1,2,3,4,5,6,62,63,64,65,66,67];
for(const a of A)ck(check([a]),[53,h2.includes(a)?2:a===15||a===53?3:1]);
ck(A.filter(a=>check([a],[a]).join()==="53,1"),A.slice(7,62));
const cls=[[0,1,2,3,4,5,6,62,63,64,65,66,67],[15,53],[21,37],[22,38],[23,39],[24,40],[25,41],[26,42],[27,43],[28,44],[29,45],[30,46],[31,47]];
for(const a of A)for(const b of A)if(a<b)ck(check([a,b])[0]<53,cls.some(c=>c.includes(a)&&c.includes(b)));
const U=A.filter(a=>!cls.flat().includes(a)), rem=[];
for(const a of U)for(const b of U)if(a<b)for(const c of U)if(b<c&&check([a,b,c])[0]<53)rem.push([a,b,c]);
ck(rem,[[16,17,32],[17,18,33],[18,19,34],[19,20,35],[33,48,49],[34,49,50],[35,50,51],[36,51,52]]);
```
