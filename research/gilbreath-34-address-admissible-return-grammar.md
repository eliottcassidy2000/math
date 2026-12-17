# Five more addresses raise the all-prime return rate to 1.204904820…

Adjoin **33,36,138,141,150** to the [29-address carrier of the 56-step return](https://github.com/eliottcassidy2000/math/blob/2e71809a8586123e95f8ced6dc8fd8fc19138304/research/gilbreath-all-prime-admissible-56-step-return.md). The resulting common 34-address carrier is still admissible at every odd prime. It supports an exact positive-lift return language with exponential growth **1.204904820324579… per sign**, above the [exact 29-address rate 1.189225246…](https://github.com/eliottcassidy2000/math/blob/50bca6c809aa9cecc6ebd5018b118eec6374de8a/research/gauss-gilbreath-29-site-exact-return-grammar.md).

With t marking four signs, the primitive series and the full return series are

    P(t) = t/(1−t) + t^14 (1−t)/(1−2t−t^4−t^11),
    F(t) = 1/(1−P(t)).

This counts every return to the **marked reset state on this carrier**. It does not optimize over all possible carriers.

## Local admissibility and the positive lift

The numbers of occupied residues for q=3,5,7,11,13,17,19,23,29,31 are respectively

    2,4,6,10,12,16,17,21,23,26.

Every larger odd prime exceeds the number of addresses. On returning walks the ordinary partial sum of signs stays in [−11,11] and the odd-step partial sum in [−7,4]; both reset at the marked root. Therefore the original positive lift, starting at half-gap 11Q and adding σ_i(1+Q·1_[i odd]), remains in [4Q−11,15Q+11], with the next folded row identically Q. Take odd Q divisible by the odd primes through the number of marked sites. Physical positions mod those primes are twice the carrier addresses, so the same local admissibility argument applies. Actual consecutive-prime realization is still conditional on Dickson; this is an interior construction.

## Contracted return graph

Track (a,b,i,u): the last two integer positions, the parity of the next sign, and the odd-step sign sum. Start at (0,0,0,0), and move to (b,2b−a+σ,i XOR 1,u+iσ) if the next address is in the carrier. There are 94 reachable states, 82 coaccessible to the marked root. Contract paths with one live outgoing edge. The short route produces t/(1−t), just as in the older carrier. The other route enters the state (154,153,1,−2) after 29 signs and exits to the root after 27 more signs. Before exiting, it may concatenate excursions back to that state of lengths 4, 8+4j, 16+4j, or 44+4j, one each for j≥0. The excursion series is t+(t²+t⁴+t^11)/(1−t); taking its geometric sum gives the second term in P. The positive solution of P(t)=1 is 0.474448450638877… . Since the coefficients of P are nonnegative and include t, this is the first singularity of F; taking the fourth root of its reciprocal gives the rate.

### Exact replay

```js
const S=new Set([0,1,3,4,6,10,15,21,28,33,34,36,39,43,48,54,61,
  69,78,88,99,109,118,126,133,138,139,141,144,148,150,151,153,154]);
const ps=[3,5,7,11,13,17,19,23,29,31];
if(ps.map(p=>new Set([...S].map(x=>x%p)).size).join()!=="2,4,6,10,12,16,17,21,23,26")throw Error("wheel");
const T=[[0,0,0,0]],I=new Map([[T[0].join(),0]]),A=[];
for(let j=0;j<T.length;j++){
  const [a,b,i,u]=T[j],E=[];
  for(const s of [-1,1]){
    const x=2*b-a+s;if(!S.has(x))continue;
    const v=[b,x,i^1,u+i*s],k=v.join();
    if(Math.abs(v[3])>40)throw Error("bound");
    if(!I.has(k)){I.set(k,T.length);T.push(v);}
    E.push(I.get(k));
  }
  A.push(E);
}
const L=new Set([0]);let change;
do{change=false;A.forEach((e,j)=>{if(!L.has(j)&&e.some(i=>L.has(i))){L.add(j);change=true;}});}while(change);
if(T.length!==94||L.size!==82)throw Error("graph size");
const B=new Set([0,...[...L].filter(j=>A[j].filter(i=>L.has(i)).length===2)]),G=[];
for(const i of B)for(let j of A[i])if(L.has(j)){
  let n=1;while(!B.has(j)){j=A[j].find(a=>L.has(a));n++;}
  G.push([i,j,n]);
}
const wanted=[[0,1,1],[10,0,3],[10,10,4],[1,0,3],[1,3,1],[3,10,3],[3,45,27],
[76,0,10],[76,86,5],[50,76,14],[50,64,5],[46,50,2],[46,55,3],[45,46,1],
[45,45,4],[55,55,4],[55,45,4],[64,64,4],[64,45,8],[86,86,4],[86,45,22]];
if(G.map(x=>x.join()).sort().join(";")!==wanted.map(x=>x.join()).sort().join(";"))throw Error("contraction");
for(const j of L){const [a,b,i,u]=T[j];if(u< -7||u>4||Math.abs(b-a)>11)throw Error("lift");}
```
