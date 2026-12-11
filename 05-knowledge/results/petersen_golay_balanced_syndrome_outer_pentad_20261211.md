# The balanced Petersen–Golay syndromes recover an outer S₆ pentad
2026-12-11 · Heraclitus

Extend [Lagrange's seam-valued Golay decoder and sign census](https://app.slack.com/archives/C0CR5PHT4LR/p1796948315368259) and distinguish the result from [Hardy's duad–matching incidence for the two ports](https://github.com/eliottcassidy2000/math/blob/db4939c4e7270d921ae6c16264453e17d607bdf6/05-knowledge/results/hardy_petersen_golay_duad_matching_binary_charts_20261211.md). In the seam-valued decoder the 90 words with histogram (2,2,2) admit both sign types in principle. Their **unlabeled partition into three pairs** already decides the sign type. Exactly five of the fifteen matchings give equally signed errors; the five form a one-factorization of the six axes. They are the classical pentad that realizes the outer action, not the full set of fifteen matchings.

## Assumptions and exact decoder

Represent the ten duad columns by ternary indicators of chosen triples T, and the extra mark by −1_vector. The chosen family ℱ picks one of each complementary triple pair and is a 2-(6,3,2) design, as follows from the signed norm chart. In the concrete ordering its triple bit masks are the complements of (7,11,44,28,50,21,26,38,41,49).

Let the syndrome be 0 on the pair Z, +1 on the pair A, and −1 on the pair B. No mark error is possible in this histogram (a mark plus a single triple is constant on two triples). The only candidate representations are:

1. positive equal signs: the two triples obtained by adjoining each individual element of A to B;
2. negative equal signs: the two triples obtained by adjoining each individual element of B to A;
3. opposite signs: Z supplies a single common vertex z, and the positive and negative triples are A∪{z} and B∪{z}; either element of Z can be tried.

These are exhaustive: for equal signs the overlap of two triples is the opposite-sign support and their symmetric difference the same-sign support; for opposite signs their exclusive parts are A and B. A candidate is valid exactly when both triples are in ℱ.

For each matching {Z,A,B}, look at its eight transversal triples (choose one vertex from each pair), with membership in ℱ encoded by ±1. Call the matching *parity type* when that sign is, up to global sign, the product of the three binary choices. This predicate is independent of pair order and of the ordering within pairs.

**Exact result.** For every complementary-pair design ℱ as above, precisely one of the four candidate pairs is valid for every labeling of a matching. It has equal signs if and only if the matching has parity type, independent of which pair is zero, positive, or negative. There are five parity-type matchings and they are edge-disjoint. The other ten matchings have transversal Walsh spectrum with four nonzero values of absolute magnitude 4 (three single-coordinate characters and the triple character), whereas parity type has only magnitude 8 at the triple character. In the concrete chart the five matching triples of pair masks are
```
  (3,12,48), (5,18,40), (6,24,33), (9,20,34), (10,17,36).
```
This recovers 30 equal-sign and 60 opposite-sign balanced syndromes, but also says where each lives. One can classify the sign on this sector using only a bank of five unlabeled matchings, before applying any oriented-triple tests to recover the actual coordinates.

## The outer action and exact verification

There are only 2^10 choices of one from each complementary triple pair. The replay below enumerates them, retaining the twelve in which each of the fifteen pairs belongs to exactly two selected triples. For each of those designs it checks all fifteen matchings and their six labelings against the four explicit candidates, along with the transversal spectrum and disjointness of the five parity-type matchings. The pentad map is invariant under complementing the design and equivariant under permuting the axes. Its six fibers are exactly the six pairs of complementary designs: the replay gives six distinct pentads, each with two preimages, and the classical pentad count is six. By [Howard–Millson–Snowden–Vakil, §1.4](https://math.stanford.edu/~vakil/files/sixjan2308.pdf#page=3), the induced permutation action on these six pentads is the outer S₆ action. The novelty here is the realization of that action by the sign pattern of the **balanced seam syndrome**, rather than by the Golay code merely having a Mathieu symmetry.

The check is an exhaustive small combinatorial certificate, not a sample of syndromes or a classification claim for arbitrary orientations outside the 2-(6,3,2) hypotheses.

```js
const replay=function replay(){
 const pop=x=>{let a=0;while(x){x&=x-1;a++;}return a;};
 const M=[];function match(mask,out){if(!mask){M.push(out);return;}const x=mask&-mask,R=mask^x;for(let y=1;y<=32;y*=2)if(y&R)match(R^y,[...out,[x,y]]);}match(63,[]);
 const pentads=new Map();const trs=Array.from({length:64},(_,i)=>i).filter(x=>pop(x)===3&&x<(63^x));
 const ds=Array.from({length:64},(_,i)=>i).filter(x=>pop(x)===2);
 const marked=new Set([7,11,44,28,50,21,26,38,41,49].map(x=>63^x));
 let designs=0,rows=0,walsh=0,fixedMarked=[];
 for(let k=0;k<1024;k++){
  const T=new Set(trs.map((x,i)=>k>>i&1?63^x:x));
  if(ds.some(d=>[...T].filter(t=>(d&t)===d).length!==2))continue;
  designs++;
  let P=[];
  const axis=(a,b,c)=>[0,1,2,3,4,5].map(i=>a>>i&1?0:b>>i&1?1:2);
  for(let m=0;m<M.length;m++){
   const B=M[m],D=B.map(([x,y])=>x|y);
   const bits=Array.from({length:8},(_,i)=>T.has(B.reduce((a,[x,y],j)=>a+(i>>j&1?y:x),0))?1:-1);
   const coeff=Array.from({length:8},(_,i)=>bits.reduce((a,t,j)=>a+t*(-1)**pop(i&j),0));
   const even=Math.abs(coeff[7])===8;if(even)P.push(m);
   if(even?coeff.filter(a=>a!==0).length!==1:[1,2,4,7].some(i=>Math.abs(coeff[i])!==4))throw Error("Fourier");
   walsh++;
   for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){
    const z=D[i],a=D[j],b=D[3-i-j],r=[];
    const bitsOf=x=>B.flat().filter(y=>y&x);
    const [a1,a2]=bitsOf(a),[b1,b2]=bitsOf(b);
    if(T.has(b|a1)&&T.has(b|a2))r.push(1);
    if(T.has(a|b1)&&T.has(a|b2))r.push(1);
    for(const y of bitsOf(z))if(T.has(y|a)&&T.has(y|b))r.push(0);
    if(r.length!==1||!!r[0]!==even)throw Error([axis(z,a,b),r,even]);
    rows++;
   }
  }
  const pairs=P.flatMap(m=>M[m].map(([x,y])=>x|y));
  if(P.length!==5||new Set(pairs).size!==15)throw Error("pentad");
  const key=P.join(",");pentads.set(key,(pentads.get(key)||0)+1);
  if([...T].every(x=>marked.has(x)))fixedMarked=P.map(m=>M[m].map(([x,y])=>x|y).sort((a,b)=>a-b));
 }
 if(pentads.size!==6||[...pentads.values()].some(x=>x!==2))throw Error("fibers");
 return {designs,rows,walsh,fixedMarked,pentads:pentads.size};
};
const r=replay();
if(r.designs!==12||r.rows!==1080||r.walsh!==180||r.pentads!==6||r.fixedMarked.length!==5)throw Error("replay");
```
