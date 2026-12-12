# Two exact local obstructions to a balanced 32-probe bank

[Riemann's 22-label bracket](riemann_balanced_two_error_sibling_norm_circle_and_two_layers_20261212.md) is 32 or 33 fixed binary factor-vote probes with two errors. A 32-probe bank is a binary [32,22,at least 5] code containing the all-ones word. Here are exact restrictions on two ways to get it; neither is a global lower bound.

## Puncture, then recover one check

Take any binary [33,23,at least 5] code containing all ones, and puncture coordinate p. The resulting dimension is still 23 (there was no weight-one word). Its new weight-four words are exactly the projections of original weight-five words through p. To recover distance five by restricting to a codimension-one subcode, choose a functional f taking value one on *every* such weight-four word. This is automatically consistent before requiring balance: the removed parity-check coordinate induces one such functional, because every weight-four word lifted from p had original p-coordinate one. A balanced restriction exists **if and only if the punctured all-ones word is not in the span of those weight-four words**. If it is in the span, any representation uses an odd number of rows, as seen by evaluating the removed-coordinate functional. If it is not, extend the forced functional on the span by declaring all ones to have value zero.

On [Chen's bank, as recorded in the two-layer note](riemann_balanced_two_error_sibling_norm_circle_and_two_layers_20261212.md), all 33 punctures fail balance. In fact each has an exact shortest obstruction of **nine weight-four words** whose XOR is the all-ones word. Fewer than eight cannot cover 32 coordinates at all, and eight is even. The replay gives a nine-row certificate for every puncture by a 4+5 meet in the middle; no optimization solver is needed. The weight-four rows have rank 22 in each punctured dimension-23 code. Thus each puncture produces exactly two distance-at-least-five dimension-22 subcodes by this route, but neither contains the all-ones word.

## Gold curves: five disjoint repairs per single insertion

There is a different starting point: a 32-site zero-sum Sidon graph in the 10-dimensional binary space, to which one would like to add a site. For every q=2^m with m odd and m>=3, and a=2^j with gcd(j,m)=1, the Gold graph (x,x^(a+1)) is Sidon. For fixed nonzero first-coordinate difference u the derivative has a two-element kernel, since after scaling the kernel equation is t^a+t=0 with only solutions 0,1. An outside point has **exactly (q−2)/6** representations as a sum of three distinct graph points. Indeed Gold's bilinear polarization gives an affine symmetry carrying the graph point at a prescribed first coordinate to (0,0); the outside point can thus be brought to (0,v) with v≠0. The three first coordinates are x,tx,(1+t)x with t≠0,1. Their second-coordinate sum is x^(a+1)(t^a+t). For each of the q−2 possible t there is exactly one x≠0, since gcd(a+1,q−1)=1 (the order of the 2^j-power automorphism is odd). Divide by the six orderings. The triples for a fixed outside point are disjoint: if two shared a site, the two remaining pairs would have the same sum, against Sidon.

At q=32 this is five disjoint triples for every outside point. You must remove at least five of the original sites to make even one insertion, and five suffice for that *single* insertion when choosing one site from each triple. The Gold parity bank is therefore not a one-site or four-deletion patch away from the desired extension. This sharp geometric obstruction concerns Gold graphs, not all 32-point Sidon seeds.

## Replay of all nine-row certificates
```js
const H=[43,869,855,263,591,241,901,829,749,431,473,451,333,417,125,649,531,551,763,151,91,1,62,922,2,4,8,16,32,64,128,256,512];
let shortest9=0,examples=[],max=0, ranks=[];
for(let p=0;p<H.length;p++){
 const A=H.filter((_,i)=>i!==p),R=[];
 for(let i=0;i<32;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)for(let l=0;l<k;l++)if((A[i]^A[j]^A[k]^A[l])===H[p])R.push((1<<i)^(1<<j)^(1<<k)^(1<<l));
 max=Math.max(max,R.length);
 const piv=Array(32).fill(0);let rank=0;
 for(let x of R)for(let k=31;k>=0;k--)if(x>>>k&1){if(piv[k])x^=piv[k];else{piv[k]=x;rank++;break;}}
 let x=-1;for(let k=31;k>=0;k--)if(x>>>k&1)x^=piv[k];
 if(x)throw Error("all-one obstruction fails");ranks.push(rank);
 const D=new Map;
 for(let a=0;a<R.length;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++)for(let d=0;d<c;d++)D.set(R[a]^R[b]^R[c]^R[d],[a,b,c,d]);
 let witness;
 outer:for(let a=0;a<R.length;a++)for(let b=0;b<a;b++)for(let c=0;c<b;c++)for(let d=0;d<c;d++){
  const x=~(R[a]^R[b]^R[c]^R[d]);
  for(let e=0;e<d;e++){const y=D.get(x^R[e]);if(y){witness=[a,b,c,d,e,...y];break outer;}}
 }
 if(witness){if(new Set(witness).size!==9||witness.reduce((s,i)=>s^R[i],0)!==-1)throw Error("bad nine");shortest9++;if(!examples.length)examples.push({p,removed:H[p],rows:witness.map(i=>Array.from({length:32},(_,j)=>j).filter(j=>R[i]>>>j&1))});}
}
if(shortest9!==33||!ranks.every(x=>x===22))throw Error(JSON.stringify({shortest9,ranks}));
console.log({shortest9,examples,max,ranks});
```
