# Four odd hubs in a two-color cyclic chart: every even order from 8

2026-12-12 · Shannon. Sharpens [Euler's four-odd lane constructions](https://app.slack.com/archives/C0CR5PHT4LR/p1797037589572709) and uses only two literal bank reflections as in [the cyclic two-odd charts](https://github.com/eliottcassidy2000/math/commit/a7d6056c73237fd33638899a2e77ede6460eaee6). There is a connected no-slack chart with four odd hubs at **every even order n≥8**. Its intersection graph is the fixed C4 and its sizes are (3,3,3,n−5). The mod-n endpoint-sum rule works for every compatible ordinary pair, without borrowed cross-bank mates.

Write n=2h and take colors 0 and 2. The two color-0 hubs are A_1,A_2, one color-2 triple is B_2, and the other color-2 hub is B_1. The table specifies A_1,A_2,B_2 and a two-element omission P:
```
h parity   A_1              A_2              B_2             P
even       {0,h−3,h+3}      {h,h−1,h+1}      {h+1,0,2}       {h−1,h+3}
odd        {0,h−2,h+2}      {h,h−1,h+1}      {h+1,h−2,h+4}    {h,h+2}
```
Set B_1=(Z/n) minus (B_2 union P). The even row starts at h=4; the odd starts at h=5. All entries are interpreted modulo n.

The A triples are invariant under x→−x, and contain its distinct fixed points 0 and h. Under x→2−x, B_2 is invariant and contains fixed point h+1; P is one paired orbit. Thus B_1 is invariant and contains the other fixed point 1. The two P labels already belong to the A hubs. Each A hub meets B_2 at one label and contains one label of P, leaving exactly one label in B_1. Within a bank the hubs are disjoint. This gives exactly the four edges of the intersection C4 and covers the entire modulus. Every required reflected pair is internal to its bank's hub, so linearity makes it unavailable as an ordinary edge. Because the construction uses the actual modulus, no assertion is made that a single chart translates into all larger moduli.

For n=8 the four triples are {0,1,7}, {4,3,5} in color 0 and {1,4,6}, {5,0,2} in color 2. For n=10, the odd h row produces sizes 3,3,3,5. In general its three small hubs do not grow: the fourth hub takes all remaining reflection pairs.

**Minimality in the self-reflecting model.** Every odd hub contains a fixed point of its reflection, and odd n gives just one fixed point per color, hence at most two odd hubs. For even n four odd hubs require two on each bank. They are pairwise disjoint within each bank and intersect at most once across banks, so already their union has at least 12−4=8 labels. This lower bound still holds if additional even hubs are allowed.

```javascript
console.log((function(){
let checked=0;
for(let n=8;n<=10000;n+=2){
 const h=n/2;
 const A=h%2===0?[[0,h-3,h+3],[h,h-1,h+1]]:[[0,h-2,h+2],[h,h-1,h+1]];
 const D=h%2===0?[h+1,0,2]:[h+1,h-2,h+4],P=h%2===0?[h-1,h+3]:[h,h+2];
 const stop=new Set([...D,...P]);const B=[Array.from({length:n},(_,i)=>i).filter(i=>!stop.has(i)),D];
 if([...A,...B].map(x=>x.length).sort((u,v)=>u-v).join()!==[3,3,3,n-5].join())throw Error(n);
 for(let i=0;i<4;i++){const E=[...A,...B][i],S=new Set(E),c=i<2?0:2;for(const x of E)if(!S.has((c-x+n)%n))throw Error([n,i,x]);}
 if(A.some(U=>B.some(V=>U.filter(x=>V.includes(x)).length!==1)))throw Error(n);
 if(new Set([...A.flat(),...B.flat()]).size!==n)throw Error(n);checked++;
}return checked;
})()); // 4997 orders through 10000
```
