# The Petersen two-lie adaptive optimum has no locality penalty

[The ten-read two-local Petersen strategy](https://github.com/eliottcassidy2000/math/blob/147c514ee8d0f0a48a20049df19d3218122e7524/research/hardy-petersen-two-local-adaptive-mixed-fault-frontier.md) is optimal even if *arbitrary* adaptive Boolean questions and repeated questions are permitted. The nine-question capacity under two lies is actually **eight states**, not ten. This is a small instance of the classical [two-lie problem solved by Guzicki](https://www.sciencedirect.com/science/article/pii/009731659090002E), not a new general liar-game bound. The new transfer is that Hardy's two-local, no-repeat strategy already attains the completely unrestricted optimum on the actual projective bank.

## Reduce named flags to three counts

A state (a,b,c) counts candidates consistent with zero, one or two lies so far. An arbitrary Boolean question can select x of the a, y of the b and z of the c candidates, independently of which names they have. Its two children are
```
(x, y+a−x, z+b−y),  (a−x, b−y+x, c−z+y).
```
No history of previously used masks is needed: this relaxed observer permits everything. With n questions left a necessary weight bound is
```
a(1+n(n+1)/2) + b(1+n) + c ≤ 2^n.
```
For any fixed candidate the transcripts indexed by different allowable future lie locations are distinct, even with adaptive questions: the first differing lie changes the next answer in a shared prefix. A successful observer cannot share any of these transcripts between distinct candidates. This proves the bound. At n=9, the first question on ten candidates is forced to split 5–5: the 6–4 alternative already gives 258 transcripts for one child with only 256 available. Even the balanced child (5,5,0) at n=8 cannot be completed.

The following compact replay tests the unrestricted split relation. Failure for ten is visible after only six forced rounds of respecting the necessary weight bound, allowing all surviving prefixes at depth six for free. For capacity it also checks that nine candidates lose and eight win at full depth. The algorithm ignores a previously used question even if it is repeated, so allowing physical rereads does not evade the lower bound. It places no limit on touch count, fairness or polynomial degree. The ten-read two-local witness remains the upper bound.

```js
function game(N,n0,h0){
 const memo=new Map();let calls=0;
 function f(a,b,c,n,h){calls++;if(a+b+c<=1)return true;if(a*(1+n*(n+1)/2)+b*(n+1)+c>2**n)return false;if(!h)return true;
 let key=[a,b,c,n].join();if(memo.has(key))return memo.get(key);
 for(let x=0;x<=a;x++)for(let y=0;y<=b;y++)for(let z=0;z<=c;z++){
  if(f(x,y+a-x,z+b-y,n-1,h-1)&&f(a-x,b-y+x,c-z+y,n-1,h-1)){memo.set(key,true);return true;}
 }
 memo.set(key,false);return false;}
 return [f(N,0,0,n0,h0),memo.size,calls];}

if(game(10,9,6)[0] || game(9,9,9)[0] || !game(8,9,9)[0])throw Error("capacity");
if(!game(10,9,5)[0])throw Error("unexpected earlier weight obstruction");
```
