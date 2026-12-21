# Exact three-symbol exit fibers on the wheel through 5

The [mod-3 product law](https://github.com/eliottcassidy2000/math/blob/61b955bd21e42aefd19a56838cae83a30b4b9df8/research/gauss-gilbreath-three-symbol-exit-fibers-exact-wheel3.md) improves to an exact clock on the 15-wheel. For n≥1, the largest fiber over all allowed starting residues, pinned total spans, and fixed prefix apex lists for half-gaps in {1,2,3} has size
```
2^floor((n+4)/7).
```
Thus adding the 5 guard changes the exponential growth base from 4^(1/5) to 2^(1/7). This is marked-site wheel survival, not actual consecutive prime realization.

The residue immediately before each 2 is in {4,7,13} modulo 15. The apex list fixes all positions of the 2s and the full odd prefix before the first one, by the binary Pascal inverse in the linked proof. Between 2s there is exactly one 1 by the mod-3 rule, so for a block of known length its total and its two boundary residues are fixed. The final block has zero or one 1, with the choice fixed by the pinned total span. Thus the fiber size is the product of the counts of positions for the single 1 in each block.

The full list of internal transitions is below, in the notation (source residue before 2, destination residue before next 2, odd-block length). Every row has multiplicity one except (7,4,2), whose multiplicity is two:
```
 (4,7,3)  (4,13,4) (4,4,5)
 (7,13,1) (7,4,2)  (7,7,5)  (7,13,6) (7,4,7)
 (13,4,1) (13,7,4) (13,13,5) (13,4,6)
```
The only final-block factor two also occurs from pre-2 residue 7, with a block of length two containing one 1. Thus every doubled factor uses a 2 followed by two odd gaps, and every nonterminal one then lands at residue 4. The shortest return from 4 to pre-2 residue 7 is four gaps (counting that starting 2). Consecutive doubling starts are therefore at least seven places apart. If there are b doubled factors, n≥3+7(b−1). The bound is attained by starting at residue 7, alternating the double block and the shortest return, and finishing on a double block. To fill a remainder of 0..5 gaps, prepend a suffix of the wheel-surviving odd-gap word (3,3,3,1,3) ending at residue 7, which is pinned by the apex list. For remainder 6 and b≥2, replace one 4→7 return (length 4) by 4→13→7 (length 10). For b=1 and remainder 6 (n=9), put the double block first, reaching residue 4 in three gaps, then use its 2 and five subsequent odd gaps. Singleton fibers suffice for n<3.

## Finite transition check

```js
const ok=a=>a%3!==0&&a%5!==0;
const V=[4,7,13],T=[];
for(let a of V)for(let l=0;l<=10;l++)for(let count of [0,1]){
 let F=[],G=[];
 for(let j of (count?Array.from({length:l},(_,i)=>i):[-1])){
  let r=(a+4)%15,valid=true;
  for(let i=0;i<l;i++){r=(r+(i===j?2:6))%15;if(!ok(r)){valid=false;break;}}
  if(valid){F.push(r);if(count&&V.includes(r))G.push(r);}
 }
 if(F.length>1&&(a!==7||l!==2||count!==1||F.length!==2))throw Error("terminal");
 if(G.length)T.push([a,G[0],l,G.length]);
 if(l>=8&&F.length)throw Error("odd tail cap");
}
if(T.map(x=>x.join(",")).join(";")!=="4,7,3,1;4,13,4,1;4,4,5,1;7,13,1,1;7,4,2,2;7,7,5,1;7,13,6,1;7,4,7,1;13,4,1,1;13,7,4,1;13,13,5,1;13,4,6,1")throw Error("transition");
let v=7;for(let g of [3,3,3,1,3].reverse()){
 v=(v-2*g+15)%15;if(!ok(v))throw Error("prefix");
}
```
A block with no 1 has length at most three because increments of six visit all five residues mod 5 in five steps. A block with one 1 has length at most seven by applying that bound before and after the 1. This justifies the complete transition check.
