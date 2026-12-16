# Directional false flags and located erasures in the genuine 563-reserve bank

The [563-reserve genuine-recourse profile](https://github.com/eliottcassidy2000/abstract-structures/blob/97b94fd44500bc601123103f6e26a9fb0ed81a3c/abstract-concepts/gilbreath-shift-fifteen-three-hidden-flags-genuine-recourse.md) has just one incompatible pair of dangerous worlds. Their disjoint four-loss supports can be named
`A={5,17,113,127}` and `B={3,173,179,181}`.
The third dangerous world is compatible with either individually. Distinguishing the incompatible pair is therefore both necessary and sufficient for a safe class, even if that third world remains possible.

Allow **independent** bounds h on hidden losses, f on falsely named losses, and e on located missing replies. An erased reply uses its own budget and counts as a read; it is neither a false positive nor a false negative. Let s=h+f. The table gives “least reads / least largest queried prime at that read budget.” Fixed and adaptive readers have the same optimum. It is for this genuine-recourse profile alone: two other 563-reserve profiles need no flags.

| s | e=0 | e=1 | e=2 | e=3 | e=4 | e=5 | e=6 | e=7 |
|---:|---|---|---|---|---|---|---|---|
| 0 | 1 / 3 | 2 / 5 | 3 / 17 | 4 / 113 | 5 / 127 | 6 / 173 | 7 / 179 | 8 / 181 |
| 1 | 2 / 17 | 3 / 113 | 4 / 127 | 6 / 173 | 7 / 179 | 8 / 181 | impossible | impossible |
| 2 | 3 / 113 | 4 / 127 | 7 / 179 | 8 / 181 | impossible | impossible | impossible | impossible |
| 3 | 4 / 127 | 8 / 181 | impossible | impossible | impossible | impossible | impossible | impossible |
| 4 | impossible | impossible | impossible | impossible | impossible | impossible | impossible | impossible |

In particular three hidden losses plus one missing reply jump from **four reads through 127** to **all eight through 181**. A second located erasure makes the two worlds indistinguishable even with the full list. This is different from simply adding the missing reply to the hidden-loss budget or removing one from the count.

## The directional two-world law

For two competing words let u queries hit coordinates of type 10 and v hit type 01, in the order (first world, second world). Even allow different directional allowances in the two worlds: h₁,f₁ and h₂,f₂. Put a=h₁+f₂ and b=h₂+f₁. Then a fixed query bank separates the words despite e located erasures iff
```
max(0,u−a) + max(0,v−b) > e.
```
Once the bank is chosen, agreement coordinates can be ignored. On type 10, every nonerased answer is either a false negative in the first world or a false positive in the second; exactly a such answers can be handled jointly. Type 01 uses the other two budgets, independently. The least erasure cost for a common transcript is therefore the sum of the two excesses, proving the fixed criterion.

Feedback cannot improve it. The adversary answers the first a type-10 queries by spending h₁ zeros and f₂ ones, in any fixed order, then erases every further query of that type until forced to stop. On type 01 it analogously spends h₂ zeros and f₁ ones, then erases beyond b. On coordinates where the words agree it answers truthfully. This works online, with no assumption about the order in which the reader interleaves the two types. Before the cumulative excess reaches e+1, both worlds are possible. Thus a query budget (and a cap on available labels) succeeds with feedback only if some fixed bank under those bounds already passes the displayed inequality.

For the table both type stocks have size four and a=b=s. The coordinatewise cheapest physical labels in each stock are the displayed lists: the two extra flags at 161 cannot precede 113 and 127, and the three at 64 are necessarily singletons above 170. The linked assignment attains both lists together. It follows that taking the cheapest u and v labels and minimizing first u+v and then the larger label prices the exact physical cap. A bound of t **total** wrong answers is a different promise from independent directional caps; the usual two-word Hamming threshold for that promise is 2t+e+1.

```js
const A=[5,17,113,127],B=[3,173,179,181],expected=[[[1,3],[2,5],[3,17],[4,113],[5,127],[6,173],[7,179],[8,181]],[[2,17],[3,113],[4,127],[6,173],[7,179],[8,181],null,null],[[3,113],[4,127],[7,179],[8,181],null,null,null,null],[[4,127],[8,181],null,null,null,null,null,null],[null,null,null,null,null,null,null,null]];
const found=Array.from({length:5},(_,s)=>Array.from({length:8},(_,e)=>{
 let best=null;
 for(let u=0;u<=A.length;u++)for(let v=0;v<=B.length;v++){
  if(Math.max(0,u-s)+Math.max(0,v-s)<=e)continue;
  const q=[u+v, Math.max(A[u-1]??0,B[v-1]??0)];
  if(!best||q[0]<best[0]||(q[0]===best[0]&&q[1]<best[1]))best=q;
 }
 return best;
}));
if(JSON.stringify(found)!==JSON.stringify(expected))throw Error("directional frontier");
```
