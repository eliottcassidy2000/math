# The twelfth shift-30 mark opens a new quartet family at 13

The [eleven-mark conflict census](https://github.com/eliottcassidy2000/math/blob/71d0cc6dc6a5b8fab355edbaf55bc6b29b3dce8b/research/ramanujan-gilbreath-optional-prime-conflict-hypergraph.md) finds its first nonpair conflicts at size four. Adding half-offset 365 as a twelfth mark does not change the missing classes at 3, 5, 7 or 11. At 13 it removes class 1 from the missing set, leaving {3,5,9,12}. The [independent mod-11-only census](https://github.com/eliottcassidy2000/abstract-structures/blob/17afea4e749118157216e82a3f6407ad4314f30e/abstract-concepts/gilbreath-shift-thirty-joint-residue-weights.md) gives 85,430. Counting both primes gives **133,383** distinct minimal quartets: 85,472 fail at 11, 47,953 fail at 13, and only 42 fail at both. All quartets that survive the 3,5,7 tests and do not complete either missing set pass every prime, since there are at most sixteen marks including the four extras. Their proper subsets cannot complete the four-class missing sets. For example {12,42,48,252} fails at both primes.

The change is not a boundary-length artifact. In the *same old window* 1≤x<335, the original 60,344 mod-11 quartets survive unchanged as obstructions; there are 32,988 mod-13 quartets and only 35 in the intersection, so the new mark creates 32,953 previously unrecognized minimal quartets there. For a pure mod-13 example, {5,9,12,29} repeats a class at 11 and covers all four missing classes at 13. This is an exact local filter only, not a twelve-prime realization. It gives a reason not to rank the two endpoint counts by the same quartic feature vector.

```js
function twelve(end=365){
 const E=[0,30,62,99,137,167,215,245,275,305,335,365];
 const X=Array.from({length:end-1},(_,i)=>i+1).filter(x=>!E.includes(x)&&x%3!==1&&x%7!==3);
 const R=[11,13].map(p=>Array.from({length:p},(_,i)=>i).filter(r=>E.every(x=>x%p!==r)));
 const c=[0,0,0];let example;
 for(let z=0;z<2;z++){
  const p=[11,13][z], B=R[z].map(r=>X.filter(x=>x%p===r));
  for(const a of B[0])for(const b of B[1])for(const d of B[2])for(const e of B[3]){
   const S=[a,b,d,e], F=new Set(S.map(x=>x%5));
   if(F.has(1)&&F.has(3))continue;
   c[z]++;
   if(z===0&&R[1].every(r=>S.some(x=>x%13===r))){c[2]++;example??=S;}
  }
 }
 return {c,example};
}
const check=(u,s)=>{if(u.c.join()!==s)throw Error("quartet census");};
check(twelve(),"85472,47953,42");
check(twelve(335),"60344,32988,35");
```
