# Quintic triangular shells: two Pell lanes, and only one branch can coexist with cubic holes

In the [quintic Pell reduction](https://github.com/eliottcassidy2000/math/blob/539aaf2cbe9044f8536939bf505ba44ec9b5083b/research/tournament-triangular-krawtchouk-quintic-pell-and-six-seven-shells.md), write m for the triangular cube dimension and y=m−2j. The noncentral quintic address satisfies y²=5m−10±s, where (m,s) lies in one of four forward orbits of
```
(m,s) → (19m+6s−45,60m+19s−150).
```
The seeds are (3,4), (4,6), (10,24), (17,46). Here k is the number of iterations from the specified seed.

**Two lanes are ruled out for every height, before testing y.** At (4,6) the state is fixed mod 9 and 8m+1=6 mod 9 is not square. At (17,46), m=2 mod 3 persists and 8m+1=2 mod 3 is not square. Thus only the (3,4) and (10,24) lanes need any integral-point work.

**Cubic and quintic holes at the same dimension (not necessarily same address).** A noncentral cubic hole needs 3m−2 square. On the (3,4) lane, a quintic hole of either sign passing the triangular check mod 16 forces m≡3 or 4 mod 16; neither gives 3m−2 square mod 16. On the (10,24) lane the lower square branch passes the quintic and triangular checks mod 19 only at k≡0 mod 4; mod 16 it can pass those checks and have 3m−2 square only at k≡1,5,6 mod 8. These requirements conflict. In the upper branch, mod 19 permits k≡0,3 mod 4, while mod 16 permits k≡2,3,7 mod 8 when the cubic address is tested as well. Therefore coexistence forces the **upper branch of (10,24), with k≡3 mod 4**. In particular no triangular cube with **four** off-center quintic holes can have a noncentral cubic hole. This is all-height and does not assert that any coexistence occurs. The surviving branch contains a backward degenerate point (m,s)=(1,6) at k=−1, where both square tests and triangularity hold, so modular tests alone always retain exponents congruent to −1 modulo their combined orbit periods.

## Replay of the local implications

```js
function lane(m,s,q,sign,cubic){
 const mod=x=>((x%q)+q)%q;
 const sq=new Set(Array.from({length:q},(_,i)=>i*i%q));
 const a=m=mod(m),b=s=mod(s); let k=0, hits=[];
 do{
  if(sq.has(mod(8*m+1))&&sq.has(mod(5*m-10+sign*s))&&
     (!cubic||sq.has(mod(3*m-2))))hits.push(k);
  [m,s]=[mod(19*m+6*s-45),mod(60*m+19*s-150)];k++;
 }while(m!==a||s!==b);
 return [k,hits];
}
const tests=[
 [3,4,16,-1,true],[3,4,16,1,true],
 [10,24,19,-1,false],[10,24,16,-1,true],
 [10,24,19,1,false],[10,24,16,1,true]];
const results=[[8,[]],[8,[]],[4,[0]],[8,[1,5,6]],[4,[0,3]],[8,[2,3,7]]];
if(JSON.stringify(tests.map(a=>lane(...a)))!==JSON.stringify(results))throw Error("lane test");
```

Structural routes: [mod-15 cyclic phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/mod15-height-cycle-finite-horizon-entropy.md) suggests retaining iteration indices; [cyclic covering and completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/gilbreath-long-cyclic-interval-pure-erasure-threshold.md) distinguishes an individual live constraint from compatible completions; the [tournament shell chart](https://github.com/eliottcassidy2000/math/blob/4f039623dce15b7c27a0931d7e8bc72a2dc9d3b7/07-reflections/krawtchouk-coordinates-of-tournament-space.md) identifies the object to which these arithmetic restrictions apply. This is a marked-shell result, not the prime wall.
