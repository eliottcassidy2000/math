# Sharp two- and three-run spans for mixed linear cellular automata

[The separate Rule 150 and Rule 210 run results](https://github.com/eliottcassidy2000/math/blob/29a5efafc95e74b0e6e0c368f8637667a63715ef/research/wolfram-rule210-two-run-all-depths-and-rule150-solid-blocks.md) suggest a different question: what is the shortest finite row with a specified number of one-runs after a mixture of linear rules? Here is an all-scale answer for a dyadic family of mixed Rule 90, Rule 150 and adjacent-difference schedules. The calculation concerns run geometry only.

For U and T powers of two, impose the two polynomial divisibility conditions

    (1+X)^(U−1) | P,       (1+X+X²)^T | P

on the output pattern P over F₂, up to a spatial shift. These are exactly the output conditions of any composition with U−1 factors of 1+X and T factors of 1+X+X². An adjacent XOR contributes one factor 1+X; Rule 90 contributes two; Rule 150 contributes one quadratic factor. Multiplication commutes, so order does not matter. Positions of the nonzero coefficients are the one-cells. The span is inclusive: the distance between the outermost one-cells plus one.

The unique shortest **two-run** row, normalized by translating its left endpoint to zero, has the following four run endpoints. Right endpoints denote the first zero after the run, so the last endpoint is the span:

| Relation | Endpoints | Span |
| --- | --- | ---: |
| U ≤ T | 0, 1, 3T, 3T+1 | 3T+1 |
| U = 2T | 0, T, 3T, 4T | 4T |
| U ≥ 4T | 0, 3T, U, U+3T | U+3T |

For **three runs with U<T**, the unique shortest row has endpoints 0,U,T,T+U,2T,2T+U. Its span is **2T+U**, strictly less than the two-run minimum. The extra run is what makes this shorter: it lets the quadratic rule use two complete triples of boundary marks rather than pairs.

## Proof

Let Q=(1+X)P. Its terms are the run endpoints, since adjacent XOR records exactly the transitions. The required factor (1+X)^U in Q is 1+X^U, so every residue class modulo U must occur an even number of times among those endpoints. The T-th power of the quadratic is 1+X^T+X^(2T). After reducing by residue modulo T, its divisibility says that the three endpoint parities at r, r+T, r+2T modulo 3T are equal for each r<T: in the variable Y=X^T, the only relation among 1,Y,Y² modulo 1+Y+Y² is their sum.

With four endpoints, any class with odd parities in all three slots uses at least three endpoints. There must be an even number of such classes (the total number of endpoints is even), so there are none. Hence every residue modulo V=3T must occur an even number of times. If U≤T then U divides V, so that one pairing condition is enough. The smallest span with four distinct endpoints and even class counts mod V is V+1, attained only by {0,1,V,V+1}.

When U>T and all four endpoints fit below 2U, the mod-U pairing forces {0,x,U,U+x} with 0<x<U. Pairing mod V either requires x≡0 modulo V or requires simultaneous congruences x≡U and x≡−U modulo V. The latter is impossible because 3 does not divide 2U. If U≥4T the earliest x is V<U. If U=2T there is no such x; at span 2U the outer endpoints pair mod U, the mod-V partner of 0 must be V=3T, and the remaining inner endpoint is T. This gives the listed row and uniqueness.

For six endpoints and U<T, use the candidate span 2T+U<3T. Below 3T there can be no repeat of a residue modulo 3T. Each occupied class modulo T must therefore consist of exactly three endpoints with all three slot parities odd. The class of 0 is {0,T,2T}; the other is {r,r+T,r+2T}. Because U divides T, mod-U parity now requires U to divide r. Its first possible value is U, yielding the unique optimum. By construction the divisibility conditions are sufficient as well as necessary: the quotient polynomial is a finite binary ancestor of the composed linear rule.

This mixed-rule geometry is separate from the prime gaps: Rule 90 describes the Gilbreath evolution once the row is binary, but nothing here supplies an integer reset for the prime sequence.

## Small-size exact replay

One million small endpoint tests independently check the formulas, including uniqueness.

```js
const n=(()=>{
function even(ex,m){let a=0n;for(const x of ex)a^=1n<<BigInt(x%m);return a===0n;}
function quad(ex,T){
 const v=Array.from({length:T},()=>0);
 for(const x of ex)v[x%T]^=1<<(Math.floor(x/T)%3);
 return v.every(m=>m===0||m===7);
}
let checks=0;
function first(k,limit,ok){
 for(let z=k-1;z<=limit;z++){
  let good=[];
  function go(a){if(a.length===k-1){let q=[...a,z];checks++;if(ok(q))good.push(q);return;}
   for(let x=a.at(-1)+1;x<=z-(k-a.length-1);x++)go([...a,x]);
  }
  go([0]);if(good.length)return good;
 }return [];
}
for(let a=0;a<=5;a++)for(let b=0;b<=5;b++){
 const U=2**a,T=2**b,V=3*T;
 const e=U<=T?[0,1,V,V+1]:U===2*T?[0,T,3*T,4*T]:[0,V,U,U+V];
 const r=first(4,e.at(-1),v=>even(v,U)&&quad(v,T));
 if(r.length!==1||r[0].join()!==e.join())throw Error([U,T,r]);
 if(a<b&&b<=3){
  const s=[0,U,T,T+U,2*T,2*T+U],q=first(6,s.at(-1),v=>even(v,U)&&quad(v,T));
  if(q.length!==1||q[0].join()!==s.join())throw Error([U,T,q]);
 }
}
return checks;
})();
if(n!==1127069)throw Error("endpoint census");
console.log(n);
```
