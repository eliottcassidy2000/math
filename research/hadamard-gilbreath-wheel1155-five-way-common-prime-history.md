# One marked prime history would lift all five wheel branches at unchanged guard cost

In the [span-38 five-way wheel fiber](https://github.com/eliottcassidy2000/math/blob/be889ae7313cd9d565c917dbe1e91771880745a1/research/hadamard-gilbreath-wheel1155-first-primitive-five-global-phase.md), use the literal common four-gap history 3124. Relative to the local start at a, its selected positions are a−20,a−14,a−12,a−8,a. They give exactly the marked state (1066,4,2,1,0) and fourth-row observation 0010000122101 for all five following branches. The one extra skipped position surviving the old wheel in this history is a−18.

For every branch this history can be included at the [same optimal guard cost](https://github.com/eliottcassidy2000/math/blob/18e4f09326f453a5831d45e4a65e5c70a41474fd/research/hadamard-gilbreath-wheel1155-five-way-adjacency-guards.md) as the bare gap word. In the table p:c means require a=−c modulo p.

| Word after 3124 | Cost | One bank including history |
|---|---:|---|
| 3534351513212 | 4 | 17:1, 19:4, 23:5, 29:10 |
| 3534353313212 | 4 | 19:10, 23:5, 29:13, 31:18 |
| 5312313353432 | 5 | 13:8, 17:12, 19:13, 23:2, 29:6 |
| 5334351513212 | 4 | 17:1, 19:4, 23:5, 29:6 |
| 5334353313212 | 5 | 17:6, 19:4, 23:5, 29:19, 31:18 |

Each bank forces all intervening unselected odd integers composite for sufficiently large starts, preserves the eighteen selected positions, and is CRT-compatible with a odd and a=1066 modulo 1155. Primes dividing that progression's modulus never divide a selected position. For any other prime, only 13 or 17 is small enough to threaten admissibility, and the residue counts are strictly below the modulus in every row. Thus Dickson's prime-tuples conjecture would produce each of the five full consecutive-prime blocks, including the *same prescribed four-gap history* and full marked state. The five blocks would live on their own progressions, not at a single common start. There is no unconditional simultaneous-primality claim.

```js
const cases=[["3534351513212",[[17,1],[19,4],[23,5],[29,10]]],["3534353313212",[[19,10],[23,5],[29,13],[31,18]]],["5312313353432",[[13,8],[17,12],[19,13],[23,2],[29,6]]],["5334351513212",[[17,1],[19,4],[23,5],[29,6]]],["5334353313212",[[17,6],[19,4],[23,5],[29,19],[31,18]]]];
for (const [word,bank] of cases) {
 let p=-20,E=[],S=[p];
 for(let g of "3124"+word){g=Number(g);S.push(p+=2*g);let x=g;const T=[x];for(let v of E)T.push(x=Math.abs(x-v));E=T.slice(0,4);
 if(p===0&&E.join()!=="4,2,1,0")throw Error("history");}
 const old=[3,5,7,11],ok=z=>old.every(q=>(1066+z)%q);
 for(let z=-20;z<=76;z+=2){const hit=bank.some(([q,c])=>(z-c)%q===0);
  if(S.includes(z)?(!ok(z)||hit):(ok(z)&&!hit))throw Error(word+" "+z);}
 for(const q of [13,17]){const C=new Set(S.map(z=>(z%q+q)%q));if(C.size===q)throw Error("inadmissible");}
}
```
