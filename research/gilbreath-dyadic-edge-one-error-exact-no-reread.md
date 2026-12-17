# One lie without rereading: only the extreme dyadic edge budgets cost an extra XOR

On an equal-endpoint binary-tail edge of dyadic length L≥4, consider the Boolean test "at most r ascents", where 0≤r<L/2. The free dimension is n=L−1. With one adversarially wrong response and no repeated parity mask, the optimal adaptive cost is

- **n+3** for r=0 or r=L/2−1;
- **n+2** for 1≤r≤L/2−2.

At length 16 the two extreme caps cost 18 and the six middle caps cost 17. With rereads all eight cost 17. Compare the [odd-cardinality adaptive one-lie theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/78b5ac677e23baec6c59ebc565ddab07fc205b7e/research/gilbreath-full-classification-one-lie-adaptive-star.md) and the [dyadic edge parity barrier](https://github.com/eliottcassidy2000/math/blob/646de6cffa1efb3b6191d9b80cc608b85eb7618b/research/gilbreath-dyadic-edge-ascent-parity-read-lower-bound.md). The parities may be arbitrary on the marked binary input; this does not assert pair-local or fixed-bank optimality.

## The sensitivity-directed checksum

Work in any invertible set of n free linear coordinates. Read all n coordinates once, reporting y. The possible truths are y (lie still available) and its neighbors y+e_i (lie already spent). Let J be the directions in which the decision changes. If J is empty, stop. Otherwise, query a new mask Q containing J. If the answer agrees with y, every remaining possible truth has the same decision, so stop. If it differs, the lie is spent and the candidate set is y plus the neighbors in Q. On this set the decision is exactly the parity mask J, up to its known value at y. We can use *any* last mask R whose restriction to Q is J.

For 2≤|J|<n use Q=J and add one outside coordinate to form R. For |J|=1 use Q=J plus one extra coordinate and R=J plus a different extra coordinate (n≥3). Both cases avoid every previously read mask, including the unit masks. If J is the full set, use Q=J; for n≥4 split Q into two complementary masks of sizes 2 and n−2. On disagreement read each once. They are fresh and their XOR is J, so the cost is at most n+3. For n=3, six fixed masks suffice instead: puncture one coordinate of the length-seven simplex bank (every nonzero difference has four 1s before puncture). The six-query bank still has distance at least three.

## Why the middle budgets never meet the all-sensitive case

Choose the first L−1 toggle bits as coordinates; the last toggle is their parity. Flipping one coordinate flips that toggle and the last toggle. Accepted words have even weight ≤2r. For an accepted word to change its answer under *every* coordinate flip, each pair flip must raise weight by two, forcing all toggles to be zero and r=0. For a rejected word to change its answer under every flip, each pair must lower weight by two, forcing every toggle to be one and r=L/2−1. Hence all middle thresholds have an n+2 no-reread algorithm. The accepting cardinality is odd by the dyadic binomial identity, so the linked all-functions lower bound n+2 applies.

## Why no adaptive algorithm saves a read at either extreme

After possibly complementing the decision, each extreme is the indicator of a single input x*. Follow truthful answers from x*. To pass, the queried masks must eventually reach rank n; otherwise a different input has the same transcript even without lies. Just before rank first reaches n, there are exactly two inputs in the current truthful fiber, one passing and one failing. Give the answer identifying x*. Then the other input has spent its lie while x* has not. With only one further question, x* can imitate the failing input whether or not their truthful final answers agree. Thus in a putative n+2 algorithm the first n questions along this truthful branch are independent.

Use those questions as the coordinate basis. At this node x* is unspent and every one-coordinate neighbor is spent and must fail. The next query is forced to be the all-coordinate XOR: omitting any direction lets that failing neighbor survive the agreement branch and the unspent x* can imitate it on the one remaining query. On the disagreement branch, x* and every failing neighbor have spent their lies. The only possible last mask separating x* from all its neighbors is again the all-coordinate XOR. This repeats the previous mask, contradicting the rule. Thus n+3 is necessary at both extremes under *arbitrary* adaptive parities.

The three candidate shapes here (agreement, disagreement, all-sensitive star) are a finite decision result about one marked path, not the cost of choosing the best path to the prime wall.

## Replay (Node.js)

All 4,986,368 promised input and fault-position cases at lengths eight and sixteen are checked, plus the seven nonzero differences for the length-four punctured simplex.

```js
function parity(x){let a=0;for(;x;x&=x-1)a^=1;return a;}
function wt(x){let a=0;for(;x;x&=x-1)a++;return a;}
function protocol(n,x,f,lie) {
  const all=(1<<n)-1,seen=new Set();let calls=0;
  function ask(m){if(!m||seen.has(m))throw Error("duplicate");seen.add(m);return parity(x&m)^(calls++===lie);}
  let y=0;for(let i=0;i<n;i++)y|=ask(1<<i)<<i;
  let j=0;for(let i=0;i<n;i++)if(f(y)!==f(y^(1<<i)))j|=1<<i;
  if(!j)return [f(y),calls];
  let q=j,r=0;
  if(j===all){r=3;}
  else if(wt(j)===1){const a=(all^j)&-(all^j), b=(all^j^a)&-(all^j^a);q=j|a;r=j|b;}
  else {const a=(all^j)&-(all^j);r=j|a;}
  if(ask(q)===parity(y&q))return [f(y),calls];
  let bit;
  if(j===all) bit=ask(r)^ask(all^r)^parity(y&all);
  else bit=ask(r)^parity(y&r);
  return [f(y)^bit,calls];
}
let checked=0;
for(const L of [4,8,16]){
  const n=L-1;
  for(let r=0;r<L/2;r++){
    const extremal=r===0||r===L/2-1;
    if(n===3)continue; // use the six punctured simplex columns instead
    const f=x=>+(wt(x)+parity(x)<=2*r);let max=0;
    for(let x=0;x<(1<<n);x++)for(let lie=-1;lie<n+3;lie++){
      const [y,c]=protocol(n,x,f,lie);if(y!==f(x))throw Error([L,r,x,lie]);
      checked++;max=Math.max(max,c);
    }
    if(max!==n+2+extremal)throw Error([L,r,max]);
  }
}
for(let x=1;x<8;x++)if([1,2,3,4,5,6].filter(m=>parity(m&x)).length<3)throw Error("puncture");
console.log(checked);
```
