# Five one-endpoint primes suffice on the 985 Collatz repairs

Revisit the [through-82 shared-prefix square-repair exclusion](https://github.com/eliottcassidy2000/math/blob/54fb7edac863c8aa95027099c8e793f59df6dc5f/research/collatz-71-75-shared-join-fixed-prefix-square-repairs-excluded-through-82.md). Keep the same integral exponent orbit in every local test; annotate whether zero square-by-square hits is caused by an empty projection or by disjoint nonempty projections on the exponent circle.

There are 1,730 marked repair/orbit rows, because the 745 landing-5/13 pairs each have two subrays and the 240 landing-12/13 pairs have one. Through prime 97, exactly 343 such rows see a genuine phase-separation veto at some prime: each endpoint can individually be square, only not together. This happens at primes 13,23,29,37,41,43,47,53,59,61,67,71,73,79,83. For five rows this is even the first failed prime (13 in all five).

Nevertheless, **all rows are excluded by the unique minimum bank {7,11,17,29,31}**, using only one-endpoint vetoes with cap 31. Here 'one-endpoint' means that at the prime, one entire endpoint projection is disjoint from squares; the failing endpoint can depend on the row and on the prime. Primes 7,11,17,31 each have a row in which they are the only one-endpoint veto at cap 31. Prime 29 is then forced by the residual rows. This shows how to retain the actual paired phase for diagnosis without paying for it in the shortest cap-31 exclusion certificate. No broader word family is ruled out.

Replay by modifying the linked source. Before `const R=menus(W,true,82)` insert `const raw=[];`. Replace `let veto="";` by `let veto=[], synergy=[];`, and extend `yes=false` in the orbit loop with `yesV=false,yesW=false`. Before the existing joint-hit test set `yesV ||= sq.has(String(v)); yesW ||= sq.has(String(w));`. Keep the early break on a joint hit. Replace the line `if(!yes){veto=[String(p),values];break;}` by `if(!yes){veto.push(Number(p));if(yesV&&yesW)synergy.push(Number(p));}`. Before `first.push(veto)` insert `raw.push({veto,synergy});`. At the end of the IIFE return raw rather than out, and replace the final assertion with:

```js
if(records.length!==1730||records.filter(x=>x.synergy.length).length!==343||
 records.filter(x=>x.synergy.includes(x.veto[0])).length!==5)throw Error("joint census");
const P=[7,11,13,17,19,23,29,31],best=[];
for(let mask=0;mask<256;mask++){
 const B=P.filter((_,i)=>mask>>i&1);
 if(!records.every(r=>B.some(p=>r.veto.includes(p)&&!r.synergy.includes(p))))continue;
 if(best.length&&B.length<best[0].length)best.length=0;
 if(!best.length||B.length===best[0].length)best.push(B);
}
if(JSON.stringify(best)!=="[[7,11,17,29,31]]")throw Error("bank");
```
