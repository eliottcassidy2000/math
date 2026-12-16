# Third fresh raw-square join excluded through 68 shortcut inverses

For the fixed sharp length-(32,32) pair, no third fresh raw-square join from a smaller positive source occurs on the initial `110` ascent through reverse length **68**, uniformly on all rungs k≥7. The original two joins still exist. This says nothing about other pairs, landings after the initial ascent, or global Collatz descent.

## Exact-layer replay

Start with the [length-67 certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/de2548d4823c17d699ea9aab8981218f5e6018d3/concepts/guarded-computation/collatz-third-fresh-square-join-67-prime-13121.md), which uses the [full 65-step marked-prefix engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md). In the terminal test use `l===L` instead of `l===67` and run `enumerate(68)`. Keep the two slope-only continuation and forced-multiple-of-three pruning lines unchanged. Here the height reasoning follows from the fixed pair's lower bound B>2^(10^14), not a coefficient criterion for unrelated seeds.

Run the following driver against that engine, with its original small-prime and ternary tests:
```js
assert(prime(13121n));
primes.push(13121);
const result=enumerate(68);
assert(result.counts.join()==="38308870,2114040");
const ledger={};
for(const t of result.surv){
  let z=check(t);
  if(z==="open") z=test3(t,3000)||"open";
  if(z==="open"){
    z=exactVeto(t,13121);
    assert(z!=="open");
    ledger[z]=(ledger[z]??0)+1;
  }
}
assert(JSON.stringify(ledger)===JSON.stringify({
  1459:40,3137:1,3457:13,3583:7,3889:13,4801:5,5119:1,6803:2,7883:3,13121:1
}));
```
There were 38,308,870 terminal height/ternary passes, 2,114,040 dyadic passes, and 86 tapes entering the final full-phase gate. The already-known linked prime 13,121 is necessary for this bank's last tape; there is no locally surviving tape in the stated census. Unlike a squareclass test on three independent lifts, each final veto respects the same ternary, dyadic and integrality exponent constraints as the two original joins. The [exact rung-fiber law](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) gives a further strengthening if a future tape survives the relaxed dyadic bank.
