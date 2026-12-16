# Full literal Petersen needs at least 35 wraps on either fixed-gap rail

Applying [Euler's exact strip replay](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) at 33 and 34, while resetting its global counters before each cap, gives:

| Wrap cap | First-neighbor states | Ordered rooted pair-overlap placements | Exact pure Petersen support on plus rail | On minus rail |
|---:|---:|---:|---:|---:|
| 33 | 84 | 372 | 0 | 0 |
| 34 | 92 | 1480 | 0 | 0 |

To reproduce, keep all definitions in the linked Node replay and replace its final loop by:

```js
for (const [w,n,k] of [[33,84,372],[34,92,1480]]) {
  total=0; out=[];
  const [v,t,o]=go(w);
  if(v!==n || t!==k || o.length!==k || o.some(x=>x.some(Boolean)))
    throw Error(JSON.stringify([w,v,t,o.length]));
  console.log(w,v,t);
}
```

The argument for finite rooted coverage is the same: the new caps are finite; the ratio gap separating distinct rational slopes is positive; no repeated normalized order label is possible since 2*12*(W+1)≤840<1536. For these caps W*12<L, so the test for allowed strip pairs still exhausts the only integers with that residue in the overlap interval. The scope is sufficiently large minimum order, the actual fixed gap 12 on either residue rail, and an exact physical support for each of the fifteen named edges. The continuous strip exclusion does not claim that 35 is attainable; the [seven physical class reads at 31](https://github.com/eliottcassidy2000/math/blob/33eaa63ab62f805d0f3b90a4c0d3bc4e49ea91ec/research/collatz-31-wrap-seven-literal-class-reads.md) are a different, reduced target.