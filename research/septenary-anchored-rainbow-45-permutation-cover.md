# A 45-permutation anchored seven-symbol rainbow menu

The anchored seven-symbol width is now between **39 and 45**, including when unbalanced coordinates are allowed. The [lower bound of 39](https://github.com/eliottcassidy2000/math/blob/49fb7a44ac75abd2a94ec471fb75264ba836b4b4/research/septenary-rainbow-anchored-width-at-least-39-by-pair-surplus.md) does not use balance, while this upper witness consists entirely of balanced matchings and improves the [46-row certificate](./septenary-anchored-rainbow-46-and-exact-translation-49.md).

Use two labeled shores of seven sites and mark one of the sites on the source shore. A row is a matching (permutation) from that shore to the other shore. A cut crossing each edge is specified by swapping equal-size subsets U and V between the shores, and the matching crosses precisely when it maps U to V. By replacing U,V by their complements we only need sizes 0,1,2,3. The unique shore avoiding the marker identifies the required rainbow 7-subset of the original 13 sites. Thus the replay below certifies every required cut; it checks all 1,716 subset transports.

The witness uses changes that fill a specifically named missing transport, rather than insisting on complete cyclic translation orbits. The search that found it is not needed for verification. This is an upper bound for the menu, not a construction of 39 rows or a prime-phase result.

```js
const W="2571364 7635421 4632517 5134627 6245731 6173542 1746352 2435716 3546127 4657231 1745623 7213564 1324675 2573641 3614752 4725163 5136274 6247315 7351426 1462537 3762145 2457163 7346152 6743512 4573216 4157623 6127435 5412367 5713426 3612475 2156734 5761342 3562174 3261754 4372165 1247653 6524317 6154273 2376145 3521476 7136542 6523471 3417256 7265143 1376254".split(" ");
if(W.length!==45||new Set(W).size!==45||W.some(p=>[...p].sort().join("")!=="1234567"))throw Error("rows");
const pc=x=>x.toString(2).replace(/0/g,"").length;
let checks=0;
for(let x=0;x<128;x++)if(pc(x)<=3){
 const Y=new Set(W.map(p=>[...p].reduce((y,z,i)=>y|((x>>i&1)<<(Number(z)-1)),0)));
 if(Y.size!==[1,7,21,35][pc(x)])throw Error(x);
 checks+=Y.size;
}
if(checks!==1716)throw Error(checks);
```
