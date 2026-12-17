# Exact criterion for which polynomial-apex sites can be erased

For n≥4 strictly increasing sites, index j can have coefficient zero in the eventual polynomial apex **if and only if binom(n−1,j) is even**. The zero is attainable in an open chamber with every ordinary comparison strict. This completely classifies rigidity of full polynomial apex profiles on increasing normalized shapes: for n≥4 the profile is injective at the dyadic widths, and not injective at *any* other width. Widths 1,2,3 are also rigid. The result concerns the formal increasing tape. The [actual consecutive-prime aliases at widths 5, 6, 7, 9, 10](https://github.com/eliottcassidy2000/math/blob/799802e0ee56f12d86af191735e4d966db7f2aa5/research/gilbreath-polynomial-apex-actual-alias-widths-and-two-dyadic-jet-repair.md) are separate existence results.

The necessity is the [Pascal-parity invariant](https://github.com/eliottcassidy2000/math/blob/12798b8a4d60a019384b4bb0a4557d288a9eaabe/research/gilbreath-full-polynomial-apex-jet-dyadic-rigidity-and-first-alias.md): all ordinary comparison signs are units mod 2, so an odd coefficient cannot vanish. Here is a constructive sufficiency that simultaneously handles all nondyadic widths, though it chooses a different sign board for different target sites.

## Program a sign board, then realize it by backward integration

Write D for one adjacent absolute difference. The first signs are all positive because the input is increasing. In a strict sign chamber, the coefficient of the chosen site propagates as signed neighboring differences. It starts as the point vector e_j. Just after the first fold it is the truncated vector (+1,−1), at positions j−1 and j when these exist. Now choose each next comparison sign so the propagated coefficient is nonnegative in its cell (either sign is allowed for a zero). In the second row the resulting target coefficients are the truncated local pattern (1,2,1), or its clipped boundary version. After the third fold they are all 0 or 1: adjacent entries of (0,1,2,1,0) differ in magnitude by at most one. The same is true for any clipping. The remaining folds apply XOR exactly on this binary coefficient track. Hence the final *integer* coefficient is either 0 or 1 and, by the invariant, equals binom(n−1,j) mod 2.

These sign choices were derived from the target derivative, not from input magnitudes. **Every** such sign board is realizable. Start with the positive apex value 1 and integrate down row by row. Given a positive child row y_i and the desired signs σ_i on the parent comparisons, set x_(i+1)−x_i=σ_i y_i and choose the parent additive constant so all its entries are positive. All differences are strict and D(x)=y. Repeat down to the first gap row; the bottom input uses all-positive comparisons, so it is increasing. All entries can be integral. Translate the input to start at 0. If the coefficient at j vanishes, one may now move x_j a little without crossing a sign wall; scaling first also gives distinct integral tapes. The eventual polynomial profile is the fixed signed point measure throughout this chamber, so moving that site changes no polynomial apex.

Lucas's criterion gives an even entry whenever n−1 is not all ones in binary. Such an entry is necessarily interior. At widths 1 and 2 rigidity is immediate, and at width 3 the coefficient vector is always ±(1,−2,1), so the even middle index cannot be erased there. The [alternating exponential construction](https://github.com/eliottcassidy2000/math/blob/ada20bab94af183edfd63a9ec1a6d3db2847c459/research/littlewood-gilbreath-polynomial-apex-krawtchouk-square-width-aliases.md) gives a stronger two-site simultaneous erasure at square-plus-one widths. This criterion does not say all even positions are erased simultaneously by one sign board.

```js
for(let n=4;n<=64;n++) for(let j=0;j<n;j++){
 let a=Array.from({length:n-1},(_,i)=>Number(i+1===j)-Number(i===j));
 while(a.length>1) a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(a[0]!==Number((j&(n-1))===j)) throw Error([n,j,a[0]]);
}
```
