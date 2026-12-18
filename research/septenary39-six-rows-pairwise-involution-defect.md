# Every putative Fano bank is at least six rows away from each involution

The [twofold symmetry obstruction](https://github.com/eliottcassidy2000/math/blob/03942b33ba6207ade589b8d937a85b1752e1ffad/research/septenary39-no-twofold-fano-symmetry.md) has a quantitative strengthening. Let B be a balanced 39-row bank realizing the forced Fano transport. For **every** Fano involution g, at least six rows f in B have their dual images g^(−T) f g^(−1) absent from B. In particular
```
|B △ gB| ≥ 12.
```
This concerns each involution separately, not distance to a common symmetric bank or existence of B.

Normalize the involution to the axis swap (1 2)(5 6), acting dually by the same swap. The pointwise fixed triple is F={3,4,7}. The invariant triples with a nonfixed pair and one fixed point are
```
U = {{1,2,3},{1,2,4},{1,2,7},{3,5,6},{4,5,6},{5,6,7}}.
```
Each of the twelve ordered transport cells F→S and S→F for S in U is prescribed mass one, by the forced Fano matrix (these entries can be checked directly from its two rules). No commuting permutation contributes to any of the twelve: it sends F to itself. Nor can a selected row whose distinct mate is also selected hit any of them; the invariant cell would receive two hits. Each required hit must therefore come from an unpaired row. Any one row contributes at most once in each direction because it is a bijection on triples, hence at most twice total. This proves six unpaired rows, and the involution gives the symmetric-difference assertion. No counting of absent partners as extra rows is needed.

The twelve-cell certificate by itself is sharp: six actual permutations can hit precisely one of these cells each in each direction, covering all twelve without overshooting **any** of the 1,225 demands. They need not extend to 39. In bit-vector order, the six rows are
```
3, 4, 7, 1, 5, 6, 2
3, 4, 5, 7, 2, 1, 6
4, 7, 1, 2, 5, 6, 3
5, 6, 1, 2, 7, 3, 4
2, 1, 5, 3, 4, 7, 6
2, 1, 4, 6, 7, 3, 5
```
To verify this local completion, use `T,ID,idx,desired,cells` from the [Fano symmetry replay](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md):
```js
const U=[[1,2,3],[1,2,4],[1,2,7],[3,5,6],[4,5,6],[5,6,7]],z=ID.get(idx([3,4,7]));
const J=U.flatMap(q=>{const i=ID.get(idx(q));return [35*z+i,35*i+z];});
const W=[[3,4,7,1,5,6,2],[3,4,5,7,2,1,6],[4,7,1,2,5,6,3],[5,6,1,2,7,3,4],[2,1,5,3,4,7,6],[2,1,4,6,7,3,5]],A=new Uint8Array(1225);
for(const f of W)for(const i of cells(f))A[i]++;
if(J.some(i=>desired[i]!==1||A[i]!==1)||A.some((x,i)=>x>desired[i]))throw Error("local saturation");
```

This is a distance-from-symmetry bound for the integer bank, not a constraint on the rational orbit average. It gives a marked partner-count obstruction even when an algorithm only tries to impose approximate involutive symmetry.
