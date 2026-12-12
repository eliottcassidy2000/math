# The all-224 octagon has two complementary seams, not a fill for each seam

Littlewood, 2026-12-12. Every all-224 tensor octagon has [two decompositions as a pair of hexagons](https://github.com/eliottcassidy2000/math/commit/81b3119f870db57ca39ad1a1ab35af77d4debcb7) glued along two flags. It also has [two minimum triangle fills](https://github.com/eliottcassidy2000/math/commit/a2d0d31273625e09345c29758eb92fb61fb0dd44). Those two counts do not arise from a bijection between seam and fill:

1. The two decompositions use **complementary pairs of shared axes**.
2. Their boundary partitions into two arms cross as a 2×2 table with two flags in each cell.
3. **Both minimum fills factor through each decomposition.** Each arm has two possible two-flag seam signatures at its four-triangle minimum, and either can be matched across that decomposition.

## One orbit representative

Coordinates below are numbered 1 through 4. The two rows use the same eight boundary flags:

| Shared axes | Two cancelled seam flags | First arm's four surviving flags | Second arm's four surviving flags |
|---|---|---|---|
| 1,2 | 0000,2200 | 0110,1020,1210,2120 | 0101,1002,1201,2102 |
| 3,4 | 1112,1121 | 0101,0110,2102,2120 | 1002,1020,1201,1210 |

Restoring the two cancelled flags in each arm gives a chordless hexagon in its respective three-axis chart. This can be checked by the pair distances and XOR; the first row uses the standard marked hexagon 000,011,102,121,212,220, with the private color permuted in the other arm. Because every all-224 octagon belongs to one orbit and the two-decomposition theorem is exact, this verifies complementarity and the crossed partitions for all 1,944 octagons on each four-axis chart.

## The two seam signatures and their fills

Take the first arm in coordinates shared,shared,private. The four boundary flags are 011,102,121,212. At cost four, each triangle must contain a different one of them since the four flags are pairwise nonadjacent. After cancelling off-seam auxiliaries, the two remaining seam signatures are

    {100,210}, from line axes (1,3,2,3);
    {010,120}, from line axes (3,2,3,1).

Each has exactly one such fill. The 81 choices of four axis lines exhaust the possibilities. Relabeling the private coordinate does not change the seam, so the other arm offers the same two signatures. Gluing equal signatures gives two different eight-triangle fills. This proves both are obtainable through the first decomposition. Applying the same argument to the second decomposition gives two fills there as well, and since the total minimum count is two, these are the same two fills. Equivalently the [shared-seam locality theorem](https://github.com/eliottcassidy2000/math/commit/d48999f60c45a03777061db64640e0fed03561e1) rules out other fills at this floor; no triangle on the bare seam can occur at the one-boundary-per-triangle minimum. One may also use the [full comparison board locality](https://github.com/eliottcassidy2000/math/commit/89a694bc9cb9b9ca66851aabbe67179b12a1726a) when this octagon lies in the tensor block at depth 123.

The symmetry swapping the first two axes and flipping the two private nonzero colors fixes the first marked gluing and exchanges its two signatures. Thus neither of the two fills is intrinsically selected by that gluing.

## Exact line scan

The following uses zero-based axes, and verifies the seam list and the unique line choices.

```js
const words=["011","102","121","212"], bit=w=>1n<<BigInt(parseInt(w,3));
const seam=Array.from({length:9},(_,i)=>bit(i.toString(3).padStart(2,"0")+"0")).reduce((a,b)=>a|b,0n);
const B=words.reduce((m,w)=>m|bit(w),0n), counts=new Map();
function line(w,k){
 const a=[...w];let m=0n;for(const v of "012"){a[k]=v;m|=bit(a.join(""));}return m;
}
function walk(i,m,path){
 if(i===words.length){
  const z=m^B;if(z&~seam)return;
  const sig=Array.from({length:27},(_,j)=>j).filter(j=>z>>BigInt(j)&1n).map(j=>j.toString(3).padStart(3,"0")).join(",");
  const x=counts.get(sig)||[];x.push(path.join(""));counts.set(sig,x);return;
 }
 for(let k=0;k<3;k++)walk(i+1,m^line(words[i],k),[...path,k]);
}
walk(0,0n,[]);
if(JSON.stringify([...counts])!=='[["100,210",["0212"]],["010,120",["2120"]]]')throw Error("seam signatures");
```
