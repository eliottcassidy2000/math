# Erdős #151: the 522-bank invariant has only ten intrinsic comparison shapes

Extends [Euler's exact 522-bank closure](https://github.com/eliottcassidy2000/math/commit/5fd0fe36306f3c8e0bb98c255bfd1076ea6b139f) and [Hadamard's transfer](https://github.com/eliottcassidy2000/math/commit/6ed9be62a62c828bc5e3246db1082f29d2991587). This is an exact reduction of the local state space, not a solution of the physical-collar return.

## The order-theoretic origin of the small banks

Represent a word by its support in the Boolean lattice B_k. Let c denote complement, and let
    A^perp = { y : y is incomparable by inclusion with every x in A }.
For any set A, A subset A^{perp perp} and A^{perp perp perp}=A^perp, by symmetry of incomparability. Complement commutes with perp.

Fix one outgoing port w in Hadamard's chart. Let X be the set of projected h-to-common-neighbor words obtainable after removing w's incident tests, with incoming word outside F. The bit hw is free at this point. Given w's supplied word y, a color for hw exists iff either x and y have no common 0 or they have no common 1, for some x in X. Equivalently x and c(y) are comparable. Therefore the new **exact** forbidden bank is

    F'_w = c(X^perp).

In particular each output is perpendicular-closed: (F'_w)^{perp perp}=F'_w. This remains true when X is empty (all words forbidden), and holds in the initial source collar by the same two choices for its boundary edge. Thus the physically generated states cannot range over all pinned small banks. They are the closed sets of a symmetric Galois connection, not arbitrary subsets. Every non-full nonempty bank excludes both constant words and is order-convex. Both conclusions also follow directly from the formula.

## 106 named banks, ten shapes

Enumerate nonempty pinned banks at most three words for k=2,3,4 and retain exactly those fixed by double perpendicular. The ordered counts are 2,18,86, totaling **106**. Modulo coordinate permutations and simultaneous complement there are only 1,3,6 types. The table uses little-endian integer word supports and records the exact maximal reverse set (complement of the tabulated perpendicular if using the physical convention).

| k | representative words | named multiplicity | size of perpendicular |
|---|---|---:|---:|
|2|1|2|1|
|3|1|6|3|
|3|1,3|6|2|
|3|1,2,3|6|1|
|4|1|8|7|
|4|3|6|9|
|4|1,3|24|6|
|4|1,2,3|12|3|
|4|3,5|12|6|
|4|1,3,5|24|5|

The 86 original ordered input banks consist of all 2 two-port, all 18 three-port and 66 four-port closed banks. Euler's greatest 522-bank family contains all original banks and every pinned <=3-word four-port bank. Hence it contains all 106 above. In any trapping chart for an input in the 106, Euler supplies an empty escape or output in his family. That output is an exact perpendicular-closed bank, so it lies in the 106. This proves closure of the 106 with no new graph census. The initial source formula also proves that any actual exact generated bank passing the same small pinned test is in this list.

The reverse register is exact: for any bank F in the table, the largest possible X yielding F is c(F^perp). Indeed X must be a subset of that set, and taking all of it gives F back by the double-perpendicular identity. In particular the 3-port triple and its singleton form an involutive pair after taking complement. The four-port three-word type {1,2,3} has a three-word dual; {1,3,5} has a five-word dual. This is a sharper seam budget than cardinality alone.

## Small replay

```js
const pop=x=>x.toString(2).replaceAll("0","").length;
for(let k=2;k<=4;k++){
 let n=1<<k,U=(1<<n)-1,I=Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>y).reduce((a,y)=>a|(((x&y)!==x&&(x&y)!==y)?1<<y:0),0));
 let pol=f=>{let a=U;for(let x=0;x<n;x++)if(f>>x&1)a&=I[x];return a};
 let F=[];
 for(let f=1;f<=U;f++){
  if(pop(f)>3)continue;let a=n-1,b=0;
  for(let x=0;x<n;x++)if(f>>x&1){a&=x;b|=x}
  if(!a&&b===n-1)continue;
  if(pol(pol(f))===f)F.push(f);
 }
 if(F.length!==[2,18,86][k-2])throw Error("count");
 console.log(k,F);
}
```

Archive routes: [fixed-gap Ferrers atomic-port lattice](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-31-fixed-gap-atomic-transport-ferrers-lattice.md) says to retain comparability rather than the number of hops; [cap-six interval-sum antichains](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-cap-six-interval-sum-cut-budget.md) shows why the extremal supports are the natural decoding object; [first-reset-2 Collatz positive frieze](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/frieze_collatz_reset2_20261007.md) warns that an exact response register still needs its original physical boundary. Here the ten shapes preserve the named comparability response but not arbitrary physical contacts. The next problem is the actual return, especially the two dual triple types.


## Stronger replay: the original 86 already close (eight shapes)

A separate exhaustive pass fed only the 106 polar banks into Euler's exact scanner. It checked 113,036 trapped chart/bank states and retained all 106. Four have no trapping chart (4-port masks 4,32,1024,8192). More sharply, let I be the 86 ordered initial banks from sourceRows, with permutations. Keeping only I as eligible target, every trapping chart with input in I has some outgoing target in I or an empty escape. Thus **the original 86 are already closed**, with no extra state required. Their eight shapes are the ten above except the four-port weight-one singleton and the four-port triple {1,2,3} (8+12 named instances). This is minimal among closed state families required to contain every original bank, trivially by cardinality; no claim about reducing the initial source charts.

Replay by using the definitions graphs, sourceRows, perms, pop, scan from Euler's linked proof, then replacing its final driver by:

```js
const G=graphs(4), R=sourceRows(), I=new Set();
for(let r of R)for(let p of perms([...Array(r.k).keys()])){
 let m=0;
 for(let w=0;w<1<<r.k;w++)if(r.bad>>w&1)
  m|=1<<p.reduce((s,v,i)=>s|((w>>v&1)<<i),0);
 I.add([r.k,m].join(','));
}
const result=scan(G,R), clauses=new Map(result.clauses);
if(I.size!==86||result.num!==111244)throw Error("source count");
for(let id of I)
 if(clauses.get(id)?.some(l=>!l.split(';').some(w=>I.has(w)||w.endsWith(',0'))))
  throw Error("nonclosed "+id);
console.log("all 86 initial banks are closed");
```

The 106 scan gives the same conclusion by restriction of its clauses. The exact partner-transfer relation is used before taking the bank; a bank merely sharing one of the eight shapes without its named coordinates is not sufficient to reconstruct a physical response.
