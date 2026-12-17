# One-strip Mondrian nesting: only two tile-pair types can collide

Starting with a single tile U, recursively stack the same orientation of the [24-piece panel A](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) above a quarter-turn of the previous square. The piece counts are N_k=24k+1. Unlike a full-cut tree with no extra tile, this uses **one** single tile, not one new strip per panel. The exact check succeeds for k=1 through 80, i.e. counts 25,49,…,1921. This is a construction in one grammar, not a new unrestricted minimum or an assertion that every k works.

An all-depth invariant reduces the possible collisions to **just two source tile-pair types**, {3,20} and {6,22}. The reduction works for both repeated widths and rotated equality. For example, the k=5 chart clears to the integer side 4,655,102,649,120 for 121 pieces. We do not claim this is a minimum side.

## The valuation and unit tag

A normalized width w has tag (v₂(w),v₃(w),u mod24), where u is its rational unit after removing the powers of 2 and 3. All N_k are 1 mod24, so turning inside an N_k-module negates the valuation pair and inverts the last coordinate. The last coordinate is unchanged because every unit mod24 is its own inverse. In A the first two coordinates are nonpositive and never both zero. The strip alone has the zero pair.

Consequently equal widths must have the same turn-depth parity and the same source tag. A rotated collision requires opposite turn-depth parity, also with the same source tag since the final product is 1/N_k. Directly from the 24 coordinate rows, all tags are singletons except {3,20} and {6,22}. A collision with the strip is impossible (and one strip cannot form a square itself at N_k>1).

## Why one source tile cannot collide with itself at another depth

For a fixed source width a, the even-depth widths are a E_r and odd-depth widths are 1/(a O_s), where
`E_r = ∏_(t=1)^r N_(k−2t)/N_(k−2t+1)`
and
`O_s = N_(k−1) ∏_(t=1)^s N_(k−2t−1)/N_(k−2t)`.
Both products decrease strictly with their indices, so widths never repeat at different depths of the same parity. For rotated equality test E_r/O_s against 1/N_k. At r=s this ratio exceeds 1/N_(k−1): the nontrivial factors are `N_j²/(N_(j−1)N_(j+1))>1` for the arithmetic progression N_j. At r=s+1 it lies strictly below 1/N_k: relative to 1/N_k it is a product of factors `N_(j−1)N_(j+1)/N_j²<1`. Where r or s would be out of range, use the same positive formulas with their available indices. Monotonicity in r then excludes equality for every possible pair. This leaves only the two exceptional source pairs listed above.

## Exact replay of the finite range

Parse the pinned CSV as rows as in the [nested-module replay](https://github.com/eliottcassidy2000/abstract-structures/blob/544b6447508af076786194025aec787fc5f46444/research/mondrian-24-panel-nested-strip-repairs-98-and-195.md). That replay's stack and rotation preserve disjoint coverage and equal areas by construction. The following exact checks on widths detect every forbidden shape, including square tiles; rational coordinates can always be cleared to integers. The checked range is finite; the tag and same-source proofs are not.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const q=(a,b)=>{const d=gcd(a,b);return [a/d,b/d];};
const rot=(C)=>C.map(([a,b])=>q(b,BigInt(C.length)*a));
const key=a=>a.join("/");
function test(C){
 const N=BigInt(C.length),S=new Set(C.map(key));if(S.size!==C.length)return 'equal';
 return C.some(([a,b])=>S.has(key(q(b,N*a))))?'rotate':'ok';
}
const A=R.map(r=>q(BigInt(r[3]),16128n)),B=rot(A),U=[[1n,1n]];
const result=[A,B].map(V=>{
 let C=U,o=[];for(let k=1;k<=80;k++){C=V.concat(rot(C));o.push(test(C));}return o;
});
if(result[0].some(x=>x!=="ok"))throw Error("unexpected collision");
```

Use `R=rows` as the input parameter or define `const R=rows` before the block. The `result[1]` calculation separately tests the same recurrence with the other panel orientation, not mixed prescriptions. The use of 24 here is twofold: it is the reusable module size and it preserves the mod-24 unit tag of the nested denominators. It is not an explanation of the separate computer-assisted exclusion of perfect Mondrian tilings below 24.
