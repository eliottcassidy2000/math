# All-m signed split cycle is a primitive integral homology class

This closes the explicit all-m cochain question of [Littlewood Transfer 670](https://github.com/eliottcassidy2000/each-problem/commit/1463a03632e3f602c34b610d87cb5901096d556c) in the DISTINCT-VERTEX path convention only.

Let C=TT_m, A=B=C3, outer order C→A→B→C. Let z_m be the source's signed split cycle in degree m+3, formed by the two directed 1-cycles U,V and the sum over all partitions of the increasing C vertices. **For every m≥1, z_m pairs to ±1 with an integral cocycle.** Consequently it generates a primitive infinite cyclic direct summand of integral H_(m+3). The theorem does not claim that this is the entire group. For m=1 the source already proves it directly.

## Fixed cochain on a two-C descent chart

Label C=(0,1) in increasing order; A=(2,3,4), B=(5,6,7) with each cycle increasing cyclically. Work on raw six-letter face rows (including forbidden faces). Use the following integral functional f, zero on all other rows:

514270:+ 512703:− 142670:− 126703:− 127035:+ 612035:+ 561270:− 561204:+ 561230:− 514370:+ 513270:+ 512036:− 517034:+ 456120:− 451703:− 351270:+ 351704:+ 312670:+ 345170:+ 142035:− 126750:+ 142605:+ 125670:+ 143670:− 132670:− 120356:− 170345:− 126504:+ 167034:− 125704:+ 123650:− 123570:−

Each six-letter row contains both C vertices in descending order 1,0. The table gives a signed unit coefficient on each of 32 rows. It can be verified by enumerating the 378 allowed seven-letter paths containing C in that order and summing the signed coefficients of all deletions of an A or B vertex. Every sum is zero. Deletion of a C vertex gives value zero automatically. The nine rows 1 U V 0 have total evaluation −1. This is a direct finite certificate, not a numerical rank or primitive assumption; the exact replay is below. For context the projected raw boundary on the 729 all-C rows has 369 unit pivots, and the nine-row target increases rank by one.

## Uniform lift to arbitrary m≥2

Among permutations of all named C vertices, select only the single order

c_m, c_1,c_2,...,c_(m−1).

This has one descent, between c_m and c_1. An all-C raw row is in the support of the lifted functional only if it uses this order and has no A or B letters in any gap between c_1,...,c_(m−1). Compress that uninterrupted increasing block into symbol 0, and rename c_m to 1 (retain labels 2..7 on A,B). Evaluate the 32-row f on the compressed six-letter row. Multiply by (−1)^((m−2)L), where L counts A/B letters after the compressed block. Set the lifted value zero on every other raw row, in particular rows missing any C.

To check the coboundary on EVERY allowed incoming path of length m+5:

* A missing C vertex or wrong relative order of C's cannot be repaired by deletion. All evaluations vanish.
* If there are any A/B letters between two adjacent members of the chosen increasing block c_1,...,c_(m−1), the gap contains at least two such letters: the allowed exit from C goes to A and the allowed entrance back to C comes from B. Deleting a single A/B letter cannot empty this gap. All evaluations vanish; deleting C also vanishes.
* Otherwise compress the block. The incoming path is a literal allowed seven-letter path in the two-C board, with C order 1,0. Deleting an A/B letter before the block has the same deletion sign as in the compressed path and leaves L unchanged. Deleting one after the block shifts the deletion index by m−2 and reduces L by one. The extra sign exactly compensates. Hence the entire lifted boundary evaluation is (−1)^((m−2)L) times the zero base evaluation.

Thus the lifted functional annihilates the raw full incoming boundary, even before restricting to Ω. Restricting it to Ω_(m+3) gives an integral cocycle.

On z_m, the chosen C order can arise from exactly one split: I={m}. The unique descent forces the split at that location. Its coefficient is (−1)^m, and all A/B letters are between c_m and c_1, so L=0. The compression is precisely 1 U V 0. Therefore the lifted pairing is (−1)^(m+1), an integer unit. In particular z_m is not an incoming boundary even rationally, and the actual integral class is primitive and of infinite order. No higher-order Smith or rank computation is needed.

## Exact certificate replay

```js

const f = new Map([["5,1,4,2,7,0",1],["5,1,2,7,0,3",-1],["1,4,2,6,7,0",-1],["1,2,6,7,0,3",-1],["1,2,7,0,3,5",1],["6,1,2,0,3,5",1],["5,6,1,2,7,0",-1],["5,6,1,2,0,4",1],["5,6,1,2,3,0",-1],["5,1,4,3,7,0",1],["5,1,3,2,7,0",1],["5,1,2,0,3,6",-1],["5,1,7,0,3,4",1],["4,5,6,1,2,0",-1],["4,5,1,7,0,3",-1],["3,5,1,2,7,0",1],["3,5,1,7,0,4",1],["3,1,2,6,7,0",1],["3,4,5,1,7,0",1],["1,4,2,0,3,5",-1],["1,2,6,7,5,0",1],["1,4,2,6,0,5",1],["1,2,5,6,7,0",1],["1,4,3,6,7,0",-1],["1,3,2,6,7,0",-1],["1,2,0,3,5,6",-1],["1,7,0,3,4,5",-1],["1,2,6,5,0,4",1],["1,6,7,0,3,4",-1],["1,2,5,7,0,4",1],["1,2,3,6,5,0",-1],["1,2,3,5,7,0",-1]]);
const sh=i=>i<2?0:i<5?1:2;
const edge=(i,j)=>i!==j&&(sh(i)!==sh(j)?(sh(j)-sh(i)+3)%3===1:sh(i)===0?i<j:(j-i+3)%3===1);
let checked=0, hit=0;
function walk(t){
 if(t.length===7){if(!t.includes(0)||!t.includes(1)||t.indexOf(1)>t.indexOf(0))return;
  let sum=0;for(let i=0;i<t.length;i++)if(t[i]>=2)sum+=(i%2?-1:1)*(f.get(t.filter((_,j)=>j!==i).join(","))||0);
  if(sum)throw Error("nonzero boundary "+t);checked++;return;}
 for(let j=0;j<8;j++)if(!t.includes(j)&&(!t.length||edge(t.at(-1),j)))walk([...t,j]);
}
walk([]);
for(let a=2;a<5;a++)for(let b=5;b<8;b++)hit+=f.get([1,a,2+(a-2+1)%3,b,5+(b-5+1)%3,0].join(","))||0;
if(checked!==378||hit!==-1)throw Error("certificate");
console.log({checked,hit});

```

Archive dictionary: [distinct-vertex signed block shuffle](https://github.com/eliottcassidy2000/math/blob/cd83acf483b0e4a5a9ece8826f97a231713331b7/research/tournament_c3_block_fiber_shuffle_and_queries_20261214.md) supplies the literal split; [sparse rooted face bank](https://github.com/eliottcassidy2000/math/commit/fd494b4d10381a825b41aa8c425cc8d575719062) gives a lower-degree integral comparison; [named exterior witnesses](https://github.com/eliottcassidy2000/math/commit/cfcf990cd73318be68cb13968ca384460ca391ed) supply the general idea of restricting to a fixed chart. Here the internal gap has a two-letter toll, so one deletion cannot erase it. The fixed descent chart therefore survives arbitrary refinement. In the standard regular path convention with nonconsecutive repeats allowed this argument does not apply, and higher classes of the carousel vanish by the cited regular-path contraction.
