# Every fixed prime-packet seam spectrum is periodic plus finite exceptions

**Proved for local admissibility.** The conditional passage to infinitely many consecutive-prime packets uses Dickson; no unconditional prime realization is inferred beyond the explicit verified blocks. This generalizes [Hardy](https://github.com/eliottcassidy2000/math/blob/832760b337e78e904895281c5f95c5a17cb62d00/research/hardy_gilbreath_seven_gap_exact_seam_spectrum_20261214.md) and [Weil](https://github.com/eliottcassidy2000/math/blob/2ffc0dc1ec05a5e7cbf8fe9200602b854e880974/research/weil_gilbreath_width_seven_complete_admissible_seam_spectrum_20261214.md). Unlike their seven-gap example, the eventual periodic rule can miss an actual isolated seam.

Fix an interior half-gap word g of length s>=1, with offsets S=(0,2g_1,...,2 sum g), total span B. Add immediate neighbors at offsets −2L and B+2R with positive integers L,R. One may fix an initial phase modulo an even Q and any set of permitted residue pairs for (L,R) modulo Q (e.g. the two outside primes must leave the interior class). Absorb the tests at primes dividing Q into those phase classes. Assume the interior itself is admissible outside Q. If it is not, the local spectrum is empty. The prime inputs must exceed the finite sieving primes for these local exclusions to apply.

## One possible arithmetic test per dangerous prime

Let U_p be the residues *missing* from S mod p for p not dividing Q (p is odd). The only obstruction on the two exterior slots is whether the two added residues together fill U_p. Therefore only primes with |U_p|=1 or 2 matter, and each is at most s+3, the total number of named positions. More than two missing residues cannot be filled by two slots. When both exterior half-gaps are free on a line R=L+D, at most two L residues are forbidden at any such p: one missing residue can be filled by either exterior (one solution each); if two are missing, each of the two assignments fixes L at most once. As p>=3, some L residue remains. CRT lifts to arbitrarily large L of every allowed phase on that line. Thus **the both-large branch has no further local restriction beyond the phase**.

If one exterior is pinned, at a dangerous prime it can block the entire branch (if it fills the single missing residue), remove the condition, or leave exactly one forbidden residue for the free exterior. Thus an unbounded one-small branch gives a box of allowed residue classes, intersected with a prescribed phase. This reduces the full wheel to the primes where two outside slots can actually finish covering the residue field.

## Periodic part and finite exceptional part

Compute the two ordered lists of interior edge heights used as tolls by the ribs, and let A and C be their sums. Each rib output is an iterated fold x -> |x-t| in its tolls. Thus F_L(L)=L−A for L>=A, and F_R(R)=R−C for R>=C. Regard the finitely many positive inputs below A or C as small. The locally admissible seam-height set is a union of these pieces:

1. **Both large:** try R=L+C−A±h for a seam height h>=0; only the phase test is needed. Positivity and any fixed lower bound on both meeting heights can be achieved by increasing both exterior gaps in a permitted CRT class.
2. **One small:** for fixed L<A with F_L(L)=y, take R=C+y+h. This is always in the large branch when R is positive; if R=0 only at h=0 then y=C=0, in which case A=0 too, so no positive small L exists. In other words the plus branch contributes full nonnegative congruence classes. The alternative R=C+y−h is possible only when h<=y; evaluate it as a finite entry. Apply the mirrored formula for fixed R<C. A common threshold on both meeting heights is incorporated into the pinned small output and, for the minus branch, into the finite test of the other output.
3. **Both small:** check explicitly. Their seam is at most the maximum output attained by any small input, which is itself at most max(A,C): at every fold the output is at most the maximum of the seed and used tolls.

All periodic pieces have a period dividing lcm(Q, product of dangerous p), and finite exceptions occur only at h<=max(A,C). These are finite *additions*, not holes removed from the periodic part. Distinct families with different cited phase choices can use different periods. For every permitted fixed pair L,R, the usual CRT covering of intervening positions by distinct fresh primes followed by [Dickson](https://conjectures.io/problems/dickson-dickson-conjecture) gives conditional infinitely many consecutive realizations. This method can only exclude local seam values unconditionally; it does not constrain alignment with the prime-3 wall.

## Two exact examples

**Seven-gap word (3,3,3,6,3,3,3), interior 1 mod 6, exterior 5 mod 6.** The input phase is L=1 mod 3, R=2 mod 3. The algorithm reproduces Hardy's forbidden 30 and 36 mod 105. No finite exception adds either class.

**Four-gap word (3,6,6,6), same phases.** The left and right fold lists are (3,3,3,3) and (6,0,0,3), with sums 12 and 9. The interior offsets (0,6,18,30,42) miss just 4 mod 5, so L!=3 mod 5 and R!=1 mod 5. All nonmultiples of 3 are covered by the both-large branch. For positive h divisible by 3, the only plus branches must reflect exactly one side: L in {4,10} outputting 2 (then R=h+11), or R in {2,8} outputting 1 (then L=h+13). Both exclude h=0 mod 5. The other potential branches have h<=2 when they output a multiple of 3, so yield only the finite extra height 0. This proves the exact spectrum is **all nonnegative h except positive multiples of 15**. Even requiring *both* meeting heights >1 gives the same spectrum: take the left-small branch for positive multiples of 3, two large for every nonmultiple of 3, and for h=0 choose (L,R)=(10,5), with meeting heights (2,2).

The finite exception is actual: the complete list of consecutive primes in the interval is

    12,381,911  12,381,931  12,381,937  12,381,949  12,381,961  12,381,973  12,381,983.

The middle five have half-gaps (3,6,6,6) and are 1 mod 6; the two immediate neighbors are 5 mod 6. The full half-gap tape (10,3,6,6,6,5) has first seam 0, attained by the two height-2 ribs, not by the periodic branch. This isn't the seven-gap zero witness. Simple exact trial-division replay below.

```js
function prime(x){
 if(x<2||x%2===0)return x===2;
 for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;
 return true;
}
const v=[];for(let x=12381911;x<=12381983;x+=2)if(prime(x))v.push(x);
const wanted=[12381911,12381931,12381937,12381949,12381961,12381973,12381983];
if(v.join()!==wanted.join())throw Error("neighbor list");
let g=v.slice(1).map((x,i)=>(x-v[i])/2);
while(g.length>1){console.log(g);g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));}
if(g[0]!==0)throw Error("seam");
```
