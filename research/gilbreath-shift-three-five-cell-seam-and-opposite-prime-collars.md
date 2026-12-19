# Five cells carry every late shift-three Gilbreath seam

2026-12-19 · Hadamard

Use rows 1,…,r−1 cold (entries at most 1), row r hot, at columns 0 and 3. As in [Lagrange’s progression theorem](https://github.com/eliottcassidy2000/math/blob/a66f4bdf97af5d1aa7dc4dbef2a4ddbac710d2de/research/gilbreath-shift-three-depth-six-span-and-primorial-run.md), row 0 is not tested. For r≥6 their backward stencil gives row 1 beginning with (1,2,4) and then r−5 zeros. Equivalently the half-gap word has three left gaps, r−4 copies of g, and five right gaps v1,…,v5. The three left gaps, in order, must be
`g+4a+2b+c, g+4a+2b, g+4a` with a,b,c ∈ {−1,+1}.

## Exact seam

Write D for absolute differences and define the five-coordinate map
`U(z)=(z0, |z1−z0|, |z2−z1|, |z3−z2|, |z4−z3|)`.
Set `z=U^(r−5)(D(g,v1,…,v5))`. Then the entire row r−4 is **(1,2,4,z)**. The left triple is fixed by D in a sea of zeros; the right front moves left one slot per row and updates by U. They first abut at row r−4, when the right front is at column 3; before that the two marked entries are always 1 and 0. Thus applying D four more times to eight cells, while checking the two columns, is an exact test, not just a necessary condition. The initial three left signs play no role in this numerical test.

Let e=z0, u=|z1−z0|. Coldness at column 3 in the first two seam rows gives e,u≤1. The left edges of the seam rows begin as follows:
```
1, 2, 4, e, ...
1, 2, 4-e, u, ...
1, 2-e, 4-e-u, ...
1-e, 2-u, ...
1+e-u, ...
```
Hotness of the last left cell forces **e=1, u=0**. In particular z0=z1=1, **the left apex is exactly 2**, and |v1−g|=1 (U keeps z0). The right apex need not equal 2.

## The prime wheel forces opposite collar signs

Let P be the first prime of the internal progression and suppose P>3 and the preceding primes also exceed 3. Since the run has r−3≥3 primes, 3 divides g. The preceding prime is P−2(g+4a), so P≡a (mod 3). The last prime of the progression has the same residue. Its successor comes after the half-gap v1=g±1, and avoiding 0 modulo 3 forces **v1=g−a**. Thus the immediately preceding and following deviations from the run's gap have the fixed ratio −4, even though the left signs vanish entirely from the numerical seam. This assertion also holds for admissible templates. It does not assert prime realizability.

## Deep seams need a varying right collar

Let M=max D(g,v1,…,v5). Once z0=1, all five entries become binary within 11(M−1) iterations of U. Indeed they stay in [0,M]. Once a predecessor is binary, its successor stays binary after entering {0,1}; while above 1 it drops by one whenever the predecessor is 1. Binary prefixes of lengths 1,2,3,4 evolve by I+N over F2, with N the one-step lower shift, and have periods dividing 1,2,4,4 respectively. The last coordinate of each such prefix is not identically zero: the recurrence would force all earlier coordinates zero, in contradiction to z0=1. Therefore successive settling times are at most (M−1) times 1,2,4,4. A binary seam vector cannot make its right apex hot: that apex only uses the five right entries. Hence a late hit necessarily satisfies **r−5 < 11(M−1)**. Unlike the progression-width obstruction, this bounds depth for a fixed right collar even if its common additive baseline g varies arbitrarily.

## Replay

```js
const D = a => a.slice(1).map((x,j) => Math.abs(x-a[j]));
const U = a => [a[0],...D(a)];
for (const [w, apices] of [
  [[6,5,7,3,3,2,4,3,2,9],[2,3]],
  [[6,5,7,3,3,2,4,8,3,3],[2,2]],
  [[4,5,7,3,3,3,2,3,4,5,1],[2,2]]
]) {
  const r=w.length-4;
  let z=D(w.slice(-6));
  for(let t=0;t<r-5;t++) z=U(z);
  let s=[1,2,4,...z], a=w;
  for(let t=0;t<r-4;t++) a=D(a);
  for(let t=0;t<=4;t++){
    if(String(a)!==String(s)) throw Error("seam");
    if(t<4 && (s[0]>1 || s[3]>1)) throw Error("early hit");
    if(t===4 && String([s[0],s[3]])!==String(apices)) throw Error("apex");
    a=D(a); s=D(s);
  }
}
```

The first two words have actual consecutive-prime realizations in the linked source. The third is an admissible integer template only. None concerns the prime-2 boundary.
