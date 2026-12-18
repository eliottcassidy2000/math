# At most 61 consecutive gaps in the marked depth-six affine family through 4×10^18

Using the [signed partial-block census and exact lift](https://github.com/eliottcassidy2000/math/blob/9580fb33b64394c1b36fc82692a2ee3d1e176337/research/gilbreath-affine-cap1476-no-66-gaps-through-4e18.md), all 62-gap patterns in the same family can now be excluded. This uses the same published physical gap cap 1476 and covers both drift signs, with both prime endpoints at most 4×10^18. Neither 61-gap attainment nor a bound for nonaffine runs is implied.

At 64 gaps, the local census has 21 increasing and 21 decreasing shapes; the lifts are all empty by prime 197. At 62 gaps it has 34 increasing and 33 decreasing shapes. Screening starts through p=211 leaves exactly one pair of shape and start:
    (a,u,v,mask) = (−90,1308,1362,232)
    A = 1384232184447536653.
For this pair the integer offset 28698 is a prescribed endpoint. It gives
    1384232184447565351 = 263 × 5263240245047777.
Thus the last candidate fails even endpoint primality. The seven full blocks in any 62-gap word with even nonzero drift alone have span at least 8(2+4+⋯+14)=448. Starts at or below 220 have span at most 653−211=442 in their first 72 consecutive gaps, hence cannot supply a 62-gap word either.

To replay, use the two function definitions and helpers in the linked certificate, with the following driver in place of its length loop. No strong pseudoprime test is needed.

~~~js
for (const [L, E, F] of [[64,21,21],[62,34,33]]) {
  const B=census(L,1), C=census(L,-1);
  if (B.length!==E || C.length!==F) throw Error("local shape count");
  const out=[];
  for (const t of [...B,...C]) {
    const r=lift(t,L,false);
    for (const A of r.S) out.push([t,A]);
  }
  const wanted=L===62?[[[-90,1308,1362,232],"1384232184447536653"]]:[];
  if (JSON.stringify(out)!==JSON.stringify(wanted)) throw Error("lift");
  for (const [[a,u,v,m],A] of out) {
    let off=0;
    const E=[0];
    for (let j=0;j<L;j++) E.push(off+=((m>>(j&7)&1)?v:u)+a*(j>>3));
    if (!E.includes(28698) || (BigInt(A)+28698n)%263n) throw Error("last endpoint");
  }
}
~~~
