# One large-prime residue test chooses the longer complete cap-18 phase

The [one-ended fixed-shift horizon](https://github.com/eliottcassidy2000/math/blob/9eea37fb2d130a1a9016117c21fcf75a2858ecef/research/gilbreath-flat-horizon-three-level-first-missing-prime.md) leaves out the moving right strip. Restore it and consider **both** admissible phases of the [exact cap-18 lift](https://github.com/eliottcassidy2000/abstract-structures/blob/de1347ed7df6bc2edaca1b78a035e008ff91e66a/abstract-concepts/gilbreath-exact-cap-eighteen-four-phase-wheel-tariff.md), at a fixed positive half-gap translation a. Let p>463 be the least odd prime not dividing a.

The locally admissible maxima in the two phases always differ by **exactly four** flat marks. The nominal maxima and the exceptions are:

| p mod 8 | Phase 0 nominal L | Phase 4 nominal L | When the nominal winner loses eight marks |
|---|---:|---:|---|
| 1 | p−6 | p−2 | phase 4, a in {−11, −26, −52/3, −13} mod p |
| 3 | p−8 | p−4 | never |
| 5 | p−2 | p−6 | phase 0, a in {−35/4, −26, −20} mod p |
| 7 | p−4 | p−8 | never |

When the exception fires, the other phase takes over and the **best complete packet loses four**, not eight. This describes locally admissible lengths of this exact lift, not actual prime packets. The older minimum-shift results prescribe L and optimize a instead; they do not answer this fixed-a phase competition.

## A finite check covers all larger primes

Work in half-offsets. The head in phases 0 and 4 is respectively (0,0,2,9,17,17) or (0,2,2,9,17,17). It is followed by L flat marks of offset 35, then suffix (51,65,75,87,95) or (51,65,75,87,87). Their allowed L are respectively 3 and 7 mod 8. All primes q dividing a are safe by the offset alphabets in the cited phase note; q=2 is safe on odd starts. If q does not divide a, L≥q is impossible by the flat run alone.

For L<q put d=q−L. The flat run leaves the holes t=6−d,…,5 after subtracting 35 and scaling by a⁻¹. If d≥12 the eleven end marks cannot fill them. In the remaining cases the end marks have indices 0,…,5 and 6−d,…,10−d modulo q. An end mark of index j and half-offset b can fill hole t exactly when a=(35−b)/(j−t) mod q. For q>463 these rational lists intersect just as over Q. Their cross differences have no prime factor above 463, as checked below. For d≥3 their intersection is empty on either phase. For d=2 it is exactly the displayed lists. The d=1 lists are irrelevant because q and each allowed L are odd.

Therefore the larger primes q>p cannot obstruct an eligible L<p: their d is at least four by parity. At p, take the largest L of its chosen residue class below p. Only a nominal p−2 can fail. On failure the previous eligible L is p−10 and automatically passes. This proves the table. As a counts over allowed residues modulo p subject to all smaller odd primes dividing it, the winner reverses on precisely 4 out of p−1 residues in the first row and 3 out of p−1 in the third.

```js
const phases=[
 [[0,0,2,9,17,17],[51,65,75,87,95],[[-35,4],[-26,1],[-20,1]]],
 [[0,2,2,9,17,17],[51,65,75,87,87],[[-11,1],[-26,1],[-52,3],[-13,1]]]
];
const same=([a,b],[c,d])=>a*d===b*c;
function top(n){n=Math.abs(n);let u=1;for(let p=2;p<=n;p++)if(n%p===0){u=p;while(n%p===0)n/=p;}return u;}
for(const [h,r,D] of phases)for(let d=2;d<=11;d++){
 const E=[...h.map((b,j)=>[j,b]),...r.map((b,j)=>[6-d+j,b])];
 const rows=Array.from({length:d},(_,i)=>{
  const t=6-d+i;
  return E.filter(([j])=>j!==t).map(([j,b])=>[35-b,j-t]);
 });
 const all=rows.flat();
 for(const [a,b] of all)for(const [c,d] of all)
  if(top(a*d-b*c)>463)throw Error('comparison');
 const meet=rows.reduce((a,b)=>a.filter(x=>b.some(y=>same(x,y))));
 const expect=d===2?D:[];
 if(meet.some(x=>!expect.some(y=>same(x,y)))||
    expect.some(x=>!meet.some(y=>same(x,y))))throw Error('holes');
}
```

The local obstruction at p survives irrespective of how the gaps would be cleared, but passing the wheel does not make the whole packet consecutive or settle Gilbreath.
