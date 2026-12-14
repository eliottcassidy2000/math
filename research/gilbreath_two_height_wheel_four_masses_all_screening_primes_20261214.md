# The four cheap-rib period masses persist on larger wheels

[The four-exception theorem for {5,7}](https://github.com/eliottcassidy2000/math/blob/fb05a9995cf9fa03050adc273cded924547c134a/research/gilbreath_affine_two_height_paired_toll_four_wheel_exceptions_20261214.md) extends to **every finite wheel of primes at least 5 containing 5 and 7**, with a simple quantitative length condition. Retain its assumptions that the dyadic width is N, the half-gaps are in m{a,a+d}, and both normalized driver totals are at most a+2d. Assume the screening primes do not divide m, and 5 and 7 do not divide d. Additional screening primes may divide d. Write W for the squarefree product of the wheel, P for its largest prime. For

    N ≥ max(32, 4(P−1)),

there exists a same-class interior tape avoiding the wheel with both budgets if and only if **one** of the four masses a, a+d, 2a+d, 4a+d is divisible by W. It is not enough that each prime divides some mass chosen independently. This is a wheel-model theorem, not an existence claim for consecutive primes.

## The periodic mass survives even when the tape is not periodic

Use the [three-toll atlas](https://github.com/eliottcassidy2000/math/blob/1f1cec969440c1d4b35105c68fb8c516a7c881d7/research/gilbreath_dyadic_paired_three_toll_binary_wheel_20261214.md). In its notation a mask S describes b_i=1−XOR_{s∈S}[s subset of i]. Atlas masks have at most two named address bits. They are closed under fixing either bit to 0 or 1 (by substituting in the constant, linear, and indicated quadratic masks). Thus every aligned 32-site block, not just the first, is a width-32 atlas word. A subblock of any wheel-avoiding tape also avoids the wheel.

The masks surviving at width 32 in the four (a/d mod 5,a/d mod 7) rows are, in numerical mask notation:

- (0,0): [0] only, giving constant b=0.
- (4,6): empty only, giving constant b=1.
- (1,5): [0,1,3] or [0,2,3], each with exactly one high gap per aligned four.
- (2,3): [1], [0,1], [2], [0,2], or [0,1,b] for b=2,4,8,16, each with exactly two high gaps per aligned four. Here b is a mask label, not a bit value.

These facts follow from the original width-32 enumeration; the replay below checks the lists and the aligned-block statement. Consequently, at any width divisible by 32, each surviving tape has a well-defined mass on aligned four-gap blocks: respectively 4a,4(a+d),4a+d,4a+2d. The last row may switch its alternating phase across blocks; one cannot prove the additional wheel result by simply assuming the whole tape repeats.

If p in the enlarged wheel does not divide this block mass, the positions after 0,1,…,p−1 aligned blocks occupy every residue mod p, independent of the starting phase (2m is invertible). The length assumption supplies all those positions. Because p is odd, divisibility of the block mass is equivalent to divisibility of its corresponding primitive mass above. Conversely, the constant words, period-two alternating word, and period-four single-high word supply exactly the four primitive periods. Every screened prime p≥5 sees a period with at most four residues; if its mass vanishes mod p, choose a starting phase avoiding these residues. Join phases by CRT. The same period works at every allowed dyadic width.

**Optional prime 3.** With 3 absent from m, the same conclusion extends to a wheel containing 3 except that the period-four row also requires 3|d. Otherwise 4a+d=0 mod 3 implies a≠0, and its three low steps (one high step is 0 mod 3) visit all three residues. Constant and period-two witnesses have length at most two and are unaffected.

Thus for fixed a,d,m the paired cheap regime cannot persist to unbounded prime-run widths: choose a further missing prime p not dividing any of the four masses. This conclusion requires the exact two-height hypothesis and both budgets. It says nothing about a wall path choosing the cheaper side.

Archive ideas: [dyadic repetition and its wheel phases](https://github.com/eliottcassidy2000/abstract-structures/blob/3c46bf3db9e3676235a6bc0f1d0b418f11618858/abstract-concepts/dyadic-repetition-bilateral-toll-wheel-phases.md) separates block mass from within-block visits; [sealed geometric cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/017977c9a5d7a27bacc8ad41459dec96bdbca389/concepts/guarded-computation/disjoint-input-cones-sealed-cuts.md) separates local markers from the invariant that survives gluing. The three-toll atlas supplies the exact admissible local states.

## Replay

```js
function atlas(n) {
  const T=[[],[0]];
  for(let a=1;a<n;a*=2) {
    T.push([a],[0,a]);
    for(let b=2*a;b<n;b*=2) T.push([0,a,b],[0,a,a+b],[0,b,a+b]);
  }
  return T;
}
function keep(n,p,r,S) {
  let z=0, seen=new Set([0]);
  for(let i=0;i<n;i++) {
    let bit=0;
    for(const x of S) if((i&x)===x) bit^=1;
    z=(z+r+1-bit)%p; seen.add(z);
    if(seen.size===p)return false;
  }
  return true;
}
const tests=[
 [0,0,0,[[0]]], [4,6,4,[[]]], [1,5,1,[[0,1,3],[0,2,3]]],
 [2,3,2,[[1],[0,1],[2],[0,2],[0,1,2],[0,1,4],[0,1,8],[0,1,16]]]
];
for(const [r,s,count,want] of tests){
 const names=l=>l.map(String).sort().join(";");
 const got=atlas(32).filter(S=>keep(32,5,r,S)&&keep(32,7,s,S));
 if(names(got)!==names(want))throw Error("32 list");
 for(const S of got)for(let i=0;i<32;i+=4){
  let high=0;
  for(let j=i;j<i+4;j++)high+=1-S.reduce((b,x)=>b^+((j&x)===x),0);
  if(high!==count)throw Error("block mass");
 }
}

```
