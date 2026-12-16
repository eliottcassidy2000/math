# Cover every position near every Gilbreath midpoint with odd diagonals

The [large-prime CRT line-cover construction](https://github.com/eliottcassidy2000/abstract-structures/blob/6bc960dce0b4c489b8e31a448308d31fea227f53/abstract-concepts/gilbreath-repaired-midpoints-exact-large-prime-crt-cost.md) prices one named repaired probe per gap. Here we make **every integer in every true-midpoint window of a fixed radius R composite**, while the marked forms are simultaneously prime. The marks need not be consecutive; everything outside the windows is uncontrolled.

Use the two admissible cap-18 phases, with L marks at flat offset 70. In phase 0 take L≥59, L≡3 mod 8; in phase 4 take L≥55, L≡7 mod 8. Besides the ordinary admissibility wheel and parity, the number K of sufficiently large auxiliary primes required in the same generic model satisfies

```
L−1 ≤ K ≤ L−1 + 2 floor(R/2).
```

In particular the true midpoints and both of their immediate neighbors can all be certified composite at the same exact cost L−1. In the submodel below with A even and all even-offset window forms required to receive a large-prime divisor, K≥L for R≥36. That last statement does not count arbitrary small-prime sponsorship.

## The line that cannot touch a mark

Read the packet as marks x+2jA+C_j. Here every C_j is even. The midpoint and the R positions on each side are x+(2j+1)A+c with |c−(C_j+C_(j+1))/2|≤R. Take A even and x odd; every odd c gives an even integer, hence composite once x is large. For the even c use the address

```
k = j − c/2.
```

The entire fiber lies on the line s−c=2k+1 in coordinates (s,c) for x+sA+c. No mark lies on this line: every mark has even s and even c. At a fresh prime q buy the two congruences A≡−1 and x≡2k+1. They kill every form on this line. No mark vanishes modulo q if q exceeds all the finitely many absolute differences between its odd address s−c=2k+1 and the marks’ even addresses. One q works for the whole fiber; allocate distinct q to the occupied fibers.

For the L−1 flat gaps j=6,...,L+4, the full address interval is [−29−floor(R/2), L−31+floor(R/2)], of the stated size. Every end window is contained in it. For this last check it suffices to test R=0 and R=1: increasing R by two expands every nonempty end interval by one at each end, just as for the flat interval. For even midpoint offsets the R=0 interval is nonempty; for odd offsets the R=1 interval is nonempty, and its endpoints already fit inside the unchanged flat interval. Check the packet arrays below at the first allowed L: increasing L shifts the right end addresses and the right endpoint of the flat interval equally; left end addresses are unchanged. This is why extending all eleven end windows adds no cost.

```js
for (const [phase,L] of [[0,59],[4,55]]) {
  const C=(phase?[0,4,4,18,34,34]:[0,0,4,18,34,34]).concat(
    Array(L).fill(70),phase?[102,130,150,174,174]:[102,130,150,174,190]);
  for (let j=0; j+1<C.length; j++) for (const R of [0,1]) {
    const m=(C[j]+C[j+1])/2;
    const lo=j-Math.floor((m+R)/2), hi=j-Math.ceil((m-R)/2);
    if (lo<=hi && (lo < -29 || hi > L-31)) throw Error([phase,j,R]);
  }
}
```

The [admissible phase wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/de1347ed7df6bc2edaca1b78a035e008ff91e66a/abstract-concepts/gilbreath-exact-cap-eighteen-four-phase-wheel-tariff.md) protects the marked forms at the remaining small primes: impose A=0 there and choose x in an admissible residue, including odd x at 2. The finitely many congruences combine by CRT. The only forms required to be prime are the marked forms, whose linear parts (1,2j) are pairwise nonproportional; hence the same finite-complexity Green–Tao–Ziegler argument as in the one-probe note applies in this CRT class, with positive x,A arbitrarily large. All window positions then exceed their assigned divisors and lie strictly between their two marks. There is no requirement that R remain bounded across separately chosen finite packets; however this existence argument gives no useful bound on A relative to R.

## Obstructions and scope

For the stated large-prime cover lower bound, the true midpoints of the flat run have c=70 and odd s. Two of them cannot share a generic large auxiliary prime since their horizontal line contains marked forms. This forces L−1 such primes if these c=70 forms are required to be sponsored by large primes, as in the original line-cover model. Parity does not kill them in the chosen parity class.

At R≥36, the flat windows contain three rows c=34,70,102. Each row has the same L−1 possible odd addresses s and its horizontal line is forbidden by a mark. If K=L−1 and each of the three rows must be sponsored by large primes, each line must hit one probe in each row. Write its slope-coordinate as s=a_i+b_i c. At all three distinct c the multiset of values is the same set, hence the polynomial Σ_i(a_i+b_i c)^2 takes the same value three times. It is constant, so Σ_i b_i²=0. But b_i=0 would give a constant s on that line, which cannot sponsor two probes with distinct c. Thus at least one extra prime is necessary. This geometric obstruction already holds for arbitrary real lines representable as s=a_i+b_i c.

This extends probes to full strips of any prescribed finite radius, but it does not cover the whole A-dependent gap. A fixed collection of primes cannot certify all integers in an interval of length at least their product: a full period includes a coprime residue. Accordingly the construction supplies no counterexample to Gilbreath and does not prove consecutiveness of the marked primes.
