# A genuine p-periodic clock can hide a denominator-two pole on exactly p−1 phases

Extend the [three-phase mass restriction](https://github.com/eliottcassidy2000/abstract-structures/blob/22a45652e2df51f45fb0eab2d7c4e41b067d5508/abstract-concepts/periodic-dark-poles-mixed-phase-gcd-compression.md) and separate it from the [strictly hyperbolic locked-phase bound](https://github.com/eliottcassidy2000/math/blob/876e9e925be1edbbc121edea5817bd5f29c3b4e8/research/tournament-clock-locked-phase-sharp-band-edge-distinction.md). Let p≥2 be the *least* period of positive masses. For a pole at which the period transfer has trace zero (oscillation denominator two), at most **p−1** phases can have Dirichlet zeros. This is sharp for every p≥2. In particular a dark pole with marks in all phases of a genuinely periodic clock must have oscillation denominator at least three if a repeated phase is marked: even a locked solution cannot have all adjacent phases zero.

Use x_0=0, x_1=1 and x_(j+1)=a_j x_j−x_(j−1), a_j=2−λm_j. Write A(a)=[[a,−1],[1,0]], J=A(0). A trace-zero period transfer squares to −I by Cayley–Hamilton. Thus the zeros repeat with period 2p, and no two zeros can be p apart: that would make the real Dirichlet line invariant under a real trace-zero determinant-one matrix, whose eigenvalues are ±i. No zeros can be adjacent either. Consequently marking every phase would give p zeros on the cyclic 2p sites, so they would have to alternate.

* If p is even, alternating zeros visit only half the residue classes mod p.
* If p is odd, alternating zeros visit every class, but an interval (j−1,j+1) between alternating zeros makes a_j=0. Its middle sites visit every phase mod p. Thus the mass profile is constant, contradicting least period p≥2.

## Sharp positive profiles at λ=1

All profiles below use a_j<2, so m_j=2−a_j is positive, and the indicated period is their least period.

* **Even p≥4.** Put a=0^(p−3),s,s,s with s=(−1)^(p/2). The last three transfers satisfy A(s)^3=−s I, giving period transfer −s J^(p−3), of trace zero. The zeros in [0,2p) are the even sites 0,2,…,p−2 and the odd sites p+1,p+3,…,2p−3. Indeed the initial zero coefficients give the alternating zero run up to x_(p−2); the three equal coefficients make x_(p+1)=0 and leave x_p and x_(p−1) nonzero. The next zero-coefficient run continues that shifted parity until x_(2p−3). These are p−1 zeros, all in different phases. For p=2 use a=(−1,−2); its trace is a_1 a_2−2=0 and phase zero occurs.
* **Odd p≥3.** Put a=0^(p−3),c,0,−c for any 0<|c|<2. Here A(−c) J A(c)=−J, giving period transfer −J^(p−2), again of trace zero. The zeros in [0,2p) are all even sites except p−1: the zero-coefficient run reaches x_(p−3)=0, the last three coefficients create a gap of length four, and the next zero-coefficient run continues the even zero pattern. They give p−1 phases.

For either family one obtains an arbitrarily long dark bank by marking the zero positions and ending the segment at a zero. This construction is a one-dimensional spectral model, not a claim about absolute shtukas.

## Exact check for the odd four-gap profile

Suppose an odd clock attains p−1 marked phases with a single gap of length four in one 2p cycle of zeros; all other gaps are two (the gap excess is exactly two). Rotate to place that gap from p−3 to p+1. The middle sites of the two-gaps occupy p−2 distinct residues mod p, so their coefficients vanish. Only a_(p−2),a_p are free. Starting the gap with x_(p−3)=0 and x_(p−2)=u≠0, the next three values are a_(p−2)u, −u, and −(a_(p−2)+a_p)u. Therefore exactly the displayed opposite-sign pair closes the gap without an intermediate zero. This is a classification of the single-four-gap branch, not an assumption that every maximizing profile has that gap type.

```js
for(let p=2;p<=200;p++){
 const s=(-1)**Math.floor(p/2);
 const a=p===2?[-1,-2]:Array(p-3).fill(0).concat(p%2?[1,0,-1]:[s,s,s]);
 let x=0,y=1;const z=new Set([0]);
 for(let j=1;j<=2*p;j++){[x,y]=[y,a[(j-1)%p]*y-x];if(!x)z.add(j%p);}
 if(x!==0||y!==-1||z.size!==p-1)throw Error('clock '+p);
 if(Array.from({length:p-1},(_,i)=>i+1).some(d=>p%d===0&&a.every((v,i)=>v===a[i%d])))throw Error('least period');
}
```
