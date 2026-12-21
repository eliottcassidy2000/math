# A small positive intercept can change the continuous Collatz envelope exponent

[The integer-cylinder proof at zero intercept](https://github.com/eliottcassidy2000/math/blob/2a269f1a6538acb7e5bd3afa8ae3d7cdc0596aa5/research/heraclitus-collatz-zero-intercept-cylinder-ballot-prefactor.md) does not extend verbatim to the continuous marked envelope. In fact, for **every 0<b≤1/13** and λ>0, the survival mass of that envelope is Ω(0.97^t), which is slower decay than the multiplicative rate ρ≈0.965906553. This is an obstruction for the actual two-coordinate envelope, not merely its scalar upper majorant.

Write the exact second coordinate as x/b with x=bA+B. It starts at x=b and follows E(x)=x/2 and O(x)=(3x+1)/2 exactly. If x>b then the marked envelope cannot certify. Start with one O so x>b. Now concatenate blocks O^o E^e with o=1,…,6 and 1≤e≤E_o, where
```
(E_1,E_2,E_3,E_4,E_5,E_6)=(3,4,5,5,6,7).
```
These are the floor values of log₂(14(3/2)^o−13). Indeed,
```
O^o(b) = (1+b)(3/2)^o−1 ≥ 2^e b
```
for 0<b≤1/13 by evaluating the ratio O^o(b)/b at 1/13, where it is smallest. A block starting strictly above b therefore ends strictly above b as well. Its interim odd steps increase, and the interim even steps are no smaller than the endpoint. Thus every selected word survives at every prefix, with strict inequality even at b=1/13.

Since each block has one nonempty odd run followed by a nonempty even run, concatenations have unique parsing. The numbers a_n of full concatenations of length n satisfy the renewal recurrence with length coefficients
```
(c_2,…,c_13)=(1,2,3,3,4,4,4,3,2,2,1,1).
```
At R=97/50, the sum Σ c_j R^(−j) is greater than 1: clearing 97^13 leaves positive difference 436813926632542056763523. Every n≥2 has a concatenation since lengths 2 and 3 are allowed. Induction starting at n=2,…,14 therefore gives a_n≥c R^n for some c>0. The leading O then gives fair-bit survival mass at least a_(t−1)/2^t=Ω((97/100)^t). Finally ρ≤ρ(1/2)=(1+√3)/(2√2)<97/100.

The two conclusions concern different certificates. Coordinate x preserves a renewable interval under contracting words, which is invisible to the multiplier alone. The integer-cylinder argument instead gets to charge a finite set of small residue representatives at each depth. No claim about an individual positive integer, or the sharp continuous intercept, follows.
