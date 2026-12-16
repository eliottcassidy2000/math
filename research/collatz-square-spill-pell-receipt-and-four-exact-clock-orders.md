# Exact Pell clocks for square-preserving Collatz spill receipts

This continues the [square-gap test at the optimal 53-step word](https://github.com/eliottcassidy2000/math/blob/2d38e17f6c843ef434e8012f6ad4bb6b98aab022/research/collatz-first-spill-square-gap-and-opposite-rails.md). Fix k and a candidate fresh rival word of L shortcuts with H odd steps. The inverse receipt on its marked cylinder has slope in m equal to 2^(L−1)3^(2k−H). Set m=r² and also demand R+b=z² for a chosen fixed shift b of the rival.

Write the rational affine formula as z²=(A r²+C)/B, A,B positive integers and C integer. Then X=Bz and Y=f r reduce it to
```
X²−dY²=N,     AB=d f²,     N=BC,     d∈{1,2,3,6}.
```
This retains the physical checks B|X, f|Y and the marked reverse-word, seam and parity congruences on r. The latter are finite congruences modulo some M (a guard on m=r² is also a congruence on r). All can be tested on (X,Y) modulo lcm(B,fM). The strict smaller-source comparison R<8^k r²−5 is an affine inequality in r², so it is eventually true or eventually false, with the equality of slopes decided by the intercept. For d=1 and N≠0 the exact test is finite factor pairs of N; N=0 is an aligned-square line. For d>1, N=0 has no positive root solution.

For d>1 and N≠0, take the norm-one unit ε respectively 3+2√2, 2+√3, or 5+2√6. Every solution with α=X+Y√d>0 belongs to an orbit with a representative in [√|N|, ε√|N|). Indeed multiply α by an integral power of ε to enter that range, which preserves integral coordinates and norm. Both coordinates of every representative are explicitly bounded since the conjugate equals N/α. On each finite representative orbit, the positive tail lies in a finite union of exact unit-index progressions under the guards; multiplication by ε is an invertible integer matrix of determinant one. In an eventually feasible nonsquare branch, a single surviving positive orbit phase thus gives infinitely many exact square-parameter/shifted-square rival receipts. This does **not** assert that a surviving phase exists for a given word, or settle the union over all words.

## The marked Pell returns differ from the scalar 9/8 returns

For p not dividing 2d let r₀ be the order of ε modulo p in Z[√d]. The entries below give r₀ at the four odd clocks:
```
d          11    19    41    641
2          12    20     5    320
3          10     5    14    642
6           3    18    42    642
```
Every order at p^a is exactly r₀·p^(a−1). Check the table by iterating the two coordinates (u,v) of ε^j. At the tabulated first return, u≡1 mod p² and v/p has nonzero residue modulo p in all twelve entries. Thus ε^r₀=1+pη with η nonzero in the ring modulo p. Binomial iteration raises the exact depth by one when raising to p, and a prime-to-p exponent does not change that depth, proving the lift law.

A solution vector whose two coordinates are not both divisible by p has exactly this full period, not just an upper bound. If d is nonsquare mod p then the primitive element X+Y√d is a unit in the unramified ring, so cancel it. If d is square mod p, lift the two distinct roots of d; at least one component of the primitive vector is a unit. A return forces ε^j to be 1 in that component, and its norm one forces 1 in the other. If the vector has a common p^g factor, its phase at precision p^a simply uses precision p^(max(a−g,0)). CRT combines the four clocks by least common multiple.

Thus 41 and 641, which both have scalar period five for 9/8, have different primitive square-receipt periods in **every** Pell sector above. In particular the d=2 sector retains five at 41 and needs 320 at 641; d=3 and d=6 need 642 at 641. The periodic object is a marked two-coordinate root, not an orbit point of Collatz or a residue of a multiplication table.

```js
const means=[[2,3,2,12,20,5,320],[3,2,1,10,5,14,642],[6,5,2,3,18,42,642]];
for(const [d,u,v,...rs] of means)for(const [i,p]of [11,19,41,641].entries()){
 const D=BigInt(d),U=BigInt(u),V=BigInt(v),P=BigInt(p),Q=P*P;
 let a=1n,b=0n,k=0;
 do{[a,b]=[(a*U+b*D*V)%Q,(a*V+b*U)%Q];k++}while(a%P!==1n||b%P!==0n);
 if(k!==rs[i]||a!==1n||b===0n)throw Error("clock");
}
```
