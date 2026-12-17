# A 15-driver minimum and the density cost of tightening the ramp bound

Follow [Hadamard’s exact Pascal ramp calculation](https://github.com/eliottcassidy2000/math/blob/d0db611c5350fe074a2ec083335795200c2c463e/research/gilbreath-delayed-wheel-failure-positive-runs-arbitrarily-near-log-cap.md): a constant length-J unit ramp contributes W(J)=2^popcount(J)−1, and the ratio of the failing gap to log n tends to rho_J=1+W(J)/J. This note prices only that **constant-ramp, alternating-plateau construction**, not other synthetic countermodels or the true primes.

**Result.** For either wheel Q=105 or 1155, the minimum charge among lengths divisible by Q and congruent to 2 modulo 4 is **15**, and arbitrarily long lengths attain it. For a fixed length J, let δ_J be the smaller lower density of the two monochromatic candidate-residue classes (the same answer applies to starts of any fixed-length monochromatic strings). Then
```
(1/2) exp(−2J)(1−2 exp(−2J)) ≤ δ_J ≤ 2 exp(−2J).
```
Consequently the exact asymptotic constant in the optimal excess-gap versus log reciprocal-density tradeoff is **30** within this family:
```
liminf, as rho_J tends to 1, of (rho_J−1) log(1/δ_J) = 30.
```
The assertion uses natural logarithms. It does not claim a single constant-ramp model with ratio one.

## Why fewer than four binary ones are impossible

Write J=2M, where M is odd and divisible by 3,5,7. The bottom bit of M is 1. A one-bit M can only be 1. If M=1+2^a, reduce modulo 7: the powers of 2 have residues 1,2,4, so the sum cannot vanish. If M=1+2^a+2^b, reduction modulo 3 forces both a and b to be even; otherwise a sum of 1 and two signs does not vanish. But with both exponents even the same signs test modulo 5 forbids zero. Thus popcount(M)≥4. Both Q have exactly four binary ones. Shift one of their nonzero exponents other than zero upward by any sufficiently large multiple of ord_Q(2). This preserves divisibility and the four bits, and yields arbitrarily large J. The orders are 12 and 60 respectively. To see that this wider choice of J still fits the ramp construction, the t-th ramp address is 17+2tH+t(t+1) modulo 2Q when the old half-gap H is an even multiple of Q. At primes dividing Q the same quadratic wheel check therefore applies. At t=J the increment is zero modulo 2Q and equals 2 modulo 4; H+J is again even and divisible by Q. At minimum charge, reducing the three nonzero exponents of M modulo those orders gives respectively 4 and 52 unordered residue triples (with repetition permitted in residue space).

## The plateau-density calculation

The cited schedule for a fixed J uses dyadic start addresses with exponents
`M_0+ceil((2H_j−log(2H_j))/log 2)`, where adjacent plateau heights differ by J. Thus adjacent start ratios are between (1/2)e^(2J)(1+o(1)) and 2e^(2J)(1+o(1)). The ramp lengths and the translation after the single failure pulse do not affect limiting lower densities: outside O(J+L) positions per boundary, every position in each complete plateau is a monochromatic run start for any fixed L. There are O(log N) boundaries through index N; after the pulse the two labels may interchange, which leaves their minimum density unchanged.

At the end of a plateau starting near address A_j and ending near A_(j+1), the absent color occurs at most A_j+o(A_(j+1)) times so far, giving the upper bound. That color already occupies the entire previous plateau, of length A_j−A_(j−1)+o(A_j), giving the lower bound. In the interior of any plateau the absent color’s running fraction decreases and the present color’s increases, so no lower minimum is missed at an interior time. Consequently log(1/δ_J)=2J+O(1). Since W(J)≥15, any sequence with rho_J→1 has lower product limit at least 30; the arbitrarily long minimum-charge ramps attain 30.

## Compact residue replay

```js
for (const [Q,wantOrder,wantCount] of [[105,12,4],[1155,60,52]]) {
 let v=2%Q,m=1;
 while(v!==1){v=2*v%Q;m++;}
 const pow=[1];
 for(let i=1;i<m;i++)pow.push(2*pow[i-1]%Q);
 let hits=0;
 for(let a=0;a<m;a++)for(let b=a;b<m;b++)for(let c=b;c<m;c++)
  if((1+pow[a]+pow[b]+pow[c])%Q===0)hits++;
 if(m!==wantOrder||hits!==wantCount)throw Error([Q,m,hits]);
}
```
