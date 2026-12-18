# Simultaneous Pell rows at one prime: an exact common-coordinate cutoff

[Riemann’s singular-row result](https://github.com/eliottcassidy2000/math/blob/4d2a6cab05fa1e87b813a187758c3831e00c9f82/research/collatz-pell-singular-padic-coset-and-finite-joint-cutoff.md) makes the Pell coordinate a full p-adic ball on a fixed compatible exponent class. Across distinct primes one may combine digits by CRT. **At the same prime**, a second marked row has to use the *same* Pell coordinate. Separate yes/no square tests can all pass while the shared test fails at a later, sharp depth.

## Reduction to a single affine square bank

Fix an odd prime p. The source coordinate z (u or v, according to which companion is a unit) ranges over z₀+p^s Z_p. All rows can be written A_i z²+B_i with integral coefficients, using the same choice of z and the norm identity. Put x=z².

- If v_p(z₀)=t<s, x fills the whole ball with center z₀² and depth s+t. No further constraint on x is needed.
- If v_p(z₀)≥s, x is exactly the set of squares in p^(2s) Z_p. Start with that ball and add the row x itself to the square bank.

Thus it is enough to test a ball B=x₀+p^D Z_p and finitely many affine square rows. Check constant rows separately. Write every nonconstant row as A_i(x−α_i). For a root α_i outside B, v_p(x−α_i) and its leading unit are constant on B. Check that row at x₀ and discard it if it passes. Retain repeated roots with all their original slopes.

Let
```
N = max(D, 1+max v_p(alpha_i-alpha_j) over distinct retained roots).
```
For no distinct root pair take N=D. **Exact finite test:** a candidate x mod p^N in B must make each retained row a square modulo p^(N+v_p(A_i)). Joint p-adic solvability is equivalent to existence of such a candidate.

If the candidate class contains no root, every valuation and leading unit is known at that precision; all lifts of it work. If it contains a root, it contains at most one *distinct* root. Set x exactly equal to that root; every row based there becomes zero, while all other rows keep the same valuation and leading unit. Conversely an exact solution gives a finite candidate. The p-power cutoff on each row includes its slope valuation, which is why no additional digit is needed for a root collision in just one row.

The depth bound also shows how to avoid enumerating p^N candidates: traverse only the residue tree of the retained roots. In a child with no roots, all remaining tests are already constant. At an internal depth j, for any proposed next digit d not shared by a live root, each live row has valuation v_p(A_i)+j and its leading unit is that of A_i times d−digit(α_i). Thus an empty child needs only quadratic character checks at that one digit. The occupied prefixes are at most the number of distinct roots times (N−D+1). This is an exact local graph of root neighborhoods, not independent tests of the rows.

## A sharp failure on a genuine Pell clock

Use p=7 on e≡0 mod 8. The unit eps=5+2 sqrt(6) has order 8 mod 7, and
```
eps^8 = 46099201 + 18819920 sqrt(6).
```
Its first nontrivial 7-adic depth is 2, even though the order mod 7 is prime to 7. Taking z=v, its companion u is a unit, z₀=1, and x=v² fills 1+49 Z_7.

Test two rows x−1 and 1+7³−x. Each individually passes (use its own zero), and x=1 passes both modulo 7³. They fail jointly modulo 7⁴. Their sum is 7³; over Z_7 the valuation of a nonzero sum of two squares is even because −1 is nonsquare and equal lowest even valuations cannot cancel. The same obstruction applies modulo 7⁴ by lifting any proposed residues of the two square roots. The distinct roots have distance valuation 3, so this realizes the exact N=4. Replacing the exponent 3 by any odd h≥D gives examples with necessary depth h+1.

This extends the [mod-order CRT peeling](https://github.com/eliottcassidy2000/math/blob/fe5c84316eb8327e793ade8101facff1669addf9/research/collatz-width86-pell-exact-joint-crt-peeling-316-rows.md) only as a validation rule for a proposed fixed phase with multiple marks at a single prime. For a finite bank, once the common phase has been fixed and each whole same-prime group passes, the usual CRT still combines the separate primes' requested precision digits. It does not show any actual width-86 tape has such a group, produce integral squares, or close a prefix.


## Exact joint density, including isolated solutions

The local single-row densities in [Shannon's CRT-thinning note](https://github.com/eliottcassidy2000/abstract-structures/blob/b6a869318d321d37f3552c77ab9fe62b860a1f32/abstract-concepts/collatz-pell-local-square-density-and-crt-thinning.md) do not multiply for rows at the same prime. The root tree above yields joint density exactly. If the original z-ball does not contain zero, its normalized Haar measure maps to normalized Haar on B: squaring is bijective at every translated digit level after dividing by the fixed valuation and its unit derivative.

At depth N, a successful root-free class contributes its entire normalized mass. A class with a root alpha contributes zero if a nonsingular row fails. Otherwise consider the slopes of the rows having that root. If their ratios are not all squares in Q_p, their only common success in the class is x=alpha, of measure zero. If all slope ratios are squares, the group has the same successful set as a single representative row, and its conditional density inside the class is
```
p/(2(p+1))  if N+v_p(A) is even;
1/(2(p+1))  if N+v_p(A) is odd.
```
This is the sum of the even-valuation shells, with half their units accepted on each shell. All depth-N classes have normalized mass p^(D−N). The formula therefore uses finitely many contribution types, exactly, even if rows have coinciding roots.

For a z-ball centered at zero, partition z by valuation m≥s. A shell has weight (1−1/p)p^(s−m); its squared image is uniform on the (p−1)/2 depth-(2m+1) balls with leading square units. Apply the same finite rule to those balls. Beyond the largest m for which v_p(A_i)+2m ≤ v_p(B_i) for a row with nonzero intercept, each such row has the fixed leading term of B_i. A row with zero intercept instead only asks whether A_i is a square, independently of nonzero z. Thus the remaining shell tail is geometric with either all or no shells accepted. This gives an exact rational joint density on the original z-ball.

For example on the actual p=7 noncentered ball of depth 2 above, the two rows x−1 and 3(x−1) each accept 7/16 of the ball. Their intersection is the singleton x=1 because 3 is nonsquare, so the joint phase is feasible but has Haar weight zero. This warning applies solely to same-prime rows; after grouping them, the local joint densities multiply across distinct primes for the finite CRT measure.

## Exact replay of the sharp example

```js
let a=1n,b=0n,first=0;
for(let i=1;i<=8;i++){[a,b]=[5n*a+12n*b,2n*a+5n*b];if(!first&&a%7n===1n&&b%7n===0n)first=i;}
if(first!==8||(a-1n)%49n||b%49n||b%343n===0n)throw Error([first,a.toString(),b.toString()]);
for(const k of [3,4]){
 const m=7**k,Q=new Set(Array.from({length:m},(_,x)=>x*x%m));
 const solutions=[];
 for(let x=1;x<m;x+=49)if(Q.has((x-1)%m)&&Q.has(((1+7**3-x)%m+m)%m))solutions.push(x);
 if(solutions.join()!==(k===3?"1":""))throw Error([k,solutions]);
}
```
