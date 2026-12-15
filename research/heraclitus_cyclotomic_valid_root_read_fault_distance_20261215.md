# Fault protection from additional valid integer-root reads

[The point-value quotient](https://github.com/eliottcassidy2000/math/blob/66f66039a245dc563c106281c8c4c63327582de8/research/heraclitus_cyclotomic_integer_point_observability_and_ghost_20261215.md) is visible to selected integer-root evaluations of a given cyclic chart. This asks the follow-up from Hardy's [root-read comparison with shortened Golay](https://github.com/eliottcassidy2000/math/blob/fca56c68bcbd9e03602ca23a8a019240cc39e646/research/tournament-shuffle-golay-three-error-sharp-parity-bank.md): can additional **valid substitutions**, rather than arbitrary outer-code symbols, protect the very same quotient? Yes in the order-nine mod-27 fixture, with sharp fixed budgets. For all odd primes the full valid-point code has an exact distance formula.

## Exact full-bank distance over an odd prime

Let R=(Z/p^n)[T]/(T^(p^a)−1), with p odd, a,n≥1. Put s=max(1,n−a), L=n−s, so all distinct valid roots are t=1+p^s u, u mod p^L. Write w_j=sj+v_p(j!), and let k count j<p^a with w_j<n. Always k≤p^L since s·p^L≥s+L=n. Evaluation gives an additive code of length p^L over Z/p^n after passing to the point-visible quotient.

The minimum Hamming weight of any nonzero word is already attained in its subcode killed by p: multiply a nonzero word by the largest power of p that keeps it nonzero, which cannot increase the support. By the monic Newton basis, that top-digit subcode has basis of response functions
```
u ↦ unit_j · binom(u,j) mod p,    0≤j<k.
```
Indeed multiply the j-th Newton coefficient by p^(n−1−w_j); the value is p^(n−1) times the displayed function, and the known triangular point matrix proves independence. Writing j_i,u_i for the base-p digits of j,u, Lucas turns each basis function into the product of binom(u_i,j_i). Thus the full fixed point bank has exact minimum distance
```
min_{0≤j<k} ∏_{i=0}^{L−1} (p−j_i).
```
Proof of the lower bound without a code classification: order digit monomials lexicographically from the highest digit. A nonzero combination with numerical largest index j has leading monomial exponent j. For a fixed tuple of the lower variables on which its leading coefficient in the highest digit is nonzero, at least p−j_(L−1) values of the highest digit give a nonzero output, by the polynomial root bound. Induct on the remaining variables to get the product. The basis function for that one j has precisely this weight, giving sharpness. This is a distance among *visible point-value classes*. The independently hidden Fourier row still evaluates to zero everywhere, so fault protection never improves its observability.

## Order nine, modulo 27: all fixed budgets through one wrong read

Here p=3, a=2, n=3, s=1, k=3. The nine permissible roots are 1+3u with u mod 9. All point values have a unique effective presentation
```
h(u)=b₀+3 b₁u+9 b₂u² mod 27,
 b₀ mod 27, b₁ mod 9, b₂ mod 3.
```
This follows by conversion from the first three Newton terms; every later Newton term vanishes on the whole root set. The p-torsion subcode contains indicators of each residue class u mod 3, scaled by 9 (all quadratics over F₃ are present). Thus to correct e known erasures, a fixed bank needs ≥e+1 roots from each of the three classes; to correct one wrong reply it needs ≥3 in each. These count **distinct** substitutions. Conversely if b₁ is divisible by 3 the word is constant on each class; a nonzero word in this case occupies at least one whole class. If b₁ is a unit mod 3, values at the three lifts of a class differ by nonzero multiples of 9, so at most one member of a class is zero. This proves:
- Three roots (one per class) read the whole quotient without error.
- Six roots (two per class) correct one erasure.
- Nine roots (all three per class) correct two erasures or one wrong reply.
- No distinct bank corrects three erasures or one wrong plus one erasure, since even the full bank has a distance-three word.

The lower bounds use legal point substitutions, not arbitrary binary or outer code symbols. For example t=1,4,7 and an added t=10 protect none of the classes other than u≡0 from erasure. The finite comparison is about the cyclotomic test fixture and says nothing about which reads the released Project 11 source permits.

## Replay

Enumerate all 729 parameter triples. On the consecutive roots 1,4,7,... the 3-, 6-, and 9-substitution banks have minimum distances 1,2,3, respectively. The full-root distance formula reduces to the same value 3 by taking j=2 in digits length two.
