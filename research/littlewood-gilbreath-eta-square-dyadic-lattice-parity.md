# Which residue lattices let the eta square see parity at every depth?

The [marked-lattice rounding decoder](https://github.com/eliottcassidy2000/math/blob/e92fa6c88ca981aca68856697caf3e7888851c5a/research/gilbreath-eta-square-variation-binomial-decoder.md) recovers a shallow original row if the curvature error is within half a lattice step. For normalized parity there is a separate exact dyadic test, with no bound at all on curvature, spans, or depth.

Let x_i be odd primes greater than 3 in one residue class a mod an even b. Put y_i=(x_i−a)/b, Q(x)=(x²−1)/24, and let D be adjacent absolute differences. For t≥1,
```
(12/b) D^t Q(x) = D^t z,    z_i=(x_i²−a²)/(2b)=a y_i+(b/2)y_i².
```
The left-hand quantity is always an integer: constants disappear at the first fold, and the positive scaling commutes with it. As y²≡y mod 2,
```
(12/b) D^t Q(x) ≡ (1+b/2) (D^t x/b)  mod 2.
```
This uses the exact [Pascal-XOR reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-overlapping-pascal-hot-runs-prime-logarithmic-cap.md) since |u−v|≡u+v mod 2. Hence if 4 divides b, eta-square rows read the original normalized parity at *every* positive depth without endpoint magnitudes. In a marked-lattice rounding scheme at shallow depths, if that bit is separately available then the single cell can be rounded within the specified coset of 2bZ, doubling its tolerance over rounding on bZ. If b≡2 mod 4, the same normalized eta row is always even and gives no such bit. In particular this is the failing dyadic case for the twelve-prime block with marked modulus 6, regardless of how large it starts.

## Even arbitrarily fine fixed 2-adic precision cannot replace the lost bit when b≡2 mod 4

Fix even b≡2 mod 4, coprime a, any positive t, and any K≥2+v₂(2b). There are two increasing prime lists of length t+1 in the same residue class mod b, with identical ordered square residues mod 2^K but opposite parity of their normalized original depth-t apex. To construct them, take t common increasing primes in that class, then pick the last prime r in the same class above them. Pick a replacement r′≡−r mod 2^K and r′≡a mod b. The congruences agree mod 2; their combined class is coprime to the combined modulus, so Dirichlet gives a prime r′ above the common prefix. Then r′²≡r² mod 2^K, but r′−r≡2 mod 4. As v₂(b)=1, the final normalized input parity flips. Its Pascal coefficient at the apex is 1, so the desired apex parity flips. For any requested precision of the eta values themselves, choose K at least three digits higher before dividing by 24. This is indistinguishability of the residue observer, not of exact eta values or additional exact endpoint marks. The constructed prime lists need not be consecutive.

When the actual input is consecutive, the positive result still applies on each common-residue block; it does not establish how long such blocks last or address a cone containing prime 2.
