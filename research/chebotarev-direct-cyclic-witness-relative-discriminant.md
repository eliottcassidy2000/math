# A direct fixed-field prime witness: one capacity ledger, relative ramification

The [joint capacity refinement to M50899](https://github.com/eliottcassidy2000/math/blob/f76a281d73b9545a1b255c3b516bdeec209f069f/research/chebotarev-joint-ramification-residue-degree-capacity.md) counts the union before projecting, but then the downstream M45190 comparison charges higher-residue-degree ideals again, this time in K. For the **existence** of a witness, neither a transfer bound for the whole class count nor a second high-degree count is necessary. Work directly with the *abelian* prime count over the cyclic fixed field E, and exclude ramification in E/K, not E/Q.

## Certificate

Let L/K be Galois, σ the requested Frobenius representative, s its order, E=L^⟨σ⟩, d_E=[E:Q], N=[L:Q] and D=log|disc L|. Let x=u²≥4, and let r≥1 be the integer to avoid. Write ω₁ for the number of prime divisors of r up to u, and ω₂ for the number in (u,x]. Put
```
R = log N_(K/Q)(relative discriminant ideal of E/K).
```
A sufficient condition, using the same abelian hypothesis w363873(C), is
```
∫₂^x dt/log t > C u (D+N log x)
                     + (N/2)(π(u)+ω₁+2ω₂) + s R/log u.
```
The high-degree coefficient N/2 replaces N in the two-stage shared-capacity estimate. Also sR≤D−[L:K]log|disc K|; in particular R vanishes when E=K. One can filter R further by retaining just the part supported at rational p>u not dividing r.

## Proof

Denote by A the number of unramified primes w of E of norm at most x with Frobenius σ in the cyclic extension L/E. The abelian input says sA≥I(x)−Cu(D+N log x), using s·d_E=N and s·log|disc E|≤D. These are the same hypotheses at the start of [M50899](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M50899.lean#L63-L79).

Take any w counted by A that has absolute residue degree one, lies over p∤r, and is unramified in E/K. Its restriction v to K has degree one, and the local extension E_w/K_v has both e=f=1, so is trivial. For a prime Q of L over w, the completions L_Q/E_w and L_Q/K_v are then the same unramified extension, with the same arithmetic Frobenius σ. Thus v is a degree-one witness of norm p≤x for the requested class. This uses only the local isomorphism of completions, not normality of E/K. It permits ramification in K/Q, which is not a disqualifier for the degree-one witness. The downstream witness condition is in [M45190](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L155-L208).

If no witness exists, every w counted by A fails at least one of those three tests. At p≤u outside r, either absolute residue degree or relative ramification index is ≥2, so Σ e(w/p)f(w/p)=d_E allows at most d_E/2 candidates. At p≤u dividing r allow at most d_E, and at u<p≤x dividing r allow at most d_E. Above u outside r, absolute residue degree ≥2 is impossible, so every remaining w is ramified in E/K. Each such w contributes at least f(w/p) log p>log u to R, by the different/discriminant identity. These four cases are disjoint. Multiplication by s and comparison with the abelian lower bound gives the certificate. The discriminant tower identity gives the stated inequality for sR.

This is a paper-level replacement for the witness route from the same abelian input, not an improved bound on the full nonabelian class count, a Lean replay or a global shtuka construction. The pattern in the [observation/gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) is B02: keep the joint missing direction until the actual output test. Here the output is existential, so spending the same local degree in two intermediate marginal counts is avoidable.