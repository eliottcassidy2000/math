# Pass223 — odd dimension asymptotic coefficient reduces to a finite Walsh-energy invariant
Roots: Walsh parity cube, Fourier comparison lattice, marked rank vs height. Independent pure mathematics; final circular pass.

Complete the even/odd asymptotic comparison of pass222. For sign functions f on q=2^r binary sites let
β_r=min_f [Σ_s W_f(s)^4/q³],
where the minimum includes unbalanced functions. Parseval gives β_r>=1, equality at even r by quadratic bent functions. Tensoring any sign function with an even-dimensional bent function preserves this normalized fourth moment exactly, because Walsh transforms tensor and the bent factor contributes ratio1. Thus β_(r+2)<=β_r, and for odd r the limit β*=inf_(r odd) β_r exists.

**Theorem:** if P_r is the maximal normalized real-character product over balanced subsets as in pass222, then for odd r→∞
q[-log P_r−1] → β*/2.
In particular 1/2<=β*/2<=13/16, improving the earlier upper coefficient1; no claim β*=1.

Proof lower bound: for balanced f, a_s=−W_f(s)/2 at s≠0, W0=0. Set u_s=a_s²/k²=W_s²/q². Σu=1, Σu²=(Σ W⁴/q³)/q. Then -log P-1>= 1/2 Σu²>=β_r/(2q).

For upper bound pick any fixed odd seed f0 with normalized fourth moment β(f0), tensor it with arbitrarily large even bent blocks. Tensor signs have every Walsh coefficient O(sqrt(q)), including W0. Flip |W0|/2 majority signs to balance, altering m=O(sqrt(q)) signs. Perturbation Δ has |Δ|<=2m=O(sqrt(q)), Σ Δ²=4qm=O(q^(3/2)). Difference of fourth powers bounded by O(q^(3/2)) Σ|Δ|=O(q^(11/4))=o(q³). Hence balanced normalization retains β(f0)+o(1); all u=O(1/q). Taylor expansion gives q[-log P−1]<=β(f0)/2+o(1), and these charts are connected for large q. Take inf over fixed odd seeds to get the matching upper limit. This avoids assuming a uniform concentration theorem for the unknown best unbalanced seeds.

Explicit better seed: pass220's 32-site balanced chart has sign Walsh histogram W=0:4, |W|4:16, |W|8:12, so normalized fourth energy (16·4⁴+12·8⁴)/32³=13/8. Tensoring it with even bent factors keeps balance already, attaining second-order coefficient13/16 in all odd dimensions >=5. This beats the semi-bent coefficient1.

Equivalent arithmetic invariant: put C_f(g)=Σ_x f(x)f(x+g). Parseval on this autocorrelation gives β(f)=Σ_g C_f(g)²/q²=1+Σ_(g≠0) C_f(g)²/q². Thus the full odd-order gap is exactly the irreducible normalized off-origin autocorrelation energy, not just a guessed difference of Platonic symmetries. This identifies the next target: reduce that finite odd-seed invariant, or certify a positive gap uniformly. No claim of a general conjecture proof or of absolute shtuka construction.

Circular run note: this is the final directory 000162 before return to random start 000163; the separately maintained ledger records every committed pass.
