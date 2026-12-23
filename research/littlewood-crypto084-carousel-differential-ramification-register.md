# Recursive local different register, squarefree decoding, and first collision 36

Ordered session 125/223, manifest 000084-merkle-public-key-near-optimal at pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent composition/ramification algebra, continuing the earlier carousel F(X)=X^(r-1)(1+X) local model.

Take F_m(X)=X^m(1+X), m>=2; compose in inner-to-outer word m_1,...,m_k. Write M=product m_i and s_i=product_{j<i}m_j. Over F_p let delta_p=ord_X((F_{m_k} ◦ ... ◦ F_{m_1})'(X)). Each stage has X-order m and derivative order m-1+[p|m], so the ordinary chain rule gives exactly
delta_p = M-1+ D_p, D_p=sum_i s_i [p divides m_i].
This is the derivative-order register of the totally ramified local composition. No unspecified global arithmetic comparison is needed. It counts where characteristic p changes the first derivative order, weighted by the whole preceding ramification.

## Squarefree theorem
The pair (M,(D_p)_p) determines the entire word if every m_i is squarefree. Indeed define L=∏p^(D_p). In the squarefree case L=∏m_i^(s_i), the same ordinary automorphism register studied in 077. For the final stage m, s=M/m and
floor(D_p/s)=[p|m],
because all earlier contributions sum to at most s-1 (telescoping using m_i-1>=1).
If two squarefree candidates a>b exist, b|a and therefore k=a/b is integer>=2. Then for p|b, floor(D_p/(M/a))>=k, contradicting squarefree digits 0 or 1. So the terminal stage is unique; subtract s[p|m] and recurse. No efficient factorization claim is made.

## Composite collision
For general stages compare [2,2,9] and [3,12]. Both M=36. The former has D_2=1+2=3 and D_3=4; the latter D_2=3, D_3=1+3=4. All other primes vanish. Thus characteristicwise derivative orders at all primes, even with total ramification, forget the word. This is an exact collision of differently mixed local growth, not merely equality in one residue field.

An exhaustive ordered-factorization recursion for every 2<=M<=36 gives 170 words in total and exactly this one duplicate pair (at 36). Algorithm: for residual R, branch on every divisor d>=2 and append d, adding the current prefix s to the components for primes dividing d; recurse on R/d and prefix sd. At residual 1 compare the vector. This is a reproducible bounded minimality result. The collision extends under identical outer and/or inner context by the additive chain law.

Three roots: the earlier 60/F=U+S divisor-board distinction between valuations and mere support; Zeckendorf/Ferrers mixed-radix seam budgets; and the local shtuka leg-height versus reduction defect. The ordinary Aut register retains full multiplicities, whereas the first derivative retains only prime support. The two differ already at total degree36, a useful counterpart to the old 36-element monodromy and 1728 theme; no numerical coincidence is claimed to prove a global arithmetic statement.
