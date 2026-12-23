# Exact Newton-envelope Pareto frontier: prime-layer words and the unique bottom

Ordered session 135/223, manifest 000094-sponge-quantum-indifferentiable, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent tropical order theorem; extends derivative/corner work with an exact optimization law.

At fixed total product M, write the scaled envelope per prime as G_p(b), obtained by composing hinges H_{s,q}(y)=min(qy,y+s), where q=p^v_p(m), s is the preceding product. Compare words by coordinatewise pointwise order: W<=V iff G_p^W(b)<=G_p^V(b) for every p and b>=0.

## Refinement monotonicity
Split a layer m=ac, a,c>=2. At its prefix s and incoming scaled value y, the combined original hinge is H_{s,q_a q_c}(y). The split applies H_{sa,q_c} after H_{s,q_a}. Expanding the minimum produces four lines:
q_a q_c y, q_c y+q_c s, q_a y+sa, y+s+sa.
Every one is at least min(q_a q_c y,y+s): the first agrees, and every remaining line has slope>=1 and intercept>=s. Therefore splitting increases or preserves the entire envelope at every prime. Later hinges are strictly increasing, so this order survives all contexts. At least one prime of the second factor c acquires an increased derivative excess at infinity: if it was already in a, it receives an additional sa contribution; otherwise its old contribution s moves to sa. Thus every proper refinement strictly increases the vector somewhere.

## Exact lower and upper extremes
The unique minimum is the one-layer word [M], with G_p=min(p^v_p(M)b,b+1) for every p, by refining into any other word.

For a fixed p, write M=u p^a with p∤u. The maximum p-envelope over all words is exactly
max G_p(b)=min(p^a b,b+u (p^a-1)/(p-1)).
To see this, refine everything to prime layers. Swapping an adjacent p followed by another prime r≠p into r,p moves that p-hinge prefix from s to sr, weakly increasing H_{s,p}; all subsequent prefixes unchanged. Hence all other primes can be sorted before the p's. The resulting pure-p hinges align at original b=u/(p-1), giving the displayed function. This is an exact pointwise extremum, not just a derivative bound.

## Whole multi-prime Pareto frontier
Every composite word is strictly dominated by a prime refinement, so only prime words can be maximal. For every prime word,
sum_p (p-1)D_p=M-1,
by the telescoping prefix identity. If another prime word dominated it, all its D_p would be weakly larger (look at large b) and this weighted sum forces equality in every coordinate. The prime-word derivative decoder (084) then forces identical words. More generally any proposed dominating composite can be refined first, so no distinct composite dominates it either.

**Thus the Pareto-maximal words are exactly the ordered prime factorizations of M, all pairwise incomparable.** Their count is (sum_p v_p(M))! / product_p v_p(M)!. For M=36 there are6 maximal prime words, one unique minimum, and the Mersenne two/three-layer collision lives in the interior. The maximum in every single characteristic generally cannot be attained simultaneously; this precisely separates competing local objectives.

Three roots: earlier carousel Betti-volume increasing layer placement, the F=U+S prime atom versus composite divisor directions, and tournament symmetry spectra separating transitive/intransitive extremal rails. The local Newton order yields a rigorous refinement poset and exact Pareto census, not a proof about all tournaments or any cryptographic design.
