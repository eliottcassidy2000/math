# A Recamán branch bit and the whole state survive the same two symmetry reads

[Heraclitus's tournament equality gate](https://github.com/eliottcassidy2000/math/blob/24561ca424fae2099666dba687399f9f98f864b6/research/heraclitus-recaman-tournament-equality-gate-and-tower-variants.md) reads a branch by symmetry but loses the state if used alone. Combining it with the [prime-tag membership register](https://github.com/eliottcassidy2000/math/blob/379117ceaa893effd2216b93d1f94fd57324f40b/research/lagrange-automorphism-tower-recaman-tournament-membership-register-and-halting-variants.md) fixes that loss in a precise relaxed model: one finite uncolored tournament \(T\) stores the whole state and computes the requested membership flags, and **both** \(\operatorname{Aut}(T)\) and the genuine group iterate \(\operatorname{Aut}(\operatorname{Aut}(T))\) let us recover the state and all the flags. The same construction also reads two independent zero tests, with all four outcomes distinct. It still does not rebuild the next tournament intrinsically.

## One ternary flag, with an exact carry count

Choose the odd memory primes \(p_i>3\) in the prime-tag construction with \(p_i\equiv3\bmod4\), replacing its parity congruence by this modulus-four condition. This leaves the CRT class coprime to its modulus. Use the ordered join of the cyclic tournament blocks for present data tags. Encode distinct visited values and the nonnegative subtraction candidate as same-width rigid tournament words (the masks 8 and 10 from the register note suffice for word bits). For each visited value add an ordered-join block that is Heraclitus's equality gate using that value and the candidate. A negative candidate can instead have a permanently blocked sign flag, independent of the membership test.

Because the visited set contains distinct values, at most one equality gate fires. The full tournament automorphism group is
\[
 \left(\prod_{i\in S} C_{p_i}\right)\times C_3^b,\qquad b\in\{0,1\}.
\]
There is no need to know \(b\) when constructing the equality gates. At the next ordinary group Aut step, distinct Sylows are characteristic and the read is
\[
 \prod_{i\in S} C_{p_i-1}\ \times C_2^b.
\]
The private odd divisors \(q_i\) recover \(S\). By the common modulus-four condition the rank of its Sylow 2-subgroup is exactly \(|S|+b\); subtract the now known \(|S|\) to recover the equality/visited bit. Include disjoint tag namespaces for the clock, current value and visited set if the whole Recamán state rather than just its history is needed. These extra data tags simply contribute to the same known carry count. For the two visits to 42 in the cited example the branch bit distinguishes the old candidate 21 from the new candidate 17 while still preserving the clock and history.

## Any finite number of independent branch tests

Assign distinct prime rails to *both* data tags and question flags, using one common private-divisor dictionary \((p_i,q_i)\). For a question assigned prime \(\ell=p_i\), generalize the triangle equality gate to the regular cyclic tournament on \(\ell\) vertices. Put \(X\) on one outer vertex and \(Y\) on the other \(\ell-1\), substituting rigid word tournaments. If \(X\simeq Y\), the gate automorphism group is \(C_\ell\); otherwise it is trivial. Here is why this works without named outer vertices:

1. In a strongly connected tournament, distinct maximal proper modules are disjoint. Overlap without containment would make their union a module; if that union were the whole tournament, the two differences and the intersection would form three ordered blocks, contradicting strong connectivity.
2. The regular carousel on prime \(\ell\) is strongly connected, and its translations are transitive. Its maximal proper modules therefore have equal size dividing \(\ell\), hence are singletons. In a blow-up of that carousel a proper module meeting more than one fiber would project to a nonsingleton module of the carousel. It cannot project onto the whole carousel either: a vertex outside the proper module would see both directions among its other fibers. Thus the maximal proper modules of the gate are exactly the fibers.
3. On those fibers the outer automorphism group is the cyclic translation group, as in the memory register proof. Fixing the lone exceptional word position kills the translations when the words differ; otherwise all translations lift. Rigid inner words contribute no extra automorphisms.

One can now run one such gate per distinct candidate member in a membership question. Only one gate per rail can fire, so no same-prime copy multiplicities appear. Joining all the question blocks and data blocks gives a cyclic squarefree type at the first read. The second read again factors as the product of \(C_{p_i-1}\) over exactly the active rails. Tests \(q_i\mid|\operatorname{Aut}(\operatorname{Aut}(T))|\) decode the original data and each flag independently. For example, use one fixed zero word per question to test two counter words, one on each question rail; the same symmetry computation handles all four cases without changing its operation.

The open gap is now narrower than preserving a bit *and* its input during a symmetry read: that part works here. The missing step is a single finite **group** whose next two ordinary Aut stages both perform the comparison and supply the new configuration without a freshly assembled question tournament. The prime-tag construction by itself is not such a group update; the equality gates are in the supplied tournament, not in the output multiplication table.
