# Full all-length versus two-layer Newton rigidity: only Mersenne braids

Ordered session 133/223; manifest 000092-alekhnovich-kem-size-lower-bound, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent arithmetic-composition proof. This extends 091's three-versus-two result to arbitrary word length.

**Theorem.** If a nonidentical word A of length >=2 and a two-stage B=(d,e) have the same total product and the same generic lower Newton envelope at every characteristic, then A=(k successive 2's,Q²), B=(Q,2^k Q), where Q=2^k-1 is Mersenne prime, k>=2. The converse is 085. This classifies all Newton equivalences with one side of length two.

## 1. Derivative support reduction
Write A=(a,m_2,...,m_l), prefix s_i=product_{j<i}m_j. Its prime excess is the subset sum D_p=sum_{p|m_i}s_i; B has D_p∈{1,d,d+1}. These subset sums uniquely determine the subset within A: every prefix s_j exceeds the sum of all strictly earlier prefixes, by m_i>=2 and telescoping. A late prime (one occurring beyond the first stage) is exactly a prime of e, with excess d or d+1. All its late contributions are multiples of a, and its first-stage indicator is the residue 0 or1 modulo a.

If all late primes have only one excess type d or d+1, their first-stage indicators agree and their late subsets agree. Thus all late stages have the same prime support. If both excess types occur and d≡0 mod a, the late subsets still agree (subtract first indicators 0 and1), giving the same common support. In every such case put L=sum_{i>=2}s_i=a U, U=1+m_2+...+m_2...m_{l-1}.
- If d=L, then e=product_{i>=2}m_i/U. Since the late stages share prime support, U≡1 mod every prime of m_2 and gcd(U,product late)=1. For l>=3 this is impossible.
- If d=L-1, all late primes have first indicator 0 and all primes of a are first-only, hence divide d; contrary to gcd(a,d)=1.
- If d=L+1, all late primes have first indicator 1 and all primes of M divide a; again gcd(a,d)=1 is impossible.
For l=2 the d=L case makes B identical, while the other cases remain impossible.

If both excess types occur, their residues both belong to {0,1}. The only remaining possibility is a=2 and d odd (the wrap from1 to0). In this case only p=2 supplies excess d, and every odd prime of M supplies excess d+1, so rad(d) is exactly the odd prime support of M.

## 2. Adjacent subset sums force a binary carry
Divide the late subset sums D_2-1=d-1 and D_odd=d+1 by a=2. They differ by one. Their weights are normalized prefixes 1,m_2,m_2m_3,... . At the largest differing weight, the difference is at least that weight minus the sum of all smaller ones, which is at least1, with equality iff all intervening radices are 2. To attain one, the larger subset uses the largest differing weight, all smaller weights belong to the smaller subset, and all higher weights have equal membership. Hence A consists of k initial twos, one odd layer c, then zero or more tail layers each containing 2 and precisely the entire odd support of c. No other stage is possible because it would belong to neither subset. In particular rad(c)=rad(d). Put s=2^k and tail word T. If the tail is nonempty, then D_2=d=s-1+s c U_T, where U_T is the sum of tail prefixes starting at1. Hence every prime of d divides s-1.

## 3. Full characteristic-2 envelope forbids the tail
In B, d is odd, so its characteristic-2 scaled Newton envelope has one corner at d/(2^K-1), K=v_2(M). A's initial pure2 stages insert a corner at 1, which never disappears. Therefore d=2^K-1. A nonempty tail contains an even factor, so K>k. Step 2 would imply every prime of 2^K-1 divides 2^k-1. This is impossible by the following elementary support lemma:
If K>k>=1 and all primes of 2^K-1 divide 2^k-1, then writing g=gcd(K,k), all those primes divide A_0-1 with A_0=2^g, since the gcd of the two Mersenne integers is 2^g-1. Let n=K/g>=2. For any odd prime dividing A_0-1, the valuation of (A_0^n-1)/(A_0-1) equals v_p(n), by the binomial valuation formula (first prove for n prime to p, then each multiplication by p adds one). The quotient has no other prime divisors, hence divides n. But the quotient=1+A_0+...+A_0^(n-1)>n, contradiction. No primitive-prime theorem is needed.

Therefore A=(k twos,c), d=2^k-1, rad(c)=rad(d), e=2^k c/d.

## 4. Odd-prime corner alignment forces d prime and c=d²
Fix p|d, let Q=p^v_p(d), R=p^v_p(e). Both nontrivial because p has excess d+1 in B. In A there is exactly one p-corner (the odd layer c). In B the first p-corner is at b=1/(Q-1), giving unscaled output Q/[d(Q-1)]. The second stage must align with it, which is equivalent to
R-1=(d/Q)(Q-1).
Thus Q-1 divides R-1. For powers of p this implies v_p(d) divides v_p(e), by the elementary gcd identity for p^a-1,p^b-1. Write R=Q^h, h>=1. The alignment says
d=Q+Q²+...+Q^h, hence d+1=1+Q+...+Q^h=2^k.
Because Q odd, h+1 must be even. If h+1 contains an odd factor j>1, factor the geometric sum to produce an odd integer >1 dividing 2^k; impossible. Thus h+1=2^j. If j>=2, Q²+1 divides the sum, is >2, and is 2 mod8, also impossible for a power of2. Thus h=1, d=Q and R=Q. So d is a prime power; since d+1 is a power of2, d must actually be prime by the elementary odd-exponent factorization (as in 087). Finally c=d² and k>=2.

This proves the unrestricted two-stage-side classification. It does not prove the full rewrite conjecture for two words both having length >=3.

Three roots: binary carry/Ferrers staircases, primitive-prime/Zsigmondy work minimized to an elementary support lemma, and prior 3→5/27→125 corner alignment. The old near-Mersenne modular Collatz boundary now appears as an exact all-prime support obstruction and an actual dyadic carry, not an invented correspondence.
