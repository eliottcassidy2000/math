# One number field meets the mixed-depth Paley(19) marks

This takes the [two-arc section calculation](https://github.com/eliottcassidy2000/math/blob/e8e8ba4346cf9a6bfd5eb09f86c7ad00832ec461/research/paley_paired_cut_exact_section_radius_20261212.md) into the mixed-depth family. The distinction from the [Paley(11) simple-carry tower](https://github.com/eliottcassidy2000/math/blob/b76a65eb111c4c07f74d0a395cd98d105cb92561/05-knowledge/results/nemenyi_moving_cut_exact_ramification_and_global_paley_tower_20261212.md) is that 3 splits in the starting field and has a valuation-two carry, while five other comparison primes ramify and have valuation-one carries. A single number field realizes every minimum simultaneously at any prescribed mixed depth.

Set H=1172695746915, D=123441657570, C=11647459777. Changing the two consecutive arc weights from 1 to 1+T changes P to G(T)=H+2DT+CT². Write S={5,7,11,23,774463}. At each p in S, C is a p-adic unit, v_p(H)=1, and v_p(D)≥1. Thus G is Eisenstein at each of those primes. Put F=Q(T), where G(T)=0; it is quadratic and totally ramified at each p in S, with T a local uniformizer. At 3, v_3(H)=v_3(D)=2, and G(3u)/9 reduces to u²−1 modulo 3. The two simple roots lift, so 3 splits in F and T has 3-adic valuation 1 at both primes. Hence T is also a uniformizer at either place above 3.

## Mixed-depth field and coherent section

Choose an exponent h_p≥0 at every p∈S∪{3}, put N=∏ p^(h_p), and take E=F(α) with α^N=1+T. Its degree over F is exactly N. To see this, take any achievable root α and any place of E above a specified place of F at p. For m=N/p^(h_p), the element α^m−1 satisfies
```text
(1+Z)^(p^(h_p)) − (1+T)=0.
```
For h_p≥1 this is Eisenstein over the completion of F: T is a uniformizer, and all nonleading nonconstant coefficients are divisible by p. Thus every local degree above that place in E is a multiple of p^(h_p). The sum of the local degrees equals [E:F], so it is divisible by p^(h_p) for each p. It is at least N and at most N. This also proves irreducibility of X^N−(1+T) over F.

At each p, start with a root Y of Y^(p^(h_p))=1+T in that Eisenstein extension, or Y=1+T when h_p=0. It reduces to 1. The prime-to-p mth power map is bijective on residue-one units by Hensel's lemma, so choose α_p with α_p^m=Y and α_p≡1. Irreducibility permits sending the same global α to α_p at the chosen place. The two arc weights α, with all others 1, therefore give one E-point of the cut P(X^N)=0 that reduces to the all-one mark at suitable places over all six comparison primes. The local indices of E over Q_p at those places are exactly 3^(h_3) at 3 and 2p^(h_p) at p∈S. The local field cannot be smaller because it contains the Eisenstein root, and it cannot be larger for these choices because Hensel required no extra extension.

## These local indices are sharp even with unrestricted arc changes

In any finite local extension with ramification index e, an element x≡1 has v_p(x−1)≥1/e. In the expansion of x^(p^h)−1 the leading increment has valuation at least p^h/e, and all lower increments have valuation strictly greater than 1 for h≥1. Prime-to-p powering cannot decrease an increment's valuation. The same lower-bound conclusions below hold for h=0 by direct evaluation.

At a prime in S, if e<2p^h every increment in the pulled-back point has valuation strictly greater than 1/2. The translated linear coefficients have valuation at least one, and terms of degree at least two then have valuation strictly greater than one. Neither can cancel the constant of valuation one. At 3, if e<3^h every increment has valuation strictly greater than 1. The linear coefficients have valuation at least two, and all higher terms valuation strictly greater than two; the valuation-two constant cannot cancel. This excludes all smaller indices without assuming equal weights on the two named arcs. It does not prescribe behavior at primes outside the chosen bank or construct a Frobenius self-map.

The modular certificates for C in the order (3,5,7,11,23,774463) are (1,2,2,8,15,310720); D is zero mod every prime in this list, and the exact H factorization appears in the linked count. Nothing in the construction uses Schanuel.
