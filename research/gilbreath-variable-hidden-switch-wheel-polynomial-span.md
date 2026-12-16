# A polynomial-span common prime wheel for the variable hidden-switch cube

The [variable-height hidden-switch construction](https://github.com/eliottcassidy2000/abstract-structures/blob/03beddf50fe260838053b80c7589691aa8190010/abstract-concepts/gilbreath-variable-hidden-switch-common-prime-wheel.md) gives a common admissible offset union for all 2^M switch words, losing the height-three cap but keeping both overlap layers exactly fixed. Its elementary truncation bound for the span is exp(O(log M log log M)). The same construction actually permits span **M^O(1)**. The improvement concerns admissibility; it neither proves the offsets prime nor primes consecutive, nor anchors at 2.

## A uniform bounded-dimension sieve

Let Y≥11 and for each prime 11≤p≤Y prescribe at most eight forbidden residues, in any configuration depending on p. There is an absolute exponent C such that every interval of length Y^C contains a permitted integer. For the proof use the lower-bound beta sieve, in the form of [Theorem 2.1 of Kurlberg, Lester and Rosenzweig, Superscars for arithmetic point scatters II](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/superscars-for-arithmetic-point-scatters-ii/3CCB969E058792C1803466AE0EF29136).

Here are the uniform checks. Write nu_p for the forbidden counts, g(p)=nu_p/p, and define g multiplicatively on squarefree integers. For a length-X interval the count assigned to a squarefree d is Xg(d)+r_d with |r_d|≤prod_(p|d) nu_p, by the Chinese remainder theorem and rounding each residue count. Since p≥11,
```
    log(1−g(p))^(-1) ≤ 8/p + O(1/p²)
```
with an absolute constant. Mertens' prime sum gives the sieve dimension-eight product bound, uniformly in the choices of residues, and V(Y)=prod(1−g(p)) >> (log Y)^(-8). Set level D=Y^sigma for a sufficiently large fixed sigma, using the lower-bound sieve with positive f_8(sigma); for endpoint conventions use z=Y+1 and enlarge sigma by a fixed amount if needed. Its main term is >= c X V(Y) for fixed c>0 and all large Y. The remainder meets
```
    sum_(d≤D) |r_d| ≤ sum_(d≤D) 8^omega(d)
                   ≤ sum_(d≤D) tau_8(d)
                   ≤ D (1+log D)^7.
```
The last inequality follows by summing over the first seven factors of an ordered eight-factor representation and bounding the eighth count by D divided by their product. Taking X=ceil(Y^(sigma+1)) makes the main term dominate. Enlarge C to cover bounded Y. No hypothesis on primes represented by the remaining integers is used.

## Keep the switch positions fixed and make only the strides variable

Use the earlier gadget h=105 and H=2h. From a known pair-start address S, each of its at most eight new raw addresses has the form S+H(v+c) or S+H(2v+c), where c is a fixed integer specified by the gadget (the last gadget includes the terminal addresses). The two binary choices still have a common next pair-start. The first four addresses are made units at each prime up to Y=max(11,5M+7) by one initial CRT choice as in the original construction. For p≥11, each new address forbids just one value of v mod p, since its coefficient is H or 2H. For p≤7 all addresses retain the initial unit class.

Now take 2≤v≤Y^C+2 at every step by the preceding sieve, and update S. The union has 5M+7 addresses, all nonzero at the chosen residues for primes up to Y; larger primes cannot be covered by cardinality. Its span is O(MY^C)=M^O(1). The potentially large initial CRT translation does not enter the **span** of the offset set. The proof works uniformly at every step, regardless of S.

The block padding, odd swap difference h, and four-site spacing are unchanged. Both exact overlap layers remain independent of the choices and every named swap still toggles the selected apex parity. In the [local noisy-query count](gilbreath-hidden-swap-cube-short-distinct-noisy-query-budget.md), each nonzero prefix now changes by ±h instead of ±1; dividing known baseline differences by h does not change support, so the same exact query budgets hold on this admissible family. Actual consecutive-prime lifts remain conditional on the omitted-position CRT and Dickson step in the [original prime-residue analysis](https://github.com/eliottcassidy2000/math/blob/369f65d8b1a38b7370814ea5eb5a63308e5758ad/research/weil-gilbreath-hidden-swaps-prime-residue-dilation.md).
