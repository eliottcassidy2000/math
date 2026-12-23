# All interval products: exact work/depth optimal circuit census and dyadic entropy

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000078-key-agreement-against-log-depth/README.md. Transfer only the abstract distinction between sequential chain and parallel product depth. No cryptographic protocol, security or circuit-class separation is claimed.

Take n freely noncommuting generators a_1,...,a_n, and require all contiguous products a_i...a_j as outputs, using only binary multiplication gates, no inverse/cancellation/identity shortcuts. Work is number of gates, depth number of gates on path from an input. At least binom(n,2) gates necessary, since all nontrivial intervals distinct. A minimal-work circuit must have exactly one gate for each such interval. A length-L interval has depth at least ceil(log2 L); a balanced split achieves this simultaneously for all intervals.

The exact number of minimal-work circuits achieving minimal depth at EVERY output (labeled intervals, ignoring schedule order) is
    T(n)=Π_{L=2}^n (2^ceil(log2 L)−L+1)^(n−L+1).
Proof: a gate for interval length L must split into two contiguous subintervals (free semigroup). All other intermediates already named shorter outputs. Both child lengths must be no larger than 2^(h−1), h=ceil(log2 L). Exactly 2^h−L+1 possible split positions. Every independent choice gives an acyclic circuit by increasing lengths; every output has minimal depth inductively. Conversely every minimum-depth gate must obey this restriction. This is a pointwise depth optimum, not the looser problem of all outputs within one global maximum depth h. The exact gate count equals the number of arcs of a complete graph on n vertices, and each gate's admissible split is a marked internal parent, not an orientation bit.

Examples T(3)=2,T(4)=4,T(5)=32,T(6)=768,T(8)=1769472. Thus associativity identifies outputs but leaves an exact multiplicity of parallel dependency charts; the local pentagon is the first nontrivial parenthesization space, while depth constraints prune it.

## Exact asymptotic entropy
At n powers of2,
    log T(n) = (n²/2) log n − [(4/3)log2+5/12]n² + O(n log² n).
Use L in (2^(j−1),2^j], put m=2^(j−1), s=2m−L+1. The block log sum is Σ_{s=1}^m(n−2m+s)log s. Integral/Stirling estimates give (nm−3m²/2)log m−nm+7m²/4+O(n log m + m log m). Sum m=n/2^l for l=1,...,log2 n; the coefficients are the geometric sums Σ2^-l=1, Σ4^-l=1/3, Σl2^-l=2, Σl4^-l=4/9. Error totals O(n log²n).

More generally write n~θ·2^h, fixed 1<=θ<2. The centered entropy /n² after subtracting (1/2)log n tends to
    C(θ)=−logθ(1/θ−1/(2θ²))−log2(2/θ−2/(3θ²))
          −1/θ+7/(12θ²)
          + ∫_[1/θ,1] (1−x) log(2/θ−x) dx.
Derivation: full dyadic blocks as before have m/n=2^(-l)/θ, plus the terminal partial block L/n∈[1/θ,1], giving the integral by Riemann sums. Full log n coefficient 1/θ−1/(2θ²), partial coefficient (1−1/θ)²/2, summing to1/2. This records the fractional dyadic height rather than discarding it. All counts remain integers before the asymptotic entropy limit.

## Three archive roots
- [deck-six-sheet-all-multipliers-farey-interval.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deck-six-sheet-all-multipliers-farey-interval.md): interval endpoints and exact scale exceptions require a marked choice; here every interval splits only at its permitted dyadic positions.
- [collatz-paired-ternary-reverse-depth27-height-filter.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-paired-ternary-reverse-depth27-height-filter.md): both named depth collars matter, not only the unmarked count; all output intervals here keep their own minimal-depth budget.
- [amplifying-width-versus-joining-successive-intervals.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/amplifying-width-versus-joining-successive-intervals.md): internally joining an interval and externally extending depth are different tasks, separated exactly by our gate-count lower bound and split recursion.

Peer connection: the recursive carousel and Mac Lane pentagon work distinguish transport independent of bracketing from optimization of actual bracket charts. This enumerates the entire optimal work/depth phase register in a free product chain; it does not imply a circuit depth lower bound for general Boolean functions.
