# Ternary starts are exponentially rare among nested top-height towers

Sample uniformly from unlabelled initial multisets of the full ordered arity types with one fixed tag and with height h. Let L/2^h→λ, 3/2<λ≤2, staying in the top-height band L<2^(h+1). The conditional probability of a ternary start satisfies

    log Pr(ternary) = −(D(λ)+o(1))·2^(hθ),
    θ=ρ/(ρ+1),  ζ(ρ)=2,  ρ>1,
    D(λ)=K[(λ−1)^θ − (λ−3/2)^θ] > 0,
    K=(ρ+1) A^(1/(ρ+1)) ρ^(−ρ/(ρ+1)),
    A=Γ(ρ) ζ(ρ+1)/(−ζ′(ρ)).

This answers the nested-bank sampling question at a fixed relative position in the band. It is not about one-level partitions, labels, or arbitrary towers.

## Euler-product asymptotic

By the [binary/ternary census](https://github.com/eliottcassidy2000/math/blob/399c2a4924cad21cf2aa1d21836fb937f704df40/research/marked-permutation-tower-one-tag-padding-gaps.md#exact-census-throughout-the-top-height-band), the two counts are b₂(L−2^h) and b₃(L−3·2^(h−1)), with b_m(r)=[z^r]B_m(z), where B_m is the padding product. We prove for either m that log b_m(r)=(K+o(1))r^θ.

The ordered-factorization count a(n) obeys Kalmár’s summatory law Σ_(n≤x) a(n)∼x^ρ/[−ρζ′(ρ)]; see the [original research account by Hwang](https://citeseerx.ist.psu.edu/document?doi=236a53ef118a074c552d06910ed0fa1fc7de5c4b&repid=rep1&type=pdf). Removing the empty type and one named type at each m·2^j changes this by O(log x). Write w(n) for the remaining multiplicities and F(u)=Σw(n)e^(−un). Partial summation gives, for j=0,1,2,

    Σw(n)n^j e^(−un) ~ Γ(ρ+j) u^(−ρ−j)/(−ζ′(ρ))    as u↓0.

For domination these sums are O(u^(−ρ−j)) for all u>0; for u≥1 use exponential decay and the polynomial cumulative bound. Thus the convergent expansion log B_m(e^(−t))=Σ_(k≥1) F(kt)/k and its first two derivatives have leading terms A t^(−ρ), −ρA t^(−ρ−1), ρ(ρ+1)A t^(−ρ−2). Each differentiated term after rescaling is bounded by a constant times k^(−1−ρ), allowing dominated convergence. The log coefficient upper bound follows by evaluating at t=(ρA/r)^(1/(ρ+1)).

For the lower bound, fix 0<δ<1/3 and tilt by t=(ρA/((1−δ)r))^(1/(ρ+1)). Under the distribution proportional to b_m(s)e^(−ts), the size has mean (1−δ+o(1))r and variance O(r^((ρ+2)/(ρ+1)))=o(r²). Therefore some s in [(1−3δ/2)r,(1−δ/2)r] has tilted probability Ω(1/r), and log b_m(s)≥log B_m(e^(−t))+ts−O(log r). The remaining size r−s can always be filled for large r: allowed weights 3 and 4 are coprime for the binary bank (type (4) is not (2,2)), and allowed weights 2 and 5 are coprime for the ternary bank. Appending one fixed such padding multiset injects all counted size-s multisets into size r. Letting δ decrease to zero yields the matching lower bound without invoking a coefficient Tauberian theorem or a local limit. Subtract the two log asymptotics at the two remaining weights to obtain the entropy gap.

## Compare with all nested banks, not only those of maximum height

Let the initial multiset instead be uniform over **all** one-tag nested banks with total L. Their total count is [z^L] ∏_(n≥1)(1−z^n)^(-a(n)), whose log is (K+o(1))L^θ: the same Laplace-and-padding proof applies, now with weight one allowed. Fix λ∈[1,2] and take L/2^h→λ with 2^h≤L<2^(h+1). Along sizes other than the exact one-tag holes 2^h+1 and 2^h+2, the top-height probability satisfies

    log Pr(height=h) = −(K[λ^θ−(λ−1)^θ]+o(1))·2^(hθ).

For λ>1 the binary count has the stated exponent; the ternary count is zero or exponentially smaller. This is true even at λ=3/2, since there its padding mass is o(2^h). At λ=1, whenever binary padding is possible (including zero), its count is at least one and its log is o(2^(hθ)), by the same coefficient upper bound applied to the sublinear padding. This proves the formula at the endpoint too; the two holes have probability exactly zero, not just exponentially small. In particular the entropy cost of *reaching* top height is different from the cost of swapping its first arity from two to three.
