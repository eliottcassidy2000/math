# One deliberate switch improves the cubic tail cost after a thick last bin

The [ordered-bin cubic budget](./absolute-shtuka-ordered-bin-tail-cubic-budget.md) gives the universal thin continuation deficit at most 1/(3A³)+O(A⁻⁵) when the current last width a satisfies aA≥1. If instead a/A tends to fixed α∈(0,1], a first macroscopic switch followed by that thin continuation strictly improves the leading coefficient. Explicitly,
```
limsup A³[1/A−V(a,A)] ≤ C(α)
  = (s(α)²/α)+(1−s(α))³/3,
s(α) = α/[1+α+sqrt(1+2α)].
```
This is an attained upper bound on the best deficit, not a sharp law for thick prefixes. For α=1/2, for example, C is about 0.2484 rather than 1/3.

To prove it, append b=A p/(1−p) for any fixed rational p∈(0,1). It is legal for sufficiently large A, and the resulting B=A+b has bB≫1. The [exact one-step deficit](./absolute-shtuka-ordered-bin-tail-cubic-budget.md), multiplied by A³, tends to p²/α. The thin continuation at total width B loses at most (1−p)³/3+o(1) in the original scale. Minimize the sum over p; its derivative is 2p/α−(1−p)² and its second derivative is positive. The unique critical point is s(α); rational p approximate it. If A and a are rational these appended widths and the subsequent thin tail are rational as required by the construction. The resulting coefficient is strictly less than 1/3 since the first derivative at zero is negative. Compared with simply appending more equal widths, the deliberately wide first slot spends more on its local deficit but reduces the remaining cubic budget by a larger amount.

For a=α A with α small, the expansion is C(α)=1/3−α/4+O(α²). In application one must keep the prefix fixed: this only improves a continuation and does not resolve the optimized low-width prefix or the unrestricted Gaussian winner constant.
