# The matched cross moment of two quartic pencils is not fixed by their mutual trace

Fix two root pairs e,g in an odd finite field, let U=e∪g with h=|U|, and range f over unordered pairs disjoint from U. This registers the **same** translating pair in both quartic pencils. Their cross moment Σ_f a(e,f)a(g,f) is exactly computable from a low-rank update of the full Paley Gram matrix. Even when e,g are disjoint, it is not determined by their own mutual quartic trace.

For example in F₁₁ take e={0,1}. For g={2,5} and g={2,8}, both mutual traces a(e,g) equal zero. Yet the registered cross moments are respectively 16 and 0 over the 21 possible pairs f disjoint from e∪g. The model has no assertion about a single rational curve across varying primes.

## Exact update

Write c_b(x)=χ(x−b), k_b(x)=1[x≠b], w_e(x)=∏_(b∈e)c_b(x), and let X=w_e, Y=w_g. Let W_V have columns w_f for f in the unordered pairs of V, where V is the complement of U. Define D_e(g)=⟨X,Y⟩, t_e(b)=⟨X,c_b⟩ and similarly for g. All inner products are over the field's q named sites. Then

    Xᵀ W_V W_Vᵀ Y
      = [ (q²−2q−1)/2 − qh ] D_e(g) + (3−q)/2
        + Σ_(b∈U) [t_e(b)t_g(b) + (1+X(b))(1+Y(b))]
        + Σ_(f⊂U, |f|=2) ⟨X,w_f⟩⟨Y,w_f⟩.

For a single row vector X define L_X=Σ_(f⊂V)⟨X,w_f⟩. The needed first moment is

    L_X = Σ_(f⊂U, |f|=2)⟨X,w_f⟩ + (q−1)/2 − h − Σ_(b∈U) X(b).

As the monic quartic has two points at infinity, a(e,f)=−1−⟨X,w_f⟩. Thus add binom(q−h,2)+L_X+L_Y to the displayed cross term to obtain the trace cross moment.

## Derivation

Let C=Σ_all c_b c_bᵀ=qI−J (the standard quadratic-character correlation at equal and unequal sites), and D=Σ_(b∈U)c_b c_bᵀ. Use the entrywise square of C−D to sum over all ordered pairs of remaining columns, then subtract the repeated-column terms and divide by two. Relative to the full all-pair Gram matrix, the exact correction is

    −q diag(D) + D + Σ_(b∈U)k_b k_bᵀ + Σ_(f⊂U, |f|=2) w_f w_fᵀ.

Indeed C∘D=q diag(D)−D, and D∘D contains the pair terms twice and the repeated terms once; deleting repeated columns from the full bank restores those same repeated terms once more in the difference. The full Gram matrix is [(q²−2q−1)/2]I+[(3−q)/2]J, as in the [one-pencil moment calculation](https://github.com/eliottcassidy2000/math/blob/52851a2b3a98f35265122579bd5e6d8b1c33ea86/research/lagrange-paley-quartic-overlap-two-moments.md). Because both X and Y sum to −1 and their product vanishes on U, contracting gives the formula. The row-sum identity follows by expanding ½[(Σ_(b∈V)c_b(x))²−Σ_(b∈V)c_b(x)²]. The update needs only pair rows within U and marked one-column correlations at its sites. Even the mutual trace and complete separate-pencil histograms do not specify how the two pencils respond to the *same* follow-up pair.

Direct integer enumeration of all g against e={0,1} at q=7,11,19 checked the mixed identity, including the example above and the limiting case g=e.
