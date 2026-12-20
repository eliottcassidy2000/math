# The shortest odd tie for an antidiagonal ledger is exactly known

In any odd base q≥3 let h=(q−1)/2. For an odd centered digit word, let (X,Y) be its sums in odd and even positions, with the first position odd. The [full attainable ledger](https://github.com/eliottcassidy2000/math/blob/253357e1836a584c54bcb035093783742274be3c/research/euler-pascal-odd-tie-joint-ledger.md) permits any split of an allowed total. Here is a sharp length theorem for the whole antidiagonal, and a length asymptotic on every other permitted parallel line:

    min length for (s,−s) = 2 ceil(|s|/h) + 1.
    For fixed q and fixed permitted T, min length for (s,T−s)
        = 2|s|/h + O_(q,T)(1) as |s|→∞.

The first formula uses **two actual centered digits per pair**, rather than expanding each shear into its own zero-padded pair. It reaches the elementary capacity lower bound; identity words and congruence search are not needed for zero total.

## The two-shear frame and its reflection

Put J=K(0) and K(2x)=[[2x,q],[1,0]]. Now

    K(2x)K(2y)/q = U(2x)L(2y/q) = E(x,y).

For matrices define τ(M)=S Mᵗ S⁻¹, S=diag(−q,1). Then τ reverses order and exchanges the two signed blocks:

    τ(E(x,y)) = E(−y,−x).

Its fixed matrices have b+qc=0, exactly the trace-zero condition for M J. This is the [matrix-halves dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) with the reflection and the terminal zero named.

Set m=ceil(|s|/h). Pick legal x₁,…,x_m summing to s, and define y_i=−x_(m+1−i). The paired matrix E(x₁,y₁)⋯E(x_m,y_m) is τ-fixed, so append zero to get a legal tie of length 2m+1 and ledger (s,−s). Conversely a word of length 2m+1 has just m even positions; |Y|=|s|≤mh. This proves exact optimality, including s=0 (the one-letter zero). Any larger odd length can also be achieved by choosing more x_i slots, allowing zeros.

At length 2m+1 the number of such reflected templates is the coefficient of z^(s+mh) in (1+z+⋯+z^(2h))^m. In particular at the minimal length for s≠0 there are exactly binom(m+D−1,D) templates, D=mh−|s|<h, since no part of the deficit can reach the digit cap 2h. This counts the displayed templates, not all optimal tied words. Each comes with its named pair split, which the [joint scalar lattice](https://github.com/eliottcassidy2000/math/blob/a72586f3fe9cbfa9534b044d4a6401cd9499ecec/research/pascal-carry-two-ledger-exact-smith-lattice.md) would constrain much more strongly if we required the even prefix to be scalar.

## Shift any permitted total at asymptotically optimal cost

Let an existing odd tied word from the all-base ledger theorem have total T and first positional sum X₀. If necessary, append two zeros so that its last digit is zero; this multiplies its transfer by q and preserves both ledgers. Write its normalized transfer as M J with M τ-fixed. For any product R of r paired blocks, the new even prefix R M τ(R) is also τ-fixed. If the ledgers of R are a,b, then those of τ(R) are −b,−a, so this padding shifts (X,Y) by (a−b,−a+b). Each new pair of R can contribute any integer in [−2h,2h]; to shift by δ use r=ceil(|δ|/(2h)). Thus the seed length plus 4r suffices, after the possible two zeros. The even-position capacity lower bound is 2 ceil(|T−s|/h)+1, matching the upper coefficient of |s|. This ties the [coherence-versus-cost distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) to an exact cost at zero total and a sharp leading cost at every fixed total. No prime-gap claim is made.
