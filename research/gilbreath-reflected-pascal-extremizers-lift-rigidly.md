# Compressed reflected-wall extremizers lift rigidly

[Gauss's odd disjoint-union reduction](https://github.com/eliottcassidy2000/math/blob/0ee1973baf8d56c3099f7652f3f236d6030daf99/research/gauss-gilbreath-reflected-pascal-disjoint-union-generator-infinite-frontier.md) and [Ellis–Sudakov, Theorem 4](https://arxiv.org/pdf/1010.4877) identify the minimum trace cost in sufficiently large degree and classify the compressed extremizer. No extra active bits can hide in a minimum before compression. More precisely, whenever the extremal compressed support is a pair of power-set blocks each of size at least two, **every lift of the same sparsity and degree** is a relabeling of that compressed polynomial with unused variables adjoined. This covers all sufficiently large degrees, and it does not assume the defect is affine.

## Keep the original outside variables

Let f be the polynomial of degree d, invariant under simultaneous bit complementation, with f(0)=0. Choose a degree-d monomial on a set J. Write x for all variables outside J and y for variables in J. Compress by identifying every x with z. The compressed canonical support comes from a partition A∪B=J∪{z} into power-set blocks, with z∈A. Write U=A\{z}, V=B. Thus both U and V are nonempty. In this compressed polynomial, the monomial omitting a nonempty T⊆J∪{z} occurs exactly when T is contained in one block.

Compression preserves the number of monomials in the equality case. Hence **each compressed monomial has exactly one preimage**, with none mapping to a canceled monomial. Expand the original polynomial by its y-support as

    f(y,x) = Σ_(F⊆J) y^(J\F) c_F(x).

The omitted-support dictionary now gives all possible coefficient shapes:

    c_empty = 1;
    c_F = 1+h_F(x) for nonempty F⊆U;
    c_F = h_F(x)   for nonempty F⊆V;
    c_F = 0        if F meets both U and V,

where each h_F is a single nonconstant squarefree monomial in x. Indeed the term without z omits F∪{z} and the term with z omits F. This step retains the full outside support of every lifted term; it does not assume any of those lifts use just one variable.

## A mixed omitted set forces all outside monomials to agree

Complement invariance gives f(y+1,x)=f(y,x+1), so

    c_F(x+1) = Σ_(G⊆F) c_G(x).

If F is mixed, the left side is zero. First put F={u,v} for u∈U, v∈V. The right side is 1+(1+h_u)+h_v, so h_u=h_v. All singleton monomials equal one h.

For any nonempty S⊆U, use F=S∪{v} with a fixed v∈V. The constants from the U subsets (including the empty subset) sum to zero. The other nonzero coefficient is h_v, giving

    Σ_(∅≠G⊆S) h_G = h.

Induct on |S|. The 2^|S|−2 nonempty proper subsets have an even count, so h_S=h. For a nonempty S⊆V use F=S∪{u}; the constant from c_empty cancels the one from c_{u}, and the same induction applies. This recovers every original h_F exactly.

Finally a singleton F gives an original term y^(J\F)h of degree d−1+deg h. Therefore deg h≤1, and h was nonconstant, so it is one specific outside variable. Every other outside bit is unused. In particular equality before compression has exactly the balanced pattern-or-complement witnesses, on d+1 active address bits, under the stated equality hypothesis. The argument does not classify small-degree compressed supports that are not balanced two-block generators and makes no claim about consecutive-prime tails.

The lifting test is an instance of the [hidden mixed-direction principle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): no single compressed support records which outside variable supplied it, but comparing a mixed omitted set forces all its apparent lifts to agree.
