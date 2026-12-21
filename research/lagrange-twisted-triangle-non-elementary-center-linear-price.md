# A linear center for the twisted triangle clock

[Weil's twisted triangle bank](https://github.com/eliottcassidy2000/math/blob/c8acd93f372707c651417cc00fb71f27da3ca150/research/weil-mixed-orbit-shared-commutator-center-depth.md) has m triangles, rotating the triangles and swapping the last two marks on return. For m=2^k the elementary-center, shared-square minimum is 2^(3m+1). If unrestricted central squares are allowed, the center need only have order 8m, while any center has order at least 4m. Both bounds multiply by 2^(2m) to price the carrier. This changes the price without changing the named mask or the return permutation.

## Construction

Use an additive cyclic center C of order 2^(k+3), with generator g and distinguished involution z. Let J act on C by multiplication by 5. The valuation v₂(5^(2^k)−1)=k+2 follows by induction from factoring the next difference into (5^(2^k)−1)(5^(2^k)+1); the second factor has valuation one. Thus J^m g=g+z and J^(2m) acts trivially on C. Set w_i=5^i g for i=0,…,m−1.

For each i adjoin x_i,y_i with the only nontrivial commutators [x_i,y_i]=z, with x_i²=z+2w_i and y_i²=0 (additive notation on C). The two new binary coordinates per i and C give a group of order |C|·2^(2m). For example a normal-form cocycle is the sum of coordinate carries multiplied by the assigned squares, plus descending-pair products times z. Its cocycle identity follows from ordinary binary carry and bilinearity of the pair term. The form on the new binary coordinates is nondegenerate, so C is the whole center.

Define the third mark t_i=(x_i y_i)^(-1) w_i, where a central additive symbol denotes multiplication by its central element. Then x_i y_i t_i=w_i. The three marks have the triangle commutator mask, and t_i²=0 since (x_i y_i)²=2w_i.

Send each triple to the next; on the return send (x_(m−1),y_(m−1),t_(m−1)) to (x_0,t_0,y_0). The product on return is w_0+z, exactly Jw_(m−1). Squares are compatible, since 2(w_0+z)=2w_0; the commutator presentation gives a homomorphism. The induced maps on C and the binary quotient are invertible, so it is an automorphism. The marks generate all of C as their first triangle product is g.

## Lower bound

In any rotated carrier the triangle product w_i is central and J^m(w_i)=w_i+z, J^(2m)(w_i)=w_i. Since m is a power of two, its orbit has exactly 2m elements. Zero is fixed and not in the orbit. The same holds in the 2-primary component after projecting w_i there, since z survives and the projection commutes with J. A finite abelian 2-group with more than 2m elements has at least 4m. Finally the center quotient has exactly 2^(2m) elements by the rank of the mask.

At m=4 this gives order at most 8,192 instead of the elementary-center price of 8,192 (so no gain yet). At m=8 it gives at most 4,194,304 instead of 33,554,432. The construction explains what the binary endpoint test was actually pricing: it bounds the length of an elementary Jordan chain, not the size of a carry stored in a cyclic center. Since the square relations now use 2w_i, this does not contradict the elementary/shared-square theorem. It is not an ordinary automorphism-tower step.
