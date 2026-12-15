# Arbitrarily many degrees of polynomial Smith probes can miss an order

This extends the [recentering example](https://github.com/eliottcassidy2000/math/blob/4de59a0f6945a7a8c8a09ffed9f79ef41029f0be/research/marked-smith-power-clock-recentered-orders.md) and is distinct from [matching finitely many moments](https://github.com/eliottcassidy2000/math/blob/8a7541d056d725137dca82d166ad1aa0dfaa7ea3/research/marked-smith-clock-arbitrary-moment-blindness-one-number-field.md). Here we match the **full** Smith list for every power of **every** polynomial probe below a prescribed algebraic degree. In particular, all scalar translates together can be insufficient.

**Theorem.** Fix any prime p, d≥2, and s≥1. There exist a number field K of degree 2d, a single primitive integral α, and s+1 distinct orders R₀,…,Rₛ containing α, identical locally away from p, such that:
* For every f in Z[t] of degree <d, every k≥1, and every prime, multiplication by f(α)^k has the same Smith factors locally in all the orders.
* There is a monic g of degree d for which the least p-Smith exponent of multiplication by g(α) on Rₐ is exactly s−a. Thus one degree-d probe separates **all** the orders, and the degree cutoff is sharp for this family.

## Local construction

Choose K by a monic degree-2d polynomial irreducible mod p; global irreducibility follows, and the completion E=K⊗Q_p is the unramified degree-2d extension. Denote its degree-d unramified subfield by F. Choose a generator b of the residue field of F over F_p and a monic g in Z[t] lifting its minimal polynomial mod p. By Hensel there is a root β in O_F reducing to b, and g'(β) is a unit. Let y in O_E reduce to an element outside the residue field of F. Choose α∈O_K with
```
α ≡ β+p^s y  (mod p^(s+1) O_E).
```
Such a choice exists by the finite quotient isomorphism O_K/p^(s+1) ≅ O_E/p^(s+1). The local field Q_p(α) has residue degree at least d and divisible by d. A proper subfield of E with this property must be F, which cannot contain α: otherwise (α−β)/p^s would reduce to an element of its residue field. Hence α is primitive over Q, too.

Use the unital local orders Λₐ=O_F+p^a O_E for 0≤a≤s. They contain α; they are distinct since O_E/O_F is free of rank d over Z_p (extend a residue field basis). The corresponding global order is the pullback of Λₐ/p^s O_E to O_K; all completions outside p are maximal.

## Full equality below the cutoff, exact separation at the cutoff

Let f≠0 have degree <d. Divide out the largest common p-power p^v from its coefficients. The reduction of the remaining polynomial is nonzero of degree <d and cannot vanish on b. Thus u=p^(−v)f(α) belongs to Λₐ and has unit residue. Its inverse is in Λₐ: find an inverse mod pO_E in O_F using the residue field, then use a convergent geometric series in Λₐ. Multiplication by u^k is unimodular on this order, so the entire list is the constant kv with multiplicity 2d. The zero polynomial also gives identical probes. At all other places the orders coincide.

For degree d, Taylor expansion gives g(α)≡p^s g'(β)y mod p^(s+1)O_E. The reduction of g(α)/p^s is outside the residue field of F, since g'(β) reduces to a nonzero element of that field. Hence p^(−h)g(α)∈Λₐ exactly when h≤s−a for h≥0. For any unital order Λ, the least Smith exponent of multiplication by z equals the greatest h such that p^(−h)z∈Λ, since it suffices and is necessary to check preservation of the order after division (necessity tests on 1). This proves the sharp threshold.

## Which extra observation matters?

The reduced mark has a degree-d relation, and the first useful probe is a lift of that relation, not an arbitrary high power of a degree-one shift. A monic lift differing from g by p times a polynomial need not work at depth s: the comparison keeps the local root and the precision of its lift. This is a model for choosing source-native probes in the [Project 11 row comparison](https://github.com/eliottcassidy2000/math/blob/da08c50046605b80ef6f42dc7c3fab6fbd4fbd8e/research/marked-quotient-smith-power-clock-and-adelic-second-moment.md), not a claim that the source quotient has this unramified carrier or that the probe satisfies its weight or height budget.
