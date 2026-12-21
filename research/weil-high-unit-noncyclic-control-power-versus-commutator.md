# Noncyclic outer control: high-unit order reads powers, not commutators

Extend [the cyclic lift calculation](euler-tower-stationary-high-unit-rail-split-test.md). Let p be odd, let the marked central kernel be K=⟨z⟩=C_(p^r), and let the marked outer group be H=⊕_i C_(p^(a_i)), where a=max a_i and r≥2a. The group Q extending H by K need not be abelian. Choose lifts x_i of the cyclic basis and write x_i^(p^(a_i))=z^(k_i); normalize the k_i modulo p^(a_i), writing k_i=0 for the zero class.

The quotient-fixing lifts of the full high-unit group ⟨1+p^a⟩ form an **abelian** group over that unit group. With ε_i the shift x_i↦x_i z^(p^(r−a_i)), and with a suitable choice of generator of the projected high units, their marked presentation is
```
p^(a_i) ε_i = 0,     p^(r−a) α = Σ_i k_i ε_i.
```
In particular every lift of 1+p^a has order p^(r−a+b), with b=max_i(a_i−min(a_i,v_p(k_i))). The entire high-unit extension splits exactly when every k_i is zero modulo p^(a_i). These statements are independent of all the commutator classes, even when those classes make the original extension nonsplit.

## Direct calculation

A quotient-fixing lift of u sends z to z^u and x_i to x_i z^(t_i). The power relations impose p^(a_i)t_i=(u−1)k_i modulo p^r. The commutators lie in K[p^a], since K is central and each x_i has p^(a_i)-th power in K. All units u≡1 mod p^a fix them. The commutators and power relations give a presentation of Q, since they reduce every word to a normal form z^v∏x_i^(v_i) of the original order. Thus the displayed congruences are sufficient as well; any lift is an automorphism since it is invertible on both the kernel and quotient.

For u=1+p^a its order is L=p^(r−a). The geometric sum S_L has valuation r−a, by the odd-prime lifting-the-exponent identity. The L-th power of the lift is the shift with coordinates S_L t_i. Because t_i≡p^(a−a_i)k_i modulo p^(r−a_i), and r−a≥a_i, this equals p^(r−a_i)η k_i with the same unit η at every coordinate. Thus the relation is Σ_i η k_i ε_i; replace α by a suitable unit power to normalize η. Also ⟨u⟩ acts trivially on the shift kernel, since all its shifts have order at most p^a. An extension of an abelian kernel by one cyclic generator acting trivially is abelian.

The gain b is basis-independent. The map x↦x^(p^a) induces a homomorphism H→K/K^(p^a) because changing a lift changes the value by a p^a-th power in K, and the class-two commutator term raised to binom(p^a,2) vanishes for odd p. The image of this homomorphism has exactly p^b elements.

## Which shorter rails split?

For u_B=1+p^B with a≤B<r put e=r−B. If v_p(k_i)<e, the order congruence fixes v_p(t_i)=B−a_i+v_p(k_i), forcing an i-th shift of order p^(a_i−v_p(k_i)) in the p^e-th power. If v_p(k_i)≥e, one can choose t_i=0. Thus the **minimum** lift order has exponent
```
e + max({ a_i−v_p(k_i) : v_p(k_i)<e and k_i≠0 } ∪ {0}).
```
A shorter rail splits precisely when e is at most all valuations of the nonzero power marks. One primitive power mark therefore makes every nontrivial high-unit subrail nonsplit. Conversely a pure-commutator extension (e.g. two order-p^a lifts with [x₁,x₂]=z^(p^(r−a))) can have a very real commutator and yet all these rails split.

This separates the named power extension from the alternating commutator read, as in the [complete-receipt atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/action-kernel-displacement-complete-receipt.md). Neither the abelian restricted-lift presentation nor its intrinsic gain establishes a recurrence for the next whole ordinary Aut group.
