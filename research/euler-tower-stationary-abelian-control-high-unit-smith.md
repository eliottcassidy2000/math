# Several outer control rails give an exact Smith test for the high-unit lift

Extend the [one-rail calculation](euler-tower-stationary-high-unit-rail-split-test.md). Let p be odd, H=∏_i C_(p^a_i), a=max a_i, r≥2a. Consider a central extension Q of H by a marked C_(p^r)=<z>, and choose lifts x_i of the named generators. Write x_i^(p^a_i)=z^k_i; the lifts may fail to commute. Let E be the group of quotient-fixing automorphisms whose kernel action lies in <1+p^a>.

Then E is abelian, with shift generators s_i of order p^a_i and one generator h lifting the unit 1+p^a. Set L=r−a. After rescaling the shift generators by the same unit, an exact presentation is
```
p^L h = sum_i k_i s_i,      p^a_i s_i=0.
```
Here the relation coefficients are read modulo p^a_i. In particular the extension of the high-unit rail splits iff all k_i vanish modulo p^a_i, even if the central extension Q itself is nonabelian. The commutator classes in Q do not enter this test.

## Proof

Each commutator [x_i,x_j] is central with order dividing p^min(a_i,a_j), since the indicated power of each x_i is central. Therefore 1+p^a fixes all commutators. The power relations require a lift h to act as z↦z^u, x_i↦x_i z^d_i with u=1+p^a and
```
d_i ≡ p^(a−a_i) k_i mod p^(r−a_i).
```
These conditions suffice: the marked central power and commutator relations give a presentation of Q by collecting every word into at most p^r∏_i p^a_i normal forms, which is its actual order. The map is invertible on kernel and quotient. The automorphisms acting trivially on both are precisely the independent shifts by z^(p^(r−a_i)) in x_i; conjugation by h acts on these shifts by u and hence fixes each.

Now take p^L iterations of h. The unit becomes identity, and the shift in x_i is d_i times the geometric sum of the p^L powers of u. The sum has valuation L. Dividing out p^(r−a_i) gives the coefficient k_i times a common unit modulo p^a_i, as stated. Changing a lift by any shift does not change its p^L power because L≥a≥a_i.

The largest invariant exponent is L+max_i(max(0,a_i−v_p(k_i))). For all the other invariant factors one may just take the Smith form of this single bordered diagonal matrix; no cocycle enumeration is needed. For two equal rails of length a, let s=min(a,v_p(k_1),v_p(k_2)). A change of shift basis puts the relation in the form p^s s_1, giving Smith exponents (s,a,r−s), with exponent zero omitted. This separates a mixed commutator in the original extension from the power digits that control the new high-unit lift. It describes a subgroup of restricted Aut, not a recurrence of the full tower.
