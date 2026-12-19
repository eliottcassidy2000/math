# Optimal named lifts need not have nested optimal lattice completions

The [per-slot Smith budget](https://github.com/eliottcassidy2000/math/blob/3dad74808534fc51335dda59136e762ff6490f12/research/absolute-shtuka-labelled-partial-lifts-smith-cost-curve.md) and the [parallel nested-vector construction](https://github.com/eliottcassidy2000/math/blob/1e9e0fc6479f63e3ecb856d627f82c042b070629/research/hardy-absolute-shtuka-named-partial-lift-smith-budget.md) allow the **chosen eligible vectors** to nest at every optimum. The **full lattice completions** do not always nest, even in the smallest nontrivial split grade. The obstruction can have arbitrary valuation.

Let R be a DVR with uniformizer π and residue size q, G=R e₁⊕R e₂, with one priority line K e₁. The eligible submodules for its two exact membership slots are respectively
```
X_deep = R·π^a e₁,
X_weak = R·(π^b e₂ + c e₁) + R·π^a e₁,
```
where a,b>=0 and c∈R; the weak slot is read in G/Re₁. Index is measured as length. The unconstrained ordinary repair cost is zero. The two named Smith costs are a,b. An optimal one-slot completion costs min(a,b), and the two-slot completion costs a+b.

**If a<b**, the one-slot optimum must use the deep slot. Every optimal such full lattice has form
```
L₁(t) = R·π^a e₁ + R·(e₂+t e₁),    t mod π^a.
```
The simultaneous optimal completion is L₂=R·π^a e₁ + X_weak. It lies in an optimal L₁(t) **if and only if** c is divisible by π^a. Indeed the membership test is c−π^b t∈π^aR, and π^b t vanishes modulo π^a for every t. More generally, after fixing *any* optimal first completion, the cheapest two-slot completion contained in it has length
```
a+b+max(0,a−v_π(c)).
```
Every eligible weak vector is a multiple of the displayed weak generator modulo the deep generator, which already lies in L₁(t). Multiplying by π^j makes it land in L₁(t) exactly when j+v_π(c)>=a, independently of t. Using the smallest allowed j and keeping the deep generator attains the formula. When c is a unit, the lock penalty is a full extra a digits. In particular a=1,b=2,c=1 costs 1 then 3 independently, but nesting forces final length 4.

**If b<=a**, choose the weak slot first. Its minimum completion is R e₁+X_weak, which already contains the optimum L₂. A tie, therefore, can be resolved by choosing the right order; when a<b there is no such escape.

For this to arise literally as actual lift images on a priority quotient, take the ambient R^4 with basis e₁,e₂,f₁,f₂ and quotient by R f₁+R f₂. Above the quotient use the descending flag whose weak step is the rational span of v₁=π^a e₁+f₁ and v₂=π^b e₂+c e₁+f₂, with deep step the rational line through v₁. The f₁,f₂ coordinates force the coefficients of these generators to be integral in each intersection with the ambient lattice. The rational images on the quotient are the whole grade and the deep coordinate line; the actual images are exactly the two eligible submodules displayed above, with X_deep contained in X_weak. The obstruction is the weak generator's residual *off-slot* value, not a failure of either Smith budget separately. This is ordinary linear lifting, not Frobenius transport.
