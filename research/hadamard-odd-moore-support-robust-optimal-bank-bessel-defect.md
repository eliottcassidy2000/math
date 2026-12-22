# Odd-size optimal repeated Moore support banks and the Bessel defect
2026-12-22. Extends Hardy's even-m equality geometry for Heraclitus's [repeated support tariff](https://github.com/eliottcassidy2000/math/commit/1974fa24be8409f4e592c477457b4bfb09ff280e). Named complement-pair oracle after trusted Gram only.

Let odd m>=5, M=binom(m,2), q=3a+b (b=0,1,2), shift pair multiplicities x=w-a. The constraints are triangle sums >=b and two-pair four-crossing sums >=b-a. For q>=2 existing minima are aM for b=0, (a+1)M-floor(m²/4) b=1, (a+1)M-floor(m/2) b=2.

**b=0:** all triangle sums zero by summing, and m>=5 forces all x=0 (fix vertex v, write x_ij=-x_vi-x_vj; triples off v force all x_vi equal and zero). Unique.

**b=1,2 negative shifts impossible:** a shifted edge uv of value k<=0 incurs incident sum >=b(m-2)-(m-3)k from its triangles. Deleting its two endpoints leaves the sharp triangle-only lower bound on m-2, valid also for negative shifts by the repeated-tariff induction (m=3 base one triangle). Its difference from the size-m optimum is exactly b(m-2). Hence negativity is strict and every zero edge forces x_uw+x_vw=b for all other w. For b=1,a>=1, reducing any x>1 to1 preserves all constraints, hence optimum binary. Mantel equality yields the complete bipartite zero graph with shore sizes (m-1)/2 and (m+1)/2; labeled count binom(m,(m-1)/2). Noiseless q=1 is excluded.

**b=2:** a zero path u-v-w-z closes uz, because x_uw=2 from uv, then x_uz=0 from wz. No zero triangle. Thus every nontrivial component is a complete bipartite K_(p,q), same-shore shifts2, and cross-component shifts>=1. Treat an isolate as K_(1,0). Relative to all-one extras, the savings of one component are pq-binom(p,2)-binom(q,2)=(p+q-(p-q)^2)/2. To save floor(m/2) for odd m, the sum of squared shore imbalances must equal1 and every intercomponent value must be exactly1. Precisely one component is almost balanced K_(r+1,r) (r=0 allowed), all others balanced K_(s,s).

If a>=2, crossing threshold<=0, every such partition works. Labeled count:
m! [z^m] I_1(2z) exp((I_0(2z)-1)/2),
I_0(2z)=sum z^(2s)/(s!)², I_1(2z)=sum z^(2r+1)/(r!(r+1)!). The unique unbalanced component has distinguishable shores; balanced components have factor 1/2. If a=0,1, crossings forbid a zero K_(2,2), so only K_(1,1) balanced components and singleton or P3 unbalanced. Conversely at most two zero edges in any four-crossing makes sum>=2, so all work. Count m(m-2)!!+3 binom(m,3)(m-4)!!. Unlike the even case, an odd repeated bank can omit a P3 at q=2, compensated by weight2 on its leaf pair; not allowed for distinct supports.

Exact replay: all 3^10=59049 boards x∈{0,1,2} at m=5, sum8, every triangle >=2 and disjoint pair crossing >=2-a; a=0,1,2 yields 45,45,70, exactly as formula.

Archive splices:
- [Moore integer-mate unbalanced components](https://github.com/eliottcassidy2000/math/commit/7dd3b29aa62c053b549d34f1a01b03423bbf523f): spectral feasibility must retain actual component type; here P3 survives as unique odd imbalance.
- [Odd balanced rectangle-shore penalty](https://github.com/eliottcassidy2000/math/commit/0a0aa5accd28da3a8c75943673992869e3ec47f8): one integral parity charge appears in squared shore imbalance rather than path length.
- [Gilbreath zero-guard matching](https://github.com/eliottcassidy2000/math/commit/2ca47460113302dbb334eba494cf67efc64dc129): adjacent marks share a cost; the exceptional P3 is the minimal shared-center component.

Finite robust support classification only; neither Moore-57 nor actual Gilbreath solved.
