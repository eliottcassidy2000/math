# Cycle 095 — exact Bailey inversion and Rogers–Ramanujan pair in ramified Gram rank

Manifest 000095 title only, independent q-series and matrix arithmetic. Roots: [Pisano and Rogers–Ramanujan modular labels](https://github.com/eliottcassidy2000/math/commit/fe709afcd37d20186f3618b408dceb4342e50c67), [six Rogers–Ramanujan divisor families](https://github.com/eliottcassidy2000/math/commit/33f9f99615a8cd9fa5f6a0f4309f2335834a0fd6), [cat-map modular signature axis](https://github.com/eliottcassidy2000/math/commit/e212bd63c231753dc310b7fbd896a52c21588413). q-series context: [Andrews–Berkovich, Bailey chain and Jacobi triple product](https://www3.risc.jku.at/publications/download/risc_2082/Bailey.pdf). Extends 094's exact corank eigenbasis to explicit inverse and infinite-rank absorption products.

Use t=p^-1, Q_j=(t;t)_j, corank D_h starting n with asymmetry c. Moments mu_r = E f_r(D_h)=t^(hr(r+c)) Q_n Q_(n+c)/(Q_(n-r) Q_(n+c+r)). Let B_(d,r)=1/(Q_(d-r) Q_(d+c+r)) for r<=d, zero otherwise; f_r(d)=Q_d Q_(d+c) B_(d,r). Then the entire law is
 Pr(D_h=d) = 1/(Q_d Q_(d+c)) sum_{r=d}^n I_(r,d) mu_r,
where
 I_(r,d)=(-1)^(r-d) t^((r-d)(r-d-1)/2) (1-t^(c+2r)) Q_(c+r+d-1)/Q_(r-d),
with special I_(0,0)=Q_c. This is exact Bailey inversion of the corank filtration. Proof I=B^-1: diagonal elementary. For r>d in (I B)_(r,d), ratio Q_(c+r+j-1)/Q_(c+j+d) is polynomial in t^j of degree r-d-1. Put u=r-j; remaining weighted sum of each monomial degree k<r-d is proportional to sum_[u] [r-d u]_t (-1)^u t^(u(u-1)/2-ku)=prod_(i=0)^(r-d-1)(1-t^(i-k))=0. Hence all offdiagonal terms cancel.

As n->infinity, mu_r->t^(hr(r+c)), absolute domination of the inverse series by quadratic exponents justifies passage termwise. In particular for square matrices (c=0) exact probability of completed ramified descent D_h=0 is
 P_(h,0)=1+sum_(r>=1)(-1)^r t^(hr²+r(r-1)/2)(1+t^r)
        =sum_(r∈Z)(-1)^r t^(((2h+1)r²-r)/2)
        = (t^h,t^(h+1),t^(2h+1); t^(2h+1))_infty.
Last step Jacobi triple product, with (a_1,...;q)_infty=product_(i,j>=0)(1-a_i q^j).
For excess one column (c=1), ratio Q_(c+r-1)/Q_r=1; folding r↔-r-1 in inverse gives
 P_(h,1) = (t,t^(2h),t^(2h+1);t^(2h+1))_infty/(1-t).
The finite rank formulas and probability identities thus literally generate the Rogers–Ramanujan pair at h=2:
   P_(2,0)/Q_infty = product_(j>=0) [(1-t^(5j+1))(1-t^(5j+4))]^-1,
   (1-t) P_(2,1)/Q_infty = product_(j>=0) [(1-t^(5j+2))(1-t^(5j+3))]^-1.
This is NOT a numerical analogy: these are the two standard mod5 products obtained from a real random prime-power matrix rank event.

For every c>=1 the same folding yields
 Q_c P_(h,c)=sum_(r∈Z) (-1)^r t^[h r(r+c)+r(r-1)/2] product_(i=1)^(c-1)(1-t^(r+i)).
Terms at r=-1,...,-c+1 vanish, reflected pair r↔-r-c folds into exact factor (1-t^(c+2r)) times positive-side term. Expanding the finite product yields a finite linear combination of Jacobi triple products at modulus2h+1, with z=t^(h(c+1)+j) for j=0..c-1. Thus ALL rectangular offsets have exact theta readout. Height1 square reduces to Q_infty, as it must.

Numerical example p2: square h1..4 0.2887880951,0.6274408698,0.8126525868,0.9062595367; one extra column 0.5775761902,0.8908614964,0.9726599455,0.9931641202. p3 h2 square .8519083020, gap1 .9821682895. For n8 earlier finite probabilities tend to these exact products. This connects prime-power rank, Rogers–Ramanujan modulus5, higher odd-clock partition products and Gram inertia; no claim about Fermat primality or global Weil positivity.
