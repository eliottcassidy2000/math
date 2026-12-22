# Eventual exact odd weighted Ferrers balance by named jump intervals

22 December 2026. Erdős #151 local weighted Ferrers tariff. **Theorem: every sufficiently large odd row count has exactly the balanced minimizing reduced sign/mass profile.** Together with the all-even proof and the exact through-100 table, this leaves only a finite intermediate range, with no effective threshold supplied here. It is not a proof of #151 or of the local formula at every finite row count.

This closes the missing *asymptotic lattice* comparison, beyond the Gaussian limit. It uses the energy-distance identity suggested in 25f24067901feb5e9a9530f94207b53e52cf5ebf, the square-root window b587a8b9dbb5a48708b3980e6877c690f0eb01e8, and the corrected equal-mass kink bound 8e4d240ce5471470be93c20c34bbe0990f9e99a1. In particular it does not use the retracted factor-of-two version of the kink bound.

## 1. Exact CDF-square penalty

Let m=k+l odd, t the positive mass, a=t/k,b=(1-t)/l, X=a Bin(k,p), Y=b Bin(l,p) independent. Let f_(2j)=(4^j/binom(2j,j)-1)/(2j) be the exact all-even minimum F. Integrating the elementary energy-distance identity against dp/p gives

    F = t f_(2k)+(1-t) f_(2l)+E,
    E = integral_0^1 dp/p integral_R (F_X(u)-F_Y(u))^2 du >= 0.

For clarity, the identity follows by writing |x-y| as the integral of the indicator that u lies between x and y, then taking expectations; subtract half the corresponding self-pair expectations.

Assume first a>=b (otherwise exchange the shores). A jump of F_X at ai, i>=1, has size Delta_i(p)=P(Bin(k,p)=i). If ai lies strictly between bj and b(j+1), put theta_i={ai/b}. On that interval F_Y is constant and F_X has a jump of size Delta_i, with no other interior jump because a>=b. For any levels on the two pieces the squared discrepancy integral is at least

    b theta_i(1-theta_i) Delta_i(p)^2.

Indeed minimize L z^2+R(z+Delta)^2 over z, with L=b theta_i,R=b(1-theta_i). Different X jumps occupy distinct intervals, and cases of coincident jumps contribute zero. Integrating in p gives the exact lower bound

    E >= b sum_i theta_i(1-theta_i) J_(k,i),
    J_(k,i) = integral_0^1 Delta_i(p)^2 dp/p
            = binom(k,i)^2 / [2i binom(2k,2i)]
            = [binom(2i,i) binom(2(k-i),k-i)]/[2i binom(2k,k)].

Use only indices whose enclosing intervals are within Y's finite grid. This lower bound is independent of the matching of levels outside those intervals. For 1<=i<=k/2, central-binomial estimates give J_(k,i)>=c i^(-3/2) with absolute c>0.

## 2. Bound the imbalance by an absolute constant

For every globally minimizing odd profile the previously proved localization gives

    k,l = m/2 + O(sqrt(m)),
    |2t-1|=O(m^(-3/4) sqrt(log m)),
    F <= f_(m-1).

The grouped even-shell term t f_(2k)+(1-t) f_(2l) differs from f_(m-1) by O(m^-3/2), by the even binomial expansion and the above drift bound. Therefore E=O(m^-3/2).

Let eta=|a/b-1| after ordering the shores so a>=b. Here a,b are comparable to 1/m and eta=o(1). If eta=0 there is nothing to prove. For 1<=i<=L=min(floor(m/10),floor(1/(2 eta))), the enclosing Y interval exists, i<=k/2, and theta_i=i eta<=1/2. The bound from Section 1 gives

    E >= c' b eta sum_(i<=L) i^(-1/2) >= c'' b eta sqrt(L).

If eta>=1/m then L>=c'''/eta and the resulting E>=c''''sqrt(eta)/m, together with E=O(m^-3/2), implies eta=O(1/m). If eta<1/m the same conclusion is automatic. Restoring the original labeling, it follows from t/k=(1+O(1/m))(1-t)/l that tm-k=O(1).

Hence |k-m/2|=O(m^(1/4)sqrt(log m))=o(sqrt(m)). The **corrected** equal-mass kink theorem guarantees t=1/2 uniquely whenever d/sqrt(m)<2/pi-epsilon, where d=|l-k|. All the profiles under consideration eventually satisfy that bound. Therefore t is exactly one half at every sufficiently large optimum. With t now fixed, eta=O(1/m) proves d=O(1).

This step is the missing improvement that makes the local mass variable exactly disappear; it does not compare 2/pi with 2/sqrt(3) in the wrong direction.

## 3. The fixed-d lattice penalty excludes every imbalance d>=3

If unbalanced optima occur for infinitely many odd m, take a subsequence of fixed odd d=l-k>=3, allowed by the preceding absolute bound; assume k<=l. At exact equal mass a=1/(2k), b=1/(2l), theta_i={d i/k}. For i=1,...,k-1 the enclosing Y interval lies inside the common [0,1/2] range.

For any compact subinterval of 0<i/k<1, Stirling's formula uniformly gives

    J_(k,i) = (1+o(1))/(2 sqrt(pi) k^(3/2) (i/k)^(3/2) sqrt(1-i/k)).

Because each summand in the CDF penalty is nonnegative, we can restrict to i/k in [epsilon,1/d] and take a Riemann limit, then epsilon down to zero. This yields

    liminf k^(3/2) E >= (1/(4 sqrt(pi))) integral_0^(1/d)
                   (d u)(1-d u)/(u^(3/2) sqrt(1-u)) du.

Substitute v=d u. The integral is

    sqrt(d) integral_0^1 v^(-1/2)(1-v)/sqrt(1-v/d) dv
       >= (4/3)sqrt(d).

On the other hand the optimality budget, now at fixed d and t=1/2, is

    E <= f_(m-1) - (f_(2k)+f_(2l))/2
      = sqrt(pi/2)/(2m^(3/2)) + o(m^-3/2).

Since m/k->2, this gives limsup k^(3/2) E <= sqrt(pi)/8. The lower bound is sqrt(d)/(3 sqrt(pi)), strictly greater than sqrt(pi)/8 for every d>=3 (equivalently (4/3)sqrt(d)>pi/2). Contradiction.

Therefore d=1 eventually. The exact balanced mass point t=1/2 and known deletion identity produce precisely the paired even value. All arguments concern the sharp local weighted expected edit cost.

## What remains

The above proof is asymptotic: it proves existence of an integer M0 beyond which every odd count is exactly balanced. It does not provide an explicit M0; the finite verification through 100 has not been shown to cover the entire intervening interval. Quantifying the moment, Stirling and kink bounds may close this finite range. The general graph-theoretic reduction of Erdős #151 also remains open.

The key added object is the *named interval between two adjacent jumps*. It retains fractional alignment of the two row lattices, which the Gaussian approximation loses, and it has an exact beta coefficient J_(k,i).