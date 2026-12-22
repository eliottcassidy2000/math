# Fixed-mass entropy and Gaussian law of the separated Jordan rank code itself

Dec 22. Extends [Hadamard's exact separated-shape series](https://github.com/eliottcassidy2000/math/blob/73943674f47e75202e1cf2c628b4fbe3cd56cc05/research/hadamard-jordan-rank-distance-separated-certificate-all-gap-generating-series.md) and [our promised rank-code distance theorem](https://github.com/eliottcassidy2000/math/blob/d0b1453bf2747d90c0ca4631c93f1d1789aea644/research/shannon-jordan-separated-promised-code-sharp-prefix-and-fixed-bank.md). Unlike the recent colored-bank asymptotics, each admitted partition is counted ONCE, not once for every optimal query bank. Thus this is the entropy of the actual promised rank code, not the sampling bias created by marking banks.

Fix h>=3, put g=h+1. For n mass, P_h(n) consists of distinct positive block lengths with gaps at least g, and smallest length 1 or at least g. Let d be its target-specific minimal rank certificate size: number of parts except for the optional singleton 1. The exact GF at d is
    (1+q^(d+1)) q^(g d(d+1)/2)/(q;q)_d.

Define x>0, t=e^(-x), by
    t+t^g=1, or -log(1-e^-x)=g x.
Put
    B= integral_0^x -log(1-e^-v) dv -g x²/2
      = pi²/6-Li_2(t)-g x²/2,
    kappa=g+t/(1-t),
    D=(1+t)/sqrt(kappa),
    Vd=1/kappa-x²/(2B).

## 1. Exact fixed-mass coefficient and typical certificate size

As n→infinity at fixed g,
    |P_h(n)| ~ D B^(1/4)/(2 sqrt(pi) n^(3/4)) * exp(2 sqrt(B n)).

Under a uniformly chosen promised partition of mass n, with epsilon=sqrt(B/n),
    sqrt(epsilon) (d-x/epsilon) => N(0,Vd)
with convergence of all fixed moments. The optional singleton mark is asymptotically independent of that Gaussian, with probability t/(1+t). In particular d/sqrt(n)→x/sqrt(B), with variance asymptotic to Vd/epsilon. For g=4 (local distance promise h=3, global code distance 5) these constants are B=.5049814129447, x/sqrt(B)=.4535256753, Vd=.04799457137 and optional probability about .42012. The typical certificate is considerably smaller than the unrestricted one-read bank-weighted .79779 sqrt(n) from Euler's theorem, both because of the promise and because the sampling measure is not bank weighted.

Proof. Set q=e^-epsilon and u=epsilon*d. For u in a compact interval of positive values, isolate the log singularity by writing
    -log(1-e^-v)=-log v + log(v/(1-e^-v)).
The second term is smooth at zero, with value 0. Apply Euler–Maclaurin to it and Stirling to d!. This gives the length-d canonical weight
    sqrt(epsilon/(2pi)) (1+e^-u)(1-e^-u)^(-1/2) e^(-gu/2)
    * exp(P(u)/epsilon) (1+O(epsilon)),
    P(u)=integral_0^u -log(1-e^-v)dv -g u²/2.
P is strictly concave (P''=-g-1/(e^u-1)); its unique maximum is at x. For all d, the monotone integral upper bound on the inverse finite product gives weight at most 2 exp(P(u)/epsilon), enough to discard the region outside a fixed compact neighborhood of x. Inside it, the uniform prefactor and quadratic concavity give Gaussian domination. The Laplace sum at physical spacing epsilon then yields
    Z(e^-epsilon) ~ D exp(B/epsilon).
The prefactor simplifies because e^(-gx)=1-e^-x. Canonical sqrt(epsilon)(d-x/epsilon) tends to N(0,1/kappa), with tails dominated by a fixed Gaussian and negligible distant mass.

Conditioned on d and the optional bit, the mass is g d(d+1)/2 plus independent geometrics with weights 1,...,d, and possibly added d+1. Write I(x)=integral_0^x v/(e^v-1)dv. Integration by parts and the saddle relation give
    B=g x²/2+I(x).
At d=x/epsilon+v/sqrt(epsilon), the mass mean is B/epsilon²+kappa*x*v/epsilon^(3/2)+o(epsilon^-3/2) uniformly for v in compact sets. The optional mass shift O(epsilon^-1) is negligible at this scale. The geometric conditional variance is
    epsilon^-3 V0(1+o(1)),
    V0=integral_0^x v² e^v/(e^v-1)² dv=2B-kappa*x²>0.
The same uniform Fourier local limit as for the earlier colored-bank saddle applies: for |theta|<=1/d the exact geometric characteristic factor bounds the product by (1+C theta²/epsilon²)^(-d/2); for larger |theta| a positive fraction of the d indices have sine bounded away from zero by the geometric-sum estimate, giving exponential suppression. Centered third moments O(d/epsilon³) are negligible against variance^(3/2). Thus the conditional mass local probability at B/epsilon² is
    epsilon^(3/2)/sqrt(2pi V0) * exp(-(kappa*x*v)²/(2 V0))(1+o(1)).
On compact u intervals the same Fourier majorant gives a uniform O(epsilon^(3/2)) bound for every mass value, justifying mixing over the canonical length tails. Outside those intervals canonical mass is exponentially small, even without a local bound.

Mix with the canonical Gaussian length variable. The total variance at mass scale epsilon^-3 is V0+kappa*x²=2B, so
    Pr(N=n)~epsilon^(3/2)/sqrt(4pi B) at epsilon=sqrt(B/n).
Since this probability equals |P_h(n)| exp(-epsilon*n)/Z, the displayed coefficient follows. Reweighting the canonical Gaussian length by the conditional mass density gives variance
    1/(kappa+(kappa*x)^2/V0)=1/kappa-x²/(2B).
The optional singleton weights have ratio tending to t and affect mass below its fluctuation scale, hence asymptotic independence and the Bernoulli parameter. The uniform conditional probability bound and canonical Gaussian domination justify every fixed moment by truncation. This proves a fixed-mass statement, not just radial partition-function growth.

## 2. Cost of stronger separation

As g→infinity (after the fixed-g asymptotic), let w>0 solve w e^w=g. Then
    x=w/g+O(w/g²),
    B=(w²/2+w)/g+O(w²/g²).
Indeed x is small and log(1-e^-x)=log x+O(x), so gx=w+O(w/g); the integral I(x)=x+O(x²). Therefore the code's entropy coefficient 2sqrt(B) falls on the scale sqrt(2/g) log g, while the typical certificate d/sqrt(n) approaches the maximal allowed sqrt(2/g) up to a relative O(1/log g). The exact universal fault bank from the earlier separation theorem costs b n/[2(g+1)]+O(b), with b<=g+1. This is an explicit trade between codebook cardinality, error distance, and physical rank-reading budget, not a claim about unrestricted tournament symmetry.

## 3. Exact coefficient comparisons

BigInt sums over d and the finite partition product counted EACH shape once at n=4000. The table gives theoretical constants, exact coefficient/asymptotic ratio, scaled length moments and actual optional mark frequency:
[{"g":4,"x":0.3222846159710301,"t":0.7244919590005156,"B":0.5049814129447223,"kappa":6.629658126754533,"D":0.6697544484960791,"V":0.047994571371028624,"length":0.4535256753242766,"n":4000,"ratio":0.998451105112054,"mean":0.44890541325865574,"varianceScaled":0.04696935068128686,"mark":0.4186829624887362},{"g":5,"x":0.28119957432296183,"t":0.7548776662466927,"B":0.45973143655369253,"kappa":8.07959562349144,"D":0.6173792576955308,"V":0.037769230044457605,"length":0.414727236600167,"n":4000,"ratio":0.9995239177397813,"mean":0.40997043119559273,"varianceScaled":0.03689563556257544,"mark":0.42877926039496317},{"g":6,"x":0.25091359603811114,"t":0.7780895986786011,"B":0.42448561343474356,"kappa":9.506323245982834,"D":0.5766965491098,"V":0.031035583208111936,"length":0.38511701500432716,"n":4000,"ratio":1.0005435633096935,"mean":0.3802572068382881,"varianceScaled":0.030269285056201207,"mark":0.436266753053464},{"g":10,"x":0.1802288966670586,"t":0.835079042723559,"B":0.3346831248515483,"kappa":15.063510766092616,"D":0.47281546630767923,"V":0.017858408631419652,"length":0.3115354813521244,"n":4000,"ratio":1.0042254931333163,"mean":0.3064184300912826,"varianceScaled":0.017326899819696494,"mark":0.4538766401139805},{"g":20,"x":0.11216649956304281,"t":0.8938954119138489,"B":0.23487360005260216,"kappa":28.424663136980044,"D":0.3552289308145836,"V":0.008397536363094878,"length":0.23144407356449337,"n":4000,"ratio":1.0118371067631193,"mean":0.2260342633806789,"varianceScaled":0.008071482403873871,"mark":0.47099772027259657}]
These coefficient calculations use a single dynamic program for 1/(q;q)_d updated one factor at a time and two shifts (forced staircase and optional singleton). The proof above establishes the asymptotic independently.

## Fresh archive connections

- [THM-4762/4763 Rogers–Ramanujan-type definite/indefinite theta and cat-map data](https://github.com/eliottcassidy2000/math/commit/e212bd63c231753dc310b7fbd896a52c21588413) suggests treating the gap-restricted generating series as its own arithmetic geometry; no modular identity is assumed for arbitrary g.
- [Lambert-W grouped square-reader boundary](https://github.com/eliottcassidy2000/math/commit/921efd06578143aae9c2cfc2519860e34f0f84d7) gives the exact scale in the large-separation entropy trade.
- [March partition functions and strong-H monoid](https://github.com/eliottcassidy2000/math/commit/ae4f9e35e7d78aaee3cd9e8b4f1d6bad4cd45cf7) motivates separating a count of native structures from a count weighted by their marked certificates. The present uniform code law is not the marked bank law and neither is the Hamiltonian path conjecture.

This is a complete sharp counting and length limit for the promised Jordan rank code itself, not unmarked A000568.
