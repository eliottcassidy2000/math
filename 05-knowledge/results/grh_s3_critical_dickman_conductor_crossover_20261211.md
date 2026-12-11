# Overnight checkpoint 6: the square-root coefficient transition has a Dickman clock

**Unconditional signed theta-coefficient variance, not prime cancellation or GRH.** The [all-moduli dual shell](grh_s3_all_moduli_ramified_dual_lattice_variance_20261211.md) resolves one fixed critical band and a previously hidden polylogarithmic range. At the same scale Q comparable to sqrt(X), prime moduli can retain variance of order X while primorials give o(X). For primorials the missing mass returns on a Dickman profile, not at a universal value of Q/sqrt(X).

Let a(n), w, its radial dual W, and the positive square-mean constant κ be as in the all-moduli proof. Write V(X,Q) for the variance summed over all Q classes. Put L=Q/sqrt(X), N_d=1 for 23|d and 23 otherwise, and

    B(Y) = (1/Y) sum_{n>=1} |a(n)|² |W(n/Y)|²,
    B(∞) = κ integral_0^∞ |w(v)|² dv.

We take w nonzero. The previous square-mean estimate plus rapid decay gives bounded continuous B, with B(Y) going to zero faster than every positive power of Y as Y tends to zero, and B(Y)->B(∞) as Y tends to infinity.

## A pointwise all-modulus profile

For L bounded by any fixed power of log Q,

    V(X,Q)/X = sum_{e|Q} [φ(Q/e)/Q] B(N_(Q/e) L²/(4e²)) + O_w((1+L)^10 τ(Q)/Q).

Identify e exactly as gcd(U,Q) for a uniform class U mod Q. The formula remains valid with even and ramified moduli; neither N nor the gcd distribution is replaceable by a universal constant at critical scale.

Indeed the previous exact dual shell and Parseval give the contribution of conductor d|Q as 1/(Q Y_d) times the primitive additive average of the dual norm squared, with Y_d=N_d d²/(4X). The unit-inverse and conductor phase permute or cancel before summation. Expand that squared norm. The diagonal is φ(d) times sum |a(n)W(n/Y_d)|². The off-diagonal Ramanujan sum c_d(m-n) has absolute value at most |m-n| for m!=n: the formula μ(d/g)φ(d)/φ(d/g) with g=gcd(d,m-n) gives a bound g prime power by prime power. With u_m=a(m)W(m/Y_d), the remaining absolute value before dividing by Q is at most

    (2/Y_d) (sum m|u_m|)(sum |u_m|).

Use |a(m)|=O(m), for example by counting lattice points in the two norm ellipses. At Y_d>=1 the expression is O_w(Y_d^4), while for Y_d<=1 it is O_(w,A)(Y_d^A) for any fixed A by the rapid decay of W. Summing d and using Y_d<=23L²/4 proves the stated bound (with room in the displayed exponent). The arithmetic identity behind the profile is simply # {U mod Q : gcd(U,Q)=e} = φ(Q/e), including U=0.

For c>0 fixed, along Q prime tending to infinity with L->c, the limit is B(23c²/4). Along Q=23p with p prime tending to infinity it is

    (22/23) B(c²/4) + (1/23) B(c²/(4*23)).

The summands use e=1 and e=23. For sufficiently large fixed c the first limit is positive by B(∞)>0. In contrast any sequence with φ(Q)/Q->0 and bounded L has V(X,Q)/X->0. To see this, for each divisor e,

    φ(Q/e)/Q <= [φ(Q)/Q]/φ(e),

and the sum of B(N L²/(4e²))/φ(e) over all e is uniformly bounded on bounded L by rapid decay. This includes the primorial. Neither the comparison nor the formula assumes uniform prime distribution inside the classes.

## Primorial transition

Let Q_y=product_(p<=y) p and X_y=(Q_y/y^u)² for fixed u>0. Then

    V(X_y,Q_y)/X_y -> B(∞) Pr(D<u),

where D is the Dickman random variable, the sum of a Poisson process on (0,1] with intensity dt/t. In particular for 0<u<=1 the factor is exp(-γ)u. The law is as in the [scale-invariant Poisson characterization](https://www.columbia.edu/cu/simontavare/STpapers-pdf/ABT99a.pdf). The error estimate above applies here by log Q_y ~ y.

For squarefree Q_y, the exact distribution of e in the first formula has independent indicators 1_(p|e), each of probability 1/p. For Z_y=log e/log y and fixed s>=0 its Laplace transform has logarithm

    sum_(p<=y) (exp(-s log p/log y)-1)/p + o(1)
      -> integral_0^1 (exp(-st)-1) dt/t.

For the remainder in the logarithm use domination by summable p^-2 and convergence of each fixed p term to zero. On t in [δ,1] the main sum follows by the Mertens prime harmonic asymptotic and partial summation. The part t<δ is O_s(δ), using sum_(p<=z) log p/p=O(log z). This proves weak convergence. D has no atoms: restricted to (δ,1] there is a continuous summand whenever there is at least one Poisson point, independently of the lower points, and the chance there is none is δ.

Now the dual scale is N y^(2(u-Z_y))/4, with N either 1 or 23. It converges uniformly to infinity on Z_y<u-δ and to zero on Z_y>u+δ. B is bounded; letting δ fall to zero gives the limit. The same proof with prime 23 removed is unchanged. For y>=23 the actual classes divisible by 23 have variance exactly V(X_y/23,Q_y/23) by a(23n)=a(n); their limiting fraction is still 1/23 for every fixed u>0. Thus the ramified geometry survives the crossover without changing the Dickman scale.

This sharply separates a near-scale packet effect from the prime problem. No estimate for the fixed prime Type II term, or proof of Artin or Dirichlet GRH, follows merely by this dual-window analysis.

## Exact finite check of the conductor distribution

```js
const M=(a,b)=>b?M(b,a%b):a;
function phi(d){let w=0;for(let a=0;a<d;a++)w+=+(M(a,d)===1);return w;}
const Qs=[1,2,8,12,23,46,69,115,529,1058,210,2310,30030];let checked=0;
for(const Q of Qs){
 const C=new Map();
 for(let a=0;a<Q;a++){const e=M(a,Q);C.set(e,(C.get(e)||0)+1);}
 for(const [e,count] of C){if(count!==phi(Q/e))throw Error("gcd law");checked++;}
}
let C=new Map([[1,1n]]);
for(const p of [2,3,5,7,11,13]){
 const D=new Map();
 for(const [e,w] of C){D.set(e,w*BigInt(p-1));D.set(e*p,w);}
 C=D;
}
for(const [e,w] of C){if(w!==BigInt(phi(30030/e)))throw Error("Bernoulli factorization");checked++;}
console.log(checked);
```
