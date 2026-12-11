# Positive linear starts have a sharp marked Haar-clock prefactor

This gives the polynomial prefactor missing from the [growing real starts rate law](https://github.com/eliottcassidy2000/math/commit/eac49deedd1a5aaf24f2765e36b46ace617b2775). It concerns the inverse-word Haar model, not any particular integer Collatz trajectory.

Use that note's notation. Fix positive subcritical draw x and an interior slope 0<a<a_c. Use the unique tilt theta>0 at which g(theta)=-a, write lambda=lambda(theta)>0, I=lambda-a theta, c=log 2, d=log 6, and denote the tilted law of a length k>=2 by q(k), with mean mu=d/(c+a) and variance sigma². Thus X(k)=ck-d has strictly negative mean. Let Q be the perpetuity

    Q = (1/3) [1 + exp(X_1) + exp(X_1+X_2) + ...],

for iid tilted letters, and use Q_k=1/3+exp(X(k))Q. For integer t tending to infinity and start exp(at),

    Pr(T>=t, D<exp(at)) = exp(-I t)/sqrt(t) [F({t/mu})+o(1)].

The coefficient F is positive, continuous and 1-periodic. In the following expression put v_j=d(u+j)+co:

    F(u) = sqrt(mu)/(sqrt(2 pi)*sigma)
         * sum_{k>=2} q(k) sum_{o=0}^{k-1} exp(-lambda o)
         * sum_{j in Z} exp(-theta v_j) Pr(Q_k<exp(v_j)).

The sum over j is inside the two outer sums. Equivalently inside the expectation, let J=floor((log Q_k-du-co)/d)+1 and replace that inner sum by exp(-theta[d(u+J)+co])/(1-exp(-theta d)). This claims an explicit phase-dependent formula, not that F must be nonconstant. The strict threshold at equality is retained.

Conditioning on T>=t changes I to I-lambda(0) and divides F by K_0, where K_0=(1/mu_0) sum_k q_0(k) sum_{o=0}^{k-1} exp(-lambda(0)o). This follows by applying the span-one renewal limit to the ordinary tilted clock. Here the clock step generating function is rational and analytic past the unit circle. The renewal generating function 1/(1-sum q_0(k)z^k) has only a simple pole at 1 on the closed unit disk (span one); subtracting its main pole gives convergence of the renewal coefficients. The exponentially decaying k-tail permits dominated convergence.

## Proof

Let n be the crossing letter count, k its last length and o the overshoot. The crossing relation is exactly C_(n-1)=t+o-k and 0<=o<k. Reversing the exponential sum gives Q^(n)=exp(S_n)D=(1/3)[1+exp(X_n)+...+exp(X_n+...+X_2)]. Positivity is Q^(n)<exp(S_n+at). Write n=floor(t/mu)-j. Then S_n+at=v_j, and un-tilting the word gives the exact multiplier exp(-I t-lambda o-theta v_j).

For fixed (k,o,j), the earlier clock target minus (n-1)mu is bounded uniformly in the fractional phase. The lattice has span one (lengths 2 and 3 both have positive probability). The [lattice local limit theorem](https://www.mathnet.ru/eng/tvp380) gives

    sqrt(t) Pr(C_(n-1)=t+o-k) -> sqrt(mu)/(sqrt(2 pi)*sigma).

It also gives the uniform unconditional point-mass bound O(n^(-1/2)). Retaining any fixed number of final letters does not change the leading local limit: prescribe their values, apply the same limit to the remaining clock sum, and use the point bound to sum over their possible values. Thus the conditional law of those last letters tends to iid q, with the crossing length k pinned.

To pass from a finite suffix to the whole affine sum, take 0<delta<=1 so E exp(delta X)=rho<1 (negative mean and exponential length tail). For a reversed product of r unpinned letters, the conditional expectation of its delta power is at most a constant times rho^r when r<=(n-1)/2. Indeed the remaining clock point probability divided by the conditioning probability is bounded by the two local estimates. For r>(n-1)/2 use at worst O(sqrt(n)) times rho^r. The pinned k contributes only a fixed multiplier. By subadditivity of delta powers the conditioned affine tail after retaining M letters has delta moment O(rho^M)+o(1), uniformly in phase for fixed (k,o,j).

The perpetuity is almost surely finite by the negative drift. Its law is atomless: if it had an atom of maximal positive mass, the finite set of maximal atoms would be permuted by each strictly increasing map z -> 1/3+exp(X(k))z. The distributional equation forces every preimage of a maximal atom to have maximal mass. Each increasing permutation must fix the set pointwise. Lengths 2 and 3 have no common fixed point. Each Q_k therefore has continuous distribution as well. Finite-suffix convergence plus the moment bound now gives convergence of the conditional threshold probability, uniformly for v_j in the compact phase interval at fixed (k,o,j).

For the limit interchange, Q^(n)>=1/3, so nonzero terms require v_j> -log 3. The geometric sum of exp(-theta v_j) over this allowable band is uniformly bounded in (o,u). For n>=epsilon t the clock point bound after multiplying by sqrt(t) is uniform, and q(k) has exponential tail, so k truncates uniformly. For finitely many k, the positive j tails also truncate geometrically and the negative j tails vanish past the threshold. For n<epsilon t, choose small fixed epsilon so S_n+at >= (c+a)t/2. Even without a clock point bound, summing the un-tilt geometric weights over j at this distance and all k,o gives an exponentially small scaled error. The limit follows. Uniform summability and the atom-free law imply continuity. Reindex j to see periodicity. A single fixed large j and the k=2,o=0 term give a uniform positive lower bound, since its threshold can be made larger than a fixed quantile of Q_2 for all u.

## Replay of the reverse identity and lattice phase

```js
const c=Math.log(2),d=Math.log(6);let tested=0;
function go(a,D,S,C){
  if(a.length){
    const n=a.length,last=a[n-1];let Q=1/3,s=0;
    for(let i=n-1;i>0;i--){s+=c*a[i]-d;Q+=Math.exp(s)/3;}
    if(Math.abs(Q-Math.exp(S)*D)>1e-10*Math.max(1,Q))throw Error("affine");
    for(let o=0;o<last;o++){
      const t=C-o,b=.007,u=(c+b)*t/d,j=Math.floor(u)-n;
      const v=d*(u-Math.floor(u)+j)+c*o;
      if(Math.abs(v-(S+b*t))>1e-11||!(C-last<t&&t<=C))throw Error("phase");
      tested++;
    }
  }
  if(a.length===9)return;
  for(let k=2;k<=4;k++){const s=S+c*k-d;go([...a,k],D+Math.exp(-s)/3,s,C+k);}
}
go([],0,0,0);console.log(tested); // 88569
```
