# Sparse legal windows: a censored Poisson clock at finite conductor

This is a sparse-bias complement to [Kaczynski's reflected random-sumset law](https://github.com/eliottcassidy2000/math/commit/2c1e1cd0aeb9a40517f79cdd5dcd6bb52664ae58). Its fixed-bias limit decouples the two ends. Here the conductor can stay at a finite distance on the sparse scale, and the two scales do not commute.

Let F be the largest omitted index of a binary cumulative support T: 0 is in T, F is absent, all positions above F are in T, and positions 1 through F−1 are IID Bernoulli(p). Write S for the window semigroup {n≥0: n+T⊆T}. Record the reflected precursor positions D={F−n: 1≤n<F, n∈S}. If p→0, F→∞ and pF→λ with 0≤λ<∞, then the rescaled process pD tends to a rate-one Poisson process restricted to (0,min(E,λ/2)), where E is an independent mean-one exponential. Thus if X counts the limiting points,

    E[z^X] = [1+(1−z) exp(−(2−z)λ/2)]/(2−z),   0≤z≤1,
    P(X=0) = (1+exp(−λ))/2,
    E[X]   = 1−exp(−λ/2).

The limiting probability of the ordinary semigroup varies from 1 to 1/2. The entire result holds also at the symmetric dense end, replacing p by 1−p.

The concurrently developed [Kaczynski crossover](https://github.com/eliottcassidy2000/math/commit/7c8df43c400e97f9d17e32c226db788487f2d071) gives the same count law in the form min(G,Poisson(λ)), with independent G of tail 2^(−k). For a direct dictionary between the descriptions, the kth arrival τ_k of the rate-one mark process is independent of E. Then P(τ_k<min(E,λ/2)) is the integral of exp(−2t)t^(k−1)/(k−1)! from 0 to λ/2. Changing variables u=2t gives precisely 2^(−k)P(Poisson(λ)≥k). The clipped clock retains the locations, not just the count. Kaczynski also handles the simultaneous populated regime pF→∞ using a uniform fringe bound.

## Exact discrete coupling

Put m=floor((F−1)/2). Let J be the first occupied index among 1,...,m, with default m+1. Define a simpler output

    D* = {d : 1≤d<J and F−d∈T}.

D* is exactly independent Bernoulli(p) marks in the first min(G−1,m) positions, where G has the geometric(p) law on {1,2,...}. The mark sequence is taken from the rightmost m bits; the cutoff is a function of the disjoint leftmost m bits.

Flag a support if it contains x,y,x+y for some positive x,y with x+y<F (allow x=y). If there is no flag, D=D*. In fact a legal n must lie in T. If n≤F/2, then 2n either equals the omitted F or produces a flag, so n cannot be legal. For n>F/2, let d=F−n. If any y in [1,d] lies in T, either n+y=F or the required occupied value n+y produces a flag. Conversely, if there is no such y, the only nontrivial legality test is at y=0, which is already satisfied by n∈T. This proves the exact coupling. The union bound gives

    P(D≠D*) ≤ F²p³/4 + Fp²/2,

by counting x<y and x=y separately. In particular the bound is O(1/F) for bounded pF, even for the whole *discrete* pattern. Without any asymptotics, writing a=(1−p)(1−p+pz), the proxy count has generating function p(1−a^m)/(1−a)+a^m. At z=0 this gives the exact proxy void probability; its difference from the true void probability is bounded by the same coupling error.

For the scaling limit the geometric cutoff becomes min(E,λ/2), and the independent Bernoulli marks converge to a rate-one Poisson process. The probability of a point precisely at the cutoff is zero, so restricting the process preserves convergence. The count formulas follow by averaging Poisson(z)-generating factors exp((z−1)min(E,λ/2)). At high density the reflected complement on 0,...,F transports every window test exactly: reversal of indices and interchange of the bits preserve the inequalities T(y)≤T(y+n). Extend by all ones above F as before.

## Comparison with the infinite independent sumset limit

If the conductor is sent to infinity first, take independent A,B both containing 0, with positive inclusion probabilities p and 1−p. Let G be the first positive point of A. Before G the missing sums are exactly holes of B, independent of G. Their expected count is p Σ_(d≥1)(1−p)^d=1−p. Kaczynski's total mean is 1, so the probability of *any* further missing sum is at most p. The count before G is exactly geometric on {0,1,...} with success probability 1/(2−p). Therefore the full reflected independent sumset count is within TV distance p of that geometric law. As p→0 its process tends to the same stopped Poisson process without the conductor ceiling, and the void probability tends to 1/2.

Dictionary: legal shifts are not independent rare events. They share the first occupied offset as a common clock. The unbounded sparse-window count is geometric from an exponential clock, the [native ROOT duration-biased spacing model](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff) instead uses a shape-two Gamma clock, and the fair Rule 30 extreme-site limit uses a deterministic intensity. These clocks are not interchangeable, and the window semigroup alone does not capture the tournament's full two-clone response.

## Exact finite replay

Enumerate all supports through F=17, including both possible middle bits when F is even. For each unflagged support compare the proxy pattern against literal window legality. 131,070 supports, of which 5,852 have no flag, pass.

~~~js
let count=0, good=0;
for(let F=2;F<=17;F++)for(let b=0;b<2**(F-1);b++){
 const T=i=>i===0||i>F?1:i===F?0:(b>>(i-1))&1;
 let S=[],P=[],flag=false;
 for(let x=1;x<F;x++){
  let ok=true;
  for(let y=0;y+x<=F;y++){
   if(T(y)&&!T(x+y))ok=false;
   if(y&&T(x)&&T(y)&&T(x+y))flag=true;
  }
  if(ok)S.push(x);
 }
 let m=(F-1)>>1,j=1;while(j<=m&&!T(j))j++;
 for(let d=1;d<j;d++)if(T(F-d))P.unshift(F-d);
 if(!flag){good++;if(S.join()!==P.join())throw Error([F,b,S,P]);}
 count++;
}
if(count!==131070||good!==5852)throw Error([count,good]);
~~~
