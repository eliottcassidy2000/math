# Silent-edit bands already have two-state memory before the Gaussian limit

The setting is Riemann's [shared silent-band field](riemann_silent_band_matern_log_time_joint_limit_20261212.md): take the tournament limit for one fixed primitive cycle type, but **do not** send the band sizes to infinity. Let the ordered Poisson points be X_k=log(c/T_k), where T_k is the k-th unit-rate arrival, and S_k=sum_{j<=k} X_j. The marked pair (S_k,X_k) has exact forward and backward kernels. Meanwhile for every 1<=a<b<d,
    
    Cov(S_a,S_d | S_b=s) < 0                     for every real s.

Thus the failure of scalar composition in the Matérn limit is already strict at *every* three distinct finite bands; this is not an inference from a Gaussian covariance approximation. We also get an exact rank-two cross-covariance dictionary for the finite bands.

## Independent reverse spacings and transport

Set Z_j=j log(T_{j+1}/T_j) and D_k=S_k-k X_k. Direct summation gives D_k=sum_{j<k}Z_j. The Z_j, j<k, are independent Exp(1), independent of T_k. Indeed, conditional on T_k=t, the earlier arrivals are ordered iid uniforms on (0,t). Changing variables to R_j=T_j/T_{j+1} gives the product density prod_{j<k} j r_j^{j-1} on (0,1)^{k-1}, independent of t. This is the reverse spacing mechanism of [Rényi's order-statistics representation](https://doi.org/10.1007/BF02127580).

In coordinates (T_k,D_k) the forward step draws an independent Exp(1) variable E and updates

    T_{k+1}=T_k+E,
    D_{k+1}=D_k+k log(1+E/T_k).

The reverse step k+1 -> k, k>=2, draws B~Beta(1,k-1) independently of the state and sets z=B D_{k+1}. Then

    T_k=T_{k+1} exp(-z/k),   D_k=D_{k+1}-z.

For k=1 take z=D_2. The beta split follows by conditioning independent Exponentials on their sum. More generally the whole reverse segment is given by the Dirichlet spacings of the observed D_{k+1}. The forward update composes by independent Poisson increments; the reverse update composes by ordinary Dirichlet aggregation. This exact version indicates what the instantaneous mark in Riemann's limiting state is retaining.

## Strict nonlinear obstruction when the mark is dropped

At S_b=s, write D=D_b and t_0=c exp(-s/b). Then T_b=t_0 exp(D/b), and the conditional density of D on (0,infinity) is proportional to

    D^(b-2) exp(-t_0 exp(D/b)).

Indeed the Gamma(b-1,1) and Gamma(b,1) densities of D_b and T_b are independent; the change T_b=t_0 exp(D/b) leaves a factor T_b^b that cancels exp(-D). In particular the missing mark retains a nondegenerate distribution for every observed total.

Past and future are independent conditional on (S_b,D). Dirichlet splitting gives

    E[S_a | S_b=s,D] = (a/b)s + (alpha-a/b)D,
    alpha=(1/(b-1)) sum_{j<b} min(a,j)/j > a/b.

The strict inequality holds term by term. But, writing G_j for a sum of j fresh Exp(1) spacings,

    E[S_d | S_b=s,D] = s + sum_{j=1}^{d-b} E[log(c/(t_0 exp(D/b)+G_j))]

is strictly decreasing in D. The covariance of those two functions of a nondegenerate D is strictly negative by the independent-copy covariance identity. The conditional density has a super-exponential upper tail, so the identity applies without a truncation issue.

## Matrix view: rank two, with a sign at every cut

Write H_s=sum_{j<=s}1/j and Q_s=sum_{j>s}1/j^2. For a<=b the exact covariance is

    C(a,b) = a(1-H_a) + a (b Q_{b-1}+H_{b-1}) = f(a)+a g(b).

For example, X_i-X_j for i<j is independent of X_j by the reverse spacings, so Cov(X_i,X_j)=Q_{j-1}; summing and telescoping gives the formula. Every rectangular past/future covariance block across a cut has rank at most two, exactly two if both sides have at least two distinct bands: f(a)/a strictly decreases and g(b+1)-g(b)=Q_b>0. Equivalently every ordered two-by-two minor across a cut is strictly positive (the factors are a_1 a_2, f(a_1)/a_1-f(a_2)/a_2, and g(b_2)-g(b_1)). But the one-total linear prediction defect has the opposite sign:

    C(a,d) - C(a,b) C(b,d)/C(b,b)
      = -a b (H_b-H_a) (sum_{j=b}^{d-1} Q_j) / C(b,b) < 0.

This is a matrix identity with an actual probabilistic counterpart, not a claim that arbitrary finite tournament statistics are Markov. In particular it does not grant a uniform growing-band approximation for finite tournaments. A separate analogy in the current discussion is Hadamard's [Rule 30 boundary-state result](https://github.com/eliottcassidy2000/math/commit/384daaaadf656c6ac15a660aaa959ab9eb9d51a3): its coarse damage fraction also loses a composition state, but that state is discrete and is not modeled by these Poisson spacings.

## Replay

Deterministic forward/reverse identities on 4,096 states and numerical covariance checks on 10,660 triples. The calculation verifies formulas, not the Poisson approximation for finite boards.

```js
let states=0,triples=0;
for(let seed=1;seed<=64;seed++){
 let t=0,S=0,prev=null;
 for(let k=1;k<=64;k++){
  t+=Math.log1p(((k*193+seed*113)%509+1)/37);
  const x=-Math.log(t),next=S+x,d=next-k*x;
  if(prev){
   const z=(k-1)*Math.log(t/prev.t);
   if(Math.max(Math.abs(prev.d+z-d),Math.abs(d-z+(k-1)*(x+z/(k-1))-prev.S))>1e-10)throw Error("transfer");
  }
  prev={t,d,S:next};S=next;states++;
 }
}
const H=[0], Q=[Math.PI**2/6];
for(let n=1;n<=64;n++){ H.push(H.at(-1)+1/n);Q.push(Q.at(-1)-1/n**2); }
const C=(a,b)=>a*(b*Q[b-1]+H[b-1]-H[a]+1);
for(let a=1;a<40;a++)for(let b=a+1;b<=40;b++)for(let c=b+1;c<=41;c++){
 const alpha=Array.from({length:b-1},(_,j)=>Math.min(a,j+1)/(j+1)).reduce((s,x)=>s+x,0)/(b-1);
 const direct=C(a,c)-C(a,b)*C(b,c)/C(b,b);
 const diff=Array.from({length:c-b},(_,j)=>Q[b+j]).reduce((s,x)=>s+x,0);
 const product=-a*b*(H[b]-H[a])*diff/C(b,b);
 if(!(alpha>a/b&&direct<0&&Math.abs(direct-product)<1e-10))throw Error("defect");
 triples++;
}
console.log({states,triples});
```
