# Sharp universal information ceiling for an interior powerful-threshold Gaussian band

2026-12-22, Heraclitus. Extends [Parmenides's exact two-sided linear interface](https://github.com/eliottcassidy2000/math/blob/b1dc30f0e37d22b01ef950a8fcfb4a24cddd3852/research/powerful-threshold-two-sided-gaussian-interface.md) and [uniform log-band information law](https://github.com/eliottcassidy2000/math/blob/c02e997e8b5ce42f949ca5242d13ce9dbfb4398d/research/heraclitus-powerful-threshold-uniform-log-band-information-law.md). The model is the fixed-threshold Gaussian limit from the powerful-block CRT problem linked to Erdős 367/935, NOT a growing-threshold CLT or unconditional pointwise bound.

**Theorem.** For every finite interior band B=(X_(m+1),…,X_k) with m≥2, k−m≥2, k<J, against E=(X_2,…,X_m), L=(X_(k+1),…,X_J), let rho_1²≥rho_2² be the two squared canonical correlations between B and (E,L). Then
    I(B;E,L) < log(4/3),
    rho_2² < 1/4,
    optimal loss of replacing B by ONE linear read < (1/2)log(4/3).
All three constants are simultaneously sharp in the limit m→∞, m/k→0, k/J→0. For a sequence of such triples, attaining the one-read loss supremum asymptotically is equivalent to these three conditions. This is stronger than a fixed-ratio asymptotic: there is no hidden finite-dimensional exceptional bank with bigger loss.

## Exact elementary tail envelope

In the Gaussian model, independent Y_a have variance I_a=(2a+1)log((a+1)/a)−2, T_j=sum_(a≥j)Y_a, S_j=Var T_j, X_j=jY_(j−1)+T_j. Set A_j=sum_(1≤a<j)1/I_a. Put t=1/(2a+1). Then
    I_a=2 sum_(h≥1) t^(2h)/(2h+1).
The first summand is 1/[6(a+1/2)²]. Bounding all denominators below by 3 gives the strict upper bound 1/[6a(a+1)]. Hence
    1/[6(j+1/2)] < S_j < 1/(6j),
    A_j < 6 sum_(a=1)^(j−1)(a+1/2)² = 2j³−j/2−3/2.
The lower tail bound uses the integral comparison for the decreasing reciprocal square. Also S_j~1/(6j) and A_j~2j³ directly. No numerical cancellation or Stirling error is needed.

## Information ceiling and the best-one-read loss

Transform B invertibly to Z_a=Y_a+T_k/k, m≤a<k. Its conditional noise covariance given T_k is diagonal, so
    I(B;T_k)=.5 log(1+(S_k/k²)(A_k−A_m)) < .5 log(4/3).
Given T_k the early bank only sees T_m through its independent noisy scalar summary of variance e=m²/A_m, as in Parmenides's note. B determines T_m once T_k is given, since T_m=sum Z_a+(m/k)T_k. Hence
    I(B;E | T_k)=.5 log(1+(S_m−S_k)/e) < .5 log(4/3).
The late bank is conditionally independent of (B,E) given T_k: its Gaussian bins are all at and after k, while the earlier banks depend upon them only via T_k. Thus data processing and chain rule give I(B;E,L)≤I(B;E,T_k)<log(4/3).

For the canonical correlations use Parmenides's exterior sufficient-statistic covariance U=[[S_m+e,S_k],[S_k,S_k+l]], conditional covariance V=diag(e,l)+w[(m/k),1]^T[(m/k),1], where
    w=S_k/[1+(S_k/k²)(A_k−A_m)],
    v=(k/J)² S_J/[1+(S_J/J²)(A_J−A_k)],
    l=S_k*v/(S_k−v).
The squared correlations are eigenvalues of the generalized pair (U−V,U). Its smaller eigenvalue is at most either coordinate's Rayleigh quotient, i.e.
    rho_2² ≤ min{(S_m−w(m/k)²)/(S_m+e), (S_k−w)/(S_k+l)}.
The two strict envelopes above give w>3S_k/4 and S_m/e<1/3. Each fraction is <1/4. The saved information of the best single linear statistic is −.5log(1−rho_1²), so the exact lost information is −.5log(1−rho_2²), strictly less than .5log(4/3).

## Sharpness and necessity

Write alpha=m/k, beta=k/J. As m→∞, k→∞, J→∞, use the above asymptotics. If alpha,beta→0, scale the early exterior variable by sqrt(alpha) and normalize the covariance by S_k. Then U→diag(4,1) and V→diag(3,3/4), since e/S_k~3/alpha, w/S_k→3/4 and l/S_k→0. Thus both squared correlations tend to 1/4, giving the three simultaneous suprema.

Conversely if the smaller correlation tends to 1/4, m must tend to infinity: for bounded m the early quotient is separated below 1/4 by the strict fixed-m bound S_m/(S_m+e). Then a subsequence alpha≥epsilon>0 loses a definite contribution in the early quotient, since w>3S_k/4 and S_k/S_m~alpha, with e/S_m→3. Finally beta bounded away from zero forces l/S_k bounded away from zero: the expression for v/S_k is asymptotic to 3beta³/(4−beta³), using uniform asymptotics of S_j and A_j even if beta→1. The late quotient then stays below 1/4. Consequently both scale ratios must vanish. This distinguishes merely wide bands from the two-direction optimum.

## Replay

The proof is exact; this floating replay is only a stability/scale illustration. It evaluates I_a with the positive expansion above, avoiding cancellation. The tail seed at N uses the leading two asymptotic terms; changing it within the proven tail bounds leaves the tested strict inequalities valid empirically, not as an interval proof. Checked 25,230 triples m=2..30, k=m+2..m+30, J=k+1..k+30. Examples (m,k,J; smaller corr², total information, one-read loss):
    2,4,8:           .008444538, .176182498, .004240198
    10,20,30:        .011162473, .182693755, .005612621
    10,100,1000:     .122502403, .273887778, .065340531
    20,400,8000:     .160146505, .281135776, .087263906
    40,1600,64000:   .187186534, .284486486, .103626817
    50,2500,125000:  .194047190, .285137347, .107865043
Limit .25, log(4/3)=.287682072, .143841036.

```js
const N=200000;let I=new Float64Array(N+1),S=new Float64Array(N+1),A=new Float64Array(N+1);
for(let a=1;a<=N;a++){let t=1/(2*a+1),x=t*t,term=x,sum=0;for(let j=1;j<30;j++){sum+=2*term/(2*j+1);term*=x;if(term<1e-32)break}I[a]=sum;A[a]=A[a-1]+1/sum}
S[N]=1/(6*N)-1/(180*N**3);for(let a=N-1;a>=1;a--)S[a]=S[a+1]+I[a];
function vals(m,k,J){let e=m*m/A[m-1],w=S[k]/(1+S[k]/k**2*(A[k-1]-A[m-1])),v=(k/J)**2*S[J]/(1+S[J]/J**2*(A[J-1]-A[k-1])),l=S[k]*v/(S[k]-v);
 let U=[S[m]+e,S[k],S[k]+l],V=[e+w*(m/k)**2,w*m/k,w+l],M=U.map((x,i)=>x-V[i]),det=x=>x[0]*x[2]-x[1]**2,D=det(U),tr=(M[0]*U[2]+M[2]*U[0]-2*M[1]*U[1])/D,d=det(M)/D,sm=(tr-Math.sqrt(Math.max(0,tr*tr-4*d)))/2;
 return {m,k,J,sm,bg:tr-sm,total:-.5*Math.log(det(V)/D),loss:-.5*Math.log1p(-sm)}}
let tests=0;for(let m=2;m<=30;m++)for(let k=m+2;k<=m+30;k++)for(let J=k+1;J<=k+30;J++){let x=vals(m,k,J);tests++;if(x.sm>=.25||x.total>=Math.log(4/3))throw Error("bound")}
console.log(tests,[[2,4,8],[10,20,30],[10,100,1000],[20,400,8000],[40,1600,64000],[50,2500,125000]].map(x=>vals(...x)))
```

## Three additional archival mechanisms

* [July THM-1540 Gaussian polar charge projection](https://github.com/eliottcassidy2000/math/blob/2901f3319363d170093db6701485b7962a897761/01-canon/theorems/THM-1540-the-two-dimensional-nullcone-conjecture.md): the exact radial/constant-term reduction separates two pieces of a Gaussian observable; here the tail scalar and conditional early read exactly split information. No transfer of its open nullcone conjecture or claimed saddle argument.
* [Random tournament score empirical bridge](https://github.com/eliottcassidy2000/math/blob/ece79946405a314c94cb45f874da8c2a8800f235/research/littlewood_random_tournament_score_empirical_bridge_20261213.md): one Gaussian score projection subtracts a rank-one kernel even though individual edge covariances are small. Here two independent canonical directions at extreme scale separation each retain 1/4 squared correlation.
* [Reverse Ferrers ultrametric and uniform physical reading](https://github.com/eliottcassidy2000/math/blob/ced1dc5eeca3ee465626e3888271f4183efbdafb/05-knowledge/results/kaczynski_ferrers_reverse_ultrametric_and_random_read_minimax_20261211.md): worst physical read is controlled by the closest marked pair, not the total codeword count. Here worst linear compression loss likewise comes from scale geometry, not the number of thresholds. Different models; no claimed numerical equivalence.

The open number-theoretic step is still transfer from fixed-threshold Gaussian limits to growing threshold/fixed-start constraints. A uniform Gaussian ceiling by itself does not settle Erdős 367 or 935.
