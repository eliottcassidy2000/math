# Matched prime marginals allow opposite complement scales

**PROVED, model separation for [Erdős #32](https://conjectures.io/problems/erdos32-erdos-32).** There are two random subsets of the positive integers with **exactly the same one-point inclusion probabilities**, both having the prime number theorem in *every fixed arithmetic progression*, but radically different sizes of additive complements. The independent set almost surely needs \((1-o(1))(\log X)^2\) complement elements up to \(X\). The correlated set has a deterministic complement of size \(O_\gamma((\log X)^{1+\gamma})\) for any fixed \(\gamma>0\), with the two models chosen for that \(\gamma\). Thus even the full set of fixed-modulus prime asymptotics, supplemented with one-point marginals, does not distinguish the two outcomes sought in the actual prime problem.

Here a complement means \(A+P\) contains all sufficiently large positive integers; sums are ordinary integer sums, not a cyclic covering.

## Same sieved marginals and same fixed-modulus PNT

Fix an integer \(r>1/\gamma\) and let \(X_j=\lfloor\exp(j^r)\rfloor\) for large \(j\). On the shell \(I_j=[X_j,X_{j+1})\), take
\[
 Q_j=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\log(j+2)}\rfloor),\quad
 \rho_j=\varphi(Q_j)/Q_j,\quad
 m_j\equiv1\bmod Q_j,\quad m_j=\rho_j j^r+O(Q_j).
\]
Choose \(m_j\ge2\); finitely many small shells can be discarded. Here \(Q_j=j^{o(1)}\), \(\rho_j\ge1/Q_j\), and \(Q_jm_j=j^{r+o(1)}\) as an upper bound. For each \(n\in I_j\) the common marginal is \(1/m_j\) if \((n,Q_j)=1\), and zero otherwise.

- In the **independent model**, retain each permitted site independently with that probability.
- In the **shell-phase model**, choose a uniform \(U_j\bmod m_j\) and retain precisely the sites with \(n\equiv U_j\bmod m_j\) and \((n,Q_j)=1\). Every phase realization has the asserted additive complement; independence between shell phases is immaterial.

For each fixed modulus \(d\), eventually \(d\mid Q_j\). In a reduced class mod \(d\), an interval of length \(v\) in \(I_j\) has \(v\rho_j/\varphi(d)+O(Q_j)\) permitted sites. For the independent model this gives the expected count after division by \(m_j\). In the shell-phase model, the \(Q_jm_j\) period has exactly \(\varphi(Q_j)/\varphi(d)\) sites in that class by CRT, giving the same main term with error \(O(Q_j)\), uniformly over phases. Since \(\rho_j/m_j=(1+o(1))/\log n\) uniformly on \(I_j\), summing these counts gives \((1+o(1))\operatorname{Li}(X)/\varphi(d)\) for every reduced class. The cumulative \(O(Q_j)\) errors are polylogarithmic. Nonreduced classes have only finitely many sites. For the independent model ordinary Chernoff bounds at \(X=k^2\) are summable for every \(d\) and class; monotonicity bridges the consecutive \(k^2\)'s. Thus its expected PNT is also the almost sure PNT, simultaneously for each fixed progression.

## A deterministic thin complement to every shell-phase set

For large \(j\), put a consecutive block of shifts at \(\lfloor X_{j-1}/2\rfloor\), of length \(2\max(Q_{j-1}m_{j-1},Q_jm_j)+2\). Take the union of all these blocks as \(A\), independently of the phases.

If \(n\in I_j\), subtracting this shift block crosses at most the one shell boundary \(X_j\); all resulting integers belong to \(I_{j-1}\cup I_j\). At least one of the two shell pieces contains a full period of its own \(Q_im_i\) mesh. Such a period always contains a selected point, whatever the phase, because \((Q_i,m_i)=1\). This covers \(n\), including at the shell boundary. Up to \(X\), the total shift count is \(O((\log X)^{1+1/r+o(1)})=O_\gamma((\log X)^{1+\gamma})\), since only \(j\le 1+O((\log X)^{1/r})\) blocks can have started and the \(j\)-th block costs at most \(j^{r+o(1)}\) points.

## Every small bank leaves many holes in the independent model

Fix \(\epsilon>0\), put \(L=\log N\), and take an arbitrary \(k\)-element candidate \(A\subseteq[0,N]\), where \(k=\lfloor(1-\epsilon)L^2\rfloor\). Let \(T=[N/2,N]\cap\mathbb Z\), and let \(U\) be the number of targets in \(T\) not in \(A+P\). Write \(p_m\) for the site marginal, zero outside the positive integers. For a target \(t\), its miss probability is
\[
 \exp(-\ell_t),\qquad \ell_t=\sum_{a\in A}-\log(1-p_{t-a}).
\]
Uniformly in the shift \(a\), the sum of its hazards over \(T\) is at most \(|T|(1+o(1))/L\). Indeed positive sites below \(N/L^2\) contribute \(O(N/L^2)\) by the uniform boundedness of the hazard (cap or discard finitely many early shells if necessary). For the rest, split the translated target interval at shell boundaries. On each piece the average hazard is \(\rho_j[-\log(1-1/m_j)]=(1+o(1))/L\), uniformly in this range, with an endpoint error \(O(Q_j)\) per piece. These errors sum to \(o(N/L)\). Therefore Jensen gives
\[
       \mu=\mathbb E U\ge |T|\exp(-(1+o(1))k/L)
                         \gg N^{\epsilon/2}.
\]

The hole indicators are not independent, but each independent site variable is read by at most \(k\) targets, since \(p\) can only affect targets of the form \(p+a\). This is the [read-\(k\) dependence setting](https://arxiv.org/abs/1205.1478). For clarity, iterated Hölder gives the needed bound: for nonnegative functions of independent variables, whenever each variable appears in at most \(k\) functions, the expectation of their product is at most the product of their \(L^k\) norms. Integrate one variable at a time, using exponent \(k\) on each factor depending on it and a constant factor 1 to fill out Hölder. Apply this to \(e^{-s1_{\{\mathrm{hole}\}}}\) for each target. At \(s=\log2/k\) it yields
\[
       \Pr(U\le\mu/2)\le
                \exp(-(1-\log2)\mu/(2k)).
\]
This beats \((N+1)^k\) choices of the entire bank and is summable over dyadic \(N\). Banks of size at most \(k\) are covered too by padding to size \(k\). Thus almost surely all such banks leave at least \(N^{\epsilon/3}\) holes at every sufficiently large dyadic \(N\). This even survives an *adaptive* addition of \(N^{\epsilon/4}\) sites to the independent prime model, since each added site covers at most \(k\) targets. In particular any cofinite complement must have \(\liminf |A\cap[0,X]|/(\log X)^2\ge1\); pass between dyadic bounds by monotonicity.

The leading constant 1 is attainable to arbitrary fixed accuracy in the independent model. Independently sample shifts \(a\) with probability \(\min(1,2(1+\delta)\log(a+2)/(a+2))\), \(\delta>0\). A.s. the resulting bank has \((1+\delta+o(1))(\log X)^2\) elements up to \(X\), by Chernoff on dyadic checkpoints and monotonicity. For each \(n\in I_j\), restrict to \(a\le n/2\) with \((n-a,Q_j)=1\). Their expected selected count is \((1+\delta+o(1))\rho_j(\log n)^2\), uniformly in \(n\): count the allowed residues in consecutive complete \(Q_j\)-blocks, using monotonicity of the sampling weight beyond a fixed small initial segment. The loss of the first incomplete/small blocks is \(O((\log(2Q_j))^2+Q_j)\), negligible here. The Chernoff bound for falling below \((1+\delta/2)\rho_j(\log n)^2\) is summable over \(n\) since \(\rho_j=(\log n)^{-o(1)}\). Thus a.s. these lower counts hold eventually. For each such chosen \(a\), the difference \(n-a\) lies in \(I_{j-1}\) or \(I_j\); its wheel divides \(Q_j\). Its site probability in either shell is at least \((1-o(1))/(\rho_j\log n)\): the consecutive \(\rho\)-ratios tend to 1 as the wheel grows. These sites are distinct, so the conditional miss probability is at most \(n^{-1-\delta/3}\) eventually. Borel–Cantelli and Fubini give the claimed upper bound for almost every independent prime realization, for every fixed \(\delta>0\). This is an integer model counterpart to the [random covering-by-translates perspective](https://arxiv.org/abs/0910.3815), not a claim that the actual primes are independent.

## Small exact wheel replay

Checks uniform one-site phase marginals, CRT counts in reduced classes, and all phase-pair cases for a few two-shell crossing windows. The asymptotics are analytic.

~~~js
const B=[[1,2,3],[40,2,5],[520,6,7],[6000,30,11],[90000,30,13]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const phi=n=>Array.from({length:n},(_,i)=>i).filter(i=>gcd(i,n)===1).length;
let marginal=0, ap=0, crossing=0;
for(const [x,Q,m] of B){
 const P=Q*m;
 for(let u=0;u<P;u++){
  let c=0;for(let t=0;t<m;t++)c+=gcd(u,Q)===1&&u%m===t;
  if(c!==Number(gcd(u,Q)===1))throw Error("marginal");
  marginal++;
 }
 for(let d=1;d<=Q;d++)if(Q%d===0)for(let r=0;r<d;r++)for(let t=0;t<m;t++){
  let y=0;for(let a=0;a<P;a++)y+=a%d===r&&a%m===t&&gcd(a,Q)===1;
  if(y!==(gcd(r,d)===1?phi(Q)/phi(d):0))throw Error("AP");
  ap++;
 }
}
for(let j=2;j<B.length-1;j++){
 const [xp,Qp,mp]=B[j-1],[x,Q,m]=B[j],xn=B[j+1][0];
 const b=Math.floor(xp/2),w=2*Math.max(Qp*mp,Q*m)+2;
 for(let u=0;u<mp;u++)for(let v=0;v<m;v++)for(let n=x;n<Math.min(xn,x+300);n++){
  if(!Array.from({length:w},(_,i)=>n-b-i).some(y=>y>=xp&&
     (y<x?(y%mp===u&&gcd(y,Qp)===1):(y%m===v&&gcd(y,Q)===1))))throw Error("hole");
  crossing++;
 }
}
if([marginal,ap,crossing].join()!=="778,1836,33600")throw Error("counts");
~~~

**Boundary.** The separation does not decide #32. It says any transfer from an independent prime surrogate needs extra joint information: the usual first-order inputs, even strong enough to recover every fixed-modulus prime number theorem, all survive a shell-phase correlation that destroys the quadratic-logarithmic complement barrier.
