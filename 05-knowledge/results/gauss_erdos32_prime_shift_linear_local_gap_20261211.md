# Linear local progressions for thin shifts of the actual primes

December 11, 2026. This improves the local all-missed-progression bound in [Erdős's stopped-product construction](https://github.com/eliottcassidy2000/math/commit/3b18857eee0382844f17934556d951f592ae2b8e). It does not supersede that note's fractional-hole estimate on much larger progressions, and does not prove cofiniteness in [Erdős #32](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/32.lean).

Let \(F\ge1\) be nondecreasing with \(F(X)\le\log X\) eventually. There is a set \(A\subset\mathbb N\) with \(A(X)=O(F(X)\log X)\) and the following property for every sufficiently large \(X\). Put \(F_0=F(X^{2/3})\), \(L=\log X\), and \(Q=q/\varphi(q)\). With absolute constants \(C,c>0\), every arithmetic progression \(J\subset[X,2X]\) of step \(q\) and cardinality \(Y\) satisfying
\[
Y\ge C L/F_0,\qquad Q\le F_0
\]
is hit by at least
\[
cF_0\min(Y,L/Q)
\]
**distinct shifts** \(a\in A\), each meaning \((a+\mathbb P)\cap J\ne\varnothing\). In particular \(A(X)=O(\log X)\) suffices to meet every interval of \(C\log X\) consecutive integers, robustly under deletion of fewer than \(c\log X\) pertinent shifts. For \(A(X)=O(\log^{1+\alpha}X)\), \(0<\alpha<1\), the largest wholly missed local progression is \(O(\log^{1-\alpha} X)\) in cardinality, uniformly over the allowed steps, rather than exponential in that power. Every fixed step qualifies eventually in the latter case. The same shell bank can be required to pass the earlier stopped-product constraints too, by a union bound.

## 1. Count hits of a progression by one randomly drawn shift

Take \(N_j=\lfloor\exp((5/4)^j)\rfloor\), \(M_j=\lfloor N_j/4\rfloor\), \(L_j=\log N_j\), and sample \(a\) uniformly from \([M_j,2M_j)\cap\mathbb Z\). Targets are in \([N_j,N_{j+1})\). For each target \(x\), the variable \(x-a\) ranges over an interval of length \(M_j\) at height comparable to \(x\). The [short-interval prime number theorem of Huxley](https://gdz.sub.uni-goettingen.de/download/pdf/PPN356556735_0015/PPN356556735_0015.pdf#page=173) gives \(\Pr(x-a\in\mathbb P)\asymp1/L_j\) uniformly, since the interval length is at least a constant times \(x^{4/5}\).

For two distinct targets separated by \(h\), the upper-bound sieve gives
\[
 \Pr(x-a,\ x+h-a\in\mathbb P)
 \ll \frac{S(h)}{L_j^2},
 \qquad
 S(h)=\prod_{p\mid h,\ p>2}\left(1+\frac{1}{p-2}\right).
\]
This is only an upper bound, not a prime-pair asymptotic. An interval-uniform derivation is included below. Submultiplicativity gives \(S(qd)\le S(q)S(d)\), and \(S(q)\ll q/\varphi(q)\) by the convergent product of ratios \(1+1/[p(p-2)]\) up to an inessential adjustment of constants (the exact ratio at \(p>2\) is \(1+1/[p(p-2)]\)). Also \(\sum_{d\le Y}S(d)\ll Y\): expand the product over squarefree divisors and bound the mean of each divisibility indicator by \(1/d\); the resulting infinite product converges.

Let \(Z\) be the number of points of a given \(Y\)-term progression hit by a single shift. There are \(Y-d\) pairs at aligned difference \(qd\). The first and second moments thus satisfy
\[
\mathbf EZ\asymp Y/L_j,\qquad
\mathbf EZ^2\ll Y/L_j+QY^2/L_j^2.
\]
Cauchy–Schwarz now gives
\[
\Pr(Z>0)\gg \min(Y/L_j,1/Q).
\]
The crucial gain is that two-point correlations on the whole progression average well; a bound on the most hits a single shift can produce does not see this gain.

## 2. One robust shift bank for every progression

Use \(K_j=\lceil B L_jF(M_j)\rceil\) independent draws, with \(B\) a large absolute constant. If \(Y\ge L_j/F(M_j)\) and \(Q\le F(M_j)\), the expected number of successful draws is \(\gg B L_j\) and also \(\gg B F(M_j)\min(Y,L_j/Q)\). The elementary binomial Chernoff bound makes the probability of falling below half that expectation at most \(\exp(-c_1 B L_j)\). There are \(O(N_{j+1}^3)\) progression windows in a shell. Moreover the chance of any duplicate draw is \(O(K_j^2/M_j)=o(1)\). Choose \(B\) large enough, apply the union bound, and choose one distinct bank passing all tests per shell. To impose the earlier stopped-product constraints as well, include their exponentially small failure probability in the same union bound, increasing its absolute constants if necessary.

Take the union of the chosen banks. Their numbers sum to \(O(F(X)\log X)\) up to \(X\) by geometric growth of \(L_j\). A progression in \([X,2X]\) meets at most two shells for large \(X\), and its larger piece has cardinality at least \(Y/2\); use that piece's bank. Here \(M_j\ge X^{2/3}\) and \(L_j\asymp\log X\). This proves the full claim after adjusting absolute constants. With \(F=1,q=1\), the number of successful shifts is already of order \(\log X\). Cofiniteness would still require repairing singleton holes.

## 3. Direct justification of the interval pair bound

If \(h\) is odd both values cannot be prime once both exceed 2, as they do here. Otherwise for each prime \(p\), the pair forbids \(\rho(p)=1\) residue if \(p\mid h\), two otherwise. For squarefree \(d\) put \(g(d)=\prod_{p\mid d}\rho(p)/p\) and \(R(d)=d g(d)\). The number of integers in any interval of length \(M=M_j\) lying in forbidden classes simultaneously for every prime dividing \(d\) equals \(Mg(d)+O(R(d))\) by the Chinese remainder theorem.

For completeness, the Selberg square with coefficients \(\lambda_d\) supported on squarefree \(d\le D=\lfloor M^{1/8}\rfloor\), \(\lambda_1=1\), bounds the pair count from above. On a counted prime pair no forbidden residue occurs for \(p\le D\). Define \(\eta(r)=\prod_{p\mid r}(1/g(p)-1)\), and \(G=\sum_{r\le D,\ r\ {\rm squarefree}}1/\eta(r)\). The main quadratic form is
\[
\sum_{d,e}\lambda_d\lambda_e g([d,e])
 =\sum_r \eta(r)\left(\sum_{r\mid d}\lambda_d g(d)\right)^2.
\]
Choose the inner sums to be \(\mu(r)/(G\eta(r))\); triangular inversion gives \(\lambda_1=1\) and \(|\lambda_d|\le\prod_{p\mid d}(1-g(p))^{-1}\le3^{\omega(d)}\). This gives main term \(M/G\) and error \(O(D^2(1+\log D)^{10})\) since \(R([d,e])\le2^{\omega(d)+\omega(e)}\) and \(6^{\omega(d)}\le\tau_6(d)\). This is the usual Selberg pair bound; compare [Goldston and Yıldırım's discussion of the sieve input for prime tuples](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/DCE557AC8750333E68426FCEEC11858C/S0025579300016442a.pdf).

To bound \(G\), take the product over primes \(p\le D^\epsilon\) of \(1+1/\eta(p)=(1-\rho(p)/p)^{-1}\). On its terms normalized as a probability distribution, a prime is selected with probability \(\rho(p)/p\), and the mean logarithm of the selected divisor is \(\sum_{p\le D^\epsilon}\rho(p)\log p/p\ll\epsilon\log D\). With a fixed small \(\epsilon\), at least half the product is supported on divisors \(\le D\) by Markov's inequality. Mertens's product estimate gives a lower bound \(\gg(\log D)^2/S(h)\): using two forbidden residues at all odd primes gives the squared logarithm; replacing two by one at primes dividing \(h\) divides the product by the indicated factors. Thus \(M/G\ll M S(h)/(\log M)^2\), uniformly over intervals and shifts. The error is smaller.

## Exact finite replay

The first loop checks the weighted singular-series mean and submultiplicative bounds on 1,024 integer parameters. The second computes literal first and second moments and the Cauchy–Schwarz inequality on 2,162 progressions in a small cyclic translate model. The proofs above do not rely on either finite check.

~~~js
const primes=[];
for(let p=3;p<=1024;p+=2)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
const D=primes.reduce((z,p)=>z*BigInt(p-2),1n);
const E=primes.reduce((z,p)=>z*BigInt(p*(p-2)),1n);
const B=primes.reduce((z,p)=>z*BigInt(p*(p-2)+1),1n);
const S=Array(1025).fill(0n);
for(let h=1;h<S.length;h++){
 let A=D;for(const p of primes)if(h%p===0)A=A/BigInt(p-2)*BigInt(p-1);
 S[h]=A;
}
let averages=0,products=0;
for(let q=1;q<=32;q++){
 let A=0n;
 for(let Y=1;Y<=32;Y++){
  const h=S[q*Y];A+=h;
  if(h*D>S[q]*S[Y])throw Error("submultiplicativity");
  if(A*E>BigInt(Y)*S[q]*B)throw Error("mean");
  averages++; products++;
 }
}
const M=47,P=new Set([0,1,4,7,13,23,34]),corr=[];
for(let h=0;h<M;h++)corr[h]=[...P].filter(x=>P.has((x+h)%M)).length;
let moments=0;
for(let q=1;q<M;q++)for(let Y=1;Y<=M;Y++){
 let first=0,second=0,hits=0;
 for(let a=0;a<M;a++){
  let z=0;for(let i=0;i<Y;i++)z+=P.has((i*q-a+M)%M<0?((i*q-a)%M+M)%M:(i*q-a+M)%M);
  first+=z;second+=z*z;hits+=+(z>0);
 }
 let cnt=Y*P.size;
 for(let h=1;h<Y;h++)cnt+=2*(Y-h)*corr[q*h%M];
 if(first!==Y*P.size||second!==cnt||hits*second<first*first)throw Error("moment");
 moments++;
}
console.log({averages,products,moments});
~~~
