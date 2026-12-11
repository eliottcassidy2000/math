# Exact local counts of heavy atoms in the atomic prime-jump law

For the \(\beta>1\) prime-jump law, the [fixed-scale heavy-interval bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797014050884739) counts squarefree labels before merging collisions. The same labels give an exact **spatial** asymptotic, governed by another independent-prime law with inclusion probabilities asymptotic to \(1/p\).

Let the original prime selections be independent with probabilities \(p^{-\beta}\), with positive jumps \(a_p=O(p^{-\alpha})\), \(\alpha>0\). A squarefree label \(n\) has position \(x_n=\sum_{p\mid n}a_p\) and mass \(w_n\). Write
\[
 d_p=(1-p^{-\beta})^{1/\beta},\qquad
 \kappa_\beta=\frac1{\zeta(2)}\prod_p\frac{1+p d_p}{p+1}.
\]
Let \(\nu\) be the law of the sum of the same jumps with independent selection probabilities \(1/(1+p d_p)\). Then
\[
 u^{1/\beta}\sum_{\substack{n\ {\rm squarefree}\\ w_n\ge u}}\delta_{x_n}
 \ \Longrightarrow\ \kappa_\beta\,\nu .
\]
The same holds with a strict weight inequality, and it is uniform on intervals. For \(a_p=\log(p/(p-1))\), all the labels are distinct positions, so this is an exact count of **actual** atoms. For general jumps it counts labels, and upper bounds below remain valid despite collisions.

## From squarefree counting to the atom cutoff

For a uniformly chosen squarefree \(n\le X\), any finite set of divisibility marks converges to independent Bernoulli choices of probabilities \(1/(p+1)\). Indeed the densities for each fixed marked prime are obtained by conditioning local residues on \(p^2\nmid n\). For a direct proof truncate the squarefree inclusion–exclusion over square divisors \(d^2\), use CRT for the finite calculation, and bound the discarded density above by \(\sum_{d>D}d^{-2}\). The factors outside the fixed marks give the density \(1/\zeta(2)\). Applying the same count at \(tX\) shows that \(n/X\), restricted to any fixed bounded range, has independent Lebesgue density after this squarefree factor is taken out.

The positive jump tails are harmless in this joint limit: among \(n\le AX\), for any fixed \(A\), the number divisible by \(p\) is at most \(AX/p\), so the expectation bound for the discarded sum is \(O_A(\sum_{p>P}a_p/p)=o(1)\). The multiplicative tail of \(\prod_{p\nmid n}d_p\) converges uniformly because \(\beta>1\). These two bounds upgrade the finite-mark convergence to the pair of position and multiplicative factor.

Writing \(X=u^{-1/\beta}\), the exact threshold is
\[
 w_n\ge u \ \Longleftrightarrow\ n/X \le \prod_{p\nmid n}d_p,
\]
because \(w_n=n^{-\beta}\prod_{p\nmid n}(1-p^{-\beta})\). The product is at most one, and the equality boundary has zero limiting measure because \(n/X\) is independently Lebesgue-distributed. Integrating over \(n/X\) thus weights the limiting squarefree Bernoulli law by \(\prod_{\xi_p=0}d_p\). This factor changes each Bernoulli probability from \(1/(p+1)\) to \(1/(1+p d_p)\). The product of the normalizers gives \(\kappa_\beta\). Its convergence is absolute since \(1-d_p=O_\beta(p^{-\beta})\).

The limiting position distribution has no atoms. For all sufficiently large primes, write a mark of probability \(\pi_p=1/(1+p d_p)\le1/2\) as the product of an independent selector of probability \(2\pi_p\) and a fair bit. Infinitely many selectors are open almost surely since \(\sum_p\pi_p\) diverges. Conditional on any \(k\) open selectors, and fixing the contributions of other bits, the same-position finite subsets of those \(k\) selectors form an antichain because all jumps are positive. Sperner's bound gives maximum atom \(O(k^{-1/2})\); letting \(k\) grow proves the claim. Weak convergence to a continuous distribution gives uniform convergence of the interval counts. For the original logarithmic jumps, equality of finite positions would give equality of two products of \(p/(p-1)\); after cancelling common factors, the largest remaining prime divides only the numerator on its own side. Hence there is no collision.

## A localized fixed-scale bound

For any fixed interval \(I\), writing \(N_I(u)\) for the count of heavy labels in it, the theorem gives \(N_I(u)\sim\kappa_\beta\nu(I)u^{-1/\beta}\) when \(\nu(I)>0\), and the corresponding little-oh when \(\nu(I)=0\). Partial summation gives
\[
 \sum_{\substack{x_n\in I\\w_n\le u}}w_n
   =\left(\frac{\kappa_\beta\nu(I)}{\beta-1}+o(1)\right)u^{1-1/\beta}.
\]
Indeed integrate \(N_I(t)\) from 0 to \(u\) and subtract \(u\) times the strict-above-\(u\) count. The boundary has no effect on the asymptotic. A disjoint heavy-interval family inside \(I\) can contain at most \(N_I(u)\) intervals meeting a heavy label; the rest together use only the displayed light mass. Thus its maximum count is at most
\[
 \left(\frac{\beta}{\beta-1}\kappa_\beta\nu(I)+o(1)\right)u^{-1/\beta}.
\]
This is an interval-local refinement; it does not settle the critical Hausdorff gauge for exceptional density spikes.

## Replay

The finite check includes 278,880 weight thresholds for \(\beta=2,3\), with exact integer inequalities and divisibility heads, and 2,491 distinct logarithmic-jump addresses checked by exact reduced rationals.

```js
console.log((()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lim=32768,P=new Int32Array(lim+1);
for(let p=2;p<=lim;p++)if(!P[p])for(let n=p;n<=lim;n+=p)if(!P[n])P[n]=p;
let checked=0,counts=[];
const R=new Set();
for(let n=1;n<=lim;n++){
 let z=n,d2=1n,d3=1n,num=1n,den=1n,head=0,last=0,ok=true;
 while(z>1){let p=P[z];z/=p;if(p===last){ok=false;break;}last=p;const b=BigInt(p);
  d2*=b*b-1n;d3*=b**3n-1n;num*=b;den*=b-1n;
  if(p===2)head|=1;if(p===3)head|=2;if(p===5)head|=4;
 }
 if(!ok)continue;
 if(n<=4096){const g=gcd(num,den),key=[num/g,den/g].join("/");if(R.has(key))throw Error("collision");R.add(key);}
 for(const [i,b,D] of [[0,2,d2],[1,3,d3]])for(let k=7;k<=13;k++){
  const X=2**k,c=BigInt(X)**BigInt(b);
  if(D<=c){const I=[i,b,k,head].join();counts[I]=(counts[I]??0)+1;}
  if((D<=c)!==(n<=X*(Number(BigInt(n)**BigInt(b))/Number(D))**(1/b)))throw Error('mass criterion');
  checked++;
 }
}
return {checked,unique:R.size,last:Array.from({length:2},(_,i)=>Array.from({length:8},(_,j)=>counts[[i,i+2,13,j].join()]??0))};
})());
```
