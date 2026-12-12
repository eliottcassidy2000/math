# The exact extremal constant for composite-clock units

December 12, 2026. Refines [Kaczynski's sharp-order result](https://github.com/eliottcassidy2000/math/commit/32fec52bf71d1f9bc69abb4e27e58ac4ded6f37e). With its convention for the unit fraction \(U(m)\) at odd part \(m\), independent of dyadic thickness,
\[
 \boxed{\displaystyle
 \min_{\substack{m\le X\\m\ \mathrm{odd}}} U(m)
 \sim
 \frac{4e^{-\gamma}}{\sqrt{\ln X}}\sqrt{\frac{\ln2}{2}}\,
     \prod_{p}\left(1-\frac1p\right)^{1/(2p)} .
 }
\]
The constant is approximately \(0.98928\). The near-optimal degree bank is not an initial interval: it is the divisor-closed set \(k\phi(k)\le Y^2\). This is an extremum over labeled clock fractions, not a statement about which lengths occur naturally.

## Exact price of a divisor-closed degree bank

For a finite divisor-closed set \(A\), let \(m_A=\operatorname{lcm}_{k\in A}(2^k-1)\). There is an exact identity
\[
 m_A=\prod_{k\in A}\Phi_k(2).
\]
For an odd prime \(p\) of order \(a=\operatorname{ord}_p(2)\), the only cyclotomic factors where it occurs are \(a\) and \(ap^j\), \(j\ge1\), with its initial valuation at \(a\) and valuation one at each higher occurrence. This follows by binomial lifting and the cyclotomic product. Divisor closure includes precisely the initial part of this chain up to the largest funded \(p\)-power in \(k/a\), which proves the identity prime by prime. Since \(\log\Phi_k(2)=\phi(k)\ln2+O(1)\), the asymptotic expense is the sum of the totients times \(\ln2\).

Write \(I_k\) for the number of irreducible monic polynomials of degree \(k\) over \(\mathbb F_2\), and put \(b_k=-I_k\log(1-2^{-k})\) for \(k\ge2\). Filling degree \(k\) yields reward \(b_k=1/k+O(2^{-k/2}/k)\) in \(-\log U\). Both linear factors are excluded from the clock reward, so
\[
 \sum_{k=2}^{J}b_k=\log J+\gamma-\ln4+o(1).
\]
For example this follows directly by expanding the Euler product: \(\sum_{kl=j}k I_k=2^j\), so the contribution with \(kl\le J\) is the harmonic sum; the terms with \(k\le J<kl\) and \(l\ge2\) are \(o(1)\). Removing the two degree-one factors subtracts \(\ln4\). Compare the degree-form [function-field Mertens estimate](https://thornef.github.io/maier-ff.pdf).

## Totient-adjusted threshold asymptotics

Let \(A_Y=\{k:k\phi(k)\le Y^2\}\). The set is divisor-closed, since both \(k\) and \(\phi(k)\) are nondecreasing under divisibility. Put \(r(k)=\phi(k)/k\). Its empirical law tends to
\[
 R=\prod_p(1-1/p)^{B_p},\qquad
 B_p\text{ independent Bernoulli}(1/p).
\]
Indeed any finite list of divisibility indicators has its periodic CRT law, and the mean of the omitted positive log tail is bounded by \(\sum_{p>P}-\log(1-1/p)/p\), uniformly in the averaging endpoint. This joint convergence also holds with the scaled sampling coordinate \(k/Y\) on each fixed bounded interval, first for the periodic approximants and then by the same mean bound. Moreover for every fixed \(a>0\), the averages of \(r(k)^{-a}\) are uniformly bounded. Expand the product as a sum over squarefree divisors with nonnegative coefficients and bound each divisibility frequency by \(1/d\); the resulting Euler product converges.

The threshold is \(k/Y\le R^{-1/2}\). Integrating the local cost \(xR\) and the excess harmonic reward \(1/x\) gives
\[
 \frac1{Y^2}\sum_{k\in A_Y}\phi(k)\longrightarrow
 \mathbb E\int_0^{R^{-1/2}}xR\,dx=\tfrac12,\qquad
 \sum_{k\in A_Y}\frac1k-\log Y\longrightarrow
 \gamma+\mathbb E\int_1^{R^{-1/2}}\frac{dx}{x}
 =\gamma-\tfrac12\mathbb E\log R .
\]
To justify the unbounded cut, for \(k>TY\) in \(A_Y\) use
\(1_{r(k)\le(Y/k)^2}\le r(k)^{-a}(Y/k)^{2a}\) and \(\phi(k)\le Y^2/k\), then sum by dyadic blocks using the uniform negative moment bound. Both normalized tails are \(O_a(T^{-2a})\). The moving boundary on bounded intervals has zero product measure even if \(R\) has atoms, since for each fixed \(R\) it is one point in \(x\). Thus nothing about continuity of the profinite law is needed here.

For a lower bound on the maximal reward, take \(Y=(1-\varepsilon)\sqrt{2\ln X/\ln2}\). The matching cost is \((\ln2)Y^2/2+o(Y^2)<\ln X\), since \(|A_Y|=o(Y^2)\) follows from \(\phi(k)\ge\sqrt{k/2}\). All degrees in \(A_Y\) are filled by \(m_{A_Y}\). The harmonic limit and function-field correction give the proposed log constant, up to \(\log(1-\varepsilon)\); let \(\varepsilon\downarrow0\).

## Fractionally funded degrees do not beat the constant

Use Kaczynski's primitive part \(P_k\) of \(\Phi_k(2)\), supported on primes of exact order \(k\). The \(P_k\) are pairwise coprime and \(\log P_k=(\ln2)\phi(k)+O(\log k)\), since the lost nonprimitive factors divide \(k\). Call \(k\) funded if \(\log(P_k/\gcd(m,P_k))\le 2\log k\); also include, freely for the bound, every degree through a cutoff \(K_0\) tending to infinity sufficiently slowly. A nonfunded degree contributes \(O(k^{-3})\): the number of degree-\(k\) slots is at most \(\gcd(m,2^k-1)/k\), and its fraction of the \(2^k-1\) possible nonzero roots is at most \(\gcd(m,P_k)/P_k\). Above \(K_0\) these missed contributions sum to \(o(1)\).

For the funded set \(F\), coprimality and \(\phi(k)\gg\sqrt{k}\) show
\[
 \sum_{k\in F}\phi(k)\le (1+o(1))\ln X/\ln2
\]
uniformly over \(m\le X\); the slow initial cutoff contributes \(o(\ln X)\). All rewards from \(F\) are at most their full rewards. Since \(F\) contains the initial segment, the sum of the summable corrections \(b_k-1/k\) on \(F\), with degree one discarded, is \(-\ln4+o(1)\) relative to the full harmonic sum including degree one.

Take \(Y=\sqrt{2\ln X/\ln2}\). The exact dual comparison, obtained by maximizing each signed item \(1/k-\phi(k)/Y^2\) separately, is
\[
 \sum_{k\in F}\frac1k
 \le\sum_{k\in A_Y}\frac1k
       +Y^{-2}\left(\sum_{k\in F}\phi(k)-\sum_{k\in A_Y}\phi(k)\right).
\]
The last term is at most \(o(1)\). This upper bound matches the construction, and \(\mathbb E\log R=\sum_p \log(1-1/p)/p\) gives the stated product constant. The same comparison gives a stability test: any sequence of lengths attaining the limiting constant has
\(\sum_{k\in F\triangle A_Y}|1/k-\phi(k)/Y^2|=o(1)\)
for a sufficiently slow initial cutoff. Near-optimal lengths cannot shift a positive amount of the weighted budget far across the threshold.

## Numerical replay

The script checks 20 finite divisor-closed lcm identities exactly and evaluates the two threshold asymptotics through \(Y=16{,}384\). At that endpoint the normalized cost ratio is \(0.99931\), and the scaled unit product is \(0.98929\).

```js
const ys=[16,64,256,1024,4096,16384],B=Math.ceil((Math.SQRT2*ys.at(-1)**2)**(2/3))+1;
const phi=Uint32Array.from({length:B+1},(_,i)=>i),mu=new Int8Array(B+1).fill(1);mu[0]=0;
let primeSum=0;
for(let p=2;p<=B;p++)if(phi[p]===p){
 primeSum+=Math.log1p(-1/p)/p;
 for(let j=p;j<=B;j+=p){phi[j]-=phi[j]/p;mu[j]*=-1;}
 if(p*p<=B)for(let j=p*p;j<=B;j+=p*p)mu[j]=0;
}
function b(k){
 if(k>60)return 1/k;
 let z=0;for(let d=1;d<=k;d++)if(k%d===0)z+=mu[d]*2**(-k+k/d);
 const x=2**(-k);return (z/k)*(-Math.log1p(-x)/x);
}
const E=.5772156649015329,ct=4*Math.exp(-E+primeSum/2)*Math.sqrt(Math.LN2/2);
const g=(x,y)=>y?g(y,x%y):x, vals=[1n];
for(let k=1;k<=40;k++){
 let c=(1n<<BigInt(k))-1n;for(let j=1;j<k;j++)if(k%j===0)c/=vals[j];vals.push(c);
}
let exact=0;
for(let Y=1;Y<=20;Y++){
 const S=Array.from({length:40},(_,i)=>i+1).filter(k=>k*phi[k]<=Y*Y);
 if(S.some(k=>{for(let d=1;d<=k;d++)if(k%d===0&&!S.includes(d))return true;return false;}))throw Error('closure');
 let L=1n,U=1n;
 for(const k of S){const z=(1n<<BigInt(k))-1n;L=(L/g(L,z))*z;U*=vals[k];}
 if(L!==U)throw Error('lcm');exact++;
}
const rows=[];
for(const Y of ys){
 let cost=0,h=0,gain=0,size=0;
 for(let k=1;k<=B;k++)if(k*phi[k]<=Y*Y){
  cost+=phi[k];h+=1/k;if(k>=2)gain+=b(k);size++;
 }
 rows.push({Y,costRatio:2*cost/(Y*Y),harmonicShift:h-Math.log(Y),scaledUnit:Math.exp(-gain)*Math.sqrt(Math.LN2*cost),size});
}
console.log({ct,meanLogRatio:primeSum,exact,rows});
```
