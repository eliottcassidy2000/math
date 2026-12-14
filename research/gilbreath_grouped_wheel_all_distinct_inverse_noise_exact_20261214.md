# A denominator-free grouped wheel can amplify a one-count error 193-fold

The [partition wheel](./gilbreath_wheel_partition_integral_probes_20261214.md) recovers the weighted equality histogram with a unimodular inverse. For the all-distinct class there is an exact closed inverse row and a sharp error bill. With four marks and one prime \(p\ge5\), a per-probe error bounded by one can change that reconstructed count by exactly
\[
 3p^2+2p+32.
\]
This is 117 at 5 and 193 at 7. With both primes and all the tensor probes, the factor is **22,581**. The relevant error norm here is the maximum error in an individual raw phase-total, not the number of corrupted probes.

## Fold the two triangular inversions together

Let \(k\) be the number of marks, \(p\ge k\), and use the raw probe for a partition \(\pi\) of the marks. Denote its nonsingleton block sizes by \(s_1,\ldots,s_\ell\), put \(s=\sum s_i\), and \(t=k-s\). The coefficient of this probe in the all-distinct inverse is exactly
\[
 c_\pi=(-1)^{\ell+t}\left(\prod_i(s_i-1)!\right)t!\,[z^t]\,
       (1-z)^{p-s}\exp\!\left(\frac{(p-1)z}{1-z}\right).
\]
First recover the indicator that a specified block \(B\) consists of equal marks. If \(|B|=m\ge2\), its expansion in raw subset probes has coefficient \((-1)^{|S|}\) for each retained \(S\subseteq B\) of size at least two, and constant \(p-m(p-1)\); this is ordinary Boolean inclusion-exclusion, keeping the empty and singleton phase counts \(p,p-1\). For an incidence partition take the product of those expansions on disjoint blocks. Then Möbius-invert at the discrete partition: each block of size \(m\) of the coarser incidence partition contributes \((-1)^{m-1}(m-1)!\).

Fix the retained probe blocks \(S_i\). They have to lie in distinct incidence blocks. Attaching \(j\) leftover labels to such a block gives an exponential generating factor \(-(s_i-1)!(1+x)^{-s_i}\). All other incidence blocks are unlabeled as groups, with a singleton weight one and an \(m\)-block (\(m\ge2\)) weight \((-1)^{m-1}(m-1)![p-m(p-1)]\). Their block-series is \(p\log(1+x)+(1-p)x/(1+x)\), including the singleton. Taking sets exponentiates the series; replacing \(x\) by \(-z\) gives the displayed formula. For \(s\ge2\) every logarithmic coefficient of the displayed factor is nonnegative: that of \(z^j\) is \((p-1)-(p-s)/j\). Thus all nonempty probe rows have a definite sign \((-1)^{\ell+t}\). The empty coefficient is included as written, with its own sign.

## Exact error factor

The sharp factor is the sum of the absolute values of these coefficients, by the triangle inequality and equality obtained by perturbing each raw total in the sign of its coefficient. Integer errors attain it when their cap is an integer. The formula also reduces the norm to a sum over \(s\): for a fixed chosen \(s\)-set the total weight \(\prod_i(s_i-1)!\) over its no-singleton partitions is the derangement number \(!s\), by writing each block as a cycle. There are \(\binom ks\) choices of that set. For \(k=4\), by probe type the coefficients are
\[
 \begin{array}{c|ccccc}
 \text{type}&1|1|1|1&2|1|1&2|2&3|1&4\\\hline
 c&3p^2-4p+1&-(p+1)&1&4&-6\\
 \text{multiplicity}&1&6&3&4&1 .
 \end{array}
\]
They sum in absolute value to the claimed quadratic. In a product wheel under the same noise convention the inverse row is the tensor product of the local rows, so their exact amplification factors multiply. If noisy counts must themselves come from a possible nonnegative weighted histogram, the same unrestricted bounded-integer-error sharpness can be realized by starting sufficiently far inside the nonnegative cone: the inverse has integer entries. Other noise conventions, relative or probabilistic errors, require a separate calculation.

The atlas's two-hole rank card prices exact compatibility before noise, the phase-splice card motivates preserving the norm of the chosen error model, and the Newton-ladder card distinguishes integer invertibility from the cost of recovering a joint report. This is a finite programmable wheel measurement, not an observation of arbitrary prime packets.

~~~js
function verify(p,k){
 const part=n=>{const out=[];function f(a,m){if(a.length===n){out.push(a);return;}for(let j=0;j<=m+1;j++)f([...a,j],Math.max(m,j));}f([],-1);return out;};
 const fac=n=>{let z=1n;for(let i=2;i<=n;i++)z*=BigInt(i);return z;};
 const comb=(n,m)=>{let x=1n;for(let j=1;j<=m;j++)x=x*BigInt(n-j+1)/BigInt(j);return x;};
 const B=pi=>{const b=[];pi.forEach((j,i)=>(b[j]??=[]).push(i));return b.filter(x=>x.length>=2);};
 function coeff(s,t){const g=[1n];for(let n=1;n<=t;n++){let z=0n;for(let j=1;j<=n;j++)z+=BigInt((p-1)*j-(p-s))*comb(n-1,j-1)*fac(j-1)*g[n-j];g.push(z);}return g[t];}
 const ps=part(k), C=ps.map(pi=>{const bs=B(pi),s=bs.reduce((z,b)=>z+b.length,0),t=k-s;return ((bs.length+t)%2?-1n:1n)*bs.reduce((z,b)=>z*fac(b.length-1),1n)*coeff(s,t);});
 for(const rho of ps){let z=0n;for(let i=0;i<ps.length;i++)z+=C[i]*B(ps[i]).reduce((q,b)=>q*BigInt(p-new Set(b.map(i=>rho[i])).size),1n);if(z!==BigInt(new Set(rho).size===k))throw Error([p,k,rho,String(z)]);}
 const abs=x=>x<0n?-x:x;
 return {p,k,norm:String(C.reduce((z,x)=>z+abs(x),0n)),C:k===4?C.map(String):undefined};
}
for(const [p,k] of [[5,4],[7,4],[7,5],[7,6]])console.log(verify(p,k));
~~~
