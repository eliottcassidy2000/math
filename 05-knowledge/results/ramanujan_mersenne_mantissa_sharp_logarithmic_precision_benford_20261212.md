# Sharp Benford precision for the Mersenne padding clock

[Riemann's radix switch](https://github.com/eliottcassidy2000/math/commit/6c437dc8463fc754b3a53cd5b08ed2aeb344e13a) proves erasure for fewer than (1−ε) log_B log Y fractional mantissa digits. The actual scale is much larger: **every b=o(log_B Y) mixes**, and for a fixed finite initial law this is exactly the scale on which the rounded law converges in total variation to the corresponding Benford histogram.

Fix an integer radix B not a power of two. Use all odd prime degrees p≤Y except a fixed finite set; independently include the factor (2^p−1) with probability 1/p. The initial phase is independent of the padding. With K=B^b, denote the Benford law on these (B−1)K mantissa bins by the binning of Haar measure on log_B phase. Uniformly in the initial phase law,

    TV(rounded law, rounded Haar) ≪_B (log(K+2)+log log Y)/log Y

for Y sufficiently large (constants may depend on the fixed omissions). In particular the 105/5607 old-law pair is indistinguishable after any o(log₁₀ Y) fractional decimal digits. Conversely, if b ≥ c log_B Y along a sequence with fixed c>0 and the initial law has fixed finite support, the distance of **each** rounded law from Benford stays bounded below. This converse is not a lower bound on the distance of the two old-law histograms from one another.

## Upper bound: remove the empty large-prime event before Fourier inversion

Pick a cutoff X. Let θ_p=log_B(2^p−1), and P₀=∏_(X<p≤Y)(1−1/p), the mass of taking no degree above X. For the positive subprobability ν of the large-prime phase on the *nonempty* event, its nonzero Fourier coefficients are exactly

    ν̂(k) = P₀ [ ∏_(X<p≤Y)(1 + e(k θ_p)/(p−1)) − 1 ].

This subtraction keeps positivity in physical space while eliminating the empty event in Fourier space. The fixed exclusions can be omitted from the display once X clears them. The full multiplier alone cannot give this estimate: the contribution P₀ is coherent at every frequency.

There are constants η,ρ>0 depending only on B with

    Σ_(X<p≤Y) e(k θ_p)/(p−1) = O_B(X^−η)
    for 1≤|k|≤X^ρ, Y≥X.

For clarity, here is the power-saving deduction. Put α=log_B 2. [Matveev's logarithm bound](https://doi.org/10.1070/im2000v064n06ABEH000314) gives ||nα||≥c_B n^−κ for κ≥1 because α is irrational. For each U≥X, approximate kα by a reduced a/q with q≤U^(1/2) and |qkα−a|≪U^−1/2. The lower bound forces q≫U^(1/(2κ))/|k|, hence q≫U^(1/(4κ)) for ρ≤1/(4κ). The approximation meets |kα−a/q|≤1/q². [Vaughan's prime exponential-sum estimate](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/37/0/102622/an-elementary-method-in-prime-number-theory), with the terms U/√q, U^(4/5), √(Uq) and logarithms, saves a positive power of U. Prime powers cost O(U^(1/2) log² U). Partial summation of the prime sum weighted by log p gives the displayed tail power uniformly in Y. Replacing 1/p by 1/(p−1) costs O(X^−1); replacing pα by θ_p costs O_B(|k|2^−X). The quadratic remainder in the product logarithm also costs O(X^−1). Shrink η if necessary. Thus |ν̂(k)| ≪ P₀ X^−η throughout this range.

Convolve ν with the independent small-prime phase and arbitrary initial phase; this cannot increase its Fourier coefficients or change its mass. Compare the result with (1−P₀) Haar. By [Erdős–Turán interval discrepancy](https://users.renyi.hu/~p_erdos/1948-03.pdf) for this positive subprobability (or normalize by its mass when nonzero), each bin has signed error O_B(X^−γ) for some γ>0: use a Fourier cutoff floor(X^ρ) and absorb the harmonic log into the positive power saving. The bins are single circle intervals of lengths log_B((j+1)/j). The nonempty component therefore costs O_B(K X^−γ) in binned total variation, and the missing component costs at most P₀. The Mertens product bounds P₀≪ log X/log Y. Take X=(max(K+2,log Y))^C with fixed C>2/γ large enough to absorb K. When X≤Y this proves the asserted bound; if X>Y the right-hand side is already bounded below by a positive constant and the trivial bound suffices.

## Lower bound: a sparse union of bins from quiet large degrees

Suppose K≥Y^c. Set δ=min(c/8,1/2), take X=Y^δ, and condition on no degree above X being selected. This event has probability tending to δ by the Mertens product and does not change the lower-prime law. For the selected **degree primes**, not the selected Mersenne numbers, the squarefree product J has expected logarithm Σ_(p≤X) (log p)/p = log X+O(1). By Markov's inequality J≤Y^(c/2) with conditional probability at least 3/4−o(1). The product J identifies its lower bank by unique factorization; at most Y^(c/2) lower subsets pass. If the initial phase has L fixed support points, the event is visible inside at most L Y^(c/2) bins. Their Benford mass is O_B(L Y^(−c/2)), while their actual mass is at least (3/4−o(1))δ. In particular the liminf of the TV distance is at least 3δ/4 along the sequence. This proves the sharp qualitative threshold for Benford approximation without making any claim of disjointness between the two sparse supports.

## Archive and exact controls

The [March τ–φ clock code](https://github.com/eliottcassidy2000/math/commit/2e19c792d8369dbbef19c160ae1b5c54cb6424a0) tests its near-binary angle against the literal cubic rather than treating near resonance as exact. Here the transferable distinction is a retained exact phase versus an erased rounded phase. The sparse-support proof counts actual selected prime-bank addresses; a phase approximation alone cannot give that converse. The objects are degree-clock padding and mantissa observations; the operation is convolution and subsequent binning. Exact mantissas can still identify odd denominators in integer radices not powers of two, but Benford convergence at sublogarithmic precision is an asymptotic law. No claim is made for arbitrary deletions of primes or for a general tournament or absolute-shtuka invariant.

The replay below checks the nonempty subtraction on a finite multiplicative residue ring and the sparse support certificate in literal integer mantissa bins, with over 100,000 weighted old-value/padding states. These finite examples do not test the asymptotic power saving.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function old(M){let x=1n,n=0n,Z=new Map();do{x=2n*x%M;n++;const d=gcd(M,x-1n);Z.set(d,(Z.get(d)||0n)+1n)}while(x!==1n);return [Z,n]}
function board(P){
 let cloud=[[1n,1n,1n]],den=1n;
 for(const p of P){const D=(1n<<p)-1n;den*=p;cloud=cloud.flatMap(([z,j,w])=>[[z,j,w*(p-1n)],[z*D,j*p,w]])}
 if(cloud.reduce((a,x)=>a+x[2],0n)!==den)throw Error("mass");
 return [cloud,den]
}
function bin(d,B,b){let u=1n;while(u*B<=d)u*=B;return d*B**BigInt(b)/u}
function replay(P,X,B,b,Q){
 const A=P.filter(p=>p<=X),C=P.filter(p=>p>X);
 const [all,den]=board(P),[left,dl]=board(A),[right,dr]=board(C);
 const z=right.filter(x=>x[1]===1n)[0][2];
 const N=Number(Q),r=new Array(N).fill(0n),a=r.slice();
 for(const [D,,w] of right)r[Number(D%Q)]+=w;
 a[1]=1n;
 for(const p of C){
   const m=((1n<<p)-1n)%Q, n=new Array(N).fill(0n);
   a.forEach((w,i)=>{n[i]+=w*(p-1n);n[Number(BigInt(i)*m%Q)]+=w});
   for(let i=0;i<N;i++)a[i]=n[i];
 }
 a[1]-=z;r[1]-=z;
 if(r.some((w,i)=>w!==a[i])||r.reduce((s,w)=>s+w,0n)!==dr-z)throw Error("nonempty subtraction");
 const M0=512n,low=left.filter(x=>x[1]<=M0),W=low.reduce((a,x)=>a+x[2],0n);
 if(low.length>Number(M0))throw Error("subset product not injective");
 return [105n,5607n].map(M=>{
  const [Z,n]=old(M),bins=new Set();
  for(const [m] of low)for(const d of Z.keys())bins.add(bin(d*m,B,b));
  let mass=0n;for(const [m,,w] of all)for(const [d,j] of Z)if(bins.has(bin(d*m,B,b)))mass+=w*j;
  if(mass<W*z*n||bins.size>low.length*Z.size||den!==dl*dr)throw Error("sparse support bound");
  const tv=Math.max(0,Number(mass)/Number(n*den)-bins.size/Number(B**BigInt(b)));
  return {M:String(M),support:bins.size,events:all.length*Z.size,lower:Number(W*z)/Number(den),actual:Number(mass)/Number(n*den),TVlower:tv};
 });
}
console.log(replay([5n,7n,13n,17n,19n,23n,29n,31n,37n,41n],17n,10n,4,17n));
console.log(replay([5n,7n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n],23n,3n,8,23n));
```
