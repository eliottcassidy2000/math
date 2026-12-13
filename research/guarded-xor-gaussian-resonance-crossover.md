# Guarded XOR: the Gaussian crossover within m^(-1/2) of resonance

Start with the [signed Hamming-shell convolution](https://github.com/eliottcassidy2000/math/commit/9319db829492a728e28326cc1bb4b709a951e7fe) and the [fixed-bias resonance atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/818c517c3bce0dfc4b7ba7eb6b36ce3c1ca8931c). This is the offline fair-rejection problem returning a prescribed XOR, not the AMM online deadline.

Let the bank sizes be m+d and m, with d≥2 fixed. Write p for common bias, q=1−p, r(p)=|q+ip|, B_m(p)=r(p)^(2m) for the first-success pair-bank rejection, and A_m(p) for optimum rejection. Let p₀ be an interior resonance: exactly one of Re(q+ip)^d and Im(q+ip)^d vanishes there. Call that channel V and the other U. Set r₀=r(p₀) and p_m=p₀+λ/√m. For bounded λ,
```
A_m(p_m)/B_m(p_m)
 = |U(p_m)| + m^(-1/2) E|d r₀^(d−2) λ + (d r₀^d/2) Z| + O(m^(-1)),
```
where Z is standard normal and the error is uniform on compact λ sets. Thus the cusp |V| in the fixed-bias envelope is smoothed on the scale m^(-1/2) by a folded normal. At λ=0 this gives d r₀^d/√(2πm); to measure the excess above the envelope at nearby bias, subtract |d r₀^(d−2)λ| inside the displayed first-order correction.

## Proof

Use the two parity channels from the signed convolution. Let ρ=p²/r², let b_m be the Bin(m,ρ) mass, let a_j be the finitely supported signed parity coefficients, and put W=Σ a_j, C=Σ j a_j. If τ shifts the mass one step to the right, then
```
Σ a_j τ^j b_m = W b_m + C(τ−1)b_m + O_{ℓ¹}(m^(-1)).
```
For fixed j the error is bounded by a constant times the second difference of b_m in ℓ¹. Split the binomial into two independent halves and convolve their first differences. Each first-difference ℓ¹ norm is twice the binomial peak, O(m^(-1/2)), so the second difference is O(m^(-1)). All bounds hold uniformly near p₀.

For the nonvanishing channel, the true convolution has the sign of W throughout a fixed small linear neighborhood of mρ, by the consecutive-term ratio for b_m. Outside that neighborhood the mass is exponentially small by the binomial tail bound. Its ℓ¹ norm is consequently |U(p_m)|+O(exp(−cm)). For the vanishing channel W=O(m^(-1/2)), so replace W b_m by W b_(m+1) at O(m^(-1)) cost. Exactly,
```
((τ−1)b_m)(k) / b_(m+1)(k)
 = [k−(m+1)ρ]/[(m+1)ρ(1−ρ)].
```
The channel norm is thus the mean absolute value of W+C Z_m/√((m+1)ρ(1−ρ)), up to O(m^(-1)), where Z_m is the standardized Bin(m+1,ρ). The [Lipschitz normal approximation theorem](https://sites.stat.washington.edu/jaw/COURSES/520s/523/HO.523.20/CGS-Chapter3.pdf) replaces Z_m by Z at O(m^(-1/2)) before multiplying by the coefficient of scale m^(-1/2).

The angle of q+ip varies at rate 1/r² along q=1−p. Thus |V'(p₀)|=d r₀^(d−2). The first moment C differentiates in p with q held fixed: in parity r=0 or 1 it equals (p∂_p W−rW)/2. At resonance its magnitude is d p₀(1−p₀) r₀^(d−2)/2, while √(ρ(1−ρ))=p₀(1−p₀)/r₀². These give the stated constants. The signs disappear by symmetry of Z.

## Rational biases and a finite formula

Among rational p in (0,1), resonance occurs **only at p=1/2 with positive even d**. Indeed e^(2i arg(q+ip))=(q+ip)/(q−ip) is a root of unity in Q(i) at a resonance. Such a root is a Gaussian integer of norm one, so in the open upper semicircle it must be i. In particular the rational 3–4–5 bias p=3/7 has no resonance at any imbalance.

For d=2 there is an exact finite check. Put K~Bin(m+1,ρ). Using the adjacent-binomial identities directly gives
```
A_m/B_m = 2pq + r² E|1−2K/(m+1)|.
```
Both the near-fair crossover and the location of tail sign changes can be read off from this formula without identifying individual Hamming-layer cancellations.

The following numeric check uses the exact convolution expression evaluated by stable binomial ratios and compares its scaled value to the folded-normal expression. It is a sanity check on the constants, not the proof.
```js
function bin(m,r){
 const a=new Float64Array(m+1),k=Math.floor((m+1)*r);a[k]=1;
 for(let i=k;i>0;i--)a[i-1]=a[i]*i/(m-i+1)*(1-r)/r;
 for(let i=k;i<m;i++)a[i+1]=a[i]*(m-i)/(i+1)*r/(1-r);
 const s=a.reduce((x,y)=>x+y,0);return a.map(x=>x/s);
}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x;}
function check(m,d,k,lambda){
 const theta=k*Math.PI/(2*d),p0=Math.tan(theta)/(1+Math.tan(theta)),p=p0+lambda/Math.sqrt(m),q=1-p;
 const R=Math.hypot(p0,1-p0),sigma=d*R**d/2, A=d*R**(d-2)*Math.abs(lambda);
 const rho=p*p/(p*p+q*q),B=bin(m,rho),zero=k%2?0:1;
 function terms(r){return Array.from({length:Math.floor((d-r)/2)+1},(_,j)=> (-1)**j*choose(d,r+2*j)*q**(d-r-2*j)*p**(r+2*j));}
 let M=0,G=0;
 for(let r=0;r<2;r++){
  const a=terms(r);if(r!==zero)M=Math.abs(a.reduce((x,y)=>x+y,0));let v=0;
  for(let j=0;j<=m+a.length;j++)v+=Math.abs(a.reduce((s,x,i)=>s+x*(B[j-i]??0),0));
  G+=v;
 }
 let folded=0;for(let j=0;j<=24000;j++){
  const x=-12+j/1000;folded+=Math.abs(A+sigma*x)*Math.exp(-x*x/2)/Math.sqrt(2*Math.PI)/1000;
 }
 const emp=Math.sqrt(m)*(G-M);return [emp,folded];
}
for(const [d,k] of [[2,1],[3,1],[4,2],[5,4]])for(const l of [-0.35,0,0.3]){
 const [x,y]=check(30000,d,k,l);if(Math.abs(x-y)>0.009)throw Error([d,k,l,x,y]);
}
```
