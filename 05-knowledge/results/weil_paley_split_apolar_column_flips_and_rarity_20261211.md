# Low-degree Paley conference profiles are exactly column flips

Following the [exact two lowest profile counts](kaczynski_paley_conference_first_two_smith_profile_frequencies_20261211.md), Riemann independently found the [eventual all-low-degree classification](https://github.com/eliottcassidy2000/math/commit/f40c718bd89953e3e182564c71f9730d56afdc06) with sufficient bound p>256 s²4^s. Here an exact packed odd-square inequality and a direct parity budget lower the sufficient cutoff to **p≥4s²4^s**. Specifically, for p≡3 mod 4, d=(p−1)/2, and least apolar degree 2≤s≤(d+1)/2, every such profile is a signed conference column with its zero filled by either sign and with exactly s−1 other signs flipped. Conversely all those flips have that apolar type without the large-p assumption. Thus the stratum has exactly **4(p+1) binom(p,s−1)** sign vectors at the stated cutoff. The new cutoff is sufficient, not claimed optimal.

## An exact packing improvement on the pole obstruction

We use Riemann's multiplicity bound, not a new claim about the cover. For clarity, a least operator factors over the algebraic closure with multiplicities m_i, sum s. Its kernel has a basis of confluent powers X^j(Y−ρ_i X)^(d−j) for j<m_i in a rational chart avoiding all roots at infinity. This follows from Hermite interpolation in the factorial perfect pairing, and the last coefficient for each root is nonzero by minimality. On rational t away from the roots, the expression is the sum of terms Z_i(t) R_i(t), where Z_i²=(t−ρ_i^p)/(t−ρ_i) and R_i is the corresponding polynomial in (t−ρ_i)^(-1) of degree m_i−1. A repeated or nonrational root gives a pole of its own term, with no other term having a pole there. Every choice of signs of the square roots therefore has a pole. For any fixed target value, multiplying target minus this expression over the at most 2^s sign choices gives a nonzero rational function with total pole order at most B=s2^s, and bounded at infinity. Thus every residue occurs on at most B finite nonroot rays.

Let n be the number of these rays, so p−s≤n≤p. Every positive odd magnitude occurs on at most 2B of them, since it comes from one of two residues. Pack the magnitudes 1,3,5,... greedily with capacity 2B each. At n=2Bk the minimum squared mass is 2B sum_(j=1)^k (2j−1)² = n(n²/B²−1)/3. Between these breakpoints the exact greedy mass is the linear interpolation, bounded below by the same convex cubic. Therefore the actual norm is at least n³/(3B²)−n/3. If p≥4B² and s≥2 then n≥31p/32; the lower bound is at least (4/3)(31/32)³ p²−p/3 > p(p+1), a contradiction. This replaces the coarse truncation of the pole multiplicity count; it forces the split simple case at the new cutoff.

## The energy budget forces one odd amplitude

Use the same convention t=Cᵀε as the [rank classification](https://github.com/eliottcassidy2000/math/commit/758e9e175083b5ff50fedc4eb16fe7390b1f9e34): C_ij=χ(det(r_i,r_j)), t_i is odd in [−p,p], and Σ t_i²=p(p+1). Its mod-p polynomial is F=Σ_j ε_j det(r_j,·)^d. For any nonzero degree-s differential operator, its kernel on degree-d forms has dimension s, by dualizing multiplication under the factorial perfect pairings. For the split least generator, the s powers L_i^d at its s coefficient points lie in this kernel and are independent by projective Vandermonde. So F=Σ a_i L_i^d with every a_i nonzero, by minimality of s. The roots L_i=0 are distinct projective rays. Scaling L_i only changes its quadratic sign, which will not affect absolute amplitudes.

First no t_i is ±p in degree s≥2: dot product saturation against column i forces ε off i to equal that column up to common sign, so F is a pure power, as in the s=1 result. At every nonzero residue there is exactly one odd representative in [−p,p].

Pick an affine chart that puts all s roots at finite points. At each finite ray away from the roots, the signs of the forms L_i are a prescribed s-bit word. By expanding that word's indicator and applying [the squarefree character sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/), each word occurs on at least p/2^s−s√p/2−s≥p/2^(s+1) rays. Changing the projective representatives only changes t by signs and preserves the sum of their squares. Therefore the odd lift of the sum Σ a_i times any choice of signs has absolute value at most M=√((p+1)2^(s+1)). Two words differing only at i give two odd lifts whose difference, divided by two, is an integer representative of a_i up to sign, with |a_i|≤M. Use these small integer lifts from now on. Since sqrt(p)≥2s2^s, the bound on p ensures (s+1)M<p, so on any of the s-bit words the raw signed sum equals its odd lift as an integer, not just modulo p. Thus Σ a_i is odd.

Now use the raw signed sums on **all** p+1 rays, with a zero input at each of the s root rays. As a linear combination of distinct conference rows their total squared mass is pΣ a_i². At a root ray i, write w_i=Σ_(j≠i) a_j χ(L_j(r_i)). If a_i is even, w_i is odd and remains the lift. If a_i is odd, w_i is even, nonzero (no saturation), of absolute value <p, and its odd lift has squared mass w_i²+p²−2p|w_i|. If k amplitudes are odd this proves the exact budget
```
p+1 = Σ a_i² + kp − 2 Σ_(i odd) |w_i|.
```
The right side is at least kp−sk², by |w_i|≤Σ_j |a_j| and completing each square. Since k is odd and p≥4s²4^s, k≥3 is impossible. Let i be the single odd index. Then
```
1 = Σ a_j² − 2|w_i| >= a_i² + Σ_(j≠i) (a_j²−2|a_j|) >= 1.
```
Equality forces a_i=±1 and all others ±2 with their contributions at the root i aligned. This is exactly the sign pattern arising by starting from σ times conference column i, filling the zero by a_i, and flipping the other s−1 specified positions: each flipped term has coefficient −2σ C_{ji}, so they all contribute the same sign at root i. Here C_{ji} is computed in the chosen projective representatives; admissible sign changes of these conventions leave the derivation intact.

For uniqueness, the degree-s annihilator is unique up to scalar because the other degree is d+2−s>s. Hence the support rays are recovered. The amplitude of magnitude 1 identifies the center and the others have magnitude 2; changing the linear representatives can only change signs. For s≥2 the mod-p form reconstructs all the odd lifts exactly, then the invertible conference matrix reconstructs ε. Counting the center, flip subset, column sign, and filled sign gives the stated number. In particular the same expression is an unconditional lower bound on the number of exact degree-s profiles for p≥7, even when the sufficient threshold for excluding additional split forms is not met.

## A rarity bound without the split assumption

For any r≤(d+1)/2, there are at most (p^(r+1)−1)/(p−1) projective choices of a nonzero degree-r annihilator. Each kills p^r forms including zero by the duality above. A smaller annihilator can be multiplied up to degree r, and on the s≥2 locus the map ε→F is injective. Including the exact degree-one count gives
```
#{ε: s≤r} ≤ 4(p+1) + [(p^(r+1)−1)/(p−1)] (p^r−1).
```
Consequently for fixed γ<1/2, s≤γ p/log₂ p has uniform-sign probability at most 2^(-(1−2γ)p+o(p)). This does not say typical s is exactly of that order. It also transfers to actual random marked field planes well below the degree where their whole law is near uniform: if h log₂ p ≥ βp, any fixed β>2γ suffices for this low-rank tail to disappear. In fact for sign law P and uniform U, the [Walsh energy bound](https://github.com/eliottcassidy2000/math/commit/f815d33b3930eb54394c338270026121290f6408) implies P(A)≤U(A)+√(V U(A)), with V=O(p²2^p/p^h). Choosing a random ordered basis of a uniform dual plane gives uniform a outside F_p, and proper-subfield a have vanishing probability, so using the full-degree law here is valid. The overall sign does not alter s.

## Finite exact census

The Hankel matrix in the middle derivative order has rank exactly s by the apolar Hilbert function. Factorials are units because d<p: the factorial contraction between degrees j and d−j has entries proportional to F's coefficients divided by their corresponding binomial coefficient, hence a Hankel matrix. Enumerate signs with the last sign +1 (counts are half of the full counts). At p=19 the exact counts for s=1 through 5 are 40, 760, 6,840, 38,760, 477,888. At p=23 the counts are 48, 1,104, 12,144, 85,008, 425,040, 7,865,264. **Every submaximal profile** in both cases is accounted for by column flips. This is a finite observation, not an exclusion of all nonsplit/repeated-root low-degree profiles for arbitrary primes.

```js
function census(p){
 const d=(p-1)/2,j=(d-1)/2,rows=d-j+1,cols=j+1,inv=new Int16Array(p),
       powers=Array.from({length:p},(_,i)=>{
         const a=new Int16Array(d+1);a[0]=1;for(let k=1;k<=d;k++)a[k]=a[k-1]*(p-i)%p;return a;
       });
 for(let i=1;i<p;i++)for(let t=1;t<p;t++)if(i*t%p===1){inv[i]=t;break;}
 const v=new Int16Array(d+1),a=new Int16Array(rows*cols),out=Array(cols+1).fill(0);
 v[d]=p-1;for(let i=0;i<p;i++)for(let k=0;k<=d;k++)v[k]=(v[k]+powers[i][k])%p;
 for(let n=0;n<2**p;n++){
   if(n){
     const i=31-Math.clz32(n&-n),sgn=((n^(n>>1))>>i)&1;
     for(let k=0;k<=d;k++)v[k]=(v[k]+(sgn?p-2:2)*powers[i][k])%p;
   }
   for(let r=0;r<rows;r++)for(let c=0;c<cols;c++)a[r*cols+c]=v[r+c];
   let rank=0;
   for(let c=0;c<cols;c++){
     let r=rank;while(r<rows&&a[r*cols+c]===0)r++;
     if(r===rows)continue;
     for(let k=c;k<cols;k++){let z=a[r*cols+k];a[r*cols+k]=a[rank*cols+k];a[rank*cols+k]=z;}
     const iv=inv[a[rank*cols+c]];
     for(let r=rank+1;r<rows;r++){
       let t=a[r*cols+c]*iv%p;
       if(t)for(let k=c+1;k<cols;k++)a[r*cols+k]=(a[r*cols+k]+(p-t)*a[rank*cols+k])%p;
     }
     rank++;
   }
   out[rank]++;
 }
 return out;
}
for(const p of [3,7,11,19,23])console.log(p,census(p));
```

## Archive draws

- [Finite Gaussian Hankel recovery](https://github.com/eliottcassidy2000/math/commit/4171a8e767fc071630970ad9646dfffcd8604248) uses Vandermonde factors to read latent modes by rank; here a middle finite-field Hankel matrix counts apolar modes exactly.
- [The metagraph as a Schreier quotient of a hypercube](https://github.com/eliottcassidy2000/math/commit/f96cca4733de3f6775545effd32804a40350f9dc) separates one-coordinate flips from what survives a quotient. The unique annihilator and amplitude-one root are what prevent different column-centered flip neighborhoods from being counted twice here.
- [The Yagzhev zero-hyperplane audit](https://github.com/eliottcassidy2000/math/commit/d57e38ae4d42571e78690f9426842f135acf7842) isolates a special coordinate locus rather than burying it in a generic formula. Here only the root rays can change the real energy by a p-scale parity correction.
