# Mod-five GRH: the fixed prime window shrinks below 5.217

December 10, 2026. In the [eightfold fixed-prime-sign criterion](quadratic_grh_mod5_one_eightfold_prime_sign_20261210.md), the same dilation 2 performed three different jobs. The three quadratic-tail coefficients do not need the same dilation. Tuning them separately yields a smaller fixed **single** prime sign, with no auxiliary filters or second reading.

Set a₀=(143/100)², a₁=(132/100)², a₂=(121/100)². For the real primitive character χ modulo 5 use the same squared prime tail F as in the eightfold note. Then GRH for L(s,χ) is equivalent to

    [(1−D_(a₀))(1−a₁⁻¹D_(a₁))(1−a₂⁻²D_(a₂)) F](X) ≤ 0

at every sufficiently large integer X. This exact rational comparison uses at most eight dilation knots. The window is

    X < p < (a₀ a₁ a₂) X < 5.217 X.

The forward sign is conditional on GRH, with a positive normalized margin of at least .002 after the asymptotic error; the proof does not settle the sign or bound its onset.

## Separate cancellation from the width

For primes beyond the product of the dilations, the kernel before cancellation is a quadratic polynomial of X divided by p. The j-th factor kills its j-th monomial regardless of the chosen a_j. The Mellin factor is

    M(s) = B(s,3) · ∏_(j=0)^2 (1−a_j^(−s−j)),

nonzero in the detection strip, positive at σ=3/2. Thus the [same Landau converse](quadratic_grh_mod5_one_eightfold_prime_sign_20261210.md) applies: no real zero exists by that note's block convexity argument, and nonreal off-line zeros cannot be erased.

There is a useful geometric reading of the normalized critical-line factor. Put h_j=log a_j and λ_j=σ+j. The complete normalized factor is the product of the Fourier transforms of exponential densities of rates λ_j restricted to [0,h_j] and normalized to mass one:

    M(σ+iγ)/M(σ) =
      ∏_(j=0)^2 [λ_j/(λ_j+iγ)] [(1−e^(−(λ_j+iγ)h_j))/(1−e^(−λ_j h_j))].

Thus the three distinct log-lengths are not simply three numerical knobs: each pays for a different term of the original square-tail kernel. No assertion of minimum width in this three-parameter class is made.

## Exact zero budget

Use [LMFDB's certified conductor-five ordinates](https://www.lmfdb.org/L/1/5/5.4/r0/0/0) with their [precision statement](https://www.lmfdb.org/L/1/5/5.4/r0/0/0/Reliability). The first 24 positive ordinates (and their negatives) lie below 55. The accompanying integer replay uses only enclosing intervals of width 10⁻⁶ and proves their total normalized contribution is <.4745. The remainder has inverse-cubic weight <.0003, by the same Bennett–Martin–O'Bryant–Rechnitzer tail integration in the eightfold note. For the displayed dilations, multiplying that tail by the upper envelope

    (105/8) ∏_(j=0)^2 (1+d_j)/(1−d_j),    d_j=a_j^(−λ_j),

gives less than .023 by exact rational arithmetic. Hence all noncentral oscillations pay <.4975 against a .5 prime-square coefficient. The log-free compact explicit formula from the earlier theorem gives the claimed strict eventual sign under GRH.

The replay uses outward atanh intervals for h_j, and the real Taylor bound for cosine with an interval Lipschitz correction. Since each d_j is a rational number, squaring the magnitude and rounding up needs only integer operations.

```js
const S=10n**20n,D=10n**6n,U=10n**9n,E=1000n;
const G=[6648453,9831444,11958845,16033821,17566994,19540732,22227405,24588466,26776095,28461035,29707909,33000456,34728812,35868638,38129184,39560572,41842438,44031290,45427300,46492727,48345661,51087751,52125902,53830445].map(BigInt);
const B=[1430n,1320n,1210n],up=(n,d)=>(n+d-1n)/d;
function logBox(B){
 const u=B-E,v=B+E;let h=0n;
 for(let j=1n;j<=47n;j+=2n)h+=4n*S*u**j/(j*v**j);
 return [h,h+24n+up(4n*S*u**49n,49n*v**47n*(v*v-u*u))];
}
function cosLow(x){
 let n=S,d=1n,s=S;
 for(let j=1n;j<=90n;j++){
  n*=x*x;d*=S*S*(2n*j-1n)*(2n*j);
  s+=(j%2n?-1n:1n)*(n/d);
 }
 return s-91n-up(n*x*x,d*S*S*181n*182n);
}
const H=B.map(logBox), pows=B.map((b,j)=>[E**BigInt(3+2*j),b**BigInt(3+2*j)]);
let total=0n;
for(const g of G){
 let n=4n*105n**2n*D**6n*U*U,d=[3n,5n,7n].reduce((u,k)=>u*(4n*g*g+k*k*D*D),1n);
 for(let j=0;j<3;j++){
   const [l,h]=H[j],x=l*g/D,y=up(h*(g+1n),D);
   const lo=cosLow(x)-(y-x),[a,b]=pows[j];
   n*=S*(a*a+b*b)-2n*a*b*lo;d*=S*(b-a)**2n;
 }
 let l=0n,h=2n*U;
 while(h-l>1n){const m=(h+l)/2n;if(m*m*d>=n)h=m;else l=m;}
 if(h*h*d<n)throw Error('sqrt');
 total+=h;
}
if(total*10000n>=4745n*U)throw Error('finite zeros');
let tn=3n*105n,td=10000n*8n;
for(const [a,b] of pows){tn*=a+b;td*=b-a;}
if(tn*1000n>=23n*td)throw Error('tail');
if(B.reduce((x,y)=>x*y,1n)**2n*1000n>=5217n*E**6n)throw Error('span');
console.log(total.toString(), 'finite < .4745, tail < .023, total < .4975, R < 5.217');
```
