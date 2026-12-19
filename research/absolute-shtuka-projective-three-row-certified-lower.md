# Three rows cannot beat the half-disk determinant coefficient

The [strip dichotomy](./absolute-shtuka-projective-incidence-tightness-and-strip-dichotomy.md) reduces the unresolved global coefficient to the infimum over all fixed-width row problems. Width two was [settled analytically](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md). Here is a rational certificate for **width three**: its optimum is strictly greater than **−1.637**, hence greater than the disk coefficient log(π/6)−1 (approximately −1.64703). No claim for wider strips follows.

The row caps are c=(1,1,2). For row masses α on the probability simplex let l_i=α_i/c_i. The exact saturated-interval value from the fixed-strip formula is
```
E(α)=2Σ α_i log i + 2Σ c_i c_j [F((l_i+l_j)/2)−F((l_i−l_j)/2)],
F(x)=x² log|x|/2−3x²/4, F(0)=0.
```
There is no division by a vanishing interval length here. On the simplex F' is bounded by one in magnitude (F'(x)=x(log|x|−1)), and each partial derivative of E is bounded in magnitude by 2log 3+4Σ c_j<19. This includes the diagonal by differentiating both slots. Rounding all masses to multiples of 1/2048 while preserving the sum can keep L1 error at most 2/2048: round floors upward in the coordinates with largest remainders; the positive and negative errors each total at most one grid unit in dimension three. Hence E differs from an evaluated mesh point by less than 38/2048.

The integer replay uses the series 2Σ_{j≥0} t^(2j+1)/(2j+1) for the logarithm after scaling the argument into [1,2]. Here |t|≤1/3; summing 24 terms gives an absolute remainder <10^(−23). Each intermediate truncation at scale 10^20 loses less than one unit, and the dyadic scaling exponent has magnitude at most 13. The subsequent tabulation at scale 10^9 therefore approximates each F and log i to within 2·10^(−9). In the energy formula the sum of the absolute coefficients of these evaluations is at most 4(Σ c_i)^2+2=66, so total numerical error is less than 10^(−6). All grid accumulators are integers of magnitude less than 2^53. The minimum evaluated grid value is −1.616621004..., and in particular every true grid value is above −1.617001. Subtracting 38/2048 proves the advertised −1.637 bound. The strict comparison to the disk can also be made without a decimal for π: use π<22/7 and e^{0.637}<21/11. The latter follows from the exponential series truncated at degree 5 with geometric tail ratio at most 0.637/7. Thus log(π/6)−1<−1.637.

```js

const H=2048,D=4*H,Q=100000000000000000000n,S=1000000000n;
const atan=(a,b)=>{let u=BigInt(a),v=BigInt(b),p=u,q=v,sum=0n;
 for(let j=0;j<24;j++){sum+=2n*Q*p/(q*BigInt(2*j+1));p*=u*u;q*=v*v;}
 return sum;};
const L2=atan(1,3);
function logR(a,b){
 let e=0;
 while(a<b){a*=2;e--;}
 while(a>=2*b){b*=2;e++;}
 return atan(a-b,a+b)+BigInt(e)*L2;
}
const F=[0];for(let j=1;j<=D;j++){let a=BigInt(j),b=BigInt(D);F[j]=Number((a*a*(2n*logR(j,D)-3n*Q)*S)/(4n*b*b*Q));}
const l=[0,0,Number(logR(2,1)*S/Q),Number(logR(3,1)*S/Q)];
let min=0;
for(let i=0;i<=H;i++)for(let j=0;j<=H-i;j++){
 const k=H-i-j,a=2*i,b=2*j,c=k;
 const V=2*(j*l[2]+k*l[3])+H*(2*F[2*a]+2*F[2*b]+8*F[2*c]+4*(F[a+b]-F[Math.abs(a-b)])+8*(F[a+c]-F[Math.abs(a-c)])+8*(F[b+c]-F[Math.abs(b-c)]));
 if(V<min)min=V;
}
if(BigInt(min)<=-1617n*S*BigInt(H)/1000n)throw min;
if(min!==-3310839816216)throw min;
```
