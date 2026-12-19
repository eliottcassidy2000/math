# Four rows cannot beat the disk: random rounding cancels the linear mesh cost

In the [saturated strip program](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md), the first four rows have caps c=(1,1,2,2). Their optimum is greater than **−1.641**, whereas the half-disk coefficient is below −1.641. This improves the [three-row certificate](./absolute-shtuka-projective-three-row-certified-lower.md). A first-derivative grid bound would need many more lattice points; random rounding on the mass simplex removes the linear error even at the boundary.

For any mass vector α and grid step h=1/256, there is a distribution of grid vectors X with E X=α, ΣX=1 and |X_i−α_i|≤h. To see it, take floors of α_i/h. The fractional remainders lie in the polytope 0≤r_i≤1, Σr_i=m for an integer m. Its extreme points are binary (otherwise transfer between two fractional slots), so randomly choose a binary vector from a convex representation and add it to the floors.

As in the three-row case the exact energy is
```
2Σ α_i log i + 2Σ c_i c_j [F((l_i+l_j)/2)−F((l_i−l_j)/2)],
l_i=α_i/c_i,   F(x)=x² log|x|/2−3x²/4.
```
On [−1,1], F′ is continuous and absolutely continuous, with F″=log|x| away from zero. Over an interval of length r≤h the integral of |F″| is at most r(1+log(2/r)), attained by centering the interval at zero. Hence for each endpoint argument a shifted by d, |d|≤h, the error after first-order Taylor expansion is at most h²(1+log(2/h)). The expected first-order terms vanish by E X=α. Thus some grid point has energy at most
```
E(α)+4(Σ c_i)^2 h²(1+log(2/h)).
```
This last error is less than 0.016: log 512=9 log 2 and log 2<0.695 suffice. The grid minimum is certified to be greater than −1.624750 by the integer replay and its <10^(−6) evaluation error, so E(α)>−1.641. In comparison π<22/7 and the exponential series give e^0.641<21/11, proving log(π/6)−1<−1.641.

The replay uses the same scaled arctanh series as the three-row calculation. Each F or log evaluation has error below 2·10^(−9); multiplying by the sum of absolute coefficients, at most 146, gives the advertised numerical bound. All grid loop arithmetic uses integers below 2^53. This is a lower bound over the entire simplex, not a numerical observation that optimized row masses give a value about −1.624763.

```js

const H=256,D=4*H,Q=100000000000000000000n,S=1000000000n;
function atanh2(a,b){
 const u=BigInt(a),v=BigInt(b);let p=u,q=v,t=0n;
 for(let j=0;j<24;j++){t+=2n*Q*p/(q*BigInt(2*j+1));p*=u*u;q*=v*v;}return t;
}
const L2=atanh2(1,3);
function logR(a,b){
 let e=0;while(a<b){a*=2;e--;}while(a>=2*b){b*=2;e++;}
 return atanh2(a-b,a+b)+BigInt(e)*L2;
}
const F=[0];for(let j=1;j<=D;j++){let a=BigInt(j),b=BigInt(D);F[j]=Number(a*a*(2n*logR(j,D)-3n*Q)*S/(4n*b*b*Q));}
const L=Array.from({length:4},(_,i)=>Number(logR(i+1,1)*S/Q));
let m=0,where=[];
for(let i=0;i<=H;i++)for(let j=0;j<=H-i;j++)for(let k=0;k<=H-i-j;k++){
 const h=H-i-j-k,a=2*i,b=2*j,c=k,d=h;
 const v=2*(j*L[1]+k*L[2]+h*L[3])+H*(2*F[2*a]+2*F[2*b]+8*F[2*c]+8*F[2*d]+4*(F[a+b]-F[Math.abs(a-b)])+8*(F[a+c]-F[Math.abs(a-c)]+F[a+d]-F[Math.abs(a-d)]+F[b+c]-F[Math.abs(b-c)]+F[b+d]-F[Math.abs(b-d)])+16*(F[c+d]-F[Math.abs(c-d)]));
 if(v<m){m=v;where=[i,j,k,h];}
}
if(m!==-415935766386)throw [m,where];
```
