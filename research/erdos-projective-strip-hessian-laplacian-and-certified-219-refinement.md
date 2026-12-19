# Strip mass curvature is a Laplacian minus a Laplace square

**PROVED identity; exact rational 219-row trial.** In the [saturated-strip program](https://github.com/eliottcassidy2000/math/blob/87f3bf05df0d6055c9ec873ecca22d0e95a2ffb6/research/absolute-shtuka-projective-thin-saturated-interval-program.md), put c_i=φ(i) and a_i=m_i/(2c_i), the half-width of row i with mass m_i. Assume the occupied half-widths are positive and pairwise distinct. For a direction z with Σz_i=0, the Hessian of the energy on the mass simplex is exactly
```
 zᵀH z = Σ_(i<j) c_i c_j log((a_i+a_j)/|a_i−a_j|)
                         · (z_i/c_i−z_j/c_j)^2
          − 2∫₀^∞ (Σ_i z_i exp(−a_i t))² dt/t.
```
The first term is a positive weighted graph Laplacian of width velocities; the second retains the continuous common endpoint potential. Thus a Newton or local stability test needs the two terms together, not just positivity of the pair weights. If a_i and a_j become equal, the pair weight diverges, but the mode with equal velocities through that seam does not incur that divergence.

## Derivation

Let g(t)=Σ_i c_i·1_(|t|≤a_i) and U(x)=∫log|x−y|g(y)dy. The first mass derivative is 2(log i+U(a_i)), up to a common constant for the mass constraint. Increasing m_j moves the two endpoints of row j, each with speed 1/(2c_j). At i≠j this gives
```
 H_ij = log|a_i²−a_j²|.
 H_ii = 2 log(2a_i)
      + Σ_(j≠i) (c_j/c_i) log((a_i+a_j)/|a_i−a_j|).
```
For the diagonal, the self-row potential at its own endpoint equals c_i times G(2a_i) with G(x)=x(log x−1), so differentiation there is finite. Split each off-diagonal term into 2 log(a_i+a_j) minus the positive log ratio. Combining the log ratios with the diagonal yields the weighted Laplacian in the formula. The identity log x=∫(e^(−t)−e^(−xt))dt/t turns the remaining matrix 2log(a_i+a_j) into the negative square, since the constant multiplies (Σz_i)²=0. The integral converges at zero by that same constraint and at infinity by positive widths. This is a direct way to keep the competition between discrete row spacing and the continuum kernel; it does not assert convexity or global optimality of a stationary solution.

## Rational trial

Using the mass gradient in the above formula generates a 219-row profile with the coefficient below **−1.64703147610**, slightly improving the parallel [219-row variational trial](https://github.com/eliottcassidy2000/math/blob/9d1af813fa7aeb3ae11bc7cc2b8b3fa342d7a607/research/cauchy-projective-strip-219-variational-refinement.md). This is not a new width record. Use the integer widths w_i below and normalize by W=Σφ(i)w_i=10,000,000,000,441; the slope interval has length w_i/W. The optimizer is not needed to trust the bound: this point is in the simplex and the [fixed-point log certificate](https://github.com/eliottcassidy2000/math/blob/636f70d4320c58ff202fb4ea292b8f6c290a84ad/research/riemann-projective-strip-219-rows-beats-half-disk.md) verifies its energy directly. The truncation/rounding error is <10^(-19) for this profile as well: the log rescalings take fewer than 64 shifts, and each log multiplier is bounded using w_i≤W and φ(i)≤219. The strict reported bound has more than 10^(-11) slack. No claim is made that this point or its width minimizes the unrestricted functional.

```js
function verify(){
const H=220n,S=10n**35n, A=10n**9n;
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}}
const c=Array.from({length:Number(H)},(_,i)=>i);for(let p=2;p<c.length;p++)if(c[p]===p)for(let i=p;i<c.length;i+=p)c[i]=c[i]/p*(p-1);
const w=[0,95149548135,47634528250,31753963844,23812690333,19049965478,15872028076,13602705686,11901645459,10576958917,9516607742,8649999838,7927538359,7316056673,6791782827,6336360358,5938018206,5587267542,5275214795,4995847322,4744247315,4516027248,4308553085,4119452176,3945953688,3786116381,3638558261,3501773290,3374705109,3256529881,3146104385,3042737278,2945832836,2854533087,2768484546,2687314870,2610580232,2538075398,2469390766,2404054616,2341916511,2282880176,2226595695,2172882128,2121580520,2072389460,2025298952,1980278860,1937066014,1895534657,1855613954,1817166768,1780176732,1744613094,1710301791,1677144430,1645137515,1614208494,1584336443,1555505913,1527580473,1500533626,1474338914,1448875619,1424163636,1400195607,1376906045,1354314670,1332374999,1310996550,1290182743,1269965832,1250287683,1231118549,1212438331,1194169859,1176340577,1158965122,1141998107,1125453278,1109300863,1093491358,1078046419,1062970097,1048203798,1033731338,1019575819,1005709419,992130891,978854378,965830280,953046949,940523324,928231769,916175225,904353689,892746576,881369162,870201956,859208342,848407123,837819803,827413915,817183280,807123438,797194252,787427478,777849721,768419664,759133525,749983952,740949632,732050928,723299718,714667596,706143317,697741443,689447071,681265985,673203800,665240400,657388061,649648329,641996103,634438795,626981538,619609416,612336627,605158855,598047670,591010135,584065389,577194436,570389006,563660184,556990000,550390590,543880550,537433027,531046902,524717913,518431438,512206680,506045249,499931419,493866924,487858957,481894412,475981983,470136354,464331022,458569263,452853803,447160581,441498970,435880195,430298645,424764854,419272998,413798873,408349640,402936574,397552628,392204864,386886855,381571089,376278534,371029737,365795335,360574984,355371617,350171350,344991175,339840042,334691767,329536681,324392357,319255719,314131049,309027508,303917656,298805193,293690505,288551707,283405106,278252917,273081535,267899778,262708020,257481988,252230440,246980705,241707253,236403718,231066142,225652856,220186766,214702069,209158544,203550930,197871237,192082569,186203879,180233258,174131364,167894357,161525008,154978908,148242677,141315524,134118048,126650482,118868552,110607630,101793915,92299601,81813685,69972422,55958060,37207898].map(BigInt);
const q=w.map((a,i)=>a*BigInt(c[i])),W=q.reduce((a,b)=>a+b,0n);
function series(a,b){let z=(a-b)*S/(a+b),zz=z*z/S,t=z,R=0n;for(let k=1n;k<=89n;k+=2n){R+=t/k;t=t*zz/S;}return 2n*R;}
const ln2=series(2n,1n);
function L(a,b){let k=0n;while(a>=2n*b){b*=2n;k++;}while(a<b){a*=2n;k--;}return series(a,b)+k*ln2;}
let U=-3n*W*W*S;
for(let i=1;i<w.length;i++){
 U+=2n*q[i]*q[i]*L(w[i],W)+4n*W*q[i]*L(BigInt(i),1n);
 for(let j=1;j<i;j++){
  const u=w[j]+w[i],v=w[j]>=w[i]?w[j]-w[i]:w[i]-w[j];
  U+=BigInt(c[i]*c[j])*(u*u*L(u,2n*W)-(v?v*v*L(v,2n*W):0n));
 }
}
const D=2n*W*W*S;
const piLow=314159265358979n, B=100000000000000n;
const disk=L(piLow,6n*B)-S;
if(!(100000000000n*U< -164703147610n*D && 100000000n*disk> -164702961n*S))throw Error("failed");
return {W:String(W),scaledEnergy:String(U*10n**15n/D),diskLower:String(disk*10n**15n/S), wFirst:w.slice(1,8).map(String)};
}
console.log(verify());

```
