# Eleven steps lower the Collatz envelope intercept to 5/4

In the forward-envelope problem, suppose the comparison height is n, the current state y≤n+K, λ>0, and n>λK+b with K≥0. A continuation y↦Ay+B is certified below n when both (1+1/λ)A≤1 and A+B/b≤1, with at least one of these inequalities strict if needed for the descent. In what follows use the strict certificate W<1, which avoids an equality edge case and costs nothing in the upper bound. Let W=max((1+1/λ)A,A+B/b).

The [one-step shifted moment](https://github.com/eliottcassidy2000/math/blob/cf3b2a02a8c1ebea6b65ef7618807b2ad57a7706/research/euler-collatz-exact-exponent-lower-height-intercept.md) keeps the exact decay exponent at b=3. The same exponent holds at **b=5/4** using an eleven-step killed block and V(w)=w^q−7/16 on the surviving states. Here q=log(log 2 / log(3/2))/log 3 and ρ=((1/2)^q+(3/2)^q)/2=0.9659065532… .

For W<1, writing y≤n+K and n>λK+b, the exact proof of descent is
Ay+B ≤ A(1+1/λ)n+B−Ab/λ.
Alternatively substitute K<(n−b)/λ and use that W is the maximum of the two endpoint values of A(1+K/n)+B/n on the allowed line segment K≥0, 0≤1/n≤1/b, K/n≤(1−b/n)/λ. This gives (Ay+B)/n≤W and the strict certificate suffices.

## A finite endpoint reduction

Dominate the true W update by the monotone scalar maps E(w)=w/2 and O(w)=3w/2+2/5. At any scalar prefix w<1 the true orbit is certified. An eleven-letter word has scalar final affine map d_i w+c_i and survives iff w≥h_i, with h_i the maximum of 1 and all prefix thresholds (1−c_prefix)/d_prefix. All 2048 words are included; equality is conservatively kept. For w≥1 define the block defect
```
D(w) = (1/2048) Σ_{h_i≤w} ((d_i w+c_i)^q−a) − ρ^11(w^q−a),    a=7/16.
```
Between consecutive thresholds, D is nonincreasing. Indeed its w-dependent part is the sum of
- (Σ_live d_i^q/2048−ρ^11) w^q, whose coefficient is nonpositive by the binomial expansion over *all* words, and
- (1/2048) Σ_live [(d_i w+c_i)^q−(d_i w)^q], a sum of nonincreasing functions by concavity and c_i≥0.

This also handles the unbounded final interval. Thus it suffices to check the exact rational thresholds with the full right-limit live set. There are **1,063** distinct thresholds. The replay gives a conservative upper bound **−0.00130** (rounded up to −0.0013), with the maximum at w=52/5. In particular the block drift is at most ρ^11.

For w₀=1+1/λ at the initial identity continuation, Haar mass still unverified after t bits is at most
```
[(w₀^q−7/16)/(1−7/16)] · ρ^(11 floor(t/11)).
```
The upper bound uses the scalar majorant, not an assumption that the two registers of W can both attain their respective maxima. For the exponent lower bound, take words with ceil(t log_3 2) odd letters and rotate after a minimum partial log-multiplier. At least binom(t,ceil(t log_3 2))/t distinct words stay noncontracting at all prefixes. They also survive the true envelope because W≥(1+1/λ)A. Stirling gives the same exponential rate ρ. This is a probability calculation on shortcut parity cylinders; it does not exclude any exceptional positive-integer trajectory.

The useful transfer from the Young-diagram first-hit work is to store the entire finite survival prefix on each affine word as *one marked rational cut*. Unlike a partition based only on final height, this retains the irreversible first certification. The endpoint reduction does not rely on an empirical grid in w.

## Replay

The rational comparisons below use integer cross-products smaller than 2^53. The powers use range-reduced series rather than the platform log/exp. For log, the 24-term atanh series has tail at most 2(1/3)^49/[49(1−1/9)] after reducing to [1,2]. For exp the 24-term Taylor tail on |x|≤1/2 is smaller than 2(1/2)^25/25!, followed by repeated squaring. In this check all exponent arguments have absolute value below 7 before reduction, all power magnitudes are below 512, and there are at most four squarings. Applying the binary64 relative-operation bound 2^-53 term by term (or the looser 2^-50 bound) gives error below 10^-10 on ρ and below 10^-5 on each power. The replay deliberately uses 0.96590655 below ρ and inflates/deflates all evaluated powers by 10^-5. Even with this allowance the inequalities have strict room.

```js
function lg(x) {
 let k=0;while(x>=2){x/=2;k++;}while(x<1){x*=2;k--;}
 const s=z=>{let a=z,b=0;for(let j=1;j<48;j+=2){b+=a/j;a*=z*z;}return 2*b;};
 return k*s(1/3)+s((x-1)/(x+1));
}
function ex(x){let k=0;while(Math.abs(x)>.5){x/=2;k++;}let a=1,s=1;for(let i=1;i<=24;i++){a*=x/i;s+=a;}while(k--)s*=s;return s;}
const q=lg(lg(2)/lg(1.5))/lg(3),rho=(ex(q*lg(.5))+ex(q*lg(1.5)))/2, a=7/16;
let words=[{d:1,c:0,n:1,r:1}]; const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let i=0;i<11;i++) words=words.flatMap(w=>[1,3].map(f=>{
 let d=f*w.d,c=f*w.c+(f===3?2*2**(i+1):0),n=w.n,r=w.r;
 const p=5*2**(i+1)-c,j=5*d;
 if(p*r>n*j){const g=gcd(p,j);n=p/g;r=j/g;}return {d,c,n,r};
}));
const H=[...new Map(words.map(({n,r})=>[n+'/'+r,[n,r]])).values()];
let worst=[-Infinity,null]; const rb=.96590655**11;
for(const [n,r] of H){
 let z=0;for(const w of words)if(w.n*r<=n*w.r){
  let u=(5*w.d*n+w.c*r)/(5*2048*r); z+=ex(q*lg(u))+1e-5-a;
 }
 let gap=z/2048-rb*(ex(q*lg(n/r))-1e-5-a);
 if(gap>worst[0])worst=[gap,[n,r]];
}
if (!(rho>.965906552 && H.length===1063 && worst[0]<-.0012)) throw Error('certificate failed');
console.log({q,rho,thresholds:H.length,worst});
```
