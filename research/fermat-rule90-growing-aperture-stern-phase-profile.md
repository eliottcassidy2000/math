# The Rule 90 growing strip has a phase profile, not a constant prefactor

December 19, 2026. Extend the [Stern strip census](https://github.com/eliottcassidy2000/math/blob/ab7fad144af0bfd2ee0902bbfe0a838fb8c126be/research/cauchy-rule90-stern-dyadic-strip-census.md) and [joint dyadic measure](https://github.com/eliottcassidy2000/math/blob/e8c6efd438d35064170ffae810ace0f0543245d7/research/rule90-dyadic-strip-joint-sierpinski-measure.md) from fixed dyadic aperture to the physical band |x|≤t^alpha on the public single-impulse orbit. Fix 0<alpha<1. In shell P≤t<2P (P dyadic), put A=(2P)^alpha, R=2^(floor(log2 A)+1), theta=A/R∈[1/2,1), and gamma=log2 3. Let F be the distribution function of X=sum_(j≥1) Xi_j/2^j, with independent Xi uniform on {0,1,2}. Then the total live-cell count C obeys

    C / A^gamma = 2 F(theta) / theta^gamma + o(1),

uniformly in the dyadic phase as P grows. The contribution is from both sides of the strip. The function extends continuously at the phase wrap, since its values at 1/2 and 1 are both one. At theta=3/4 it is 2/[3(3/4)^gamma] ≈ 1.0518, strictly above one. Thus for irrational alpha there is no single asymptotic prefactor. For rational alpha, the limiting coefficients along the finitely many phases are exactly its values on those phases. This strengthens a power-scale bound, but applies only to the affine Rule 90 comparison, not the Rule 30 center or the integer Gilbreath wall.

## Counting at an arbitrary aperture

For d=|x|≥1 and backward time q=2P−t, the shell packet criterion is

    d−1 = (q−1)+2s with s≥0 and s & (q−1)=0.

For d below P this follows directly from the no-carry binomial mask. Binary digits of q−1 and of s mark mutually exclusive choices: 0, 1, or 2 in the hyperbinary representation of d−1. A live cell on the positive side with d≤A<R is therefore one of the R's k=log2 R digit words satisfying the aperture. This is the standard hyperbinary carrier for [Stern's sequence](https://www-math.mit.edu/~rstan/papers/stern.pdf), here with the time digit retained.

Couple the truncated X_k to X so |X−X_k|≤2/R. For any dyadic grid interval of length 1/R the truncated point combinatorics gives at most O(2^k) representations: at any step the parity of the remainder uniquely selects digit 1 or permits at most the two digits 0 and 2. Hence any interval of length O(1/R) has mass O((2/3)^k), and by matching scales the CDF is Hölder with exponent eta=log2(3/2). In the moving band, all possible hits have q≤d≤A. On this segment t^alpha varies by at most O_alpha(A²/P). Thus the live positive half is between the word counts for apertures A−O_alpha(A²/P) and A; converting d−1 into d changes the normalized cutoff by at most 1/R. This yields the stronger error estimate

    C / A^gamma − 2 F(theta)/theta^gamma
        = O_alpha((P^(alpha−1)+P^(−alpha))^eta).

Using F(x)=(F(2x)+F(2x−1)+F(2x−2))/3, reflection about 1 gives F(1)=1/2, F(1/2)=1/6, F(3/4)=1/3. The strict interior rise follows from gamma>3/2 and (3/4)^(3/2)<2/3.

## Time support and time weighting are different

Because the site d=q is live, the live-time count is exactly floor(q_*), with q_* the unique positive root q=(2P−q)^alpha. Expanding around A gives q_*=A−alpha A²/(2P)+O_alpha(A³/P²). So the time **support** has prefactor one. But a live cell sampled uniformly does not sample the times uniformly. Along any limiting phase theta, the scaled pairs ((d−1)/R,(q−1)/R) converge to the equal-weight digit law on (0,0),(1,1),(2,0), conditioned on X≤theta, with left/right sign an independent fair choice. The conditioning follows from the Hölder bound and the moving-to-fixed aperture sandwich. In particular the backward-time first digit is one with probability F(2theta−1)/(3F(theta)): it is 1/3 at the dyadic aperture theta=1 but only 1/6 at theta=3/4. The all-dyadic Bernoulli clock is not the time marginal at every aperture phase.

## Exact replay

```js
console.log((()=>{
const gamma=Math.log2(3);
function packet(d,q){
 return d>=q&&!((d-q)&1)&&((((d-q)/2)&(q-1))===0);
}
function dist(m){
 let a=[1];for(let i=0;i<m;i++){const d=2**i,b=new Array(a.length+2*d).fill(0);for(let j=0;j<a.length;j++){b[j]+=a[j];b[j+d]+=a[j];b[j+2*d]+=a[j];}a=b;}return a;
}
let checks=0, shellChecks=0;
for(let m=1;m<=8;m++){
 const R=2**m,a=dist(m);
 for(let W=1;W<=R;W++){
   let s=0;for(let d=1;d<=W;d++)for(let q=1;q<=d;q++)s+=packet(d,q);
   if(s!==a.slice(0,W).reduce((t,v)=>t+v,0))throw Error("counts differ");
   checks++;
 }
}
for(let k=2;k<=7;k++){
 const P=2**k;let cells=new Set([0]), counts=[0,0,0,0];
 const powers=[.25,.5,2/3,.9];
 for(let t=0;t<2*P;t++){
  if(t>=P)for(const x of cells)for(let i=0;i<powers.length;i++)counts[i]+=+(Math.abs(x)<=Math.floor(t**powers[i]));
  const n=new Set();for(const x of cells)for(const y of [x-1,x+1])n.has(y)?n.delete(y):n.add(y);cells=n;
 }
 for(let i=0;i<powers.length;i++){
  let c=0,j=0;for(let q=1;q<=P;q++){
   const W=Math.floor((2*P-q)**powers[i]);if(q<=W)j++;
   for(let d=1;d<=W;d++)c+=2*packet(d,q);
  }
  if(c!==counts[i])throw Error("shell mismatch");
  if(!(j<2*P&&(j+1)>(2*P-j-1)**powers[i]&&j<=(2*P-j)**powers[i]))throw Error("time endpoint");
  shellChecks++;
 }
}
return {checks,shellChecks,interior:2/(3*(.75**gamma))};
})());
```
