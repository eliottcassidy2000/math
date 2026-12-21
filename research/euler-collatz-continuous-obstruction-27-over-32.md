# The continuous Collatz obstruction includes b=27/32

The [downward dyadic grid](./shannon-collatz-continuous-exponent-lower-intercept-three-quarters.md) extends beyond the [845/1024 lower endpoint](./hadamard-collatz-continuous-obstruction-through-845-over-1024.md). Every **0<b≤27/32** has survivor mass Ω(0.96593^t), strictly larger than the pure multiplier rate. The proof uses 90,752 grid states for the actual second coordinate X=bA+B, 2,048 mantissas per octave, and maximum height 2^44.

The states lie strictly above 27/32. For either exact affine update, round down to the greatest grid state at most its value, or kill if none exists. Three leading odd bits give actual X=(27/8)b+19/8>2 (and keep the first coordinate >1), so start the lower grid at 2. Monotonicity keeps the actual height above each surviving grid state. The finite weight inequality is
```
100000(w_even+w_odd) ≥ 193186 w_current.
```
Its minimum slack is 12,254 and the weight at 2 is 59,151. The mantissas, shifts and updates have exact binary representations; the separately verified weight products are safe integers. Floating iteration discovers the weights, but the integer check supplies the proof. Positivity and iteration give the claimed rate. The earlier rational enclosure ρ<0.96591 certifies strict separation. The [upper certificate at 41/40](./collatz-exact-envelope-intercept-forty-one-fortieths.md) now gives 27/32 < b_crit ≤ 41/40 by the established finite-witness openness argument.

## Standalone replay
```js
function calc(num,den,J=1024,cap=24,q=3000){
const scale=2**4*J,vals=[];for(let k=-1;k<=cap;k++)for(let r=J;r<2*J;r++){let x=r*(scale/J)*2**k;if(x>num/den*scale&&x<=2**cap*scale)vals.push(x);}
let N=vals.length;function idx(x){let l=-1,r=N;while(l+1<r){let m=(l+r)>>1;if(vals[m]<=x)l=m;else r=m}return l}
const E=Int32Array.from(vals,x=>idx(x/2)),O=Int32Array.from(vals,x=>idx((3*x+scale)/2));let a=new Float64Array(N).fill(1),z=a.slice();
for(let k=0;k<q;k++){let m=0;for(let i=0;i<N;i++){let x=(E[i]<0?0:a[E[i]])+a[O[i]];z[i]=x;if(x>m)m=x;}for(let i=0;i<N;i++)z[i]/=m;[a,z]=[z,a];}
let w=Float64Array.from(a,x=>Math.round(x*1e10));let worst=2,minSlack=Infinity,start=w[idx(2*scale)];for(let i=0;i<N;i++){let s=(E[i]<0?0:w[E[i]])+w[O[i]];if(!Number.isSafeInteger(w[i])||w[i]<=0||!Number.isSafeInteger(100000*s)||!Number.isSafeInteger(193186*w[i]))throw Error('integer');worst=Math.min(worst,s/(2*w[i]));minSlack=Math.min(minSlack,100000*s-193186*w[i]);}
return {num,den,J,cap,q,N,worst,minSlack,start};}
const a=calc(27,32,2048,44,4200);
if(a.minSlack<0||a.N!==90752||a.start<=0)throw Error(JSON.stringify(a));
console.log(a);
```

This is a continuous-envelope statement; it does not affect the integer-cylinder exponent or resolve any individual orbit.
