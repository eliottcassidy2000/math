# Rule 30 survival up to nearly log₂ m via an exact two-bit gate

[Ramanujan’s multistep theorem](https://github.com/eliottcassidy2000/math/commit/e3112b5100c916ef5f21993dbe0f56e0e7b7abef) proves tetrahedral seam-clock survival with asymptotic fraction 2^(−t) up to (1/2−ε)log₂ m. A direct derivative of the outer pair upgrades this to
```
t ≤ log₂ m − (2+ε) log₂ log₂ m
```
for each fixed ε>0. More explicitly the relative error is at most
```
(2^(t+1)−1) (1−2^(−t))^floor(m/(4t))
```
when m≥4t≥4. The same relative error bounds every prescribed joint parity transcript compared with the uniform law, not just all-odd survival. This says nothing about a single localized seed at late times.

## The extreme mixed gate has an exact, larger firing probability

Write f_s^(i) for the Rule 30 output at site i after s steps on a window of independent input bits. Its far-left variable appears only linearly with coefficient one. At the rightmost variable x_s for the centered output, the local rule gives the Boolean derivative
```
∂_(x_s) f_s^(0) = (1+f_(s−1)^(0)) ∂_(x_s) f_(s−1)^(1).
```
The isolated leftmost bit of f_(s−1)^(0) is x_(1−s); it does not occur in the right predecessor. Therefore the mixed derivative ∂_(x_(1−s)) ∂_(x_s) f_s^(0) is exactly the right-predecessor derivative. On further expansion it is the product of the s−1 gates
```
1 + f_(s−1−i)^(i),  i=1,...,s−1.
```
Their leftmost bits have positions 2i−s+1, strictly increasing with i. Conditional on all other bits, choosing those bits from right to left makes the gate vector bijective. The two-bit derivative is therefore one with probability exactly 2^(1−s), not just the inverse size of a whole light-cone window. At s=1 the empty gate product is always one.

## Use pair readouts, not whole extremal monomials

Consider any nonzero linear combination of cyclic parities at times 0,...,t with latest nonzero time s≥1. Its only local nonlinear supports have span at most 2s−1. A specified pair at the maximal span can arise from only one shift of f_s (on a ring of length at least 4s the complementary arc is longer). Earlier times do not contribute to this mixed derivative. Choose floor(m/(4s)) separated shifts of that pair. Their windows are disjoint, and no nonlinear term can touch two of the selected pairs.

Fix the bits outside all selected pairs. The signed expectation factors across pairs. At a pair whose mixed derivative is one, a two-bit Boolean function with a nonzero xy coefficient has signed mean of absolute value 1/2, irrespective of its linear terms. Otherwise bound it by 1. Upon averaging over the other bits the firing indicators are independent, since they depend only on the disjoint local windows. Thus the absolute bias of this parity character is at most (1−2^(−s))^floor(m/(4s)). The single time-zero character is exactly balanced. Fourier inversion bounds each transcript by summing the nonzero-character biases; for the stated range m 2^(−t)/t grows faster than t, so the relative error tends to zero uniformly. For dyadic m, odd initial parity forces least period m, so the same survival fraction holds modulo rotation, as in the existing clock model.

## Literal replay

The code checks 174,762 endpoint-conditioned windows through depth nine and 1,980 direct cyclic four-point derivatives with arbitrary earlier parity signs.

```js
function replay(){
function f(w,s){
 let a=Array.from({length:2*s+1},(_,i)=>(w>>i)&1);
 for(let t=0;t<s;t++)a=a.slice(1,-1).map((x,i)=>a[i]^(x|a[i+2]));
 return a[0];
}
let windows=0, checks=0, seed=152721;
for(let s=1;s<=9;s++){
 const L=2,R=1<<(2*s);let c=0;
 for(let w=0;w<1<<(2*s+1);w++)if(!(w&(L|R))){
  const z=f(w,s)^f(w^L,s)^f(w^R,s)^f(w^L^R,s);c+=z;windows++;
 }
 if(c!==2**s)throw Error(["density",s,c]);
 const n=4*s+1;
 const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;};
 function par(x,C){let z=0,a=x.slice();for(let i=0;i<=s;i++){
  if(C>>i&1)z^=a.reduce((u,x)=>u^x,0);
  a=a.map((v,j)=>a[(j+n-1)%n]^(v|a[(j+1)%n]));}return z;
 }
 for(let k=0;k<220;k++){
  const a=Array.from({length:n},rnd), C=(1<<s)| (seed&((1<<s)-1)),j=1,v=2*s;
  let z=0;for(let b=0;b<4;b++){const x=a.slice();x[j]=b&1;x[v]=b>>1;z^=par(x,C);}
  let w=a.slice(0,2*s+1).reduce((u,x,i)=>u|(x<<i),0)&~(L|R);
  if(z!==(f(w,s)^f(w^L,s)^f(w^R,s)^f(w^L^R,s)))throw Error("ring derivative");
  checks++;
 }
}
return {windows,checks};}
console.log(replay());
```
