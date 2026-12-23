# Pass199 — seven-clock two-offset seam always repairs
Roots: balanced-clock-dyadic-walsh-cell-completion, cubic-parity-petersen-cut-cycle-observer, affine-gauge-displaced-zero-anchors. Pure mathematics.

In the seam of passes197–198, use cycle vertex marks b_i in {0,1}, length 2p, with alternating sum zero. Set d=sum b_i/2 and y_i=sum_(j<=i)(-1)^j b_j. The solution to vertex equations has edge entries x_i=(-1)^i(y_i+t), t a scalar. The minimum possible squared norm is sum y_i²-(sum y_i)²/(2p), which must be <=d. Also the actual prime rotation moves edge labels by two positions, preserving the mixed alternating direction. Thus for t=1..p-1 the Gram entry between a probe and its shifted same-symbol probe is exactly
d - 1/2 Σ_i (y_i-y_(i+2t))² ∈ {0,1}.
These are stronger than norm feasibility and independent of the unknown coefficient.

Exhaust all 2^(2p) binary patterns with these filters. Binary feasibility simply try the initial incoming edge value 0 or1 and recursively set next=b_i-previous; demand binary values and final return. Exact replay:
```js
for(let p of [3,5,7,11]){
 let n=2*p,good=0,bad=0;
 for(let m=0;m<2**n;m++){
  let b=Array.from({length:n},(_,i)=>(m>>i)&1);
  if(b.reduce((s,x,i)=>s+(i%2?-x:x),0)!==0)continue;
  let d=b.reduce((s,x)=>s+x,0)/2,h=0,y=[];
  for(let i=0;i<n;i++){h+=(i%2?-1:1)*b[i];y.push(h)}
  let s=y.reduce((a,b)=>a+b,0),ss=y.reduce((a,b)=>a+b*b,0);
  if(n*ss-s*s>n*d)continue;
  if(!Array.from({length:p-1},(_,i)=>i+1).every(t=>{
   let v=d-y.reduce((s,x,i)=>s+(x-y[(i+2*t)%n])**2,0)/2;return v===0||v===1
  }))continue;
  let ok=false;
  for(let z of [0,1]){let x=z,k=true;for(let v of b){x=v-x;if(x!==0&&x!==1){k=false;break}}if(k&&x===z)ok=true}
  if(ok)good++;else bad++
 }
 console.log(p,good,bad)
}
```
Output: p3 16,0; p5 76,15; p7 358,0; p11 4280,132.
Thus **every actual two-offset seam at p3 or p7 automatically completes**, since all locally required filters imply a matching, and pass198 glues them globally. At p5 and p11 real norm+autocorrelation do not by themselves imply integrality, e.g. at p5 marked string 1111100100 has d3, minimum norm 5/2, but odd runs. This is an explicit finite distinction between the Mersenne 3,7 clocks and neighboring prime 5,11 clocks within this model, not a universal characterization of primes. The other probes may still veto those bad local patterns. The exact replay uses integer arithmetic only.
