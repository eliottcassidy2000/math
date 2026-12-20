# Closing the rounding window in the lazy-walk threshold

For the [odd return-probability threshold](https://github.com/eliottcassidy2000/math/blob/c96191ea1d35c96170441fb15ecda53fe438e61a/research/hadamard-gold32-lazy-walk-parity-transition-near-full-activity.md), write r=2q−1, λ=−log r and A=2(1+r)√r. Let ν be the larger solution of Aν exp(−λν)=1. As q→1, put H=λν−1 and

    κ=(3+5r)/(4(1+r)),     η=−9/8 + 3(r+5)/(8(1+r)) − (r²+9)/(8(1+r)²),
    b=κ/H,                c=(η−κb−b²/2)/(ν H).

The exact continuous crossing is

    n_* = ν + b + c + O(1/(λν³)).

In particular, the first concave odd distance is the odd ceiling of the displayed approximation unless it is within O(1/(λν³)) of an odd integer. The remainder scale is O(λ²/log(1/λ)^3), narrower than the [first Lambert-inverse window](https://github.com/eliottcassidy2000/math/blob/f7a010c12cf5a9fbd3f65f25c46919f4d365399a/research/shannon-gold32-lazy-walk-threshold-two-corrections-lambert-inverse.md). The constants depend on neither the odd integer grid nor a probability sampling mesh. This is a threshold for the abstract gate walk only.

## Two uniform endpoint expansions

Use the positive and negative endpoint integrals I_+(n), I_−(n) from the cited proof, extended to all real n≥1. In I_+ let y=1−x; in I_− let y=1−u/r. Pull out the endpoint values of the two smooth factors. The remaining beta laws are Beta(3/2,n+1) and Beta(1/2,n+1). The normalized smooth factors are (1−y/(1+r))^(−1/2) and (1−ry/(1+r))^(1/2). The cubic Taylor remainders are uniformly bounded by C y³ on 0≤y≤1 when r≥1/2, and the beta third moments are O(n^(−3)).

Writing z=1+r, the results for the normalized averages are

    positive: 1+3/(4zn) + [−15/(8z)+45/(32z²)]/n² + O(n^(−3)),
    negative: 1−r/(4zn) + [3r/(8z)−3r²/(32z²)]/n² + O(n^(−3)).

These follow from the exact first two beta moments. The ratio of the bare beta integrals is 2n+3. Taking logs therefore gives log(I_−/I_+) = log(An)−λn+κ/n+η/n²+O(n^(−3)), uniformly. Inserting n=ν+b+c cancels the ν^(−1) and ν^(−2) terms, since the derivative of log(An)−λn at ν is −H/ν. At n=ν+b+c±C/(λν³) the leading term has opposite signs and dominates the error for a large constant C. The ratio has a single crossing: in the signed integral for I_+−I_−, the net weight is negative for x<r and positive for x>r, so multiplying by a further positive power of x cannot turn a nonnegative integral into a negative one. This proves the bracket and the odd rounding rule.

The [endpoint separation in the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates keeping both β-moment expansions rather than pooling them; the [local phase threshold](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md) supplies the monotone odd ladder; the [Gold-32 bridge register](https://github.com/eliottcassidy2000/math/blob/a6884d2b0b5cd0805273769d138170e8b6f134da/research/elliptic-gold32-minimal-geodesic-bridge-register.md) is the motivating distinction between a continuous chart and a discrete readout, not a proof of these asymptotics.

## Integer replay of selected ceilings

For q=1−1/t, let N_j be the exact return numerator with denominator (2t)^j. The constant-term generating function is 1/sqrt((1−2x)^2−4(t−1)^2x²), and differentiation gives the two-step integer recurrence below. The floating calculation is only illustrative; the reported discrete cutoff is checked using BigInt.

```js
const T=(()=>{

function continuous(e){const r=1-2*e,l=-Math.log(r),A=2*(1+r)*Math.sqrt(r),k=(3+5*r)/(4*(1+r)),B=Math.log(A/l);
 let z=B+Math.log(B);for(let j=0;j<12;j++)z-=(z-Math.log(z)-B)/(1-1/z);
 const nu=z/l;return {nu,center:nu+k/(z-1),error:1/(l*nu*nu)};
}
function exact(t){
 const P=BigInt(t-1),D=2n*BigInt(t),A=2n,delta=A*A-4n*P*P;
 let prev=1n,cur=A;for(let i=1;i<=50*t;i++){
  const j=BigInt(i),v=(2n*j+1n)*A*cur-j*delta*prev;
  if(v%(j+1n))throw Error("return recurrence");
  const nxt=v/(j+1n);
  if(i%2===1&&cur*D>=nxt)return i;prev=cur;cur=nxt;
 }
 throw Error("cutoff");
}
return [50,100,200,500,1000,2000].map(t=>({t,exact:exact(t),...continuous(1/t)}));
})();
if(String(T.map(x=>x.exact))!=="157,359,803,2275,4941,10655")throw Error("ceiling");
console.log(T);
```
