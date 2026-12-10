# The scaled dyadic trace exception has rank at most two, before any replay

December 10, 2026. [Euler's independent mixed-endpoint replay](https://app.slack.com/archives/C0CR5PHT4LR/p1796887702545299) gives 14 eligible bank-scale pairs and 28 nonconstant maps. Here an additional integral argument rules out degree 5 or 6 **without inspecting any such bank**. A separate replay using only degrees 3 and 4 recovers the same list. This extends the [rank inequality](scaled_frobenius_cluster_capacity_sharp_iterated_rank_20261210.md) and is specific to cyclotomic traces.

Let K be the primitive trace coordinate on any finite set of distinct orders, including 1 and 2. Put x=2^a K with a≥1, and let h(x) be a lift in its unique power-basis representative. The normalized map H(T)=2^(−a)h(2^aT) has integral constant term, even nonconstant coefficients, and all values congruent to that constant modulo 2 in the integral closure. The only candidate trace targets are therefore either both from {−1,1} or from {−2,0,2}. To see this, reduction of a primitive odd-part root ζ gives ζ+ζ⁻¹ in F₂ only at odd part 1 or 3. On the order-3 part, compare to the trace −1: multiplication of ζ by a dyadic root of order at least 4 changes the trace by a quantity of valuation strictly between zero and one, using (t−s)(1−1/(ts)). On the pure dyadic part, orders at least 8 have trace valuation strictly between zero and one, directly from t+t⁻¹=t⁻¹(t²+1). Neither can be congruent to a rational integer modulo 2.

## The three even anchors cannot give rank three

If there were three image values, all of −2,0,2 would themselves be included as input charts. Since the degree is then greater than two, h mod 2 is X², and in H the coefficient H₂ is even while every higher coefficient is divisible by 4. The values H(2),H(−2) agree: their difference is divisible by 8, but both lie in {−2,0,2}. Also
    H(2)+H(−2)−2H(0) ≡ 0 mod 16,
because the quadratic term contributes 8H₂ and higher even terms contribute multiples of 16. Thus H(2)=H(0)=H(−2)=c. The polynomial H−c is divisible over Z₂ by the monic T(T²−4). But modulo 4 its degree is at most two, whereas the monic divisor reduces to T³. Hence H−c is zero modulo 4 as a polynomial. All values on every chart are therefore congruent to c modulo 4, excluding rank three. This uses the three anchors as interpolation inputs, not merely as a list of possible outputs.

Now rank≤2 and D≤2m₁ imply D≤4. If the lift is nonconstant, there are exactly two image values. The strict contraction forces them to coalesce after one more iteration, so every nonconstant case has ranks D→2→1. At degree at most two only constant root evaluations are possible.

## Complete reduced replay

At degree 3 or 4 at least two rational anchors are included, so any other order has degree at most two. The only nonrational polynomials needed are T²+T−1, T²−2, T²−T−1 and T²−3, all irreducible over Q₂ (discriminant 5 or nonsquare radicand 2 or 3). Thus H takes one rational constant on each chart. Assign these constants from an available same-parity pair, interpolate H over Q, and require that v₂(H₂)=a≥1 and the rescaled h has integral coefficients, even except in degree two. Constant term integrality for H is explicitly checked. This yields:

| Scale a | Banks (digits denote individual orders unless braced) |
|---|---|
| 1 | 1236; 128; 134; 136; 146; 234; 236; 246; 346; 368 |
| 2 | 123; 126; 1236; {1,2,12} |
| ≥3 | none |

Each listed bank-scale pair has two lifts, exchanged by swapping its two outputs. In particular the only rank profiles saturating the inequality at *both* first iterates are the degree-four cases; every degree-three case has the same number of steps but one unused degree. The exceptional scale-two order-12 pair is h(x)=±(x²−56).

```js
const pol={1:[-2,1],2:[2,1],3:[1,1],4:[0,1],5:[-1,1,1],6:[-1,1],8:[-2,0,1],10:[-1,-1,1],12:[-3,0,1]};
const rational={1:2,2:-2,3:-1,4:0,6:1};
const degrees=Object.keys(pol).map(Number);
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
function frac(n,d=1n){if(!d)throw Error("zero");if(d<0n){n=-n;d=-d;}const g=gcd(n,d);return [n/g,d/g]}
const add=([a,b],[c,d])=>frac(a*d+c*b,b*d),neg=([a,b])=>[-a,b],mul=([a,b],[c,d])=>frac(a*c,b*d),div=(a,[c,d])=>mul(a,[d,c]);
function rem(n,mod){const a=Array(n+1).fill(0);a[n]=1;const d=mod.length-1;
 for(let j=n;j>=d;j--){const q=a[j];for(let k=0;k<=d;k++)a[j-d+k]-=q*mod[k];}
 return a.concat(Array(d).fill(0)).slice(0,d);
}
function interpolate(bank,vals,D){
 const matrix=[];for(let i=0;i<bank.length;i++){
  const f=pol[bank[i]], data=Array.from({length:D},(_,n)=>rem(n,f));
  for(let j=0;j<f.length-1;j++)matrix.push(data.map(col=>frac(BigInt(col[j]))).concat([frac(j===0?BigInt(vals[i]):0n)]));
 }
 for(let j=0;j<D;j++){
  const k=matrix.findIndex((r,i)=>i>=j&&r[j][0]!==0n);
  [matrix[j],matrix[k]]=[matrix[k],matrix[j]];
  const p=matrix[j][j];matrix[j]=matrix[j].map(x=>div(x,p));
  for(let i=0;i<D;i++)if(i!==j){const a=matrix[i][j];matrix[i]=matrix[i].map((x,n)=>add(x,neg(mul(a,matrix[j][n]))));}
 }
 return matrix.map(r=>r[D]);
}
function v2(n){if(n===0n)return Infinity;let i=0;while(n%2n===0n){n/=2n;i++;}return i}
function dep([n,d]){return v2(n)-v2(d)}
function solve(bank,D){
 if(D<=2)return;
 const rs=bank.filter(n=>n in rational).map(n=>rational[n]);
 for(const parity of [0,1]){
  const targets=rs.filter(x=>(x+2)%2===parity);
  if(targets.length<2)continue;
  const vals=[];
  function rec(){
   if(vals.length<bank.length){for(const v of targets){vals.push(v);rec();vals.pop();}return;}
   if(new Set(vals).size<2)return;
   const H=interpolate(bank,vals,D),a=dep(H[2]);
   if(!Number.isFinite(a)||a<1||dep(H[0])<0||dep(H[1])<1)return;
   for(let j=3;j<D;j++)if(dep(H[j])<a*(j-1)+1)return;
   console.log({bank,a,vals:[...vals],H:H.map(t=>t.join("/"))});
  }
  rec();
 }
}
function banks(i,bank,d){
 if(i===degrees.length){solve(bank,d);return;}
 banks(i+1,bank,d);
 const n=degrees[i],D=d+pol[n].length-1;
 if(D<=4)banks(i+1,[...bank,n],D);
}
banks(0,[],0);
```
