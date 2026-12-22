# Carries do not save the 1111-square observer

Let m=1111. If x and m²x both eventually have only 6/7 digits, then x eventually has one of the following tails: all 6, a cyclic shift of repeating 67776, or a cyclic shift of repeating 67767. Conversely those three options work. In particular no irrational x can pass the two observations, even without reading the intermediate mx. This strengthens the same-multiplier special case of e2c5889; the square does have carries and the two nonconstant rational possibilities are genuine.

Proof and finite certificate. m²=1234321 ≡ 1 (mod 3), so subtracting the constant decimal baseline 2/3 on both sides leaves an input binary tape and an output binary tape related by the exact column sums with ordered weights 1,2,3,4,3,2,1. More precisely, take the decimal suffix beyond a common sufficiently late position and use the fractional part of m² times that root suffix. The weighted input tape is an exact pre-normalized expansion. Every carry from the right is 0 or 1 because every column sum lies in [0,16] and the geometric sum of the remaining columns in units of that carry is <=16/9. Under 6/7 purity the normalized output digits after removing the baseline are exactly 0 or 1; no ambiguity between terminal zero and terminal nine representations can arise in such a binary expansion. At each shift store the six current bits from low to high after a low carry bit; appending bit b gives seven bits. If the old carry (to the left) is l and the new one (from the right) is r, the output is weighted sum + r - 10l. This yields 128 states and 54 arcs before restricting to states on or reaching cycles.

```js
const w=[1,2,3,4,3,2,1], E=Array.from({length:128},()=>[]);
for(let k=0;k<128;k++) for(let b=0;b<2;b++) for(let r=0;r<2;r++){
  let s=b;
  for(let j=0;j<6;j++) s+=w[j]*((k>>(j+1))&1);
  const d=s+r-10*(k&1);
  if(d===0 || d===1) E[k].push(((k>>1)&62)|(b<<6)|r);
}
function reach(u){
  const seen=new Set(), q=[...E[u]];
  for(let i=0;i<q.length;i++) if(!seen.has(q[i])){
    seen.add(q[i]); q.push(...E[q[i]]);
  }
  return seen;
}
const R=E.map((a,k)=>a.filter(j=>reach(j).has(k)));
const cycles=[[0],[29,79,103,115,57],[45,87,107,53,91]];
const key=cycles.flatMap(c=>c.map((k,i)=>[k,c[(i+1)%c.length]]));
if(E.flat().length!==54 || R.flat().length!==11 ||
   key.some(([k,j])=>R[k].length!==1||R[k][0]!==j))
  throw Error("cycle certificate");
const live=new Set(cycles.flat());
const count=()=>live.size;
for(let round=0;round<2;round++) {
  const last=new Set(live);
  for(let i=0;i<128;i++) if(E[i].some(j=>last.has(j))) live.add(i);
}
const n=count();
for(let i=0;i<128;i++) if(E[i].some(j=>live.has(j))) live.add(i);
if(n!==17 || count()!==17 ||
   key.some(([k,j])=>E[k].filter(t=>live.has(t)).join()!==String(j)))
  throw Error("live-state certificate");
```

Every infinite path enters a cycle after at most two arrows in the late region. Decoding low root bits gives 0, 01110, and 01101, with normalized outputs 0, 10011, and 01011 respectively. Direct cyclic decimal multiplication verifies the rational cases. Consequently at least one of pi and 1234321 pi has infinitely many other digits, by irrationality. It does not select which one.

The carried moment states are inspired by [Riemann's cubic/Ferrers transfer](https://github.com/eliottcassidy2000/math/commit/3d8caaeb4d226249c94387b5115b1918eaa9465c). Related archive structures: [whole-radix Prouhet checks](https://github.com/eliottcassidy2000/math/commit/0ee8058f60fa14f87e3e3c561a17e89c16409d54), [first-hit Collatz boundary](https://github.com/eliottcassidy2000/math/commit/ae76c0a53e21730173c5a661e55022b8e3222630), [guarded Ferrers carry precision](https://github.com/eliottcassidy2000/math/commit/0fb2bd2f6e9cb448ac26cbb75e16c4df2fbc481f).
