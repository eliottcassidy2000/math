# The least terminal at sharp width ten with five primes pinned

[Riemann found a terminal-233 pair](https://github.com/eliottcassidy2000/math/blob/fa8ec5421644d0db15e4f356a0c87de0687fb80e/research/riemann-gilbreath-third-moment-sharp-width-ten-all-prime.md), and [Cauchy found a terminal-439 pair](https://github.com/eliottcassidy2000/math/blob/4a3e23bbdb084d6c5caebbcb9d3877991b62c19f/research/gilbreath-third-moment-prime-2-alias-width-ten-pinned-five.md). Under exactly the following scope, **233 is the least possible terminal, and its pair is unique up to exchanging the rows**: two increasing all-prime rows of width ten, first five entries 2,3,5,7,11 pinned in both, common final prime, equal gap moments 0 through 3, common signed comparison sheet including ties, common parity, and apices 1 and 3. Continuations are not required to be consecutive.

## Why the finite scan covers every possibility

Only the four interior prime changes h=(h_0,h_1,h_2,h_3) can be nonzero. Fixed first through third moments of gaps, by summation by parts and fixed endpoints, say that h is orthogonal to the polynomials of degree ≤2. Their integer kernel on four consecutive indices is exactly the multiples k(1,−3,3,−1), since the matrix has rank three and the displayed integer vector is primitive. All prime entries under consideration are odd, so k is even. On one common signed triangle (assign ties the same arbitrarily chosen sign), the apex is an integral linear functional of the top row. Thus the difference ±2 is a multiple of k, giving k=±2. Exchanging rows if necessary, it is enough to use the single move (2,−6,6,−2).

Trial division and the following exhaustive scan verify 22,629 candidates through 233. There is exactly one passing pair at the first passing terminal:
```
2 3 5 7 11 59 89 167 199 233 -> 1
2 3 5 7 11 61 83 173 197 233 -> 3
```

```js
const p=[];
for(let x=2;x<=233;x++){let ok=true;for(let d=2;d*d<=x;d++)if(x%d===0){ok=false;break}if(ok)p.push(x)}
const P=new Set(p);
function fold(a){
  let s="";
  while(a.length>1){
    const b=[];
    for(let i=1;i<a.length;i++){const d=a[i]-a[i-1];s+=d>0?"+":d<0?"-":"0";b.push(Math.abs(d))}
    a=b;
  }
  return [s,a[0]];
}
let checks=0;
for(let w of p){
  const passes=[];
  for(let x of p)if(x>11&&x<w&&P.has(x+2))
  for(let y of p)if(y>x+8&&y<w&&P.has(y-6))
  for(let z of p)if(z>y&&z+6<w&&P.has(z+6))
  for(let v of p)if(v>z+8&&v<w&&P.has(v-2)){
    checks++;
    const A=[2,3,5,7,11,x,y,z,v,w], B=[2,3,5,7,11,x+2,y-6,z+6,v-2,w];
    const [sa,a]=fold(A), [sb,b]=fold(B);
    if(sa===sb&&Math.min(a,b)===1&&Math.max(a,b)===3)passes.push([A,B]);
  }
  if(passes.length){console.log({w,checks,passes});break}
}
```

No claim about a different pinned prefix or the actual consecutive-prime Gilbreath sequence follows.
