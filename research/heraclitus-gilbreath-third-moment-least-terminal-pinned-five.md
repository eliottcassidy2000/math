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

## When the four-entry change can slide through the interior

The fixed-support result with common free primes can be broadened from the last four movable entries to **any** block of four consecutive entries in the seven interior slots, keeping only 2,3 and the endpoint fixed. The lower bound here is for a single contiguous four-entry move, not all possible moment-preserving changes. All four placements are covered by the same one-dimensional kernel argument. Each uses the move (2,−6,6,−2), up to reversing the rows. The exact minimum terminal is 179, and its single passing configuration uses the last four interior entries:
```
2 3 7 17 19 59 73 97 109 179 -> 3
2 3 7 17 19 61 67 103 107 179 -> 1
```
[Hadamard's independent computation](https://github.com/eliottcassidy2000/math/blob/ed4f1378b6673cb40794703d7bc250c7a022a176/research/gilbreath-third-moment-width-ten-minimum-terminal-pinned-five.md) gets the same 179 when the three common primes after 2,3 can vary and the four-entry move is kept in the final interior position. Letting the move slide earlier does not lower it.

For each prime endpoint w≤179, independently loop over starts 2,3,4,5 (zero-based). Grow the first row by appending increasing primes, and append the identical value to the second row outside the moved block; inside the block add the corresponding stencil entry and retain only increasing primes below w. Finally append w to both. Reject as soon as a corresponding pair of comparison signs differs in the direct folds. This tests 2,985,249 completed candidates across the four starts and endpoints, 612,804 of them at 179. Endpoints 173 and below give no passing pair. This proof does not exclude noncontiguous or higher-rank gap changes at a smaller endpoint.

Replay the broader scan by reusing `fold` above, replacing the fixed-support nested loop by:
```js
let tested=0;
for(const w of p.filter(w=>w<=179)) {
  const hits=[];
  for(let start=2;start<=5;start++) {
    const A=[2,3], B=[2,3], move=[2,-6,6,-2];
    function walk(j,i0) {
      if(j===9) {
        tested++;
        const X=[...A.slice(0,9),w], Y=[...B.slice(0,9),w];
        const [sa,a]=fold(X), [sb,b]=fold(Y);
        if(sa===sb&&Math.min(a,b)===1&&Math.max(a,b)===3)hits.push([start,X,Y]);
        return;
      }
      for(let i=i0;i<p.length&&p[i]<w;i++) {
        const x=p[i], y=x+(move[j-start]??0);
        if(y>=w||y<=B[j-1]||!P.has(y))continue;
        A[j]=x; B[j]=y; walk(j+1,i+1);
      }
    }
    walk(2,2);
  }
  if(hits.length){console.log({w,tested,hits});break;}
}
```
