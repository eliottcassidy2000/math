# The edge-eight large-column return is a reflected translation in y−x

Continue the [scalar edge-eight return](https://github.com/eliottcassidy2000/math/blob/7430068f699492da7e9357a43efda944319ed956/research/gilbreath-binary-edge-eight-scalar-strobe-return.md). Let x and y be columns 4 and 8 at a 16-step boundary. At an eight-step boundary with x≥16 and the other six coordinates in the [seven-edge box](https://github.com/eliottcassidy2000/math/blob/71ce3efb592928001bb9f5b11ce7058f73e9659a/research/gilbreath-single-spike-seven-edge-binary-certificate.md), the eight column-7 taps have x-coefficients
```
0, 0, 0, +1, 0, 0, 0, −1.
```
Thus the large height enters one flat fold and one live fold, and cancels in the block sum. The exact ranges of the intercepts are (0..1, 0..2, 0..1, −3..0, 0..1, 0..2, 0..1, −5..9); the seven-flat sum minus x is in [−2,5], and the full block sum is in [−4,11].

For a 16-step block, assume x≥26 initially and column 4 is still ≥16 at the halfway return. Use A,K,L,B,J from the scalar note. The return is
```
y_new = x + J(y) + (A−x) − K + L − B,
```
since K−L+B−(A−x)≤11+4+8+2=25, so the outer absolute-value sign is fixed. In particular if x_new=x+δx, the new gap y_new−x_new is J(y) plus a term independent of the two large values as long as the fixed large branches hold.

More explicitly, if y≥4 let S be the first three tap sum, c=v_3−x, U=v_4+v_5+v_6, and z=y−x. The first three folds subtract S. The unique large flat tap then produces |z−(S+c)|. The final three flat folds subtract U whenever |z−(S+c)|≥U. Since S+c∈[−3,4] and U≤4, this includes all z≥8 and z≤−7. On these tails the update for z is exactly `|z−(S+c)| + (A−x) − K + L − B − U − δx`. The middle strip needs only the three small folds. For y<4 there are just four small initial y values to handle when counting binary thresholds.

This reduces the doubly large region to a reflected scalar gap with bounded local offsets, but does not show its normalized drift is nonpositive across reachable cycles. It neither proves the all-depth +7 claim nor changes the finite witness thresholds.

## Symbolic replay

Each pair stores the coefficient and intercept of the tap as a function of x. The check of every absolute value verifies its sign over the *whole half-line* x≥16, rather than extrapolating from two sample values.

```js
const box=[];for(let a=0;a<2;a++)for(let b=0;b<3;b++)for(let c=0;c<2;c++)box.push([a,b,c]);
function symbolic(l,r,w){
 let e=[[0,0],...l.map(x=>[0,x]),[1,0],...r.map(x=>[0,x])],taps=[];
 for(let t=0;t<8;t++){
  taps.push(e[7]);
  const h=w>>t&1;
  e=e.map(([p,b],q)=>{
   if(!q)return [0,0];
   const s=(q&t)===q,u=((q-1)&t)===q-1, [j,k]=e[q-1];
   p-=j;b-=k;
   if(s===u){
      if(p*(16)+b<0||(p*16+b===0&&p<0)){p=-p;b=-b;}
      if(p<0)throw Error('sign crosses');
      return [p,b];
   }
   return s?[p,b+h]:[-p,h-b];
  });
 }
 return {e,taps};
}
let range=Array.from({length:8},()=>[Infinity,-Infinity]), sumRanges=[[Infinity,-Infinity],[Infinity,-Infinity]];
const add=xs=>xs.reduce((a,b)=>a+b,0);
for(const a of box)for(const b of box)for(let w=0;w<256;w++){
 const {e,taps}=symbolic(a,b,w);
 if(String(taps.map(x=>x[0]))!=="0,0,0,1,0,0,0,-1")throw Error('tap pattern');
 const zs=taps.map(x=>x[1]);zs.forEach((x,i)=>{range[i][0]=Math.min(range[i][0],x);range[i][1]=Math.max(range[i][1],x);});
 [add(zs.slice(0,7)),add(zs)].forEach((x,i)=>{sumRanges[i][0]=Math.min(sumRanges[i][0],x);sumRanges[i][1]=Math.max(sumRanges[i][1],x);});
}
if(String(range.flat())!=="0,1,0,2,0,1,-3,0,0,1,0,2,0,1,-5,9" ||
   String(sumRanges.flat())!=="-2,5,-4,11")throw Error('ranges');
```
