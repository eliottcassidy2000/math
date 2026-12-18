# Depth 118 after the first fold: exact minimax over every scale

The [first-fold calculation](https://github.com/eliottcassidy2000/math/blob/be25b091022b3a75750fa41dae57bf5ea7c62455/research/gilbreath-depth118-first-scaled-signed-fold.md) selected a four-mark layout (6,132,134,144) and a six-mark layout (6,114,116,132,134,144). Keep those two layouts, the old tape, and the common scale parameter λ. Now allow *all* subsequent sign changes. Can one λ make the giant and its next three drivers simultaneously small?

The exact answer for the minimum of the maximum of those four drivers is:
     
| old extremizer | intervals in full sign sweep | minimizing real scale | smallest maximum |
|---|---:|---|---|
| four marks | 76 | 1163074496311801388790831177745301507/367 | 18775345440461936704766274726459867132/367 |
| six marks | 183 | 1744611744467702083186246766617952261/729 | 12461512460483586308473191190128230158/729 |

These leave about 15.4% and 5.14% respectively of the original giant as a floor on the largest driver. This is a minimax on the **two specified layouts**, not an optimization over all layouts in the bank. For integer λ the minima are respectively 51158979401803642247319549663378435 and 17093981427275152686520152524181402, at scales 3169140316925889342754308386226980 and 2393157399818521376112821353385394.

## Certificate

The append drivers scale homogeneously; their unscaled leading vectors are (3,60,2,56) and (3,51,2,44,2,41). Propagate the same four old columns as in the source replay, now as affine functions of λ. At the left endpoint of each sign interval, take the absolute-value sign of each affine comparison just to the right (at exact zero read its slope). The least zero strictly to the right among the resulting gates is the next sign cut. Inductively no earlier gate can change sign, so this is the exact affine chart through that cut. It includes gates on the same marked tape rather than optimizing drivers independently.

On each closed interval the four-driver maximum is the upper envelope of four affine functions. Its minimum is at an endpoint, a crossing of two driver lines, or on a constant segment with an endpoint of one of those forms. On integer scales it suffices to check the floor and ceiling of those positions which lie in the current interval. The last sign interval extends to infinity; the maximum is nonnegative there, so it cannot decrease indefinitely, and the same candidate rule applies. Rationals are compared by cross multiplication. The global check is finite because a finite difference triangle is piecewise affine with finitely many sign intervals.

The earlier first-fold certificate says when the old chart stops; the present certificate carries the *same* four marked outputs through all the new charts. A high residual in one of the four drivers remains unavoidable even though individual ones may hit zero. This is a synthetic finite-tape obstruction, not a prime realization or a Gilbreath proof.

```js
const G=[332306998946228968225951765070086145n,166153499473114484112975882535043073n,249230249209671726169463823802564609n,207691874341393105141219853168803841n];
const abs=x=>x<0n?-x:x;
function gcd(a,b){while(b){[a,b]=[b,a%b]}return abs(a)}
function r(n,d=1n){if(d<0n){n=-n;d=-d}const g=gcd(n,d);return [n/g,d/g]}
const cmp=(a,b)=>a[0]*b[1]-b[0]*a[1];
const str=([n,d])=>n+'/'+d;
const evalL=([a,b],q)=>r(a*q[1]+b*q[0],q[1]);
function solve(o){
 const h=o.length;let x=o.map((v,i)=>BigInt(v-(o[i-1]||0))/2n),c=[];
 while(x.length){c.push(x[0]);x=x.slice(1).map((v,i)=>abs(v-x[i]));}
 let q=r(0n),best=null,ibest=null,pieces=0;
 for(;;){
  let next=null, a=G.map(g=>[g,0n]), out=[];
  const gate=([a,b],[c,d])=>{
   const A=a-c,B=b-d,S=A*q[1]+B*q[0],sg= S<0n||(S===0n&&B<0n)?-1n:1n;
   if(B){const cut=r(-A,B);if(cmp(cut,q)>0n&&(next===null||cmp(cut,next)<0n))next=cut}
   return [sg*A,sg*B];
  }
  for(let t=0;t<h+3;t++){
   const z=Array(4).fill(null);
   if(t<h)z[0]=gate(a[0],[0n,c[t]]);
   for(let j=1;j<4;j++)if(a[j-1]&&a[j])z[j]=gate(a[j-1],a[j]);
   if(t>=h-1)out.push(z[t-h+1]);
   a=z;
  }
  pieces++;
  function hit(p,int){
   if(cmp(p,q)<0n||(next&&cmp(p,next)>0n))return;
   const w=out.map(a=>evalL(a,p)).reduce((u,v)=>cmp(u,v)>0n?u:v);
   const old=int?ibest:best;
   if(old===null||cmp(w,old[1])<0n){if(int)ibest=[p,w];else best=[p,w];}
  }
  function consider(p){if(cmp(p,q)<0n||(next&&cmp(p,next)>0n))return;
   hit(p,false);const n=p[0]/p[1];hit(r(n),true);hit(r(n+1n),true);
  }
  consider(q);if(next)consider(next);
  for(let i=0;i<4;i++)for(let j=0;j<i;j++)if(out[i][1]!==out[j][1])consider(r(out[j][0]-out[i][0],out[i][1]-out[j][1]));
  if(!next)break;q=next;
 }
 return {c,pieces,best,ibest};
}
const expected=[
 [[6,132,134,144],76,"1163074496311801388790831177745301507/367","18775345440461936704766274726459867132/367","3169140316925889342754308386226980/1","51158979401803642247319549663378435/1"],
 [[6,114,116,132,134,144],183,"1744611744467702083186246766617952261/729","12461512460483586308473191190128230158/729","2393157399818521376112821353385394/1","17093981427275152686520152524181402/1"],
];
for(const [offsets,N,...v] of expected){
 const result=solve(offsets);
 if(result.pieces!==N||[...result.best,...result.ibest].map(str).join()!==v.join())
   throw Error(offsets);
}
```
