# Close the loaded exact-one gadget into an integer Mondrian square

The [2,945-tile loaded clause](https://github.com/eliottcassidy2000/math/blob/356141dc469cb4ff4864d54efd367509708417b9/research/mondrian-loaded-clause-integral-box-area-and-component-obstruction.md) already includes its affine adder and has a rational veto for every false Boolean setting. Its tight padding variants have nonrectangular fillers. **Padding in height instead of width closes the whole construction:** a rational layout with **107,046 equal-area, pairwise noncongruent tiles** becomes an integer square by a common dilation. The three externally specified bit settings with exactly one true port have completions, by assigning the bit labels to the corresponding low/high arms. This is a marked local clause inside an actual square, not a construction synchronizing port values across clauses, a SAT reduction, or a proof of P=NP.

## Integer-area filler columns

Keep the native width \(313/4\). Extend from the lower cut \(L=-161\) to the upper cut \(T=1207\). In the accepted layout, every vertical line other than the finitely many seam lines intersects the occupied gadget in a single interval. To see this, split the native width into the left \(1/12\)-wide clause branch, the next \(1/6\)-wide clause branch meeting the adder, and the remaining lower input/reference arms. The lower clause tile, whose bottom is 27, spans both clause branches. At height 37 the entering arms fill the same entire interval as the outgoing arms, except the separate \(1/12\) branch ending at 43, which is immediately to their left. Therefore the complement in the taller box is **top columns above the outgoing arms** and **bottom columns below the incoming arms**, even if upper and lower horizontal breakpoints differ.

On top, arrange the arms of the same terminal height consecutively. In particular the two low 333-weight arms and the 75-weight reference all end at height 56 and jointly have width \(39\). On the bottom, group the two adjacent widths ending at the same height 20, and likewise the two low arms. The column bank is:
   
| End of the occupied part | Width | Filler height | Area in native tile units |
|---|---:|---:|---:|
| Upper 76 | \(111/13\) | 1131 | 9657 |
| Upper 56 | \(39\) | 1151 | 44889 |
| Upper 50 | \(396/13\) | 1157 | 35244 |
| Upper 52 | \(1/15\) | 1155 | 77 |
| Upper 47 | \(1/10\) | 1160 | 116 |
| Upper 43 | \(1/12\) | 1164 | 97 |
| Lower 27 | \(1/4\) | 188 | 47 |
| Lower 26 | \(36\) | 187 | 6732 |
| Lower 20 | \(24\) | 181 | 4344 |
| Lower 0 | \(18\) | 161 | 2898 |

The cuts satisfy the congruences for the fractional widths directly: \(T\equiv76\equiv50\pmod {13}\), \(T\equiv52\pmod {15}\), \(T\equiv47\pmod {10}\), \(T\equiv43\pmod {12}\), and \(L\equiv27\pmod4\). Their excess sizes put all ten rectangles above the 42-tile threshold. The filler count sums to 104,101. Adding 2,945 gives \(107046=(1207+161)\cdot313/4\).

## Fill each column, then check across every module

Apply the [one-strip ladder for every count at least 42](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b5375f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md) to each filler column's count. Deform the unit-square solution to its specified rectangle; it then has unit-area pieces in the native box. Transpose the filler prototypes at zero-based indices \(0,2,3,4,5,6,7\) in the table, and retain the core's previous module orientations. Stretch the entire width by \(5472/313\) to make a square of side 1368. Oriented heights do not change. Because the common area after stretching is \(5472/313\), two tiles collide if their heights are equal or their product equals \(5472/313\). The replay excludes both with exact arithmetic modulo \(2^{61}-1\), checking each bank internally and every pair of banks across gluing. All the rational height denominators in the replay are invertible modulo that prime. An actual rational collision would therefore appear in the modular test. A common dilation clears the finitely many rational coordinates after the stretch, preserving noncongruence and the unit-area ratio.

## Scope of the closed construction

The surrounding columns are built for the accepted geometry, where the positions of the low and high labels may be permuted. For a purported false-input realization of the **same marked loaded clause** inside the completed presentation, compression of its prescribed modules leaves the same two-node equilibrium. Its primitive polynomial still excludes rational heights in the three false settings. This does not force an arbitrary tiling of the same square size to follow the marked presentation. Nor does the existence of a closed square make its internal bit ports automatically available to a wire. The next issue is how to share a discrete variable between different marked clauses while retaining access through the outer fill and keeping one common tile area and all shapes distinct.

## Replay

The seed pairs below are (vertical side numerator, original square side) from the certified 42-piece layout. The three-strip recurrence is for the clause's modules and the one-strip recurrence is for the filler. The orientation search is only a convenience; the displayed solution is checked against every computed conflict.

~~~js
const seeds=[[715545600,1366041600],[374809600,1366041600],[357772800,1366041600],[345893625,1366041600],[337328640,1366041600],[321995520,1366041600],[314448750,1366041600],[306662400,1366041600],[295162560,1366041600],[293485500,1366041600],[292723200,1366041600],[281746080,1366041600],[268329600,1366041600],[266805000,1366041600],[256132800,1366041600],[245968800,1366041600],[234788400,1366041600],[223608000,1366041600],[220114125,1366041600],[213444000,1366041600],[200103750,1366041600],[184476600,1366041600],[167706000,1366041600],[161417025,1366041600],[146742750,1366041600],[125779500,1366041600],[114345000,1366041600],[73371375,1366041600],[66701250,1366041600],[61492200,1366041600],[55902000,1366041600],[49193760,1366041600],[46957680,1366041600],[44721600,1366041600],[42688800,1366041600],[42166080,1366041600],[40249440,1366041600],[38332800,1366041600],[37480960,1366041600],[36590400,1366041600],[35777280,1366041600],[34073600,1366041600]];

const P=(1n<<61n)-1n,C=new Map([[1,1n]]);
function inv(a){if(C.has(a))return C.get(a);let s=1n,v=BigInt(a);
 for(let e=P-2n;e;e>>=1n){if(e&1n)s=s*v%P;v=v*v%P;}C.set(a,s);return s;}
const mul=(a,b)=>a*b%P,frac=(a,b)=>[mul(BigInt(a),inv(b)),mul(BigInt(b),inv(a))];
const mods=[[333,37],[333,19],[333,37],[333,19],[333,17],[333,39],[396,11],[396,13],[75,17],[75,19],[1,4],[1,6],[1,12],[1,10],[1,15]];
function heights(n){ if(n===1)return [[1n],[1n]];
 const B=inv(n),A=[[],[]];let p=1n,q=1n,sg=0;
 function put([h,j]){const D=sg?[j,h]:[h,j];A[0].push(mul(p,D[0]));A[1].push(mul(B,mul(q,D[1])));}
 for(let m=n;m>42;m-=3){
  const c=[mul(mul(BigInt(m-1),inv(m-2)),inv(m)),mul(mul(BigInt(m-2),BigInt(m)),inv(m-1))];
  for(const h of [[inv(m),BigInt(m)],c,frac(m-1,m)])put(h);
  p=mul(p,c[sg]);q=mul(q,c[1-sg]);sg=1-sg;
 }
 for(const [a,b] of seeds)put(frac(a,b));
 return A;
}

function heightsOne(n){
 const B=inv(n),A=[[],[]];let p=1n,q=1n,sg=0;
 function put([h,j]){const D=sg?[j,h]:[h,j];A[0].push(mul(p,D[0]));A[1].push(mul(B,mul(q,D[1])));}
 for(let m=n;m>42;m--){
  const c=[inv(m),BigInt(m)];
  put(c);p=mul(p,c[sg]);q=mul(q,c[1-sg]);sg=1-sg;
 }
 for(const [a,b] of seeds)put(frac(a,b));return A;
}
function inverseAll(A){
 const a=Array.from(A),b=[1n];for(const x of a)b.push(mul(b.at(-1),x));
 let w=1n,v=b.at(-1);for(let e=P-2n;e;e>>=1n){if(e&1n)w=mul(w,v);v=mul(v,v);}
 const c=[];for(let i=a.length-1;i>=0;i--){c.push(mul(w,b[i]));w=mul(w,a[i]);}return c;
}
function filler(H,L){
 const rects=[[111,13,H-76],[39,1,H-56],[396,13,H-50],[1,15,H-52],[1,10,H-47],[1,12,H-43],[1,4,27-L],[36,1,26-L],[24,1,20-L],[18,1,-L]];
 const fillers=rects.map(([a,b,h])=>[a*h/b,h]);if(fillers.some(([k])=>!Number.isInteger(k)||k<42))throw fillers;
 const scale=frac(4*(H-L),313)[0],fixed=new Set();
 mods.forEach(([k,h],i)=>{const A=heights(k)[(3>>i)&1];for(const x of A)fixed.add(mul(x,BigInt(h)));});
 const reciprocal=A=>new Set(inverseAll(A).map(x=>mul(x,scale)));
 const both=(A,B)=>{let a=A,b=B;if(a.size>b.size)[a,b]=[b,a];for(const x of a)if(b.has(x))return true;return false;};
 if(both(fixed,reciprocal(fixed)))return {H,L,fixed:true};
 const F=fillers.map(([k,h])=>heightsOne(k).map(A=>new Set(A.map(x=>mul(x,BigInt(h))))));
 const G=F.map(R=>R.map(reciprocal));
 const bad=[];
 for(let i=0;i<F.length;i++)for(let a=0;a<2;a++){
   if(F[i][a].size!==fillers[i][0]||both(F[i][a],fixed)||both(F[i][a],reciprocal(fixed)))bad.push([i,a,i,a]);
   for(let j=i;j<F.length;j++)for(let b=0;b<2;b++){
      if(i===j&&a!==b)continue;
      if((i!==j&&both(F[i][a],F[j][b]))||both(F[i][a],G[j][b]))bad.push([i,a,j,b]);
   }
 }
 let bits=-1;
 for(let t=0;t<1<<F.length;t++)if(bad.every(([i,a,j,b])=>((t>>i&1)!==a)||((t>>j&1)!==b))){bits=t;break;}
 return {H,L,fillers,bits,bad,area:(H-L)*313/4};
}

const result=filler(1207,-161);
if(result.bits!==253||result.area!==107046||
   result.fillers.reduce((a,[k])=>a+k,0)!==104101)
   throw Error('square reconstruction');
console.log(result);
~~~
