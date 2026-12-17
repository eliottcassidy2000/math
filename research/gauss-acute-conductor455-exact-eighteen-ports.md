# The acute conductor-455 minimum is exactly eighteen ports

The [preceding 16–18 bracket](https://github.com/eliottcassidy2000/math/blob/e09d1a9b523561754529545d6cc7c498bde40bbf/research/heraclitus-conductor455-acute-support-sixteen-to-eighteen.md) excluded up to 15 ports and gave an 18-port construction. The two remaining sizes are now excluded for **arbitrary real weights**, not just products. A Fourier slice argument reduces the cases; the remainder is checked with an exact integer and quadratic-field replay. This prices an arithmetic probe, not the prime discrepancy.

## Cutting the support and its real degrees of freedom

The group is C4 × C6 × C12. Because the conductor is squarefree, the primitive characters are exactly the modes with all three coordinates nonzero; purity means every axis line sums to zero. Fixing two nonzero frequencies and averaging over the third gives the Fourier transform of the physical slice at that axis's **zero** coordinate. The omitted zero frequency already vanishes by purity. Thus every zero slice inherits strict positivity of the real part and is pure on the remaining axes. In particular the identity coefficient is positive (also by full Fourier averaging).

Every nonempty pure two-dimensional slice needs at least four cells; a four-cell slice is an alternating rectangle. An acute such rectangle must contain the identity, and each of its two differences must generate the corresponding cyclic factor, or some nontrivial mode gives zero. From the [angle criterion](https://github.com/eliottcassidy2000/abstract-structures/commit/02b149d7415eee003ae188335af64a741d89cda8), a generator difference on C_k has argument extrema ±π(1/2−1/k). On each pair of our axes the absolute extremes add to at least π/2. A pure two-dimensional slice cannot have five cells (every used row and column needs at least two), so **each zero slice has at least six cells**. Four occupied levels along any axis would now cost at least 6+3·4=18.

If one axis uses only two levels, it is a generator difference on that axis times a two-dimensional array, so a 17-site support is impossible and a 16-site support leaves exactly eight cells in that array. Each zero row or column of the array has at least three sites, since the corresponding 3D zero slice has at least six. Four levels on either remaining axis would cost at least 3+3·2=9 there, and two levels would require at least four on the other axis. Hence the array is a 3×3 grid with exactly one non-origin hole. Its line-sum kernel has dimension three, before normalizing the origin to 1.

Otherwise all axes have exactly three levels. Across the first axis the sizes can only be (4,4,8), (4,6,6), (4,4,9) or (4,6,7), up to order. The (4,4,9) case is impossible because the biggest slice is minus the sum of the other two and cannot use more than eight sites. Enumerate the 9-bit row/column masks for the other cases: each occupied line must have two or three sites, the origin is present, each zero slice has at least six, and all other slices at least four. Remove if the rational linear kernel forces any advertised coefficient to zero. This is an exact small Boolean enumeration: 208 supports remain, 40 of dimension one and 168 of dimension two. All named levels are chosen as ordered increasing lists containing zero; enumerating each labeling of every support covers every fixture.

## Exact strict feasibility

Normalize the coefficient at the origin to a fixed positive integer by fraction-free elimination of the line sums. Twice the real cosine coefficients belong to Z[√3]. The remaining conditions are strict affine inequalities in zero, one or two real parameters. For one variable use the exact lower/upper interval; in two variables eliminate the second by pairing each lower inequality with each upper one, preserving strict signs, and intersect the resulting first-variable intervals. A missing lower or upper bound imposes no restriction. Comparisons in Q(√3) cross-multiply by positive denominators and compare opposite-sign coefficients by squaring integers. The replay guards exact safe-integer ranges; there are no floating-point optimization or near-zero decisions.

The all-three-level bank has **343,200** fixtures; the two-level bank **12,400**. Neither has a feasible strict system. The 18-port witness is the earlier product of one generator difference on C4 and the two symmetric three-port functions 2−z−z⁻¹ on C6 and C12. The last two factors are positive real on every nontrivial character and the first has positive real part. This proves the sharp minimum 18.

Three lateral archive paths: [aliquot phase clocks and exact inverse lifts](https://github.com/eliottcassidy2000/math/commit/2c562df2b42de5098505441d228c97949a07ddcb), [Mondrian's squared-axis Pareto frontier](https://github.com/eliottcassidy2000/math/commit/ce367b5e08a710c027e89d24ac59add9b696e6fb), [Singer independence on a Pell–Fermat ladder](https://github.com/eliottcassidy2000/math/commit/cbdb462634f28d650690363c28a6b67969e88d51). They sharpen three methodological separations used here: keep the origin when passing to a slice, distinguish a support cap from a numerical margin, and do not substitute ordinary independence for a common finite-character test. None is an arithmetic premise.

## Standalone replay (Node.js)
```js
const pop=n=>n.toString(2).split("1").length-1;
const indices=(n)=>Array.from({length:n},(_,i)=>i);
const rg=(a,b)=>b?rg(b,a%b):a;
function primitive(v){const g=v.reduce((d,x)=>rg(d,Math.abs(x)),0)||1;return v.map(x=>x/g);}
function kern(A,n){
 let i=0;const piv=[];
 for(let j=0;j<n;j++){
  let k=A.findIndex((r,v)=>v>=i&&r[j]!==0);if(k<0)continue;[A[k],A[i]]=[A[i],A[k]];
  const u=A[i][j];for(k=0;k<A.length;k++)if(k!==i&&A[k][j]){const v=A[k][j];A[k]=primitive(A[k].map((x,m)=>u*x-v*A[i][m]));}
  piv.push(j);i++;
 }
 const l=piv.reduce((x,j,k)=>x*Math.abs(A[k][j])/rg(x,Math.abs(A[k][j])),1);
 return indices(n).filter(j=>!piv.includes(j)).map(j=>primitive(indices(n).map(k=>k===j?l:piv.includes(k)?-A[piv.indexOf(k)][j]*(l/A[piv.indexOf(k)][k]):0)));
}
const M={};for(let a=0;a<512;a++){let ok=true;for(let i=0;i<3;i++)if(pop((a>>(3*i))&7)===1||pop(a&(73<<i))===1)ok=false;if(ok)(M[pop(a)]??=[]).push(a);}
const P=new Set();for(const T of [[4,4,8],[4,6,6],[4,6,7]])for(const x of M[T[0]])for(const y of M[T[1]])for(const z of M[T[2]]){if((x&~(y|z))|(y&~(x|z))|(z&~(x|y)))continue; for(const b of [[x,y,z],[x,z,y],[y,x,z],[y,z,x],[z,x,y],[z,y,x]]){if(!(b[0]&1)||pop(b[0])<6)continue;let cnt=true;for(let l=0;l<3;l++){let u=0,v=0;for(const c of b){u+=pop((c>>(3*l))&7);v+=pop(c&(73<<l));}if(u<(l===0?6:4)||v<(l===0?6:4))cnt=false;}if(cnt)P.add(b.join(","));}}
const mk=(n)=>indices(3**n).map(x=>indices(n).map(i=>Math.floor(x/3**(n-1-i))%3));
function mat(n,C,shape){
 const co=C.filter(shape);
 const A=[];
 for(let j=0;j<n;j++)for(const t of mk(n-1)){
  A.push(co.map(x=>x.filter((_,i)=>i!==j).every((v,i)=>v===t[i])?1:0));
 }
 let B=kern(A,co.length);
 if(co.some((x,i)=>B.every(b=>b[i]===0)))return null;
 return [co,B];
}
const three=[...P].map(s=>{const a=s.split(",").map(Number);return mat(3,mk(3),([i,j,k])=>Boolean(a[i]>> (3*j+k)&1));}).filter(Boolean);
const two=indices(8).map(j=>mat(2,mk(2),([r,c])=>3*r+c!==j+1)).filter(Boolean);
const N=[4,6,12], gcd=(a,b)=>b?gcd(b,a%b):a;
const roots=[[2,0],[0,1],[1,0],[0,0],[-1,0],[0,-1],[-2,0],[0,-1],[-1,0],[0,0],[1,0],[0,1]];
const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],neg=a=>[-a[0],-a[1]],mul=(a,b)=>[a[0]*b[0]+3*a[1]*b[1],a[0]*b[1]+a[1]*b[0]],scale=(a,m)=>[a[0]*m,a[1]*m];
let max=0;function sign([a,b]){max=Math.max(max,Math.abs(a),Math.abs(b));if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||Math.abs(a)>3e7||Math.abs(b)>3e7)throw Error("precision"); if(!a)return Math.sign(b);if(!b||a*b>0)return Math.sign(a);return Math.sign(a)*Math.sign(a*a-3*b*b);}
const C=n=>indices(n).slice(1).flatMap(i=>indices(n).slice(i+1).map(j=>[0,i,j]));
const chars=indices(4).slice(1).flatMap(a=>indices(6).slice(1).flatMap(b=>indices(12).slice(1).map(c=>[a*3,b*2,c])));
function interval(){
 let lower=null,upper=null;
 const diff=(x,y)=>sign(plus(mul(x[0],y[1]),neg(mul(y[0],x[1]))));
 return (a,b)=>{
  const s=sign(b);if(!s)return sign(a)>0;
  const f=s>0?[neg(a),b]:[a,neg(b)];
  if(s>0){if(!lower||diff(f,lower)>0)lower=f;}else if(!upper||diff(upper,f)>0)upper=f;
  return !lower||!upper||diff(upper,lower)>0;
 };
}
function normalize(v){
 const i=v.findIndex(a=>a[0]);
 if(i<0)return null;const z=v[i][0];const a=Math.abs(z),e=Math.sign(z);
 return [v[i].map(x=>x*e),...v.filter((_,j)=>j!==i).map(b=>b.map((x,j)=>a*x-b[0]*v[i][j]*e))];
}
function feasible(V,R,cl){
 const I=interval(),lo=[],hi=[],keys=new Set();
 for(const ch of chars){
  const weights=R.map(x=>{let y=x[0]*ch[0]+x[1]*ch[1]+x[2]*ch[2];const w=roots[y%12];if(!cl)return w;return plus(w,neg(roots[(y+cl[1]*ch[cl[0]])%12]));});
  const p=V.map(v=>v.reduce((s,m,i)=>m?plus(s,scale(weights[i],m)):s,[0,0]));
  if(V.length<=2){if(!I(p[0],p[1]||[0,0]))return false;continue;}
  const key=p.flat().join(",");if(keys.has(key))continue;keys.add(key);
  const sg=sign(p[2]);
  if(!sg){if(!I(p[0],p[1]))return false;continue;}
  const others=sg>0?hi:lo;
  for(const q of others){const a=sg>0?p:q,b=sg>0?q:p;
   const f=i=>plus(mul(a[2],b[i]),neg(mul(b[2],a[i])));
   if(!I(f(0),f(1)))return false;
  }
  (sg>0?lo:hi).push(p);
 }
 return true;
}
function all(){
const d=[0,0,0],found=[];
for(const [P,B] of three){const v=normalize(B);for(const a of C(4))for(const b of C(6))for(const c of C(12)){
 d[0]++;if(feasible(v,P.map(([i,j,k])=>[a[i],b[j],c[k]]),null)){found.push(["three",P,v,a,b,c]);return [d,found,max];}
}}
for(const [P,B] of two){const v=normalize(B);for(let i=0;i<3;i++){const [j,k]=indices(3).filter(x=>x!==i);for(const b of C(N[j]))for(const c of C(N[k]))for(let g=1;g<N[i];g++)if(gcd(g,N[i])===1){
 d[1]++;const R=P.map(([u,w])=>{let x=[0,0,0];x[j]=b[u];x[k]=c[w];return x;});
 if(feasible(v,R,[i,g])){found.push(["two",i,g,R,v]);return [d,found,max];}
}}}
return [d,found,max];
}

const r=all();
if (three.length!==208 || two.length!==8 || r[0][0]!==343200 || r[0][1]!==12400 || r[1].length) throw Error(JSON.stringify(r));
console.log(JSON.stringify(r));

```
