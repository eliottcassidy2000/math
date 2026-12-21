# Six shifts to the box reduce the 24-cell–tesseract bound to 57

The [62-move rooted-tree census](https://github.com/eliottcassidy2000/math/blob/26c2d75ceb1d2da4995d8b57aa983a87b5bd7e27/research/mondrian-24-cell-rooted-tree-width-transfer-62.md) fixed the original nine-shift placement of the intermediate box. Change that placement, retaining the actual parallelepiped, all three exact rectangle transfers, and the undeformed source and target. The new construction uses **57 distinct translations**. The lower bound of six for the full dissection is unchanged.

## Exact box-wrap minimum

Let P be |x_i|<=1, sum |x_i|<=2, the normalized 24-cell, and L=2Z^4 union ((1,1,1,1)+2Z^4). [Euler's wrap proof](https://github.com/eliottcassidy2000/math/blob/main/research/euler-mondrian-24-cell-nine-wrap-box-construction.md) shows P and B=[−1,1]^3×[0,1] are fundamental domains of L. Every translate of B also is. A wrap using shifts in L then has a unique shift almost everywhere: a point has one representative in the new box. It remains to choose the placement.

For each of the three wide coordinates choose center 0 or 1; write k for the number of centers equal to 1. Keep the short interval [0,1]. In the upper half the last-coordinate shift is zero and every coordinate uses even shifts. The centered width-two coordinates need none, and each center-one coordinate independently shifts 0 or +2 according to the sign. This gives 2^k displacements. In the lower half all shifts are odd, and the last shift is +1. The center-one coordinates use +1 regardless of sign; each centered coordinate independently shifts ±1. This gives 2^(3−k). Every case occurs on an open subset by taking the magnitudes small. The wrap takes exactly 2^k+2^(3−k) shifts, hence six when k is one or two.

Six is minimal among lattice wraps into **any translate of this fixed axis box**, not only the eight center-zero/one placements. Translate the box by a lattice vector to put its short interval at [c,c+1] for c in [−1,0]. Reflect the three wide coordinates independently and translate them by even lattice vectors to make their centers s_i lie in [0,1]. The even vertical band contains points arbitrarily close to height zero. At least one odd band begins at absolute height at most 1/2. In a wide coordinate, the alternate even reduction first becomes available when the absolute coordinate exceeds 1−s_i, and the alternate odd reduction when it exceeds s_i. Allocate each axis to whichever of its two thresholds is at most 1/2. If both groups are nonempty, any subset of the assigned axes in either group can use its alternate reduction while staying in the interior of P: there are at most two coordinates to perturb above 1/2, and even the chosen odd band starts at height at most 1/2. This yields 2+4 shifts in disjoint parity classes. If all three axes are assigned to one group, at least the seven subsets of size at most two are feasible there, as well as the default shift in the other group. These counts apply to translates of this specific box using L, not arbitrary orthogonal boxes or other dissection primitives.

## Exact 57-shift dissection to the cube

Take wide centers (0,1,1), so the intermediate box is [−1,1]×[0,2]²×[0,1]. Then use the rooted fork from the previous proof: 0→2, 1→2, 2→3 with width exponents 1,1,3 at t=2^(−1/4). Reflect donor and receiver at the last stage and neither at the first two, with bits fx=4, fy=4. Strict feasibility in Q(2^(1/4)) now leaves 107 positive-volume orthant/schedule cells and 57 distinct physical net shifts. Pushforward by exact plane-wise shifts and the fundamental-domain wrap supplies a genuine equal-volume tesseract with the stated count. The distinction between this change of placement and an affine deformation is the one in the [period and solid seam atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/22965434f222ef1cad4a67977cf0e22ce7dec60e/concepts/tiling-geometry/finite-dissection-period-scale-and-solid-holonomy.md).

## Replay

The arithmetic and Fourier–Motzkin routine are adapted from the linked 153- and 62-move certificates. Widths and cumulative displacements are tracked exactly. The output is the net count, the full-dimensional cell count, and the wrap count.
```js

const abs=x=>x<0n?-x:x,gcd=(a,b)=>{a=abs(a);b=abs(b);while(b)[a,b]=[b,a%b];return a};
function F(c,d=1n){c=c.map(BigInt);let g=c.reduce((s,x)=>gcd(s,x),d);return {c:c.map(x=>x/g),d:d/g}}
const Z=F([0,0,0,0]),O=F([1,0,0,0]),T=F([0,0,0,1],2n),A=F([0,1,0,0]),beta=F([-1,1,0,0]);
function add(x,y){return F(x.c.map((v,i)=>v*y.d+y.c[i]*x.d),x.d*y.d)}
function neg(x){return F(x.c.map(v=>-v),x.d)}
function sub(x,y){return add(x,neg(y))}
function mul(x,y){let c=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[(i+j)%4]+=x.c[i]*y.c[j]*(i+j>=4?2n:1n);return F(c,x.d*y.d)}
function int(x){return F([x,0,0,0])}
let R=10n**40n,lo=11892071150027210667174999705604759152929n,hi=lo+1n;
if(lo**4n>=2n*R**4n||hi**4n<=2n*R**4n)throw Error("root bracket");
let PL=[1n,lo,lo**2n,lo**3n],PU=[1n,hi,hi**2n,hi**3n],PR=[R**3n,R**2n,R,1n];
function sign(x){if(x.c.every(c=>!c))return 0;let l=0n,h=0n;for(let i=0;i<4;i++){let c=x.c[i]*PR[i];l+=c*(c>=0n?PL[i]:PU[i]);h+=c*(c>=0n?PU[i]:PL[i])}if(l>0n)return 1;if(h<0n)return -1;throw Error("precision")}

function pow(x,p){let z=O;for(let i=0;i<p;i++)z=mul(z,x);return z}
function feasible(C){
 let ids=[0,1,2,3];
 for(let step=0;step<4;step++){
  let best=Infinity,i=-1;
  for(let j of ids){let p=0,n=0;for(let c of C){let s=sign(c[j]);if(s>0)p++;if(s<0)n++}if(p*n<best){best=p*n;i=j}}
  ids=ids.filter(j=>j!==i);
  let P=[],N=[],U=[];
  for(let c of C){let s=sign(c[i]);if(s>0)P.push(c);else if(s<0)N.push(c);else U.push(c)}
  for(let p of P)for(let n of N)U.push(p.map((x,j)=>j===i?Z:add(mul(x,neg(n[i])),mul(n[j],p[i]))));
  let M=new Map();
  for(let row of U){
   if(row.slice(0,4).every(x=>!sign(x))){if(sign(row[4])>=0)return false;continue}
   let den=row.reduce((s,x)=>s*x.d/gcd(s,x.d),1n),
    ints=row.flatMap(x=>x.c.map(c=>c*(den/x.d))),
    g=ints.reduce((s,x)=>gcd(s,x),0n),key=ints.map(x=>String(x/g)).join(",");
   if(!M.has(key))M.set(key,Array.from({length:5},(_,i)=>F(ints.slice(i*4,i*4+4).map(x=>x/g))));
  }
  C=[...M.values()];
 }return true
}

const schedules=[[[0,3,1],[1,3,1],[2,3,1]],[[0,1,1],[1,3,2],[2,3,1]],[[2,3,1],[0,1,1],[1,3,2]],[[0,2,1],[1,2,1],[2,3,3]],[[0,1,1],[1,2,2],[2,3,3]]];
function run(box,steps,fx,fy){
let full=new Set(),cells=0,wrap=new Set();
for(let mask=0;mask<16;mask++){
 let sigma=Array.from({length:4},(_,i)=>(mask>>i&1)?1:-1),lower=sigma[3]===-1;
 let delta=sigma.slice(0,3).map((s,i)=>(box>>i&1)?(lower?1:s<0?2:0):(lower?-s:0)).concat(lower?1:0);
 wrap.add(delta.join());
 for(let r0=0;r0<3;r0++)for(let r1=0;r1<3;r1++)for(let r2=0;r2<3;r2++){
  let labs=[r0,r1,r2], shifts=delta.map(int),width=[int(2),int(2),int(2),O];
  let X=sigma.map((s,i)=>({a:F([s,0,0,0],i===3?1n:2n),b:F([delta[i]+(i===3?0:1-(box>>i&1)),0,0,0],i===3?1n:2n)})),C=[[O,O,O,O,int(-2)]];
  for(let i=0;i<4;i++){
   let row=Array(5).fill(Z);row[i]=O;row[4]=int(-1);C.push(row);
   row=Array(5).fill(Z);row[i]=int(-1);C.push(row);
  }
  for(let k=0;k<3;k++){
   let [i,j,p]=steps[k],theta=pow(T,p),ath=pow(A,p),beta=sub(ath,O),x=X[i],y=X[j],q=labs[k];
   const reflect=v=>({a:neg(v.a),b:sub(O,v.b)});
   if(fx>>k&1)x=reflect(x);if(fy>>k&1)y=reflect(y);
   function ineq(u,v,w){let row=Array(5).fill(Z);row[i]=mul(u,x.a);row[j]=mul(v,y.a);row[4]=sub(add(mul(u,x.b),mul(v,y.b)),w);C.push(row);}
   if(q===0){ineq(O,Z,theta);ineq(O,theta,O)}
   if(q===1){ineq(int(-1),Z,neg(theta));ineq(O,theta,O)}
   if(q===2)ineq(int(-1),neg(theta),int(-1));
   let dx=[Z,neg(theta),sub(theta,O)][q],dy=[Z,O,beta][q];
   if(fx>>k&1)dx=sub(sub(theta,O),dx);
   if(fy>>k&1)dy=sub(beta,dy);
   shifts[i]=add(shifts[i],mul(width[i],dx));shifts[j]=add(shifts[j],mul(width[j],dy));
   width[i]=mul(width[i],theta);width[j]=mul(width[j],ath);
   X[i]={a:mul(X[i].a,ath),b:mul(add(X[i].b,dx),ath)};
   X[j]={a:mul(X[j].a,theta),b:mul(add(X[j].b,dy),theta)};
  }
  if(feasible(C)){full.add(shifts.map(x=>x.c.join(",")+"/"+x.d).join("|"));cells++;}
 }
}
return [full.size,cells,wrap.size];}

const ans=run(6,schedules[3],4,4);
if(ans.join()!=="57,107,6")throw Error("certificate");
console.log(ans);
```
