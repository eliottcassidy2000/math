# A vertical placement wall for the two winning 24-cell routes

In the [62-shift fork and path constructions](https://github.com/eliottcassidy2000/math/blob/26c2d75ceb1d2da4995d8b57aa983a87b5bd7e27/research/mondrian-24-cell-rooted-tree-width-transfer-62.md), keep the same stages and reflections but allow the wrap target to be [−1,1]^3×[z,z+1] for any real z in [−1,0]. The old optimum at z=0 is not improved. In fact every *interior* placement −1<z<0 requires at least **87** shifts for the winning chain schedule, and at least **86** for the winning fork schedule. Both interior minima occur. At the opposite end z=−1 both schedules give 65; at z=0 both give 62.

For each initial sign orthant allow vertical wrap delta4=−1,0,1. A nonzero vertical wrap fixes the first-three parity choices to delta_i=−sign(x_i); the zero shift does not change them. Impose 0<x_4+delta4−z<1. The resulting label conditions are affine in source magnitudes and parameter z. Perform strict Fourier–Motzkin elimination on the four source coordinates alone. Each surviving label is represented by a finite union of *open* intervals in z: positive-volume source-cell feasibility is strict. Check the exact algebraic endpoints as well as an exact midpoint between consecutive endpoints. This last endpoint check is needed, as disappearing labels can reduce the move count exactly at an endpoint. There are 32 distinct breakpoints inside or at the bounding interval in the chain calculation and 35 in the fork calculation (including the limiting endpoints in each list). The lowest open-interval counts agree with the lowest internal breakpoint counts.

Within each fixed placement the label-to-displacement map is injective. Process the three donating coordinates in leaf-to-root order, subtracting any already known incoming displacements. The irrational coefficient of t^p recovers the label of its one outgoing transfer; the integer part recovers its horizontal wrap. Finally the vertical physical shift recovers delta4 after subtracting all incoming displacements. Changing the starting chart height changes the inequalities, not these net moves.

## Exact replay

The following uses the quartic arithmetic from the 153- and 62-move notes; it integrates the position parameter into the same exact feasibility check. In the final comparator only the quartic sign test decides membership; no rounded z is used.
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
   if(row.slice(0,5).every(x=>!sign(x))){if(sign(row[5])>=0)return false;continue}
   let den=row.reduce((s,x)=>s*x.d/gcd(s,x.d),1n),
    ints=row.flatMap(x=>x.c.map(c=>c*(den/x.d))),
    g=ints.reduce((s,x)=>gcd(s,x),0n),key=ints.map(x=>String(x/g)).join(",");
   if(!M.has(key))M.set(key,Array.from({length:6},(_,i)=>F(ints.slice(i*4,i*4+4).map(x=>x/g))));
  }
  C=[...M.values()];
 }return C
}

for(const [steps,bits,expectedN,expectedM] of [
 [[[0,1,1],[1,2,2],[2,3,3]],2,32,87],
 [[[0,2,1],[1,2,1],[2,3,3]],7,35,86]
]){
let full=new Map(),cells=0;
for(let mask=0;mask<16;mask++){
 let sigma=Array.from({length:4},(_,i)=>(mask>>i&1)?1:-1),lower=sigma[3]===-1;
 for(let d4 of [-1,0,1]){let delta=sigma.slice(0,3).map(z=>d4?-z:0).concat(d4);
 for(let r0=0;r0<3;r0++)for(let r1=0;r1<3;r1++)for(let r2=0;r2<3;r2++){
  let labs=[r0,r1,r2],X=sigma.map((s,i)=>({a:F([s,0,0,0],i===3?1n:2n),b:i===3?int(delta[i]):F([delta[i]+1,0,0,0],2n)})),C=[[O,O,O,O,Z,int(-2)]];
  for(let i=0;i<4;i++){
   let row=Array(6).fill(Z);row[i]=O;row[5]=int(-1);C.push(row);
   row=Array(6).fill(Z);row[i]=int(-1);C.push(row);
  }
  C.push([Z,Z,Z,X[3].a,int(-1),sub(X[3].b,O)],[Z,Z,Z,neg(X[3].a),O,neg(X[3].b)]);let Moff=[Z,Z,Z,int(-1)];for(let k=0;k<3;k++){
   let [i,j,p]=steps[k],theta=pow(T,p),ath=pow(A,p),beta=sub(ath,O),
    x=X[i],y=(bits>>k&1)?{a:neg(X[j].a),b:sub(O,X[j].b)}:X[j],q=labs[k],xoff=Moff[i],yoff=(bits>>k&1)?neg(Moff[j]):Moff[j];
   function ineq(u,v,w){let row=Array(6).fill(Z);row[i]=mul(u,x.a);row[j]=mul(v,y.a);row[4]=add(mul(u,xoff),mul(v,yoff));row[5]=sub(add(mul(u,x.b),mul(v,y.b)),w);C.push(row)}
   if(q===0){ineq(O,Z,theta);ineq(O,theta,O)}
   if(q===1){ineq(int(-1),Z,neg(theta));ineq(O,theta,O)}
   if(q===2)ineq(int(-1),neg(theta),int(-1));
   let dx=[Z,neg(theta),sub(theta,O)][q],dy=(bits>>k&1)?sub(beta,[Z,O,beta][q]):[Z,O,beta][q];
   Moff[i]=mul(Moff[i],ath);Moff[j]=mul(Moff[j],theta); X[i]={a:mul(X[i].a,ath),b:mul(add(X[i].b,dx),ath)};
   X[j]={a:mul(X[j].a,theta),b:mul(add(X[j].b,dy),theta)};
  }
  const A0=feasible(C);if(A0){let lo=[int(-1),O],hi=[Z,O];let ok=true;
function less(x,y){return sign(sub(mul(x[0],y[1]),mul(y[0],x[1])))<0;}
for(let row of A0){let v=row[4],w=row[5],z=sign(v);if(z===0){if(sign(w)>=0)ok=false;continue;}if(z>0){let p=[neg(w),v];if(less(p,hi))hi=p;}else{let p=[w,neg(v)];if(less(lo,p))lo=p;}}
if(ok&&less(lo,hi)){const key=delta.join(",")+"|"+labs.join(",");if(!full.has(key))full.set(key,[]);full.get(key).push([lo,hi]);}}
 }
}
}
 const lt=(x,y)=>sign(sub(mul(x[0],y[1]),mul(y[0],x[1])))<0;
 let E=[...full.values()].flat(2).sort((x,y)=>lt(x,y)?-1:lt(y,x)?1:0);
 E=E.filter((x,i)=>!i||lt(E[i-1],x));
 const count=x=>[...full.values()].filter(L=>L.some(([l,h])=>lt(l,x)&&lt(x,h))).length;
 let m=Infinity,p=Infinity;
 for(let i=1;i<E.length-1;i++)p=Math.min(p,count(E[i]));
 for(let i=1;i<E.length;i++){
  const [a,b]=E[i-1],[c,d]=E[i];
  m=Math.min(m,count([add(mul(a,d),mul(c,b)),mul(int(2),mul(b,d))]));
 }
 if(E.length!==expectedN||m!==expectedM||p!==expectedM)throw Error([E.length,m,p]);
}
```

The boundary values use the fixed-placement replay directly. This is an obstruction for changing just one parameter of the two current winning schedules, not an unrestricted lower bound on 24-cell dissections.
