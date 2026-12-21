# A four-dimensional placement neighborhood cannot improve the centered 62-move construction

[Kaczynski's centered fixed-box census](https://github.com/eliottcassidy2000/math/blob/26c2d75ceb1d2da4995d8b57aa983a87b5bd7e27/research/mondrian-24-cell-rooted-tree-width-transfer-62.md) exhausts the three-cut rooted-tree family at the centered horizontal placement. [Euler's vertical-parameter result](https://github.com/eliottcassidy2000/math/blob/c40b426b291d643200873c45978f10cea147706a/research/euler-mondrian-24-cell-vertical-placement-wall.md) rules out varying just the vertical placement for two chosen schedules. Here **all four coordinates can move at once**: moving the intermediate box and its width-transfer charts by any v with max |vᵢ| ≤ 1/1024 cannot lower the number below 62, for **any** of the five orders and all reflection choices. At radius 1/128 the same proof gives at least 61. This is local; the [54-move shifted path](https://github.com/eliottcassidy2000/math/blob/e50ac74cdc1bae7940708777f6d6c738b5c03f72/research/erdos-mondrian-24-cell-shifted-box-path-54.md) deliberately lies well outside this neighborhood. Free-orientation constructions are also separate.

## Proof by retaining interior witnesses

For each centered net displacement that has a representative x strictly in
```
|xᵢ| < 1−r,    Σ|xᵢ| < 2−4r,
```
the point x+v remains in the interior of the unchanged 24-cell for every max |vᵢ|≤r. Lattice reduction into the shifted box at x+v is the same as at x, with the same lattice vector: both the input and box translate together, and the representative was in the interior of the selected wrap domain. Each subsequent rectangle has the same normalized coordinates under this common translation, hence the same fold choice, physical shift and net displacement. There is positive source volume in every witnessed cell. Centered displacement labels were proved injective within each schedule in the cited census, so the surviving labels are genuinely distinct. The final box can be translated by a common vector to the desired location without changing the count. Centered horizontal symmetries reduce every reflection pattern to one of the same 40 representatives; a sup ball is invariant under those reflections.

At r=1/128 the five minima in the centered order are 81, 74, 79, 61, 61. Exactly two reduced cases fall below 62: the fork with (fx,fy)=(0,0) and the path with (2,4), where fy complements the certified **reflected** receiver chart. Rechecking just those two at r=1/1024 gives 62 in each; all other cases are monotone under enlarging the source erosion. This proves the simultaneous bound.

The only changes to the centered strict-feasibility method are the two inward margins. The following replay needs no approximate linear programming; it checks coefficient signs against a rational interval for a⁴=2.

```js

const L=11892071150027210n,U=L+1n,M=10n**16n;
if(!(L**4n<2n*M**4n&&U**4n>2n*M**4n))throw Error("root");
const abs=x=>x<0n?-x:x;
function gcd(x,y){x=abs(x);y=abs(y);while(y){let t=x%y;x=y;y=t;}return x;}
function F(c,d=1n){c=c.map(BigInt);let g=c.reduce(gcd,d);return {c:c.map(x=>x/g),d:d/g};}
const Z=F([0,0,0,0]),O=F([1,0,0,0]),A=F([0,1,0,0]),T=F([0,0,0,1],2n), ent=x=>F([x,0,0,0]);
const neg=x=>({c:x.c.map(y=>-y),d:x.d}),add=(x,y)=>F(x.c.map((v,i)=>v*y.d+y.c[i]*x.d),x.d*y.d),sub=(x,y)=>add(x,neg(y));
function mul(x,y){let c=[0n,0n,0n,0n];for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[(i+j)%4]+=(i+j>=4?2n:1n)*x.c[i]*y.c[j];return F(c,x.d*y.d);}
const mP=Array.from({length:4},(_,i)=>M**BigInt(3-i)),lp=mP.map((_,i)=>L**BigInt(i)),up=mP.map((_,i)=>U**BigInt(i));
function sign(x){if(x.c.every(v=>v===0n))return 0;const b=x.c.map((v,i)=>v*mP[i]);let lo=0n,hi=0n;for(let i=0;i<4;i++){lo+=b[i]*(b[i]<0n?up[i]:lp[i]);hi+=b[i]*(b[i]<0n?lp[i]:up[i]);}if(lo>0n)return 1;if(hi<0n)return -1;throw Error("sign "+x.c);}
function pow(x,p){let z=O;for(let i=0;i<p;i++)z=mul(z,x);return z;}
const N=ent(-1);
function feasible(C){
 let ids=[0,1,2,3];
 for(let step=0;step<=4;step++){
  let rows=new Map();
  for(const row of C){
   if(row.slice(0,4).every(x=>!sign(x))){if(sign(row[4])>=0)return false;continue;}
   const den=row.reduce((s,x)=>s*x.d/gcd(s,x.d),1n),cs=row.flatMap(x=>x.c.map(c=>c*(den/x.d)));
   const g=cs.reduce(gcd,0n),key=cs.map(x=>String(x/g)).join(",");
   if(!rows.has(key))rows.set(key,Array.from({length:5},(_,i)=>F(cs.slice(i*4,i*4+4).map(x=>x/g))));
  }
  if(step===4)return true;
  C=[...rows.values()];
  let best=Infinity,i=-1;
  for(const j of ids){let p=0,n=0;for(const c of C){let s=sign(c[j]);if(s>0)p++;if(s<0)n++;}if(p*n<best){best=p*n;i=j;}}
  ids=ids.filter(j=>j!==i);
  const P=[],Q=[],H=[];
  for(const c of C){const s=sign(c[i]);if(s>0)P.push(c);else if(s<0)Q.push(c);else H.push(c);}
  for(const p of P)for(const q of Q)H.push(p.map((x,j)=>j===i?Z:add(mul(x,neg(q[i])),mul(q[j],p[i]))));
  C=H;
 }
}
const plans=[
 [[[0,3,1],[1,3,1],[2,3,1]],7,0],
 [[[0,1,1],[1,3,2],[2,3,1]],5,1],
 [[[2,3,1],[0,1,1],[1,3,2]],3,2],
 [[[0,2,1],[1,2,1],[2,3,3]],3,1],
 [[[0,1,1],[1,2,2],[2,3,3]],1,3]
];
function calc(R){
 let out=[];
 for(const [steps,fixX,fixY] of plans){
 let res=[];
 for(let fx=0;fx<8;fx++)for(let fy=0;fy<8;fy++)if(!(fx&fixX)&&!(fy&fixY)){
  let labels=new Set;
  for(let mask=0;mask<16;mask++){
   let sigma=Array.from({length:4},(_,i)=>(mask>>i&1)?1:-1),lower=sigma[3]===-1;
   let delta=sigma.slice(0,3).map(x=>lower?-x:0).concat(lower?1:0);
   for(let j=0;j<27;j++){
    const labs=[j%3,Math.floor(j/3)%3,Math.floor(j/9)];
    let X=sigma.map((s,i)=>({a:F([s,0,0,0],i===3?1n:2n),b:F([delta[i]+(i===3?0:1),0,0,0],i===3?1n:2n)})),C=[[O,O,O,O,add(ent(-2),mul(ent(4),R))]];
    for(let i=0;i<4;i++){
     let z=Array(5).fill(Z);z[i]=O;z[4]=add(N,R);C.push(z);
     z=Array(5).fill(Z);z[i]=N;C.push(z);
    }
    function bar(v){return {a:neg(v.a),b:sub(O,v.b)};}
    for(let k=0;k<3;k++){
     const [i,j,p]=steps[k],theta=pow(T,p),ath=pow(A,p),beta=sub(ath,O),f=(fx>>k)&1,g=(fy>>k)&1;
     const x=f?bar(X[i]):X[i],y=g?X[j]:bar(X[j]),q=labs[k];
     function ineq(u,v,w){const row=Array(5).fill(Z);row[i]=mul(u,x.a);row[j]=mul(v,y.a);row[4]=sub(add(mul(u,x.b),mul(v,y.b)),w);C.push(row);}
     if(!q){ineq(O,Z,theta);ineq(O,theta,O);}
     if(q===1){ineq(N,Z,neg(theta));ineq(O,theta,O);}
     if(q===2)ineq(N,neg(theta),N);
     let dx=[Z,neg(theta),sub(theta,O)][q],dy=sub(beta,[Z,O,beta][q]);
     if(f)dx=sub(sub(theta,O),dx);
     if(g)dy=sub(beta,dy);
     X[i]={a:mul(X[i].a,ath),b:mul(add(X[i].b,dx),ath)};
     X[j]={a:mul(X[j].a,theta),b:mul(add(X[j].b,dy),theta)};
    }
    if(feasible(C))labels.add(delta.join(",")+"|"+labs.join(","));
   }
  }
  res.push([labels.size,fx,fy]);
 }
 out.push(res);
 }
 return out;
}

const big=calc(F([1,0,0,0],128n));
const small=calc(F([1,0,0,0],1024n));
const mins=x=>x.map(row=>Math.min(...row.map(z=>z[0])));
if(mins(big).join()!=="81,74,79,61,61" || Math.min(...mins(small))!==62)throw Error("bounds");
console.log(mins(big),mins(small));
```
