# Two diagonal receiving axes cut the unchanged 24-cell into a tesseract in 45 moves

The [62-move rooted-tree optimum](https://github.com/eliottcassidy2000/math/commit/26c2d75ceb1d2da4995d8b57aa983a87b5bd7e27) fixes the nine-shift wrap to widths (2,2,2,1). Change the wrap instead of the schedule. Rotate just the last coordinate pair by 45 degrees, and use widths **(2,2,√2,√2)**. Two disjoint three-move rectangle transfers now suffice. Exact feasibility leaves **45 distinct net translations across 71 positive-volume cells**. The source is the unchanged 24-cell, the target is a rotated regular tesseract, and every piece is moved by translation only. This lowers the upper bound from 62 to 45 for free orientation and gives a 9–45 bracket for this rational-axis orientation by the [projected-flag lower bound](https://github.com/eliottcassidy2000/math/commit/2f8e7af23ba41e989b1b7b5169720343d0c511d5). It does not improve the upper bound for the originally aligned orientation.

## Ten initial wrap moves, but only two rectangle transfers

Let P={|x_i|≤1, Σ|x_i|≤2} be the 24-cell, a Voronoi fundamental domain of L=2Z^4 ∪ ((1,1,1,1)+2Z^4) as in the [nine-move wrap](https://github.com/eliottcassidy2000/math/blob/26c2d75ceb1d2da4995d8b57aa983a87b5bd7e27/research/euler-mondrian-24-cell-nine-wrap-box-construction.md). Write a=(x₂+x₃)/2 and b=(x₂−x₃)/2 in zero-based coordinates, so the orthonormal last two coordinates are √2a and √2b. The source conditions are exactly
```
|x₀|,|x₁| ≤ 1,    |a|+|b| ≤ 1,
|x₀|+|x₁|+2|a| ≤ 2,    |x₀|+|x₁|+2|b| ≤ 2.
```
The new box is [−1,1]²×[0,1]² in (x₀,x₁,a,b). In original coordinates a move by (d_a,d_b) in the last two normalized coordinates shifts (x₂,x₃) by (d_a+d_b,d_a−d_b). Membership in L requires that both first coordinates have that same parity. Reduce a and b separately to [0,1); then choose the first two moves to be zero if d_a+d_b is even, or minus the sign of their respective coordinates if it is odd. This gives one initial move for each of (d_a,d_b)=(0,0),(1,1), and four for each of (1,0),(0,1): ten. The same parity reduction for any point of space shows the box is a fundamental domain. Thus the reduced pieces cover it exactly without positive-volume overlaps.

For each of the pairs (x₀,a) and (x₁,b), apply the [three-move primitive](https://github.com/eliottcassidy2000/math/blob/26c2d75ceb1d2da4995d8b57aa983a87b5bd7e27/research/mondrian-three-translation-rectangle-and-24-cell-82-net-shifts.md) at θ=2^(−1/4), shrinking width 2 and growing width √2. Reflect only the receiver in the first pair. The second stage is on disjoint coordinates and therefore independent of the first. The four output widths are all 2θ. This is still a literal dissection, not a recharting that deforms any piece.

## Exact certificate

Each source sign chamber and initial move leaves a linear system in the four absolute coordinates, over Q(2^(1/4)). The three labels of each rectangle create two independent blocks of additional inequalities. Fourier–Motzkin checks strict feasibility, then the replay deduplicates the actual net translations in orthonormal coordinates. Both the label count and shift count are 45. Among the four receiver-reflection choices with this fixed uncentered wrap, the counts are 49,45,45,49. Independent donor signs just conjugate the geometry by a source and box symmetry. This comparison makes no claim about other placements or any unrestricted optimum.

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

const two=int(2),half=F([1,0,0,0],2n),rs=mul(A,A);
function feasible(C){
 let ids=[0,1,2,3];
 while(ids.length){let best=Infinity,i=-1;
  for(const j of ids){let p=0,n=0;for(const c of C){const s=sign(c[j]);if(s>0)p++;if(s<0)n++;}if(p*n<best){best=p*n;i=j;}}
  ids=ids.filter(j=>j!==i);let P=[],N=[],U=[];
  for(const c of C){const s=sign(c[i]);if(s>0)P.push(c);else if(s<0)N.push(c);else U.push(c);}
  for(const p of P)for(const n of N)U.push(p.map((x,j)=>j===i?Z:add(mul(x,neg(n[i])),mul(n[j],p[i]))));
  const seen=new Map;
  for(const row of U){
   if(row.slice(0,4).every(x=>!sign(x))){if(sign(row[4])>=0)return false;continue;}
   const den=row.reduce((s,x)=>s*x.d/gcd(s,x.d),1n),v=row.flatMap(x=>x.c.map(c=>c*(den/x.d))),g=v.reduce((s,x)=>gcd(s,x),0n),key=v.map(x=>String(x/g)).join(",");
   if(!seen.has(key))seen.set(key,Array.from({length:5},(_,i)=>F(v.slice(i*4,i*4+4).map(x=>x/g))));
  }
  C=[...seen.values()];
 }return true;
}
const blank=()=>{const z=Array(5).fill(Z);return z};
function route(ca,cb,flips){
 const offs=[ca,cb],seen=new Map;let cells=0,labels=new Set;
 for(let mask=0;mask<16;mask++)for(let da=-1;da<=1;da++)for(let db=-1;db<=1;db++){
  const s=Array.from({length:4},(_,i)=>int(mask>>i&1?1:-1)),dd=[da,db],odd=(da+db)&1;
  const delta=[odd?neg(s[0]):Z,odd?neg(s[1]):Z,int(da),int(db)];
  const C0=[[Z,Z,O,O,int(-1)],[O,O,two,Z,int(-2)],[O,O,Z,two,int(-2)]];
  for(let i=0;i<4;i++){const z=blank();z[i]=neg(O);C0.push(z);if(i<2){const y=blank();y[i]=O;y[4]=neg(O);C0.push(y);}}
  for(let j=0;j<2;j++){let z=blank();z[j+2]=s[j+2];z[4]=sub(sub(int(dd[j]),offs[j]),O);C0.push(z);z=blank();z[j+2]=neg(s[j+2]);z[4]=sub(offs[j],int(dd[j]));C0.push(z);}
  if(!feasible(C0))continue;
  for(let a=0;a<3;a++)for(let b=0;b<3;b++){
   const C=C0.slice(),r=[a,b],moves=[delta[0],delta[1],mul(rs,delta[2]),mul(rs,delta[3])];
   for(let j=0;j<2;j++){
    const q=r[j],i=j+2,fx=(flips>>j)&1,fy=(flips>>(2+j))&1;
    let xa=mul(s[j],half),xb=mul(add(O,delta[j]),half),ya=s[i],yb=sub(delta[i],offs[j]);
    if(fx){xa=neg(xa);xb=sub(O,xb);}if(fy){ya=neg(ya);yb=sub(O,yb);}
    const ineq=(u,v,w)=>{let z=blank();z[j]=mul(u,xa);z[i]=mul(v,ya);z[4]=sub(add(mul(u,xb),mul(v,yb)),w);C.push(z);};
    if(q===0){ineq(O,Z,T);ineq(O,T,O);}
    if(q===1){ineq(neg(O),Z,neg(T));ineq(O,T,O);}
    if(q===2)ineq(neg(O),neg(T),neg(O));
    let dx=[Z,neg(T),sub(T,O)][q],dy=[Z,O,beta][q];
    if(fx)dx=sub(sub(T,O),dx);if(fy)dy=sub(beta,dy);
    moves[j]=add(moves[j],mul(two,dx));moves[i]=add(moves[i],mul(rs,dy));
   }
   if(feasible(C)){cells++;labels.add(delta.map(v=>v.c[0].toString()).join(',')+'|'+r.join(','));
    const key=moves.map(v=>v.c.map(String).join(',')+'/'+String(v.d)).join('|');seen.set(key,moves);}
  }
 }
 return {moves:seen.size,labels:labels.size,cells,flips};
}

const ans=route(Z,Z,4);
if(ans.moves!==45||ans.labels!==45||ans.cells!==71)throw Error(JSON.stringify(ans));
console.log(ans);
```

The trade-off is concrete: one extra initial wrap label buys one fewer rectangle correction. The rotated two-pair chart is the geometry responsible for the improvement, not a different traversal of the old rooted tree.
