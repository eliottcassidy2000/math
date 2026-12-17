# The free-terminal Mondrian fibers plateau at 2^85

Keep the labeled 24-tile width/half-height chart, four odd widths and six odd half-heights, both source coordinates zero, both terminal coordinates free, and each tile area congruent to 4,435,200 modulo (2^k). Start with [Shannon's unique valuation word at bit 11](https://github.com/eliottcassidy2000/math/blob/b2525b06ecd7ef19648984f3668d4447fe7b767a/research/mondrian-24-free-terminal-complete-eleventh-bit-census.md) and [the all-depth terminal image and uniform fibers](https://github.com/eliottcassidy2000/math/blob/1cd12669b4d93f61f6da66ff05abbd0e0d590cc9/research/mondrian-24-free-terminal-all-depth-image-and-uniform-fibers.md).

**Result.** The exact number of assignments per allowed terminal pair is (2^{83}) at (k=11), (2^{84}) at (k=12), and **(2^{85}) at every (k\ge13)**. The total number at (k\ge13) is (2^{k+84}). Over the 2-adic integers, every exact solution in this parity sector is the published chart up to multiplication on one axis by an odd unit and on the other axis by its inverse. This is a statement about the formal coordinate chart, with no positivity assumption or claim about other diagrams.

## Normalization and finite count

Put (n=k-9). On each axis take a maximum-weight spanning tree, with edge valuations as weights. On the cut of a tree edge of valuation (v), varying its potential by (2^{v+1}t) preserves all edge valuations: no edge crossing the cut has weight exceeding (v). These cuts give independent tree coordinates for all assignments with the known valuation word, by comparing differences on the tree to the published assignment.

After dividing each tile's width and half-height by its authentic powers of two, the normalized sides are (X_i+2a_i(t)) and (Y_i+2b_i(t)), where (a_i,b_i) are integer linear forms on the 25 tree variables. Then the area condition is just

$
 F_i(t)=Y_i a_i(t)+X_i b_i(t)+2a_i(t)b_i(t)=0\pmod {2^n}.
$
Tree variables beyond this (n)-bit precision give an additional (2^{80}) assignments: the sum of (8-v) over both trees is 80.

Tile 11 has odd width. Fix that width to the published value mod (2^{n+1}) by requiring (a_{11}(t)=0\pmod{2^n}). This is a gauge normalization, not an extra physical constraint. Unit scaling acts freely and transitively on the possible values of that odd width mod (2^{n+1}), so undoing the condition multiplies the count by (2^n). Scaling and inverse scaling preserve both the valuation-word chart and the exact area congruences.

The gauged system has 25 equations in 25 variables. Its Jacobian mod 2 is constant, of rank 17. Lifting a solution mod (2^j) to mod (2^{j+1}) solves one binary system using that fixed matrix; a soluble right-hand side gives (2^8) lifts. Exact replay gives the following counts:
| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Gauged solutions | 256 | 2048 | 4096 | 8192 | 8192 | 8192 | 8192 | 8192 |
Crucially **every solution at (n=8) is zero modulo 16**, even though at (n=7) another class modulo 16 is still present. Observing the equal counts alone would not prove a plateau.

## Why the count never changes again

Let (J=DF(0)), including the gauge row. Its Smith valuations are 17 zeros, five ones, two twos, and one four. Their sum is 13 and (J^{-1}) loses at most four bits. On the ball (16\mathbb Z_2^{25}), write (F(t)=J(t+J^{-1}R(t))) with (R) the quadratic remainder. Since each quadratic coefficient is even and each coordinate in the ball is divisible by 16, (J^{-1}R) is 2-adically strictly contracting there: a difference of inputs of valuation (m\ge4) gives an output difference of valuation at least (m+1). It maps the ball into itself. Hence (t\mapsto t+J^{-1}R(t)) is an isometric bijection of the ball and of each of its finite reductions, by fixed-point iteration.

Every solution at (n\ge8) lies in this ball by reduction. The linear kernel of (J) mod (2^n) also lies there: the largest Smith valuation is four. This kernel has exactly (2^{13}) elements, and over the 2-adic integers it is trivial. Thus the gauged count is exactly (2^{13}) at every (n\ge4), and the exact 2-adic gauged root is (t=0). Combining (2^{13}\cdot2^n\cdot2^{80}) and the known (2^{k-1}) uniformly populated terminal pairs gives (2^{85}) assignments per pair. The small counts use the same formula with the respective gauged counts from the table.

The separation between congruence propagation and genuine uniqueness is the same one highlighted in [anchored residue guards](https://github.com/eliottcassidy2000/abstract-structures/blob/2c0fe07a85fe564c832aaa145d60635bcd570f44/abstract-concepts/contact-inequalities-as-dirichlet-residue-guards.md). Here the geometric inequalities are replaced by a finite ball filter and an exact inverse on that ball.

## Integer replay

~~~js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];

const E=[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]]], N=[14,13];
function tree(E,n,k){
 const p=Array.from({length:n},(_,i)=>i),root=x=>p[x]===x?x:p[x]=root(p[x]),T=[];
 for(let j of k.map((_,i)=>i).sort((a,b)=>k[b]-k[a])){let [u,v]=E[j],a=root(u),b=root(v);if(a===b)continue;p[a]=b;T.push(j);}
 let ans=[];for(let j of T){const reached=new Set([0]),q=[0];for(let i=0;i<q.length;i++)for(let e of T)if(j!==e&&E[e].includes(q[i])){let s=E[e].find(x=>x!==q[i]);if(!reached.has(s)){reached.add(s);q.push(s);}}
 ans.push([k[j],Array.from({length:n},(_,i)=>reached.has(i)?0:1<<k[j])]);}return ans;}

const vv=n=>31-Math.clz32(n&-n);const wz=V.map(([a,b])=>vv(b-a)),hz=wz.map(w=>8-w);
const T=[tree(E[0],N[0],wz),tree(E[1],N[1],hz)];
const A=E[0].map(([a,b],i)=>T[0].map(([v,z],j)=>[j,(z[b]-z[a])/(1<<wz[i])]).filter(([j,v])=>v)),B=E[1].map(([a,b],i)=>T[1].map(([v,z],j)=>[13+j,(z[b]-z[a])/(1<<hz[i])]).filter(([j,v])=>v));
const X=V.map(([a,b],i)=>(b-a)/(1<<wz[i])),Y=H.map(([a,b],i)=>(b-a)/(2<<hz[i])),C=4435200>>8;
const D=[...A.map((a,i)=>a.concat(B[i])),A[10]];
const masks=D.map(d=>d.reduce((s,[j,v])=>s^((v&1)<<j),0));
const aug=masks.map((v,i)=>[v,1<<i]);let r=0;const pivot=[];for(let j=0;j<25;j++){let i=aug.findIndex((z,i)=>i>=r&&(z[0]>>j&1));if(i<0)continue;[aug[r],aug[i]]=[aug[i],aug[r]];for(let l=0;l<25;l++)if(l!==r&&(aug[l][0]>>j&1)){aug[l][0]^=aug[r][0];aug[l][1]^=aug[r][1];}pivot.push(j);r++;}
const rhs=h=>{let z=0;for(;h;h&=h-1)z^=1;return z};
function find(b){if(aug.slice(r).some(a=>rhs(b&a[1])))return null;return pivot.reduce((s,v,i)=>s|(rhs(aug[i][1]&b)<<v),0);}
let ns=[0];for(let j=0;j<25;j++)if(!pivot.includes(j)){const b=masks.reduce((s,v,i)=>s|((v>>j&1)<<i),0),p=find(b)|(1<<j);ns=ns.concat(ns.map(v=>v^p));}
function f(t,n){const dx=a=>a.reduce((s,[j,v])=>s+v*t[j],0);let b=0;for(let i=0;i<24;i++){let a=dx(A[i]),d=dx(B[i]),z=X[i]*d+Y[i]*a+2*a*d;if(z>>n&1)b|=1<<i;}if(dx(A[10])>>n&1)b|=1<<24;return b;}
const shift=(t,z,n)=>t.map((v,i)=>v+((z>>i&1)<<n));

function actual(k){let arr=[new Array(25).fill(0)];for(let n=0;n<k;n++){const dest=[];for(const t of arr){const q=find(f(t,n));if(q!==null)for(const m of ns)dest.push(shift(t,q^m,n));}arr=dest;}return arr;}
function smith(t, bits=10){const dx=a=>a.reduce((s,[j,v])=>s+v*t[j],0), q=(1<<bits)-1;const J=A.map((a,i)=>{let row=new Array(25).fill(0),x=X[i]+2*dx(a),y=Y[i]+2*dx(B[i]);a.forEach(([j,v])=>row[j]=v*y&q);B[i].forEach(([j,v])=>row[j]=v*x&q);return row});const last=new Array(25).fill(0);A[10].forEach(([j,v])=>last[j]=v&q);J.push(last);const v2=x=>x?31-Math.clz32(x&-x):Infinity,D=[];
for(let d=0;d<25;d++){let w=bits,pi=-1,pj=-1;for(let i=d;i<25;i++)for(let j=d;j<25;j++){const z=v2(J[i][j]);if(z<w){pi=i;pj=j;w=z;}}
if(pi<0)return D.concat(new Array(25-d).fill(bits));[J[d],J[pi]]=[J[pi],J[d]];for(let i=d;i<25;i++)[J[i][d],J[i][pj]]=[J[i][pj],J[i][d]];let u=J[d][d]>>w;for(let i=d+1;i<25;i++){const v=J[i][d]>>w;for(let j=d+1;j<25;j++)J[i][j]=(u*J[i][j]-v*J[d][j])&q;}D.push(w);}
return D}


const sizes=[1,2,3,4,5,6,7,8].map(n=>actual(n).length);
if(sizes.join()!=='256,2048,4096,8192,8192,8192,8192,8192')throw Error('counts');
const last=actual(8);
if(last.some(t=>t.some(x=>x&15)))throw Error('escaped the 16-adic ball');
const diag=smith(new Array(25).fill(0));
if(diag.join()!==[...new Array(17).fill(0),1,1,1,1,1,2,2,4].join())
 throw Error('Smith exponents');
if(T.flat().reduce((s,[v])=>s+8-v,0)!==80)throw Error('free high bits');
~~~
