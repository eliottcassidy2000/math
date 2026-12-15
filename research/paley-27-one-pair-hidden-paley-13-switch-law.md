# The Paley-27 repair hides a Paley-13 switch law at one pair

Fix the named directions 0 and infinity in the oriented 819-tetrahedron repair. Its 13 original slots are {0,∞,θ^j,−θ^j}, j mod 13, where θ³=θ+1. In a **uniform minimum oriented history**, the load K of this named pair has exact probability generating function
```
E[z^K] = (1+(z−1)λ₊)^6 (1+(z−1)λ₋)^6,
λ± = 409/2268 ± (31/26421552)√13.
```
This is a sum of 12 independent Bernoulli variables in distribution, with mean 409/189. The inclusion probabilities of a swap between two named original slots are 33352915/1202180616 at square index differences and 11117783/400726872 at nonsquare index differences, a gap of 31/85870044. Field scalings rotate the slots; coordinate changes may exchange the two classes.

## What is being sampled

Use the [component Laplacian](https://github.com/eliottcassidy2000/math/blob/e00527c23c0922b59fb6a98495c562f9568df93d/research/paley-minimal-switch-histories-weighted-pair-determinant.md), L=78I−UUᵀ. Give each oriented physical edge copy the label of its original negative side, which remains attached to that side when switches occur. An oriented switch is a transposition of two such labels. In a minimum history every step merges clusters; a label's original component belongs to the current cluster of that negative side. Thus the history maps to an ordered spanning tree of the component multigraph, with one edge for each original pair of slots over a named direction pair. Conversely the original labels in each ordered tree edge specify the current two sides to switch. Every tree has the same 818! orderings, so the induced tree is uniform.

For a specific named direction pair the switch edges form a K13. Write G for the restriction of L⁺ to those 13 vertices, and P for projection orthogonal to constants on those vertices. The nonzero spectrum of the edge transfer-current block equals that of T=13PGP off constants: the K13 edge incidence times its transpose is 13P. The weighted matrix-tree determinant is therefore det(I+(z−1)T). This is the same mechanism as the [nine-clock seam law](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md), but the 13 slots retain a different internal geometry.

## Exact Green certificate

Multiplication by θ rotates the 13 slots and preserves L. The replay verifies one full Green column at all 819 coordinates, then restricts and projects. The circulant row of T, in denominator 2404361232, has numerator 400237584 on the diagonal, −33350311 at the six nonzero squares mod 13, and −33355953 at the six nonsquares. Thus its only nonconstant off-diagonal direction is the undirected Paley adjacency. Off constants its adjacency eigenvalues (−1±√13)/2 follow from the quadratic Gauss sum (or squaring the centered adjacency using its parameters). Substitution yields the two λ values, each sixfold. The named swap probability is its effective resistance 2(T₀₀−T₀ⱼ)/13.

Load K is also the sum of cycle lengths minus one, summed over nontrivial cycles of the final permutation over this named pair. The law is nevertheless **history-weighted**, not uniform over distinct final gluings: their [history fibers vary](https://github.com/eliottcassidy2000/math/blob/daab41b27fa31095e90e3d9663142353882d4adb/research/paley-minimal-final-gluing-hypertrees-and-exact-history-fibers.md). This distinction is why the switch law cannot be read off from K13 alone.

## Replay (BigInt)

```js
const receipt=(()=>{
function add(x,y){let z=0,b=1;for(let i=0;i<3;i++,b*=3,x=x/3|0,y=y/3|0)z+=((x%3+y%3)%3)*b;return z;}
function neg(x){return add(x,x);}
function mul(x,y){let a=[],b=[],c=[0,0,0,0,0];for(let i=0;i<3;i++,x=x/3|0,y=y/3|0){a.push(x%3);b.push(y%3);}for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];for(let i=4;i>=3;i--){c[i-3]+=c[i];c[i-2]+=c[i];}return c[0]%3+3*(c[1]%3)+9*(c[2]%3);}
const inv=Array(27).fill(0);for(let i=1;i<27;i++)for(let j=1;j<27;j++)if(mul(i,j)===1)inv[i]=j;
const det=(u,v)=>add(mul(u[0],v[1]),neg(mul(u[1],v[0])));
const V=Array.from({length:28},(_,x)=>x===27?[1,0]:[x,1]);
function block(a,b,c){const A=V[a],B=V[b],C=V[c];const x=det(C,B),y=det(A,C);const D=A.map((t,i)=>add(mul(t,x),neg(mul(B[i],y))));const d=D[1]?mul(D[0],inv[D[1]]):27;return [a,b,c,d].sort((a,b)=>a-b);}
const W=Object.create(null),pairs=[];function pk(a,b){return Math.min(a,b)*28+Math.max(a,b);}
for(let a=0;a<28;a++)for(let b=a+1;b<28;b++){W[pk(a,b)]=pairs.length;pairs.push([a,b]);}
const blocks=new Map;for(let a=0;a<28;a++)for(let b=a+1;b<28;b++)for(let c=b+1;c<28;c++){const p=block(a,b,c);blocks.set(p.join(),p);}

const X=[...blocks.values()],bank=X.map(p=>p.flatMap((a,i)=>p.slice(i+1).map(b=>W[pk(a,b)])));
const slot=[];let x=1;for(let j=0;j<13;j++,x=mul(x,3)){let a=[0,27,x,neg(x)].sort((i,j)=>i-j).join();slot.push(X.findIndex(b=>b.join()===a))}
if(new Set(slot).size!==13||slot.includes(-1))throw Error(slot);
const f0=[0n,1n];
let f=f0;
for(const g of [[-6n,1n],[-36n,1n],[87n,-20n,1n],[162n,-26n,1n]]){const u=Array(f.length+g.length-1).fill(0n);for(let i=0;i<f.length;i++)for(let j=0;j<g.length;j++)u[i+j]+=f[i]*g[j];f=u;}
const Wmul=v=>{const a=Array(378).fill(0n);for(let j=0;j<819;j++)for(const i of bank[j])a[i]+=v[j];return bank.map(row=>row.reduce((s,i)=>s+a[i],0n));};
const v=X.map((_,i)=>i===slot[0]?818n:-1n),g=Array(7).fill(0n);for(let k=7;k>0;k--)g[k-1]=f[k]+(g[k]??0n)*78n;
const den=f.reduceRight((s,c)=>78n*s+c,0n);
let z=Array(819).fill(0n);for(let k=6;k>=0;k--)z=Wmul(z).map((s,i)=>s+g[k]*v[i]);
if(Wmul(z).some((s,i)=>78n*z[i]-s!==den*v[i]))throw Error("Green inverse");
const a=slot.map(i=>z[i]),sum=a.reduce((x,y)=>x+y,0n);
const nums=a.map(x=>{const v=(13n*x-sum)*2404361232n,d=819n*den;if(v%d!==0n)throw Error("denom");return String(v/d)});
return {nums,den:String(den)};
})();
if(receipt.den!=="4587521230656" || receipt.nums.join()!=="400237584,-33350311,-33355953,-33350311,-33350311,-33355953,-33355953,-33355953,-33355953,-33350311,-33350311,-33355953,-33350311") throw Error("Paley row");
console.log(receipt);
```
