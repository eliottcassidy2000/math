# Three independent payer pools in one unrestricted tensor boundary

The [unrestricted unequal two-payer construction](https://github.com/eliottcassidy2000/math/commit/fae6bb6e700e27584531e3ab5ebd69294de28ed7) extends to **three** arbitrary pool sizes, without barring any triangles. Use a shared three-axis seam, one fresh private axis per arm, and three disjoint seam lines. The resulting minimum-fill graph at three replacements is the Cartesian product of the three stars. In particular the abstract [three-star 25-torsion example](https://github.com/eliottcassidy2000/math/commit/257680ae18f90789929eb3ae448d2702018cf56c) has a literal realization: **66 boundary flags on 20 axes, minimum size 36, 125 fills**, and exactly two cyclic factors of order 25 in the 5-part of the exchange graph.

## The three seam bills cannot substitute for one another

Index a seam point by `(x,y,z)` with ternary coordinates. Take X₀, X₁, X₂ to be the x-lines at `(y,z)=(0,0),(1,1),(2,2)`. Their XOR is their disjoint nine-point union. A fill of this mask by at most three seam triangles must use exactly three and cover all nine points without overlaps. The only coordinate lines contained in that union are X₀, X₁, X₂ themselves. This forces the actual three bills, not just three units of seam cost.

## One payment per suitable arm

For each seam line pick its first two x-sites Pᵢ, and make kᵢ payer arms, each placing those two points in both nonzero slices of its own private axis. If an arm instead takes the vertical triangle set T, its baseline is |P| and its cost above that baseline is at least
```
|T| + 2 e − |P|,   e = minimum seam length for P XOR T.
```
Every seam line has zero tensor. Since P is a singleton or a pair of distinct nonzero pure tensors, its tensor is nonzero. Therefore any feasible T is nonempty. If e≥2 the surcharge is at least 2e−1>e. For e=1 the surcharge is at least one, and equality is possible only when P consists of two points on the very seam line used. That unique mode replaces two vertical triangles by the third vertical triangle and two copies of the shared-axis line, one in each nonzero slice. For e=0 the zero-surcharge mode is uniquely T=P.

The short offers of the payer arms may not yet XOR to the nine-point deficit. In each of the three lines add neutral returns at the remaining one or three sites. A neutral can be a singleton or a pair from two different lines: that pair is noncollinear, so it never pays cheaply. The neutral offers, together with the payer short offers, now give exactly the nine required seam points. All arm exterior flags are literal points, no restrictions are imposed on the triangle library.

Let L be the sum of arm floors. Paying all three bills on the grid gives L+3. The [three-unit ambient locality theorem](https://github.com/eliottcassidy2000/math/commit/dbf2aac92c308a813321d0ec3f7d216ce34141a5) makes every ambient minimum through that bound chart-local. In any such local filling, represent each arm change by its cheapest seam chain and append the grid lines. Their XOR is the nine-point deficit, so their total length is at least three. The surcharge bounds therefore force cost L+3 and equality in every arm. Exactly one supplier pays each of the three bills, and any choice of suppliers works.

## Literal graph and the 5-adic example

For each coordinate, changing grid payer to private payer costs three replacements; changing between private payers costs five. Different bills change disjoint triangle sets, so these costs add. Hence at budget three the graph is the product Sₖ₀ □ Sₖ₁ □ Sₖ₂, including zero-size pools; at budget five each factor becomes complete.

For k₀=k₁=k₂=4 pair the neutral sites with indices `(0,12),(1,24),(2,13),(14,25)`, leaving 26 as a singleton, where the seam index is x+3y+9z. This uses twelve payer axes, five neutral axes and three seam axes. The Laplacian eigenvalues of S₄ are 0, 1 and 5, so every nonzero eigenvalue of its threefold Cartesian product divisible by 5 is divisible only once. Yet exact elimination modulo 125 of the 124-square grounded Laplacian gives two factors of order 25, as predicted by the abstract critical group. No absolute shtuka or Gilbreath height cutoff is asserted. The arm argument works for more bills if a longer locality theorem is available, but the proof here uses only L+3.

## Archive connections

- [Heisenberg tournament depths](https://github.com/eliottcassidy2000/math/commit/2ac60ea0377dd01383e9437dd98bccf3e0c972dd) suggested making the active coordinate part of the mark. Here an arm can pay for just its own coordinate line at the efficient rate.
- [Hamilton domino choices](https://github.com/eliottcassidy2000/math/commit/572f77c1d54389eb784004e948771c786287a2cf) suggested first pinning down the actual cheapest completion, rather than treating a lower bound on the number of bills as a full classification. The nine disjoint points force the three lines.
- [Path-cover Hermite towers](https://github.com/eliottcassidy2000/math/commit/3a0614aaf9b712a354566593306c31a85afc20ad) suggested recording the complete product of independent local choices before reading a new invariant. Here the product is exact on literal triangle differences, and the modular read still has an extra digit.

## Exact replay

```js

const pop=m=>{let n=0;for(;m;m&=m-1)n++;return n;};
const I=Array.from({length:27},(_,i)=>i), axes=[1,3,9], G=[];
for(const s of axes)for(const p of I)if(Math.floor(p/s)%3===0)G.push((1<<p)|(1<<(p+s))|(1<<(p+2*s)));
const specs=new Map;
function register(m,C,start){
 if(!specs.has(m))specs.set(m,[C]);else if(specs.get(m)[0].length>C.length)specs.set(m,[C]);else if(specs.get(m)[0].length===C.length)specs.get(m).push(C);
 if(C.length===3)return;
 for(let i=start;i<G.length;i++)register(m^G[i],[...C,i],i+1);
}
register(0,[],0);
const slots=[[0,1,2],[12,13,14],[24,25,26]], pack=S=>S.reduce((m,i)=>m|(1<<i),0);
const X=slots.map(pack),deficit=X.reduce((m,x)=>m^x,0), Xi=X.map(x=>G.indexOf(x));
if(JSON.stringify(specs.get(deficit))!==JSON.stringify([Xi]))throw Error("unique seam cover");
function local(P,i){
 const out=[];for(const [E,L] of specs){
  const T=P^E,cost=pop(T)+2*L[0].length-pop(P);if(cost>3)continue;
  for(const A of L)for(const B of L){
   const names=I.filter(j=>T>>j&1).map(j=>[i,0,j].join()).concat(A.map(j=>[i,1,j].join()),B.map(j=>[i,2,j].join()));
   out.push([cost,T,names]);
  }
 }
 return out;
}
function run(K){
 const arms=[], P=slots.map(S=>pack(S.slice(0,2))), R=slots.map((S,j)=>K[j]%2?S.slice(2):S.slice());
 for(let j=0;j<3;j++)for(let n=1;n<=K[j];n++)arms.push([P[j],j,n]);
 R.sort((a,b)=>b.length-a.length);
 while(R[0].length){
  const a=R[0].shift(), b=R[1].shift();arms.push([pack(b===undefined?[a]:[a,b]),-1,0]);R.sort((a,b)=>b.length-a.length);
 }
 const L=arms.reduce((s,r)=>s+pop(r[0]),0), menus=arms.map(([P],i)=>local(P,i));
 const fills=[],payers=[];
 function walk(j,c,T,lines,V){
  if(j===arms.length){
   for(const s of specs.get(T)??[])if(c+s.length<=3){
    if(c+s.length!==3)throw Error("below minimum");
    fills.push(new Set([...lines,...s.map(t=>"seam,"+t)]));payers.push(V);
   }return;
  }
  for(const [d,U,ids] of menus[j])if(c+d<=3){
   const W=V.slice(),[P,b,k]=arms[j];if(b>=0&&d===1){W[b]=W[b]===0?k:-1;}
   walk(j+1,c+d,T^U,[...lines,...ids],W);
  }
 }
 walk(0,0,0,[],[0,0,0]);
 if(payers.some(P=>P.includes(-1))||fills.length!==K.reduce((x,k)=>x*(k+1),1)||new Set(payers.map(p=>p.join())).size!==fills.length)throw Error("fill count");
 const M=payers.map((v,i)=>payers.map((w,j)=>{
  const c=[...fills[i]].filter(f=>!fills[j].has(f)).length;
  const dist=v.reduce((z,a,l)=>z+(a===w[l]?0:!a||!w[l]?3:5),0);
  if(c!==dist)throw Error("literal move");
  return c>0&&c<=3?-1:0;
 }));
 for(let i=0;i<M.length;i++)M[i][i]=-M[i].reduce((a,b)=>a+b,0);
 return {size:L+3,flags:2*L,axes:3+arms.length,n:M.length,M};
}
for(let a=0;a<=2;a++)for(let b=0;b<=2;b++)for(let c=0;c<=2;c++)run([a,b,c]);
const v=run([4,4,4]), A=v.M.slice(1).map(r=>r.slice(1)), p=5;
function vp(t){let k=0;while(t%p===0){t/=p;k++;}return k;}
function sn(A){
 const q=p**3,n=A.length, m=A.map(a=>a.map(x=>(x+q)%q)), out=[];
 for(let k=0;k<n;k++){
  let i=-1,j=-1,w=3;
  find:for(let x=k;x<n;x++)for(let y=k;y<n;y++)if(m[x][y]&&vp(m[x][y])<w){i=x;j=y;w=vp(m[x][y]);if(!w)break find;}
  if(i<0)throw Error("precise rank");
  [m[i],m[k]]=[m[k],m[i]];for(const r of m)[r[j],r[k]]=[r[k],r[j]];
  const d=p**w,u=m[k][k]/d,k0=q/d;let z=1;while(z*u%k0!==1)z++;
  for(let i=k+1;i<n;i++){const a=m[i][k]/d*z%k0;for(let j=k;j<n;j++)m[i][j]=((m[i][j]-a*m[k][j])%q+q)%q;}
  if(w)out.push(w);
 }return out;
}
if(String(sn(A))!=="2,2"||[v.size,v.flags,v.axes,v.n].join()!=="36,66,20,125")throw Error("example");
console.log(v.size,v.flags,v.axes,v.n,sn(A));

```
