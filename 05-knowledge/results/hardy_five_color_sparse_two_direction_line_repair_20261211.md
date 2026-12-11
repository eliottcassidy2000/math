# Eight individual line reads repair the five-color shared edge within two directions

Read all triples of x,y,z,w,x+y+z,x+2y+w over F₅. The bank has 625 cells and its comparison quotient G is (Z/5)^62⊕(Z/25)^5. [Lagrange's pencil repair](https://github.com/eliottcassidy2000/math/commit/144189fa054f636b2edf6bf949c71eef493c672e) adds two entire triple marginals. Each one contains 125 line sums. [Ramanujan's five-cell repair](https://github.com/eliottcassidy2000/math/commit/591ac715152a5fb9c7f471a7d7b28a56e678437d) instead adds exact point readings (four pinned colors). Here each extra read is just one affine line sum, retaining the original depth of three.

**Theorem.** Among added line rows in **at most two new directions**, exactly eight rows are necessary and sufficient to reduce the exponent from 25 to 5. Each of the four pencil-completing pairs admits an eight-row repair, leaving (Z/5)^64. This does not assert that seven rows spread over three or more directions are impossible.

## Construction by sharing two lines

Let u,v be a successful direction pair, and let U=⟨u,v⟩ be its two-dimensional plane. Four of the six directions in U are in the old bank. Summing the six lines through a point x in the affine plane x+U gives the plane indicator plus 5δ_x. The plane indicator was already readable by summing the parallel lines of any old direction in U. Therefore the classes of just the two new line sums through x add to 5[δ_x] in G.

Choose points 0,u,v,c,d, where u,v,c,d is a basis of F₅⁴. Their vectors 5[δ_x] span 5G by the [affine-moment criterion](https://github.com/eliottcassidy2000/math/commit/4f8c0596137d38e660572257377c116cef69e70e). The two sums at each of the five points would use ten rows, but the u-line through 0 and u is shared, as is the v-line through 0 and v. There are only eight distinct additional line rows.

For the pair (1100,1300) one can simply take c=(0,0,1,0) and d=(0,0,0,1). The symmetric calculation works at slope 3 after the same coordinate change as for the parent bank.

## Lower bound: eight is optimal within the two-direction budget

If a sparse row set in at most two directions sufficed, adding its entire parallel classes would also suffice; hence it uses one of the four pairs identified by Lagrange. All additional line rows have order dividing 5 in G because their affine moments vanish mod 5. Write H⊂G[5] for their span. Let the low projection mean the map G[5]→G/5G (its image has dimension 62). A repair requires dim H−dim(low H)=5.

The low class of a u-line is constant within a U-coset, and that of a v-line is its negative. Indeed the sum through any x is 5[δ_x], and each direction's class is unchanged by moving x along that direction. Propagating those two moves covers a plane coset. There are 25 such cosets, forming the affine quotient plane.

Two finite rank facts for each successful pair are checked below:
1. Low classes at any three noncollinear cosets are independent (2,000 triples per pair).
2. Even taking *all* added u- and v-lines in the cosets of one affine line of the quotient plane hits at most four dimensions of 5G (30 affine lines, each repeated ten times by pair enumeration).

The second fact rules out sparse choices confined to collinear cosets. The first then gives dim(low H)≥3 in any repair. Since the number of added rows is at least dim H, at least eight are necessary. The constructed set hits five top and has low dimension three, so its eight rows are independent in G[5]. The resulting order is 5^(72−8), with exponent 5.

## Reproducible finite certificate

The initial elimination and order-five coordinates are adapted from Lagrange's linked, full-direction replay. Its 62 low coordinates have kernel 5G. The extra loops below check the two finite facts directly on actual translated line indicators and independently verify all four explicit eight-row repairs. This is not an enumeration of subsets of eight rows.

```js

const p=5,m=25,N=625;
const V=Array.from({length:N},(_,i)=>[i%5,(i/5|0)%5,(i/25|0)%5,i/125|0]);
const key=v=>v[0]+5*v[1]+25*v[2]+125*v[3], mod=(a,m)=>(a%m+m)%m;
const dirs=V.filter(v=>v.find(Boolean)===1);
const F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,2,0,1]];
const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0)%5;
const D=new Set();
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
 D.add(dirs.find(v=>!dot(F[i],v)&&!dot(F[j],v)&&!dot(F[k],v)).join(""));
function lines(v){
 const seen=new Uint8Array(N), S=[];
 for(let i=0;i<N;i++)if(!seen[i]){
  const z=V[i],r=[];
  for(let t=0;t<5;t++){const k=key(z.map((x,j)=>(x+t*v[j])%5));r.push(k);seen[k]=1;}
  S.push(r);
 }
 return S;
}
const rows=dirs.filter(v=>D.has(v.join(""))).flatMap(v=>lines(v).map(l=>{const R=new Uint8Array(N);for(const j of l)R[j]=1;return R;}));
const inv=(a,m)=>{for(let b=1;b<m;b++)if(a*b%m===1)return b;throw Error(a);};
function echelon(rows,n,m,p){
 const piv=[], free=[];
 let rank=0;
 for(let j=0;j<n;j++){
  let i=rank;while(i<rows.length&&rows[i][j]%p===0)i++;
  if(i===rows.length){free.push(j);continue;}
  [rows[i],rows[rank]]=[rows[rank],rows[i]];const R=rows[rank],iv=inv(R[j],m),nz=[];
  for(let h=0;h<n;h++)if(R[h]){R[h]=R[h]*iv%m;if(h!==j)nz.push(h);}
  for(let t=rank+1;t<rows.length;t++)if(rows[t][j]){
   const T=rows[t],a=m-T[j];for(const h of nz)T[h]=(T[h]+a*R[h])%m;T[j]=0;
  }
  piv.push(j);rank++;
 }
 return {piv,free,rank};
}
const b=echelon(rows,N,25,5),len=b.free.length;
if(b.rank!==558)throw Error("units");
const E=Array.from({length:N},()=>new Uint8Array(len));
for(let j=0;j<len;j++)E[b.free[j]][j]=1;
for(let r=b.rank-1;r>=0;r--){
 const R=rows[r],c=b.piv[r],T=E[c];
 for(let j=0;j<N;j++)if(j!==c&&R[j]){
  const S=E[j], a=25-R[j];for(let h=0;h<len;h++)T[h]=(T[h]+a*S[h])%25;
 }
}
const base=rows.slice(b.rank).map(R=>Uint8Array.from(b.free,j=>R[j]));
if(base.some(r=>r.some(x=>x%5)))throw Error("base row");
const B=base.map(R=>Uint8Array.from(R,x=>x/5));
const q=echelon(B,len,5,5);if(q.rank!==62)throw Error("base");
for(let i=q.rank-1;i>=0;i--)for(let j=0;j<i;j++)if(B[j][q.piv[i]]){
 const a=5-B[j][q.piv[i]];for(let h=0;h<len;h++)B[j][h]=(B[j][h]+a*B[i][h])%5;
}
const mat=dirs.filter(v=>!D.has(v.join(""))).map(v=>{
 const reps=lines(v).map(l=>{
  const R=new Uint8Array(len);
  for(let j=0;j<len;j++)R[j]=l.reduce((s,k)=>s+E[k][j],0)%25;
  const C=q.piv.map(c=>R[c]%5);
  const copy=R.slice();
  for(let i=0;i<q.rank;i++){
   const c=q.piv[i],a=5-copy[c]%5;
   if(a!==5)for(let j=0;j<len;j++)copy[j]=(copy[j]+a*B[i][j])%5;
  }
  if(copy.some(x=>x%5))throw Error("new row order");
  // quotient by 5B: eliminate the 5-high part of each pivot coordinate, leaving its digit.
  for(let i=0;i<q.rank;i++){
   const c=q.piv[i],a=25-R[c];
   if(a!==25)for(let j=0;j<len;j++)R[j]=(R[j]+a*B[i][j])%25;
  }
  if(q.free.some(c=>R[c]%5))throw Error("high digit");
  return Uint8Array.from([...C,...q.free.map(c=>Math.floor(R[c]/5))]);
 });
 return {v,reps};
});
function reduce(H,n){const A=H.map(r=>Uint8Array.from(r.slice(0,n)));return echelon(A,n,5,5).rank;}
function high(...ds){const H=ds.flatMap(d=>d.reps);return reduce(H,len)-reduce(H,62);}
const add=(x,y)=>x.map((a,i)=>(a+y[i])%5);
const mul=(x,b)=>x.map(v=>v*b%5);
const coord=Array.from({length:4},(_,i)=>V[5**i]);
const pairs=[["1100","1300"],["1310","1130"],["1102","1303"],["1132","1313"]];
for(const [s,t] of pairs){
 const a=mat.find(z=>z.v.join("")===s),b=mat.find(z=>z.v.join("")===t),u=a.v,v=b.v;
 const U=Array.from({length:25},(_,k)=>add(mul(u,k%5),mul(v,k/5|0)));
 const cut=Q=>new Set(Q.map(key));
 const c=coord.find(w=>!cut(U).has(key(w)));
 const d=coord.find(w=>!cut(V.slice(0,5).flatMap((_,j)=>U.map(x=>add(x,mul(c,j))))).has(key(w)));
 for(const k of [a,b]){
  k.rows=lines(k.v);k.where=new Int16Array(N);k.rows.forEach((r,i)=>r.forEach(x=>k.where[x]=i));
 }
 const ix=(k,x)=>k.where[key(x)], row=(k,x)=>k.reps[ix(k,x)];
 const Q=Array.from({length:25},(_,j)=>add(mul(c,j%5),mul(d,j/5|0)));
 const L=Q.map(x=>row(a,x));
 for(let j=0;j<25;j++)for(const x of U){
  const X=add(Q[j],x);
  if(row(a,X).slice(0,62).some((val,i)=>val!==L[j][i]) ||
     row(b,X).slice(0,62).some((val,i)=>(val+L[j][i])%5))throw Error("low constant");
 }
 let triples=0,max=0;
 for(let i=0;i<25;i++)for(let j=i+1;j<25;j++){
  const dx=mod(j%5-i%5,5),dy=mod((j/5|0)-(i/5|0),5);
  for(let h=j+1;h<25;h++)if(mod(dx*((h/5|0)-(i/5|0))-dy*(h%5-i%5),5)){
   if(reduce([L[i],L[j],L[h]],62)!==3)throw Error("low rank");
   triples++;
  }
  const qline=Array.from({length:5},(_,h)=>Q[mod(i%5+h*dx,5)+5*mod((i/5|0)+h*dy,5)]);
  const H=qline.flatMap(x=>U.flatMap(y=>[row(a,add(x,y)),row(b,add(x,y))]));
  max=Math.max(max,reduce(H,67)-reduce(H,62));
 }
 const ids=new Map;
 for(const x of [V[0],u,v,c,d])for(const k of [a,b])ids.set(k.v.join("")+":"+ix(k,x),row(k,x));
 const bank=[...ids.values()];
 if(max!==4||bank.length!==8||reduce(bank,67)!==8||reduce(bank,62)!==3)throw Error("repair");
 console.log({s,t,triples,max,lines:bank.length});
}
```
