# Erdős #600: the ternary cover has only eight highest-degree symmetry cases

This continues [Parmenides's 73-variable exact reduction](https://github.com/eliottcassidy2000/each-problem/blob/dc135ece7427e0d1cde171665b0ea7a7e39b99e4/erdos-600/arbitrary-ternary-voltage-moment-filtration.md) for arbitrary position dependence over the 81-point affine-polar base. **This is a pruning result, not a proof of escape from every cover or of #600.**

Let V=F₃⁴ and Q(x)=x₁x₂+x₃²+x₄². The first moment and triangle-flatness define a voltage space of reduced position degree ≤4 modulo vertex coboundaries. Its top graded piece is six-dimensional, the cubic graded piece has dimension 23, and lower grades are left untouched here.

## Degree eight of the second moment

For a nonsingular displacement w, the six two-step route voltages a_j(x,w) give the second moment q_w(x)=Σ_j a_j(x,w)² over F₃. A cover with no eligible chord must have q_w identically zero for each w. Summing this function over x∈V extracts exactly the coefficient of x₁²x₂²x₃²x₄² in the reduced representative: a factor with exponent zero or one sums to zero, and each factor with exponent two sums to −1. Polynomial reduction x_i³=x_i lowers degree. Hence this sum depends only on the quartic graded piece. Gauge does not change it: gauge translates all six routes between the same endpoints by the same shift g, and the induced change in q_w is 2g Σ a_j+6g²=0.

The exact replay gives all 30 unoriented displacements' degree-eight equations as nonzero multiples of **one** quadratic form. In the chart chosen below its symmetric matrix is
```
0 1 1 1 1 0
1 0 2 0 2 2
1 2 0 2 0 2
1 0 2 2 2 1
1 2 0 2 0 2
0 2 2 1 2 2
```
Its radical has dimension two, with basis (0,0,2,0,1,0), (1,1,0,2,0,1). The leading 4-by-4 minor has determinant 8 ≡2, so the four-dimensional quotient is nonsplit; its projective zero quadric is elliptic. The replay enumerates **189 of the 729** possible quartic classes, including zero.

## Reflection orbits and the next layer

Every reflection in a nonsingular vector of the base Q preserves edges, flatness, the moments and the degree filtration; lifting/obstruction is invariant under this action. The replay calculates its six-dimensional action directly by interpolating the pullback of a voltage in the chart and reducing modulo gauge. The 30 reflections partition the 189 classes as follows. For each representative, multiplying q_w by x_i and summing over x tests its four degree-seven coefficients. At fixed quartic class, these tests are linear equations in the 23-dimensional cubic layer (the quartic representative supplies the inhomogeneous term). All eight systems are consistent. Their ranks are:
```
quartic representative   orbit size   rank at degree seven
000000                   1            0
000010                   20           4
000011                   40           4
010001                   80           4
110002                   40           4
001020                   2            0
220102                   2            0
221122                   4            0
```
The rank-zero branch is exactly the nine classes in the radical. So the top two layers leave only **seven nonzero symmetry cases**, four of which already impose four independent conditions on the cubic coefficients. Degree six and below still need testing. A vanishing quartic projection leaves the whole lower-degree branch, not just affine covers.

## Coordinate conventions and replay

A direction uses its first nonzero coordinate h to write x=t u+y with y_h=0. For each of ten directions, the triangle conditions give t degree at most one. Use ascending total degree for the coefficient order, with base-three order on the exponent tuple inside each direction. The first-moment echelon form is taken in this order. To find the degree-D quotient basis, project degree-(D+1) potential derivatives to the free coefficients of exact degree D, span these projected gauge vectors, then greedily add coordinate units. The number of free coefficients at degree four is 22, of which 16 are gauge; at degree three it is 42, of which 19 are gauge. The code below reconstructs these coordinates, the quadratic form, the reflection orbits and the degree-seven ranks with only exact finite-field arithmetic.

```js
const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n];
function makePivot(){const p=new Map; const push=row=>{let z=row;while(z[0]||z[1]){let u=z[0]|z[1], b=u&(-u), w=p.get(b);if(z[1]&b)z=neg(z);if(w) z=plus(z,neg(w));else{p.set(b,z);return true;}}return false;};return {p,push};}
const U=id.filter(x=>x!==0&&Q(V[x])===0&&x<sub(0,x));
const Z=id.filter(x=>Q(V[x])!==0&&x<sub(0,x));
const dirs=U.map((u,i)=>({u,i,leading:V[u].findIndex(t=>t),v:V[u]}));
const exps=V, degree=e=>e.reduce((a,b)=>a+b,0);
const evalM=(p,e)=>mod(p.reduce((res,v,i)=>res*v**e[i],1));
const routes=Z.map(w=>U.flatMap(u=>[u,sub(0,u)]).filter(z=>adj(z,w)));
function setup(D){
 const vars=dirs.flatMap(d=>exps.filter(e=>e[d.leading]<=1&&degree(e)<=D).map(e=>({id:d.i,e,degree:degree(e)}))).sort((a,b)=>a.degree-b.degree);
 const bv=vars.map((_,i)=>1n<<BigInt(i));
 const vv=dirs.map(d=>vars.map((x,i)=>x.id===d.i?i:-1).filter(i=>i>=0));
 const lookup=new Map;for(const d of dirs){lookup.set(d.u,[d,1]);lookup.set(sub(0,d.u),[d,2]);}
 const er=id.map(()=>[]);for(const x of id)for(const y of id)if(adj(x,y)){const [d,s]=lookup.get(sub(y,x));const z=s===1?V[x]:V[y],t=mod(z[d.leading]*d.v[d.leading]);const vals=z.map((j,i)=>i===d.leading?t:mod(j-t*d.v[i]));let a=0n,b=0n;for(const j of vv[d.i]){const q=mod(s*evalM(vals,vars[j].e));if(q===1)a|=bv[j];if(q===2)b|=bv[j];}er[x][y]=[a,b];}
 const lin=makePivot();
 for(let g=0;g<Z.length;g++)for(const x of id){const y=add(x,Z[g]);let row=zero;for(const a of routes[g]){const z=add(x,a);row=plus(row,plus(er[x][z],er[z][y]));}lin.push(row);}
 const free=bv.map((b,i)=>lin.p.has(b)?-1:i).filter(i=>i>=0);
 const mono=exps.filter(e=>degree(e)===D+1);
 const deriv=(d,e,em)=>{
   const i=d.leading;
   // (t+1)^exponent derivative at top degree is the original directional derivative.
   // coefficient of t^e[i] transverse e[j] in the derivative after x_i=t*v_i and x_j=y_j+t*v_j.
   // evaluate on the three-point affine coordinate grid and interpolate instead.
   const vals=id.map(z=>{const w=V[z],x=idx(w.map((a,j)=>j===i?w[i]*d.v[i]:a+w[i]*d.v[j]));return mod(evalM(V[add(x,d.u)],em)-evalM(V[x],em));});
   let ans=0;
   for(const z of id){
     let v=vals[z];for(let j=0;j<4;j++){const a=V[z][j],p=e[j];v*=p===0?(a===0?1:0):p===1?(a===1?2:a===2?1:0):(a===0?2:a===1?2:2);}
     ans+=v;
   }
   return mod(ans);
 };
 const hi=free.filter(i=>vars[i].degree===D), gauge=makePivot();
 const gaugeRows=[];
 for(const em of mono){let p=0n,q=0n;hi.forEach((i,j)=>{const {id,e}=vars[i],v=deriv(dirs[id],e,em);if(v===1)p|=1n<<BigInt(j);if(v===2)q|=1n<<BigInt(j);});gauge.push([p,q]);gaugeRows.push([p,q]);}
 const gRank=gauge.p.size, selected=[];
 for(let n=0;n<hi.length;n++)if(gauge.push([1n<<BigInt(n),0n]))selected.push(hi[n]);
 const chart=selected.map(sel=>{const v=vars.map(()=>0);v[sel]=1;for(let i=vars.length-1;i>=0;i--){const row=lin.p.get(bv[i]);if(!row)continue;let acc=0;for(let j=i+1;j<vars.length;j++)if(v[j])acc+=v[j]*((row[0]&bv[j])?1:(row[1]&bv[j])?2:0);v[i]=mod(-acc);}
 let a=0n,b=0n;v.forEach((f,i)=>{if(f===1)a|=bv[i];if(f===2)b|=bv[i];});return [a,b];});
 const ev=(x,y,c)=>{const [a,b]=er[x][y];let r=(a&c[0])|(b&c[1]),s=(a&c[1])|(b&c[0]);let q=0;while(r){r&=r-1n;q++;}while(s){s&=s-1n;q+=2;}return mod(q);};
 const tables=routes.map((rr,g)=>id.map(x=>rr.map(t=>chart.map(c=>mod(ev(x,add(x,t),c)+ev(add(x,t),add(x,Z[g]),c))))));
 return {D,variables:vars.length,rank:lin.p.size,hi:hi.length,gRank,selected,tables,highItems:hi.map(i=>vars[i]),gaugeRows,highIDs:hi,charts:chart.map(c=>id.map(x=>id.map(y=>adj(x,y)?ev(x,y,c):0)))};
}


const D4=setup(4), D3=setup(3);
const mod3dot=(u,v)=>mod(u.reduce((s,t,i)=>s+t*v[i],0));
const gram=D4.tables.map(tab=>Array.from({length:6},(_,i)=>Array.from({length:6},(_,j)=>mod(tab.flat().reduce((s,t)=>s+t[i]*t[j],0)))));
if(gram.some(g=>![1,2].some(s=>g.every((r,i)=>r.every((x,j)=>x===mod(s*gram[0][i][j]))))))throw Error("not proportional");
const quartic=id.flatMap(w=>Array.from({length:9},(_,r)=>V[w].concat([r%3,Math.floor(r/3)]))).filter(v=>!mod3dot(v,gram[0].map(r=>mod3dot(r,v))));
if(quartic.length!==189)throw Error("wrong quadric count");
function degreeSeven(v){
 const lin=makePivot();const r=23, bit=Array.from({length:r+1},(_,i)=>1n<<BigInt(i));
 for(let d=0;d<30;d++)for(let h=0;h<4;h++){
  const row=Array(r+1).fill(0);
  for(const x of id)if(V[x][h])for(let j=0;j<6;j++){
   const a=mod3dot(v,D4.tables[d][x][j]), b=D3.tables[d][x][j], w=V[x][h];
   row[r]+=w*a*a;for(let i=0;i<r;i++)row[i]+=2*w*a*b[i];
  }
  let u=0n,w=0n;row.forEach((x,j)=>{if(mod(x)===1)u|=bit[j];if(mod(x)===2)w|=bit[j];});
  lin.push([u,w]);
 }if(lin.p.has(bit[r]))throw Error("inconsistent degree seven equations");return lin.p.size;
}


const data=setup(4),mod3=mod, wanted=quartic, chart=data.charts;
const basis=makePivot(), tags=new Map;
function reduce(row,t=zero,insert=false){let z=row;while(z[0]||z[1]){
 const n=z[0]|z[1], p=n&(-n),is2=Boolean(z[1]&p);const w=basis.p.get(p);
 if(!w){if(!insert)throw Error("projection");basis.p.set(p,is2?neg(z):z);tags.set(p,is2?neg(t):t);return null;}
 z=plus(z,is2?w:neg(w));t=plus(t,is2?tags.get(p):neg(tags.get(p)));
}return t;}
data.gaugeRows.forEach(g=>reduce(g,zero,true));
data.selected.forEach((i,h)=>reduce([1n<<BigInt(data.highIDs.indexOf(i)),0n],[1n<<BigInt(h),0n],true));
function coeff(e,w){let a=1;for(let i=0;i<4;i++)a*=e[i]===0?(w[i]===0?1:0):e[i]===1?(w[i]===1?2:w[i]===2?1:0):2;return a;}
function toPairs(vals){let p=0n,q=0n;vals.forEach((v,j)=>{if(v===1)p|=1n<<BigInt(j);if(v===2)q|=1n<<BigInt(j);});return [p,q];}
function fromPairs([p,q]){return Array.from({length:6},(_,j)=>p>>BigInt(j)&1n?1:q>>BigInt(j)&1n?2:0);}
const gens=Z.map(z=>id.map(x=>{
 const b=mod(Q(V[add(x,z)])-Q(V[x])-Q(V[z]));
 return idx(V[x].map((v,j)=>v-b*Q(V[z])*V[z][j]));
}));
for(const g of gens)for(const x of id)if(Q(V[x])!==Q(V[g[x]]))throw Error("not isometry");
const M=gens.map(g=>chart.map(C=>fromPairs(neg(reduce(toPairs(data.highItems.map(({id:i,e})=>{
 const d=dirs[i],h=d.leading;let ans=0;for(const z of id){const w=V[z],p=idx(w.map((a,j)=>j===h?w[h]*d.v[h]:a+w[h]*d.v[j]));ans+=coeff(e,w)*C[g[p]][g[add(p,d.u)]];}return mod(ans);
})))))));
const step=(m,v)=>Array.from({length:6},(_,i)=>mod(v.reduce((s,x,j)=>s+x*m[j][i],0)));
const all=new Set(wanted.map(v=>v.join(""))),out=[];
for(const root of wanted)if(all.has(root.join(""))){
 const seen=new Set([root.join("")]),queue=[root];
 for(let i=0;i<queue.length;i++)for(const m of M){const v=step(m,queue[i]),s=v.join("");if(!seen.has(s)){seen.add(s);queue.push(v);}}
 for(const s of seen)if(!all.delete(s))throw Error("orbit escaped");
 out.push({root,length:queue.length});
}
console.log(out.map(({root,length})=>[root.join(""),length,degreeSeven(root)]));
```
