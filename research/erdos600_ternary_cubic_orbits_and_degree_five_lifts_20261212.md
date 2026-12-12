# Nine reflection orbits for the cubic ternary voltage in Erdős #600

The [exact cubic census](https://github.com/eliottcassidy2000/math/commit/c22ec5819a48f46a4352a0a0b9263abd2c125a56) leaves 2,241 elements in the quotient by a six-dimensional common radical. The base reflections give only **nine orbits** there: zero, two orbits of size 40, and six of size 360. Testing the full radical fiber at each representative proves that **every** leading candidate admits a quadratic-layer completion through degree five. Thus this next homogeneous layer, even applied jointly with all higher tests, does not remove any cubic candidate. Degree four and lower are open.

## Exact reduction

The 30 reflections on the 81-point polar base act on the 23-dimensional cubic upper chart: pull back the voltage along the reflection, interpolate its coefficient functions in each adapted direction, and reduce modulo lower degrees and coboundaries. Their induced action preserves the degree-six space of quadratic forms and its common radical. Hence it acts on the 17-dimensional complement after projection along that radical. Orbit closure on the first 1,000 enumerated simultaneous zeros already produces 2,241 distinct points, all checked to be zeros; the full census then proves coverage.

At a fixed cubic class v with route polynomials b_j, write c_j for the unknown quadratic-layer contribution in its 28-dimensional chart. Multiply q_w by each reduced monomial of degree at most three and sum over starting points. Terms involving the affine layer, or c_j², have degree at most four before weighting, so they vanish in that sum. The equations left are linear in the quadratic-layer coordinates, with constant depending quadratically on v:
```
Σ_(x,j) monomial(x) [b_j(x,w)² + 2 b_j(x,w)c_j(x,w)] = 0.
```
The 52-dimensional formal row span suffices. At each compressed orbit representative, enumerate all 729 radical shifts of v and test these linear equations exactly. The outcomes are:
```
compressed orbit types   number of orbits   consistent shifts   rank in c
zero                     1                  729 / 729          0
size 40                  2                  729 / 729          10
size 360                 6                  729 / 729          14
```
Transport by reflections shows the same for every compressed element. The resulting quadratic-layer affine solution dimensions are 28, 18 and 14 respectively. This consistency is about the top two moment layers; it is not a genuine flat voltage satisfying all second-moment requirements. The next layer introduces the quadratic layer's self-products and its interaction with the affine layer.

## Replay extension

Use the code from the [quartic case](https://github.com/eliottcassidy2000/math/commit/e341142345c693761a57b4d350cccf8ef8844938), followed by the [cubic census](https://github.com/eliottcassidy2000/math/commit/c22ec5819a48f46a4352a0a0b9263abd2c125a56). In the cubic census keep the first 1,000 seeds instead of 10, and append the block below **inside** that census block, after its assertion. This shares `setup`, the cubic census matrices `Ms`, and census result `out`. (It uses the cubic version of `setup` with the chart output exposed as in the quartic reflection replay.)
```js
{
const Seed=out;

const data=setup(3), chart=data.charts;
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
function fromPairs([p,q]){return Array.from({length:23},(_,j)=>p>>BigInt(j)&1n?1:q>>BigInt(j)&1n?2:0);}
const gens=Z.map(z=>id.map(x=>{
 const b=mod(Q(V[add(x,z)])-Q(V[x])-Q(V[z]));
 return idx(V[x].map((v,j)=>v-b*Q(V[z])*V[z][j]));
}));
for(const g of gens)for(const x of id)if(Q(V[x])!==Q(V[g[x]]))throw Error("not isometry");
const M=gens.map(g=>chart.map(C=>fromPairs(neg(reduce(toPairs(data.highItems.map(({id:i,e})=>{
 const d=dirs[i],h=d.leading;let ans=0;for(const z of id){const w=V[z],p=idx(w.map((a,j)=>j===h?w[h]*d.v[h]:a+w[h]*d.v[j]));ans+=coeff(e,w)*C[g[p]][g[add(p,d.u)]];}return mod(ans);
})))))));

const J=Seed.pivotColumns, stackQ=Ms.flat(), solve=makePivot(), tagsQ=new Map;
function reduceQ(row,t=zero,insert=false){let z=row;while(z[0]||z[1]){
 const n=z[0]|z[1], p=n&(-n),is2=Boolean(z[1]&p),u=solve.p.get(p);
 if(!u){if(!insert)throw Error("complement projection");solve.p.set(p,is2?neg(z):z);tagsQ.set(p,is2?neg(t):t);return null;}
 z=plus(z,is2?u:neg(u));t=plus(t,is2?tagsQ.get(p):neg(tagsQ.get(p)));
}return neg(t);}
J.forEach((j,i)=>reduceQ(toPairs(stackQ.map(r=>r[j])),[1n<<BigInt(i),0n],true));
function comp(v){let [a,b]=reduceQ(toPairs(stackQ.map(r=>mod(r.reduce((s,x,i)=>s+x*v[i],0)))));return Array.from({length:17},(_,j)=>a>>BigInt(j)&1n?1:b>>BigInt(j)&1n?2:0);}
const gensQ=M.map(m=>J.map(j=>comp(m[j])));
const mult=(m,v)=>Array.from({length:17},(_,i)=>mod(v.reduce((s,x,j)=>s+x*m[j][i],0)));
const ur=v=>{const a=Array(23).fill(0);J.forEach((j,i)=>a[j]=v[i]);return a;};
const isZero=v=>{const a=ur(v);return Ms.every(m=>mod(a.reduce((s,t,i)=>s+t*m[i].reduce((q,u,j)=>q+u*a[j],0),0))===0);};
const global=new Set, orbits=[];for(const root of Seed.survivors)if(!global.has(root.join(""))){
 const queue=[root];global.add(root.join(""));
 for(let i=0;i<queue.length;i++)for(const m of gensQ){const v=mult(m,queue[i]),s=v.join("");if(!global.has(s)){if(!isZero(v))throw Error("not zero");global.add(s);queue.push(v);}}
 orbits.push({root,size:queue.length});
}
if(global.size!==Seed.count)throw Error("orbit coverage");


const T3=setup(3).tables, T2=setup(2).tables;
const pair=[];for(let i=0;i<23;i++)for(let j=i;j<23;j++)pair.push([i,j]);
const wts=V.filter(v=>v.reduce((a,b)=>a+b,0)<=3).map(e=>V.map(x=>evalM(x,e)));
const rawP=makePivot();
for(let k=0;k<30;k++)for(const w of wts){
 const row=new Int16Array(920);
 for(let x=0;x<81;x++)if(w[x])for(let l=0;l<6;l++){
  const u=T3[k][x][l],v=T2[k][x][l];
  for(let h=0;h<276;h++){const [i,j]=pair[h];row[h]+=w[x]*u[i]*u[j]*(i===j?1:2);}
  for(let i=0;i<23;i++)if(u[i])for(let j=0;j<28;j++)row[276+28*i+j]+=2*w[x]*u[i]*v[j];
 }
 const a=toPairs(Array.from(row,mod));rawP.push(a.map(x=>x<<65n));
}
const Raw=[...rawP.p.values()].map(a=>a.map(String)), Orbits=orbits;

{

const md=x=>(x%3+3)%3, J=Seed.pivotColumns,A=Ms.flat().map(x=>x.slice()),org=J.map(i=>i+1);
for(let k=0;k<J.length;k++){const j=J[k];let r=k;while(!A[r][j])r++;[A[r],A[k]]=[A[k],A[r]];if(A[k][j]===2)A[k]=A[k].map(x=>md(2*x));
 for(let i=0;i<A.length;i++)if(i!==k&&A[i][j]){const f=A[i][j];for(let z=0;z<23;z++)A[i][z]=md(A[i][z]-f*A[k][z]);}}
const L=Array.from({length:23},(_,j)=>j).filter(j=>!J.includes(j)),ker=L.map(j=>Array.from({length:23},(_,k)=>j===k?1:J.includes(k)?md(-A[J.indexOf(k)][j]):0));
const allr=Array.from({length:729},(_,i)=>Array.from({length:23},(_,j)=>md(ker.reduce((s,r,k)=>s+r[j]*(Math.floor(i/3**k)%3),0))));
const bits=Array.from({length:987},(_,i)=>1n<<BigInt(i));
const add=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
function piv(){const m=new Map;return {m,ins:z=>{while(z[0]||z[1]){const u=z[0]|z[1],i=u&-u;if(z[1]&i)z=[z[1],z[0]];const v=m.get(i);if(!v){m.set(i,z);return;}z=add(z,[v[1],v[0]]);}}};}
const old=piv();Raw.map(v=>v.map(BigInt)).forEach(old.ins);
if(old.m.size!==52)throw Error("degree-five rank");
const bi=[];for(let i=0;i<23;i++)for(let j=i;j<23;j++)bi.push([i,j]);
const compiled=[...old.m.values()].map(([a,b])=>{
 const ko=[],cl=[];for(let i=65;i<=985;i++){let c=(a&bits[i])?1:(b&bits[i])?2:0;if(!c)continue;
 if(i<341){const [u,v]=bi[i-65];ko.push([u,v,c]);}else cl.push([Math.floor((i-341)/28),(i-341)%28,c]);}
 return [ko,cl];
});
const liftOut=Orbits.map(o=>{
 const z=Array(23).fill(0);J.forEach((j,i)=>z[j]=o.root[i]);
 const survivors=[],hist={};
 for(let i=0;i<729;i++){
  const v=z.map((x,j)=>md(x+allr[i][j])), sys=piv();
  for(const [ko,cl] of compiled){
   const row=new Int16Array(29);for(const [u,w,c] of ko)row[28]+=v[u]*v[w]*c;
   for(const [u,j,c] of cl)row[j]+=v[u]*c;
   let a=0n,b=0n;for(let j=0;j<29;j++){const c=md(row[j]);if(c===1)a|=bits[j];if(c===2)b|=bits[j];}
   sys.ins([a,b]);if(sys.m.has(bits[28]))break;
  }
  if(!sys.m.has(bits[28])){const r=sys.m.size;hist[r]=(hist[r]??0)+1;survivors.push(v.join(""));}
 }
 return {root:o.root.join(""),size:o.size,passes:survivors.length,hist,survivors};
});

console.log(liftOut.map(({survivors,...x})=>x));
}
}
```
