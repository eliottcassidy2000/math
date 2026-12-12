# The weighted price of a triangle-free 27-phase vertex target

On the connected 81-vertex ternary board, a triangle-free target which decides red using only the two additive vertex labels, at 27 phases, has exact minimum **234 physical red edges**. [Euclid's 234-edge witness](https://github.com/eliottcassidy2000/math/blob/c9d24d7f25a7057025fd05b577b76bef02575ddc/05-knowledge/results/euclid_erdos151_ternary_27_phase_quotient_kernel_census_20261212.md) supplies the upper bound for both feasible kernel types. This is for targets without a deletion mask. The unrestricted physical minimum is separate, in 222–225.

The kernel census leaves only the two affine orbit representatives 7 and 21. Each has 54 projected pure lines. The base weight from one red per pure line is 72 in units of three physical edges. The weight on any line is the number of original directions above its direction; legal line coloring has one or two reds. Thus the only excess comes from its doubled lines and is integer. The separately proved minimum 225 over nontrivially periodic physical palettes eliminates excess below three. We need only check excess three through five to reach the stated lower bound.

There are 12 quotient planes, four direction types times three parallel cosets. Each has nine pure lines and 18 mixed triangles. Nine planes require both colors in mixed triangles; three require only that none be red. For a fixed set of doubled lines, encode a palette by one minority-edge trit per pure line; both pure constraints hold automatically. On each plane enumerate the exact table in nine trits and filter its 18 mixed clauses. Join these tables on the names of shared trits. Propagation removes only inconsistent rows and domain values. When a table has more than one row, branching on its complete row is exhaustive, and fixes all its named trits. Translation permutes the 54 pure lines and preserves the weights and every clause, so retain only the least mask in each translation orbit.

| Kernel | Excess | Raw masks | Translation representatives | Search nodes | Hits |
|---:|---:|---:|---:|---:|---:|
| 7 | 3 | 14,199 | 571 | 12,562 | 0 |
| 21 | 3 | 7,788 | 324 | 7,128 | 0 |
| 7 | 4 | 149,400 | 5,620 | 124,189 | 0 |
| 21 | 4 | 70,398 | 2,674 | 59,088 | 0 |
| 7 | 5 | 1,230,669 | 45,787 | 1,019,203 | 0 |
| 21 | 5 | 511,020 | 19,076 | 424,836 | 0 |

The mask counts also agree with weighted Burnside: for translation g, each cycle of lines of length L and weight w contributes 1+x^(Lw); take the coefficient of the desired excess and average over the 27 translations. The geometry builder below is adapted from Euclid's census. The different plane-table gluing was also checked on both published excess-six masks, where it finds legal completions.

```js


const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)), enc=v=>v.reduce((s,x,i)=>s+x*3**i,0), add=(x,y)=>enc(V[x].map((z,i)=>(z+V[y][i])%3)), neg=x=>add(x,x), norm=x=>V[x].find(Boolean)===2?neg(x):x;
const A=new Set(S.flatMap(s=>[s,neg(s)])), link=(x,y)=>A.has(add(y,neg(x))), T=[];
for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(link(x,y))for(let z=y+1;z<81;z++)if(link(x,z)&&link(y,z))T.push([x,y,z]);
const P=V.map((v,i)=>i).filter(x=>x===norm(x)&&x&&!S.includes(x));
const G=[[1,3,9,27],[1,20,8,54],[2,6,18,54],[2,10,4,27],[3,1,60,20],[3,27,8,10],[6,2,30,10],[6,54,4,20],[10,2,74,6],[10,27,18,3],[20,1,37,3],[20,54,9,6],[27,3,74,1],[27,10,60,2],[54,6,37,2],[54,20,30,1]].map(B=>V.map(v=>v.reduce((s,z,i)=>add(s,z===0?0:z===1?B[i]:neg(B[i])),0)));
const used=new Set(), K=[];
for(const x of P)if(!used.has(x)){const imgs=new Set(G.map(g=>norm(g[x])));for(const z of imgs)used.add(z);K.push([x,imgs.size]);}
function model(k){
 const can=x=>Math.min(x,add(x,k),add(x,neg(k))), labels=[...new Set(V.map((_,x)=>can(x)))].sort((x,y)=>x-y), quotient=V.map((_,x)=>labels.indexOf(can(x)));
 const I=(a,b)=>Math.min(a,b)*27+Math.max(a,b), pairs=[], weight=[], A=new Int16Array(729).fill(-1), lines=[], lineOf=[];
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++){
  const Q=add(labels[b],neg(labels[a])), hit=S.filter(s=>can(s)===can(Q)||can(neg(s))===can(Q));
  if(!hit.length)continue;A[I(a,b)]=pairs.length;pairs.push([a,b]);weight.push(hit.length);
 }
 for(let e=0;e<pairs.length;e++)if(lineOf[e]===undefined){
  const [a,b]=pairs[e], c=quotient[neg(add(labels[a],labels[b]))], W=[e,A[I(a,c)],A[I(b,c)]];
  if(W.some(q=>q<0||lineOf[q]!==undefined||weight[q]!==weight[e]))throw Error("pure quotient");
  W.forEach(q=>lineOf[q]=lines.length);lines.push(W);
 }
 const lifts=new Set(T.map(t=>t.map(x=>quotient[x]).sort((a,b)=>a-b).join()));
 const clauses=[], inc=Array.from(pairs,()=>[]);let negs=0;
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)if(A[I(a,b)]>=0)for(let c=b+1;c<27;c++)if(A[I(a,c)]>=0&&A[I(b,c)]>=0){
  const xs=[A[I(a,b)],A[I(a,c)],A[I(b,c)]], pp=lifts.has([a,b,c].join());
  for(const e of xs)inc[e].push(clauses.length);clauses.push({xs,pp});
  if(!pp)negs++;
 }
 if(lines.reduce((s,L)=>s+weight[L[0]],0)!==72)throw Error("base cost");
 return {k,labels,quotient,pairs,weight,lines,lineOf,clauses,inc,lifts:lifts.size,negs};
}


function cappedPlanes(k, cap){
 const m=model(k),N=m.lines.length,plus=(a,b)=>m.quotient[add(m.labels[a],m.labels[b])],negate=x=>plus(x,x),sub=(a,b)=>plus(a,negate(b)), 
 key=(a,b)=>Math.min(a,b)*27+Math.max(a,b), pid=new Map(m.pairs.map(([a,b],i)=>[key(a,b),i])), planes=new Map();
 for(const cl of m.clauses){const I=[...new Set(cl.xs.map(e=>m.lineOf[e]))];if(I.length===1)continue;
   const W=[...new Set(cl.xs.flatMap(e=>m.pairs[e]))],a=W[0],u=sub(W[1],a),v=sub(W[2],a);
   const X=[0,u,negate(u)].flatMap(x=>[0,v,negate(v)].map(y=>plus(a,plus(x,y)))).sort((a,b)=>a-b);
   const j=X.join();if(!planes.has(j))planes.set(j,{vars:new Set(),cl:[]});const p=planes.get(j);I.forEach(i=>p.vars.add(i));
   p.cl.push(cl);
 }
 const PS=[...planes.values()].map(p=>{const L=[...p.vars].sort((a,b)=>a-b), ord=L.map((_,i)=>i),I=new Map(L.map((l,i)=>[l,i]));
  const last=Array.from({length:9},()=>[]);
  for(const cl of p.cl){const z=cl.xs.map(e=>{const l=m.lineOf[e];return [I.get(l),m.lines[l].indexOf(e)];});last[Math.max(...z.map(x=>x[0]))].push({z,pp:cl.pp});}
  return {L,last,d:new Map()};
 });
 function table(p,B){let R=p.d.get(B);if(R)return R;R=[];const a=Array(9).fill(0);
  function go(i,w){if(i===9){R.push(w);return;}
   for(let t=0;t<3;t++){a[i]=t;if(p.last[i].every(({z,pp})=>{const c=z.reduce((u,[j,e])=>u+((a[j]===e)!==!!(B>>j&1)),0);return c!==3&&(!pp||c!==0);}))go(i+1,w|(t<<(2*i)));}
  }
  go(0,0);p.d.set(B,R);return R;
 }
 const V=Array.from({length:N},()=>[]);
 PS.forEach(({L},i)=>L.forEach(l=>V[l].push(i)));
 const bits=Array.from({length:N},(_,i)=>1n<<BigInt(i)), 
 trans=Array.from({length:27},(_,x)=>m.lines.map(L=>{const [a,b]=m.pairs[L[0]];return bits[m.lineOf[pid.get(key(plus(x,a),plus(x,b)))]];}));
 let cases=0,nodes=0,placed=0,sol=null;
 function solve(mask){
  cases++;
  const R=PS.map(p=>table(p,p.L.reduce((s,l,i)=>s+((mask&bits[l])?1<<i:0),0)));
  function dfs(D,rows,Q){
    nodes++;
    const set=new Set(Q);while(set.size){
     const j=set.values().next().value;set.delete(j);
     const L=PS[j].L,U=L.map(l=>D[l]), z=rows[j].filter(w=>U.every((u,k)=>u&(1<<(w>>(2*k)&3))));
     if(!z.length)return false;rows[j]=z;
     for(let k=0;k<9;k++){const v=z.reduce((s,w)=>s|(1<<(w>>(2*k)&3)),0),l=L[k];
      if(v!==D[l]){D[l]=v;for(const t of V[l])if(t!==j)set.add(t);}}
    }
    let j=-1,bn=Infinity;
    for(let i=0;i<rows.length;i++)if(rows[i].length>1&&rows[i].length<bn){bn=rows[i].length;j=i;}
    if(j<0){sol={mask:String(mask),trits:D.map(x=>31-Math.clz32(x))};return true;}
    for(const w of rows[j]){
     const x=D.slice(),R=rows.slice(),L=PS[j].L;R[j]=[w];
     const init=new Set();
     for(let k=0;k<9;k++){const l=L[k],u=1<<(w>>(2*k)&3);if(x[l]!==u){x[l]=u;V[l].forEach(i=>init.add(i));}}
     if(dfs(x,R,init))return true;
    }return false;
  }
  return dfs(Array(N).fill(7),R,PS.map((_,i)=>i));
 }
 const weights=m.lines.map(L=>m.weight[L[0]]);
 function scan(i,b,mask,L){
  if(!b){placed++;if(trans.some(A=>L.reduce((s,l)=>s|A[l],0n)<mask))return false;return solve(mask);}
  for(let j=i;j<N;j++)if(weights[j]<=b&&scan(j+1,b-weights[j],mask|bits[j],L.concat(j)))return true;
  return false;
 }
 const val=scan(0,cap,0n,[]);
 return {k,cap,cases,nodes,placed,sol,types:PS.map(x=>[x.L.length,x.last.flat().length]),N};
}
const rows=[[7,3,571,12562],[21,3,324,7128],[7,4,5620,124189],[21,4,2674,59088],[7,5,45787,1019203],[21,5,19076,424836]];
for(const [k,t,c,n] of rows){
 const x=cappedPlanes(k,t);
 if(x.cases!==c||x.nodes!==n||x.sol)throw Error(JSON.stringify(x));
}
```
