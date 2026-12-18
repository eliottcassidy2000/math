# A unimodular sixty-read atlas for Petersen repair weights

A reading is the sum of weights on the planar two-edge repairs supported by one named pinned drawing. The [third-crossing result](https://github.com/eliottcassidy2000/abstract-structures/blob/6166c3ecf35c817c99b318c1f49f9b506615cd5e/abstract-concepts/petersen-third-crossing-full-integer-repair-lattice.md) uses determinants 3 and 5 to show that all allowed readings generate the integer lattice. Here a *single* square bank has determinant −1: **39 two-crossing drawings plus 21 three-crossing drawings from just one orbit** recover all 60 repair weights by integer combinations. Sixty total readings are necessary by dimension; 21 three-crossing readings are necessary even if all 60 two-crossing readings are supplied for free, because that entire bank has binary rank 39 and one extra row can raise it by at most one. Thus both budgets are attained simultaneously.

## Which small drawing type matters?

The [four new three-repair orbits](https://github.com/eliottcassidy2000/math/blob/c7d85ccae9d158a4d0ec9ce32ddb8cffedd8bd8e/research/petersen-four-nonsaturated-repair-orbits-and-sixteen-integral-frames.md) each have straight-line witnesses and can be made integral by [three-center rational-distance density](https://link.springer.com/article/10.1007/s10711-025-01019-0), without changing crossings. Add the indicated entire orbit to the 60 minimum-crossing readings. In the edge ordering of that census, exact row elimination gives:

| Three-crossing orbit | Integer lattice index after adding it |
|---|---:|
| (0,1), (0,4), (1,13) | 3 |
| (0,1), (0,4), (1,14) | 3 |
| (0,1), (0,11), (1,9) | **1** |
| (0,1), (0,13), (1,13) | 49152 |

All four unions have full rational rank. Among these four orbits the third is the only one that by itself repairs the full integer readout. All selected three-crossing drawings in the square certificate are relabelings of its one representative. The listed bank has maximum inverse coefficient 320 and exact worst-case absolute amplification 4449 in the infinity norm (largest absolute row sum of the inverse); these are certificate values, not optimized constants. Integer recoverability does not imply good noise conditioning.

## Exact replay

The script rebuilds the repair supports from the four-orbit census, checks the ranks/indices, and verifies the inverse by exact multiplication. The row-lattice stage uses only swaps, sign changes, and integral row additions. At full rank the product of its pivots is exactly the index. The square certificate is separately checked by fraction-free Bareiss elimination with exact divisions.
```js
const {p,E}={"best":2,"p":[[67,44],[9,38],[19,24],[4,36],[2,54],[15,5],[4,47],[46,40],[10,15],[35,42]],"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"bend":[[0,5]]};
const makeBase=(p,E)=>{
 const norm=(a,b)=>a<b?`${a},${b}`:`${b},${a}`,D=(i,j,k)=>(p[j][0]-p[i][0])*(p[k][1]-p[i][1])-(p[j][1]-p[i][1])*(p[k][0]-p[i][0]);let cs=[];
 for(let i=0;i<E.length;i++)for(let j=0;j<i;j++){const [a,b]=E[i],[c,d]=E[j];if(D(a,b,c)*D(a,b,d)<0&&D(c,d,a)*D(c,d,b)<0)cs.push([i,j]);}
 const L=Array.from({length:10},(_,i)=>i<5?norm(i,(i+2)%5):norm((i+3)%5,(i+4)%5));
 const orbit=new Map;
 function rec(l,used){if(l.length===5){const V=L.map(x=>{const [a,b]=x.split(",").map(Number);return L.indexOf(norm(l[a],l[b]));});const e=E.map(([a,b])=>E.findIndex(([i,j])=>norm(i,j)===norm(V[a],V[b])));if(e.some(x=>x<0))throw Error("bad automorphism");
 const m=cs[0].flatMap(i=>cs[1].map(j=>norm(e[i],e[j]))).sort(),key=m.join(";");if(!orbit.has(key))orbit.set(key,{m,l});return;}for(let i=0;i<5;i++)if(!(used>>i&1))rec([...l,i],used|1<<i);}
 rec([],0);const opts=[...orbit.values()],repairs=[...new Set(opts.flatMap(o=>o.m))];const ids=new Map(repairs.map((e,i)=>[e,i]));const by=repairs.map((e,i)=>opts.map((o,j)=>o.m.includes(e)?j:-1).filter(i=>i>=0));const bm=opts.map(o=>o.m.reduce((a,r)=>a|1n<<BigInt(ids.get(r)),0n));

 return {cs,L,opts,repairs,bm,ids};
};
const fresh=(a,E)=>{
 const F=[],A=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){F.push([i,j]);if(E[i].every(v=>!E[j].includes(v)))A.push([i,j]);}
 const norm=(x,y)=>x<y?`${x},${y}`:`${y},${x}`, perm=[];
 function mk(l){if(l.length===5){perm.push(l);return;}for(let i=0;i<5;i++)if(!l.includes(i))mk([...l,i]);}mk([]);
 const maps=perm.map(l=>{const V=a.L.map(x=>{const [x1,x2]=x.split(",").map(Number);return a.L.indexOf(norm(l[x1],l[x2]));});return E.map(([i,j])=>E.findIndex(([u,v])=>norm(u,v)===norm(V[i],V[j])));});
 const seen=new Set(), opts=new Map(a.opts.map(o=>[o.m.join(";"),o])), reps=[];
 const key=C=>C.map(e=>norm(...e)).sort().join(";");
 function spherical(C){
 const hit=E.map((_,i)=>C.flatMap((c,j)=>c.includes(i)?[j]:[]));const dbl=hit.map((x,i)=>x.length===2?i:-1).filter(x=>x>=0);
 for(let flips=0;flips<1<<dbl.length;flips++){
 const dart=Array.from({length:13},()=>[]), arms=[[],[],[]];let id=0;
 for(let e=0;e<15;e++){
 let h=hit[e].slice(),fi=dbl.indexOf(e);if(fi>=0&&(flips>>fi&1))h.reverse();
 let path=[E[e][0],...h.map(x=>x+10),E[e][1]],base=id;
 for(let j=0;j+1<path.length;j++){dart[path[j]].push(id);dart[path[j+1]].push(id+1);id+=2;}
 h.forEach((q,j)=>arms[q].push([base+2*j+1,base+2*j+2]));
 }
 for(let j=0;j<3;j++){const [[a1,b],[c,d]]=arms[j];dart[10+j]=[a1,c,b,d];}
 const rr0=new Uint8Array(id),rr1=new Uint8Array(id),at=new Uint8Array(id),pass=new Uint16Array(id);
 dart.forEach((d,i)=>{for(let j=0;j<d.length;j++){at[d[j]]=i;rr0[d[j]]=d[(j+1)%d.length];rr1[d[j]]=d[(j+d.length-1)%d.length];}});
 for(let m=0;m<8192;m++){let faces=0;for(let j=0;j<id;j++)if(pass[j]!==m+1){faces++;for(let x=j;pass[x]!==m+1;){pass[x]=m+1;let y=x^1;x=(m>>at[y]&1)?rr0[y]:rr1[y];}}if(faces===10)return [flips,m];}
 } return null;
 }
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++){
 const C=[A[i],A[j],A[k]],key0=key(C);if(seen.has(key0))continue;
 const covers=F.filter(f=>C.every(e=>e.some(x=>f.includes(x)))).map(f=>norm(...f)); if(covers.length!==3||covers.some(c=>!a.ids.has(c)))continue;
 for(const l of maps)seen.add(key(C.map(e=>e.map(x=>l[x]))));
 if(a.opts.some(o=>covers.every(c=>o.m.includes(c))))continue;
 const witness=spherical(C);reps.push({C,covers,witness});if(!witness)continue;
 for(let j=0;j<maps.length;j++){const l=maps[j];const m=covers.map(c=>norm(...c.split(",").map(i=>l[+i]))).sort(),k=m.join(";");if(!opts.has(k))opts.set(k,{m,l:perm[j],C,witness});}
 }
 return {opts:[...opts.values()],reps,repairs:a.repairs};
};
const H=(rs,n=60)=>{
const M=rs.map(r=>r.map(BigInt));let k=0,piv=[];
for(let j=0;j<n;j++){
 let i=M.findIndex((r,i)=>i>=k&&r[j]);if(i<0)continue;[M[i],M[k]]=[M[k],M[i]];
 for(i=k+1;i<M.length;i++)while(M[i][j]!==0n){const q=M[k][j]/M[i][j];let r=M[k].map((x,t)=>t<j?0n:x-q*M[i][t]);M[k]=M[i];M[i]=r;}
 if(M[k][j]<0n)M[k]=M[k].map(x=>-x);
 const d=M[k][j];for(i=0;i<k;i++){let q=(M[i][j]-((M[i][j]%d+d)%d))/d;if(q)for(let t=j;t<n;t++)M[i][t]-=q*M[k][t];}
 piv.push([j,d.toString()]);k++;
}
return {rank:k,index:k<n?null:piv.reduce((z,p)=>z*BigInt(p[1]),1n).toString(),nonunit:piv.filter(x=>x[1]!=="1")};};
const inverse=(matrix)=>{
 const n=matrix.length,A=matrix.map((r,i)=>[...r.map(BigInt),...Array.from({length:n},(_,j)=>i===j?1n:0n)]);let sign=1n,den=1n;
 for(let j=0;j<n-1;j++){let k=A.findIndex((r,i)=>i>=j&&r[j]!==0n);if(k<0)throw Error("singular");if(k!==j){[A[j],A[k]]=[A[k],A[j]];sign=-sign;}
 const p=A[j][j];for(let i=j+1;i<n;i++){for(let t=j+1;t<2*n;t++){const x=A[i][t]*p-A[i][j]*A[j][t];if(x%den)throw Error("nonexact");A[i][t]=x/den;}A[i][j]=0n;}den=p;}
 const det=A[n-1][n-1]*sign, inv=Array.from({length:n},()=>new Array(n).fill(0n));
 for(let i=n-1;i>=0;i--)for(let j=0;j<n;j++){let x=A[i][n+j];for(let t=i+1;t<n;t++)x-=A[i][t]*inv[t][j];if(x%A[i][i])throw Error("noninteger");inv[i][j]=x/A[i][i];}
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(matrix[i].reduce((s,x,k)=>s+BigInt(x)*inv[k][j],0n)!==BigInt(i===j))throw Error("bad inv");
 let max=0n,amp=0n; const abs=x=>x<0n?-x:x;for(const r of inv){let sum=0n;for(const x of r){sum+=abs(x);if(abs(x)>max)max=abs(x);}if(sum>amp)amp=sum;}
 return {det:det.toString(),max:max.toString(),amp:amp.toString()};
};
const a=makeBase(p,E), b=fresh(a,E), ids=new Map(b.repairs.map((x,i)=>[x,i]));
const cv=r=>{const v=new Array(60).fill(0);for(const x of r.m)v[ids.get(x)]=1;return v;};
const sat=b.opts.slice(0,60).map(cv);
const types=b.reps.filter(x=>x.witness).map(o=>b.opts.filter(x=>JSON.stringify(x.C)===JSON.stringify(o.C)).map(cv));
if(String(types.map(T=>H([...sat,...T]).index))!=="3,3,1,49152")throw Error("indices");
const B=new Array(60).fill(0n);let rank=0;for(const r of sat){let w=r.reduce((s,x,i)=>x?s|1n<<BigInt(i):s,0n);for(let i=0;i<60;i++)if(w>>BigInt(i)&1n){if(B[i])w^=B[i];else{B[i]=w;rank++;break;}}}
if(rank!==39)throw Error("binary rank");
const cert={"t":116,"out":[16,1,2,52,51,48,18,8,53,32,0,20,56,36,58,43,10,21,4,39,44,50,28,41,17,42,34,26,55,24,13,31,9,54,47,14,33,22,5],"extra":[0,1,2,3,6,7,8,12,13,14,18,19,24,25,30,31,34,35,38,42,50]};
const U=[...cert.out.map(i=>sat[i]),...cert.extra.map(i=>types[2][i])];
const check=inverse(U);
if(check.det!=="-1"||check.max!=="320"||check.amp!=="4449")throw Error("inverse");
console.log({rank,...check});
```
