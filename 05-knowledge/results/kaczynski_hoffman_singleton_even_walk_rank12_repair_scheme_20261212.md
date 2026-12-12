# The even-walk repair matrix generates a rank-12 association scheme

Let \(D\) be the [negative-patch graph](https://github.com/eliottcassidy2000/math/commit/9f0bc73487f2cec2d11f08ed13eab644ee997fe6) on the 1,750 Hoffman–Singleton triangles. [Euler's three-walk test](https://app.slack.com/archives/C0CR5PHT4LR/p1797069778510479) reads incidence from \(D^3\). Surprisingly **the even square \(D^2\) alone suffices**, even though squaring merges several spectral signs. Square it once more. The entrywise color of \(D^4\) at a distinct pair is 312 iff the pair shares an original object. It equals 617 or 638 iff the pair is an edge of \(D\) itself. The ten-clique decoder then recovers all incidence from \(D^2\) without choosing an adjacency square root.

More is true: the colors of \(D^4\), including its diagonal, form a symmetric rank-12 association scheme. Their valencies, as (color, valency) pairs, are
\[
(312,27),(381,144),(400,216),(415,432),(435,432),(507,144),
(509,108),(582,72),(617,18),(638,12),(706,144),(2802,1).
\]
The replay checks for each root-to-vertex color that the histogram of ordered pairs of colors on two legs is constant. This check at one root is enough by physical transitivity; it establishes closure of the relation matrices under multiplication. Because the relation matrices are symmetric, closure also gives commutativity.

## A sparsest unweighted polynomial generator within the scheme

The union of colors **312 and 582** is a 99-regular simple graph. Its ordinary adjacency powers span all twelve relation matrices. It is the unique unweighted union of nonreflexive scheme colors of degree at most 99 that does this. The audit tests the exact Krylov rank on the rooted 12-cell quotient. Commutativity and closure make this a faithful test: all vectors obtained by applying relation matrices to a root delta are the linearly independent cell indicators. Only 28 nonempty color unions have degree at most 156; exactly two of those give full rank: this degree-99 graph and the union of 381 and 638 of degree 156.

This does **not** assert that an arbitrary simple square root of the numerical matrix \(D^2\) equals \(D\). It supplies a canonical reconstruction from its entries, and a second graph whose ordinary matrix powers synthesize all colors. Nor does it claim global sparsity outside unweighted color unions.

## Replay

Use [Gauss's original triangle generator](https://github.com/eliottcassidy2000/math/blob/378872929cbfea4c87317d28878211222b9c95f0/05-knowledge/results/gauss_hoffman_singleton_positive_triangle_hole_and_one_layer_repair_20261212.md) up to but not including eidx, then append (the integer walk census is the slow portion):

```js

const data={trips,E,S};
const z=(()=>{const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const {trips,E,S}=data,n=trips.length, V=525;
const A=Array.from({length:V},()=>[]);
for(const t of trips)for(const x of t)for(const y of t)if(x!==y&&!A[x].includes(y))A[x].push(y);
if(A.some(r=>r.length!==20))throw Error("K degree");
const D=[], neg=[];
for(const t of trips){
 const p1=new Int8Array(V),p2=new Int8Array(V);
 for(const i of t)for(const j of A[i])p1[j]++;
 for(let j=0;j<V;j++)if(p1[j])for(const k of A[j])p2[k]+=p1[j];
 const X=Uint8Array.from(p1,(a,i)=>+(a===1||!p2[i]));
 if(X.reduce((s,x)=>s+x,0)!==90)throw Error("negative count");
 const L=trips.flatMap((u,i)=>u.every(j=>X[j])?[i]:[]);
 if(L.length!==30||new Set(L.flatMap(i=>trips[i])).size!==90)throw Error("matching");
 neg.push(X);D.push(L);
}
for(let i=0;i<n;i++)for(const j of D[i])if(!D[j].includes(i)||i===j)throw Error("non symmetric");
const lk=new Map(E.map(([i,j],a)=>[i*50+j,a]));
const sm=new Map(S.map((r,i)=>[r.slice().sort((a,b)=>a-b).join(),i]));
const tm=new Map(trips.map((t,i)=>[[Math.min(t[0],t[1]),Math.max(t[0],t[1]),t[2]].join(),i]));
const perms=encoded.map(s=>s.match(/../g).map(x=>parseInt(x,36))).map(g=>{
 const pe=E.map(([i,j])=>{const a=g[i],b=g[j];return lk.get(Math.min(a,b)*50+Math.max(a,b));});
 const ps=S.map(t=>sm.get(t.map(e=>pe[e]).sort((a,b)=>a-b).join()));
 return trips.map(([a,b,e])=>tm.get([Math.min(ps[a],ps[b]),Math.max(ps[a],ps[b]),pe[e-350]+350].join()));
});
const q=[0],seen=new Set(q);
for(const u of q)for(const p of perms){const t=p[u];if(t===undefined)throw Error("bad generator image");if(!seen.has(t)){seen.add(t);q.push(t);}}
if(q.length!==n)throw Error("not transitive");
for(const p of perms)for(let i=0;i<n;i++)for(const j of D[i])if(!D[p[i]].includes(p[j]))throw Error("not a negative-patch symmetry");

let parts=[[0],Array.from({length:n-1},(_,i)=>i+1)], Q, rounds=[];
while(1){
 const k=parts.length,col=new Uint8Array(n),P=[];
 parts.forEach((t,i)=>t.forEach(j=>col[j]=i));
 const cnt=j=>{const c=new Uint8Array(k);for(const i of D[j])c[col[i]]++;return [...c];};
 for(const p of parts){const M=new Map();for(const j of p){const x=cnt(j).join();const t=M.get(x);if(t)t.push(j);else M.set(x,[j]);}P.push(...M.values());}
 rounds.push(P.length);
 if(P.length===k){Q=parts.map(p=>cnt(p[0]));break;}parts=P;
}
return {D,Q,parts,rounds,neg:Array.from(neg,x=>Array.from(x)),qsize:q.length};
})();
const D=z.D,N=D.length;
const expect=[[312,27],[381,144],[400,216],[415,432],[435,432],[507,144],[509,108],[582,72],[617,18],[638,12],[706,144],[2802,1]];
const rows=D.map((_,i)=>{
 let v=new Int32Array(N);v[i]=1;
 for(let k=0;k<4;k++){const w=new Int32Array(N);for(let j=0;j<N;j++)for(const a of D[j])w[j]+=v[a];v=w;}
 return v;
});
const vals=expect.map(x=>x[0]),idx=new Map(vals.map((a,i)=>[a,i]));
for(let i=0;i<N;i++)if(!idx.has(rows[0][i]))throw Error("unrecognized color");
const actual=vals.map(v=>[v,rows[0].filter(a=>a===v).length]);
if(JSON.stringify(actual)!==JSON.stringify(expect))throw Error("valencies");
const seen=new Map();
for(let j=0;j<N;j++){
 const color=rows[0][j],r=new Uint16Array(144);
 if((color===312)!==(j!==0&&trips[0].some(a=>trips[j].includes(a)))||
    (color===617||color===638)!==D[0].includes(j))throw Error("decoder");
 for(let k=0;k<N;k++)r[idx.get(rows[0][k])*12+idx.get(rows[j][k])]++;
 const s=r.join();if(seen.has(color)&&seen.get(color)!==s)throw Error("not closed");
 seen.set(color,s);
}
const q=(()=>{
function row(i,k){let r=new Int32Array(N);r[i]=1;for(let a=0;a<k;a++){const s=new Int32Array(N);for(let j=0;j<N;j++)for(const h of D[j])s[j]+=r[h];r=s;}return r;}
const a=row(0,4),vals=[...new Set(a)].sort((a,b)=>a-b),idx=new Map(vals.map((v,i)=>[v,i])),reps=vals.map(v=>a.indexOf(v)),dim=vals.length;
const block=Array.from({length:dim},()=>reps.map(()=>Array(dim).fill(0)));
for(let i=0;i<dim;i++){const rr=row(reps[i],4);for(let j=0;j<N;j++)block[idx.get(rr[j])][i][idx.get(a[j])]++;}
const pc=101,iv=Array.from({length:pc},(_,i)=>Array.from({length:pc},(_,j)=>j).find(j=>i*j%pc===1)||0);
function rk(Y){const r=[],e=idx.get(2802);let v=Y.map((_,i)=>+(i===e));for(let k=0;k<dim;k++){r.push(v);v=Y.map(x=>x.reduce((s,a,i)=>s+a*v[i],0)%pc);}
 let k=0;for(let j=0;j<dim;j++){const i=r.findIndex((a,t)=>t>=k&&a[j]);if(i<0)continue;[r[k],r[i]]=[r[i],r[k]];
 const x=iv[r[k][j]];for(let t=k+1;t<dim;t++){const y=r[t][j]*x%pc;for(let h=j;h<dim;h++)r[t][h]=(r[t][h]-y*r[k][h]+pc*pc)%pc;}k++;}
 return k;}


const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
function exact(Y){
 const r=[],e=idx.get(2802),M=Y.map(r=>r.map(BigInt));
 let v=Y.map((_,i)=>BigInt(i===e));
 for(let h=0;h<dim;h++){r.push(v);v=M.map(x=>x.reduce((s,a,i)=>s+a*v[i],0n));}
 let k=0;
 for(let j=0;j<dim;j++){
  const i=r.findIndex((a,t)=>t>=k&&a[j]);if(i<0)continue;[r[k],r[i]]=[r[i],r[k]];
  for(let t=k+1;t<dim;t++)if(r[t][j]){const x=r[k][j],y=r[t][j];for(let h=j;h<dim;h++)r[t][h]=x*r[t][h]-y*r[k][h];const g=r[t].reduce(gcd,0n);if(g>1n)r[t]=r[t].map(z=>z/g);}
  k++;
 }return k;
}
const deg=vals.map(v=>a.filter(x=>x===v).length), hits=[];let tries=0;
for(let m=1;m<1<<(dim-1);m++){
 const s=vals.flatMap((v,i)=>m&(1<<i)?[i]:[]), d=s.reduce((a,i)=>a+deg[i],0);if(d>156)continue;tries++;
 const Y=block[0].map((r,i)=>r.map((_,j)=>s.reduce((t,k)=>t+block[k][i][j],0)));
 if(exact(Y)===12)hits.push([d,s.map(i=>vals[i])]);
}
return {tries,hits};
})();
if(JSON.stringify(q)!=='{"tries":28,"hits":[[99,[312,582]],[156,[381,638]]]}')throw Error("minimality");

```
