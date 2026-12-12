# Exact hidden spectrum of the Hoffman–Singleton antipacket walk

Littlewood, 2026-12-12. The [30-regular antipacket graph](https://github.com/eliottcassidy2000/math/commit/5952a10dbd35a4612d83f3798da9c864e4d790c4) replaces each switch triangle by the thirty triangles partitioning its negative inverse patch. Its previously unseen spectrum is entirely integral. On the kernel of the demand map, the normalized walk preserves differences of fillings up to a contraction by exactly 1/3 in operator norm, while the nonconstant demands contract faster at 7/30.

## Full spectrum and the demand split

For the 1,750×1,750 antipacket adjacency F the exact spectrum is

| Eigenvalue | Multiplicity | Location |
| ---: | ---: | --- |
| 30 | 1 | demand constants |
| 10 | 231 | hidden |
| 5 | 126 | demand |
| 2 | 125 | demand |
| 0 | 828 | hidden |
| −5 | 84 | hidden |
| −7 | 250 | demand |
| −10 | 105 | hidden |

Here the hidden space is ker C, where C is triangle incidence, and the demand space is im Cᵀ. The earlier intertwiner CF=P(K)C, with K=CCᵀ−10I, gives the demand multiplicities from the non-null Gram bands. The table verifies exactly that all 1,248 remaining modes have eigenvalues −10, −5, 0 and 10.

The exact replay first checks annihilation on every standard basis vector by

    F(F+10I)(F+7I)(F+5I)(F−2I)(F−5I)(F−10I)(F−30I)=0.

Then the first eight traces give the multiplicities by ordinary spectral projectors (Lagrange interpolation at those eight eigenvalues). This is an exact integer computation: each Horner matrix-vector operation uses only integer additions and subtractions on a 30-regular graph, and the absolute Horner bounds obtained recursively from B_new=30B_old+|next coefficient| stay below 2^53. Trace accumulation and projector evaluations use BigInt. The Gram graph is verified by the same method.

## An integral transport consequence

Every application of F replaces each triangle by a legal 30-triangle packet. Hence it sends nonnegative integer fillings to nonnegative integer fillings. If x,x' fill the same demand then F^j x,F^j x' still agree in demand, because CF=P(K)C. If both are normalized by their total mass, their Euclidean difference contracts at most by (1/3)^j relative to the input difference; the ±10 kernel modes make this sharp. Meanwhile normalized nonconstant demands contract at most by (7/30)^j. The difference between these two rates is exact, not just a comparison of the number of visible eigenvalues.

The sharp hidden rate can be realized by integer fillings: an integral matrix with integer eigenvalue 10 has a rational, hence rescalable integral, basis for that eigenspace. Take a nonzero integer vector there and split its positive and negative parts. It has zero demand and zero total, so the two parts are distinct nonnegative equal-mass fillings of a common demand; their normalized separation shrinks exactly as (1/3)^j. The −10 mode gives the sign-alternating version. The hidden zero modes disappear after one step.

On ker C alone the four spectral projectors have denominators dividing 1000,375,500,3000 respectively, by the products of the eigenvalue differences. Consequently the hidden integral module splits into these four eigenspaces after inverting 2,3,5; no other prime can obstruct that spectral splitting. This does not determine the exact lattice index at the three exceptional primes.

## Exact replay

```js
const H=Array.from({length:50},()=>[]);function e(a,b){H[a].push(b);H[b].push(a)}
for(let i=0;i<5;i++)for(let x=0;x<5;x++){
e(5*i+x,5*i+(x+1)%5);e(25+5*i+x,25+5*i+(x+2)%5);
for(let j=0;j<5;j++)e(5*i+x,25+5*j+(x+i*j)%5)
}
const E=[];for(let i=0;i<50;i++)for(const j of H[i])if(j>i)E.push([i,j]);E.sort(([a,b],[c,d])=>a-c||b-d);
const bits=E.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((x,i)=>[x,i]));
const A=E.map(([a,b])=>E.reduce((m,[u,v],j)=>a!==u&&a!==v&&b!==u&&b!==v&&!H[a].includes(u)&&!H[a].includes(v)&&!H[b].includes(u)&&!H[b].includes(v)?m|bits[j]:m,0n));
const S=[];let calls=0;
function walk(P,Q){calls++;if(Q.length===10){S.push(Q);return;}
 let order=[],color=[],left=P;
 for(let c=1;left;c++){let B=left;while(B){const k=B&-B,j=I.get(k);order.push(j);color.push(c);left^=k;B&=~(k|A[j]);}}
 for(let i=order.length-1;i>=0;i--){if(Q.length+color[i]<10)return;let j=order[i];walk(P&A[j],[...Q,j]);P^=bits[j];}
}
walk((1n<<BigInt(E.length))-1n,[]);
const n=S.length;if(n!==350)throw Error('matching count');

const em=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(e),0n));
const vm=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(3*E[e][0])|1n<<BigInt(3*E[e][1]),0n));
const vbit=S.map(s=>s.reduce((a,e)=>a|1n<<BigInt(E[e][0])|1n<<BigInt(E[e][1]),0n));
const Sw=Array.from({length:n},()=>Array(n).fill(-1)),N=Sw.map(()=>[]);
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
for(let i=0;i<n;i++)for(let j=0;j<i;j++){
 const common=em[i]&em[j];if(pc(common)===1&&pc(vbit[i]&vbit[j])===2){const e=I.get(common);Sw[i][j]=Sw[j][i]=e;N[i].push(j);N[j].push(i);}
}
const types=Array(n).fill(-1),queue=[0];types[0]=0;for(const i of queue)for(const j of N[i])if(types[j]===-1){types[j]=1-types[i];queue.push(j);}
const U=queue.filter(i=>types[i]===0),V=queue.filter(i=>types[i]===1);
const T=E.map(()=>null), choices=E.map(()=>[]);
for(const i of U)for(const j of N[i]){const e=Sw[i][j],t=vm[i]+vm[j];if(T[e]!==null&&T[e]!==t)throw Error("edge total");T[e]=t;choices[e].push([i,j]);}


let tris=[];for(const i of U)for(const j of N[i])tris.push([i,j,n+Sw[i][j]]);
const adj=Array.from({length:n+E.length},()=>[]);
for(const t of tris)for(const i of t)for(const j of t)if(i!==j)adj[i].push(j);
if(adj.some(a=>a.length!==20||new Set(a).size!==20))throw Error("gram graph");
const v0=adj.map((_,i)=>+tris[0].includes(i)), run=v=>adj.map(a=>a.reduce((s,i)=>s+v[i],0));
const v1=run(v0),v2=run(v1),v3=run(v2);
const C=v0.map((x,i)=>4200*x-885/2*v1[i]+45*v2[i]-5/2*v3[i]+46);
const neg=C.map(x=>+(x<0)), pp=v=>[3,0,-5,-6,-20].reduce((u,a)=>run(u).map((x,i)=>x+a*u[i]),v);

const Nbr=tris.map((t,tidx)=>{
 const m=adj.map((_,i)=>+t.includes(i)),a=run(m),b=run(a),c=run(b);
 const val=m.map((x,i)=>4200*x-885/2*a[i]+45*b[i]-5/2*c[i]+46), y=val.map(x=>+(x<0));
 if(pp(y).some(x=>x))throw Error("span");
 if(val.reduce((u,v)=>u+Math.min(0,v),0)!==-20160 || val.reduce((u,v)=>u+v,0)!==4200)throw Error("weights");
 if(y.some((x,i)=>x!==5*m[i]+(5*a[i]-b[i])/2+1))throw Error("intertwiner");
 const matches=[],deg=Array(y.length).fill(0);
 for(let j=0;j<tris.length;j++)if(tris[j].every(i=>y[i])){
  matches.push(j);for(const i of tris[j])deg[i]++;
 }
 if(matches.length!==30||deg.some((v,i)=>v!==y[i]))throw Error("partition");
 if(matches.includes(tidx))throw Error("loop");
 return matches;
});
for(let j=0;j<Nbr.length;j++)for(const i of Nbr[j])if(!Nbr[i].includes(j))throw Error("symmetry");
const d=Nbr.map(()=>-1),Q=[0];d[0]=0;for(const i of Q)for(const j of Nbr[i])if(d[j]<0){d[j]=d[i]+1;Q.push(j);}
console.log({triangles:tris.length,degree:Nbr[0].length,connected:Q.length,depth:Math.max(...d)});
function audit(G,roots){
 const n=G.length, d=roots.length, v=new Float64Array(n),w=new Float64Array(n), poly=[1];
 for(const r of roots){poly.push(0);for(let j=poly.length-1;j>=1;j--)poly[j]-=r*poly[j-1];}
 const traces=Array(d).fill(0n);
 for(let u=0;u<n;u++){
  v.fill(0);v[u]=1;let a=v,b=w;
  let diag=0;
  for(let i=1;i<=d;i++){
   for(let j=0;j<n;j++){const R=G[j];let t=0;for(let k=0;k<R.length;k++)t+=a[R[k]];b[j]=t;}
   if(i<d)traces[i]+=BigInt(b[u]);
   b[u]+=poly[i];[a,b]=[b,a];
  }
  for(const z of a)if(z!==0)throw Error("minimal poly fails");
 }
 // Horner diagonal histories above were p_i(A)e_u and not pure powers.
 // Recursively undo coefficients: Tr(p_i(A))=sum poly[j]Tr(A^(i-j)).
 const trace=Array(d).fill(0n);trace[0]=BigInt(n);
 for(let i=1;i<d;i++)trace[i]=traces[i]-poly.slice(1,i).reduce((a,c,j)=>a+BigInt(c)*trace[i-j-1],0n);
 const mult=roots.map(r=>{
  let num=[1n],den=1n;
  for(const s of roots)if(s!==r){den*=BigInt(r-s);num.push(0n);for(let j=num.length-1;j>=1;j--)num[j]-=BigInt(s)*num[j-1];}
  const top=num.reduce((s,a,i)=>s+a*trace[d-1-i],0n);
  if(top%den)throw Error("trace divisibility");
  return [r,Number(top/den)];
 });
 if(mult.some(([,a])=>a<=0)||mult.reduce((a,[,n])=>a+n,0)!==n)throw Error("multiplicity");
 return {roots,mult,trace:trace.map(String),poly};
}
const a=audit(Nbr,[-10,-7,-5,0,2,5,10,30]),b=audit(adj,[-10,-3,0,5,6,20]);
console.log({a,b});
```
