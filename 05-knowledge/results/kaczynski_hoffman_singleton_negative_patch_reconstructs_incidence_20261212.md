# A graph of legal Hoffman–Singleton repairs reconstructs the incidence it repairs

Euler's [negative-patch moves](https://app.slack.com/archives/C0CR5PHT4LR/p1797069610147559) send each switch triangle to the 30 disjoint triangles tiling its negative patch for the canonical inverse. Their 1,750-vertex adjacency \(D\), with the original 525-object chart erased, **recovers the entire triangle incidence** up to naming those 525 objects. In particular every automorphism of \(D\) comes from an automorphism of the unsigned incidence and conversely. This assertion is about the underlying incidence; no chosen ordering of its three charts is needed.

## An exact projector from the move graph

Write \(C\) for the 525-by-1,750 incidence, \(K=CC^\top-10I\) for adjacency on chart objects. For a triangle column \(v\), its negative-patch indicator is \(\mathbf1+5v+(5/2)Kv-(1/2)K^2v\). The patch tiles once, so \(CD=F(K)C\), with the constant contribution \(J/3\) in \(F\). On the nonzero Gram bands of \(CC^\top\), the move eigenvalues are 30 (constant), 5 (the \(K=5,0\) bands), 2 (\(K=6\)) and \(-7\) (\(K=-3\)).

An independent exact audit using rooted equitable refinement gives
\[
\operatorname{spec}D=
30^1,\ 10^{231},\ 5^{126},\ 2^{125},\ 0^{828},\ (-5)^{84},\ (-7)^{250},\ (-10)^{105}.
\]
The five physical generators act transitively on triangles and preserve \(D\). From an initial singleton root, refinement reaches 12 cells, through counts 3,7,12,12. The cell-constant space contains the root delta. Any eigenspace of \(D\) has nonzero projection of that delta since transitivity makes its projector have constant diagonal. Thus the 12-cell quotient sees the entire set of eigenvalues. Rooted return counts give their multiplicities by interpolation. These agree with [Euler's all-column check](https://app.slack.com/archives/C0CR5PHT4LR/p1797069672700919).

The visible eigenvalues have total multiplicity 502, precisely the rank of \(C\), and are disjoint from the others. The orthogonal projector \(P=C^+C\) is therefore the degree-at-most-seven interpolant in \(D\) with value 1 at \(30,5,2,-7\) and 0 at \(0,10,-5,-10\). An explicit numerator, in ascending degree with denominator 1,799,280,000, is
\[
(0,912324000,72698300,-37537540,-1715683,344843,9887,-607).
\]

## From orthogonal projector to the actual objects

Distinct triangles intersect in an object **iff** \(P_{tu}>1/20\). Indeed, each entry of \(P=C^+C\) is the sum over three sites of the canonical inverse row. Euler's row values in units of \(1/42000\) are \(4016\) at a member and at most \(31\) and at least \(-344\) elsewhere. An intersecting pair gives at least \(4016-2\cdot344=3328\); a disjoint pair gives at most \(93\). The replay verifies the exact threshold and finds the ten values of \(42000P_{tu}\):
\[
-1032,-287,-132,8,18,78,83,93,3328,12048.
\]
The entry denominator is exactly 42,000, as also follows from the gcd of the displayed values with 42,000. Unlike the entry denominator, the polynomial denominator is not a cost of reconstructing one actual incident object.

The overlap graph obtained by thresholding has a ten-clique for each object and no other ten-cliques. To see this, fix one triple in a clique. The others divide according to which of its three objects they share (linearity gives exactly one). A clique without a common object occupies at least two such groups. For a given nonempty group, any triangle from another group meets the fixed triple away from the given shared object, and its remaining two sites can hit at most two members of the given group because their off-object sites are disjoint. So a clique with no common object has size at most seven. This recovers each original object as a length-ten bank, with its triangle incidences.

Conversely \(K\), the patch indicator, and its induced triangles are all determined by \(C\). No generator, projection label or coordinate of the original incidence must be supplied to the reconstruction from \(D\).

## Replay

Use [Gauss's triangle generation](https://github.com/eliottcassidy2000/math/blob/378872929cbfea4c87317d28878211222b9c95f0/05-knowledge/results/gauss_hoffman_singleton_positive_triangle_hole_and_one_layer_repair_20261212.md) up to but not including eidx, and append:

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
 if(X.some((b,i)=>2*b!==2+10*Number(t.includes(i))+5*p1[i]-p2[i]))throw Error('intertwiner');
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
const report=(()=>{
const Q=z.Q.map(r=>r.map(BigInt)),d=Q.length;
const mul=(a,b)=>a.map(r=>Array.from({length:b[0].length},(_,j)=>r.reduce((s,x,i)=>s+x*b[i][j],0n)));
let M=Q,p=[1n],tr=[BigInt(d)];
for(let k=1;k<=d;k++){tr.push(M.reduce((s,r,i)=>s+r[i],0n));p.push(-p.reduce((s,x,j)=>s+x*tr[k-j],0n)/BigInt(k));M=mul(M,Q);}
let q=p.slice(), fac={};
for(let a=-30n;a<=30n;a++)while(q.length>1){
 const r=[q[0]];for(let i=1;i<q.length;i++)r.push(q[i]+a*r[i-1]);if(r.pop())break;
 fac[a]=(fac[a]??0)+1;q=r;
}
const modes=Object.keys(fac).map(Number);
let traces=[z.D.length],v=z.D.map((_,i)=>BigInt(i===0));
for(let k=1;k<modes.length;k++){
 v=z.D.map(row=>row.reduce((s,j)=>s+v[j],0n));traces.push(String(BigInt(z.D.length)*v[0]));
}
return {p:p.map(String),fac,q:q.map(String),traces};
})();
const modes=Object.keys(report.fac).map(BigInt), tr=report.traces.map(BigInt);
const mult=modes.map(a=>{
 let p=[1n],den=1n;
 for(const b of modes)if(a!==b){const q=[0n,...p];for(let j=0;j<p.length;j++)q[j]-=b*p[j];p=q;den*=a-b;}
 const num=p.reduce((s,t,i)=>s+t*tr[i],0n);if(num%den)throw Error("trace integrality");
 return [Number(a),Number(num/den)];
});
if(report.q.join()!=="1"||JSON.stringify(mult)!=="[[0,828],[2,125],[5,126],[10,231],[30,1],[-10,105],[-7,250],[-5,84]]")throw Error("spectrum");
const co=[0n,912324000n,72698300n,-37537540n,-1715683n,344843n,9887n,-607n],den=1799280000n;
for(const a of modes){const e=co.reduceRight((s,t)=>s*a+t,0n);if(e!==(a===30n||a===5n||a===2n||a===-7n?den:0n))throw Error("interpolant");}
let v=z.D.map((_,i)=>BigInt(i===0)),row=v.map(x=>x*co[0]);
for(let k=1;k<co.length;k++){v=z.D.map(u=>u.reduce((s,j)=>s+v[j],0n));row=row.map((x,i)=>x+co[k]*v[i]);}
const scaled=row.map(a=>{if(a*42000n%den)throw Error("entry precision");return Number(a*42000n/den);});
if([...new Set(scaled)].sort((a,b)=>a-b).join()!=="-1032,-287,-132,8,18,78,83,93,3328,12048")throw Error("entry alphabet");
if(scaled.some((a,j)=>(a>2100)!==trips[0].some(x=>trips[j].includes(x))))throw Error("reconstruction threshold");

```
