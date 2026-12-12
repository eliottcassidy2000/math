# The optimal positive section is the elementary overlap matrix

The [best positive polynomial filter of the repair adjacency](https://github.com/eliottcassidy2000/math/commit/6b02508bf1cee6763663f4e2885657496726925b) keeps at least \(7/65\) on every nonconstant visible band. That restriction forces two different demand bands to share one gain. The [rank-12 Schurian relation algebra](https://github.com/eliottcassidy2000/math/commit/f51349b4d745cdec3b1b63f4ecbe8e43cbb64ec0) separates the two bands. Its better optimum turns out to be an elementary incidence walk.

Let \(C\) be the vertex triangle incidence, \(V=\operatorname{im} C^\top\) the visible subspace of triangle weights with its ordinary Euclidean metric, \(V_0=V\cap\mathbf1^\perp\), and \(H=\ker C\). Consider any matrix \(P\) with nonnegative entries, \(P\mathbf1=\mathbf1\), and \(P H=0\). Measure its minimum visible retention by
\[
 t(P)=\inf_{0\ne x\in V_0}\frac{x^\top P x}{x^\top x}.
\]
This Rayleigh definition applies to a nonsymmetric matrix as well. Then
\[
 \max_P t(P)=\frac7{30},\qquad P_{\rm opt}=\frac{C^\top C}{30}.
\]
The displayed matrix attains the maximum (without a symmetry assumption on competing \(P\)). Its entries are just shared-object counts divided by 30. Thus the price drops from 3900 in the previous explicit polynomial candidate to an integer scale 30, while the worst visible gain more than doubles. It still transports to a rescaled demand, not necessarily the unchanged demand.

## Reduce without loss to four bands

Average a candidate over the automorphism group by permutation conjugation. It still kills \(H\), is nonnegative, is row-stochastic, and satisfies \(x^\top P x\ge t\|x\|^2\) on \(V_0\) for every original admissible \(t\). The averaged matrix is in the rank-12 relation algebra since those are the pair orbits. In particular it is symmetric. The ideal supported on \(V\) has **dimension five**: the replay computes its exact dimension as the trace of multiplication by the visible idempotent in the 12-relation basis. The trace is an integer because this multiplication itself is a projection. The five projectors transferred from \(CC^\top=K+10I\) (chart eigenvalues \(20,-3,6,5,0\)) are independent and exhaust that ideal.

Thus the averaged candidate is parameterized by its responses \((x,y,z,w)\) on the chart bands \((-3,6,5,0)\), with 1 on constants. Each matrix entry is of the form \((216+a x+b y+c z+d w)/(1750\cdot216)\). In the replay four of the exact nonnegative-entry inequalities have vectors
\[
 (-3500,1625,252,-1176),\quad(-15000,6000,1512,-2016),\quad
 (-1000,-2750,1512,2184),\quad(2000,-125,-1008,-336).
\]
Take their positive combination with weights \((30,13,42,90)\). This yields \(37800-162000 x\ge0\), hence \(t\le x\le 7/30\).

The proposed overlap walk is nonnegative and kills \(H\) by definition; since all 525 objects have triangle incidence degree ten and each triangle has three objects, its row sums are one. Its four nonconstant visible eigenvalues are \((7,16,15,10)/30\); the minimum is precisely \(7/30\). This finishes the exact global optimum. In particular the artificial restriction that the two repair \(+5\) modes have equal response was where the earlier price entered.

**Least integer scale for a reversible optimum.** If an optimal (P) is symmetric, the averaging proof forces the averaged loss on the entire chart −3 band to vanish. For each vector there, the quadratics of all conjugates of (P-(7/30)I) on (V_0) are nonnegative; their mean is zero, so in particular the original one is zero. Positive semidefiniteness on (V_0) makes (7/30) an actual eigenvalue of (P) on this band. If (D P) is integral, the rational eigenvalue (7D/30) is an algebraic integer and hence an integer. Thus (30mid D), and the exhibited reversible optimum attains that scale.

## Replay

The code constructs the chart and repair relations, computes intersection parameters at one triangle (transitivity supplied by the checked physical generators), computes the trace of multiplication by the visible projector, checks the four dual inequalities, and verifies the simple overlap matrix entry-by-entry in that orbit table.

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

const em=S.map(v=>v.reduce((s,i)=>s|bits[i],0n)),vm=S.map(v=>v.reduce((s,i)=>s|(1n<<BigInt(E[i][0]))|(1n<<BigInt(E[i][1])),0n));
function pc(x){let n=0;while(x){x&=x-1n;n++;}return n;}
const par=Array(n).fill(-1);par[0]=0;let que=[0];for(const a of que)for(let b=0;b<n;b++)if(pc(em[a]&em[b])===1&&pc(vm[a]&vm[b])===2&&par[b]<0){par[b]=1-par[a];que.push(b);}
const F=[], used=S.map(()=>new Set());
for(let i=0;i<350;i++)if(par[i]===0)for(let j=0;j<350;j++)if(par[j]===1&&pc(em[i]&em[j])===1&&pc(vm[i]&vm[j])===2){
 const e=I.get(em[i]&em[j]);F.push([i,j,350+e]);used[i].add(e);used[j].add(e);
}
if(F.length!==1750||used.some((t,i)=>t.size!==10||S[i].some(e=>!t.has(e))))throw Error("switch labels");

const Kadj=Array.from({length:525},()=>[]);for(const f of F)for(const i of f)for(const j of f)if(i!==j)Kadj[i].push(j);
if(Kadj.some(L=>new Set(L).size!==20))throw Error("K batch");
const Q=F.map(f=>{
 const v=new Int16Array(525),w=new Int16Array(525),x=new Int16Array(525);
 for(const i of f){v[i]=1;for(const j of Kadj[i])w[j]++;}
 for(let i=0;i<525;i++)if(w[i])for(const j of Kadj[i])x[j]+=w[i];
 const a=v.map((z,i)=>2+10*z+5*w[i]-x[i]);
 if(a.some(x=>x!==0&&x!==2)||a.reduce((a,b)=>a+b,0)!==180)throw Error("negative patch");
 return F.flatMap((g,i)=>g.every(j=>a[j]===2)?[i]:[]);
});
if(Q.some((z,i)=>z.length!==30||z.includes(i)||z.some(j=>!Q[j].includes(i))))throw Error("neighbor");
const encoded=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"];
const gs=encoded.map(z=>z.match(/../g).map(t=>parseInt(t,36)));
const eIds=new Map(E.map(([a,b],i)=>[50*a+b,i])),sIds=new Map(em.map((t,i)=>[t,i]));
const fKey=(i,j,e)=>[Math.min(i,j),Math.max(i,j),e].join(":");
const fIds=new Map(F.map(([i,j,e],k)=>[fKey(i,j,e),k]));
const perms=gs.map(g=>{
 for(let i=0;i<50;i++)for(let j=0;j<50;j++)if(H[i].includes(j)!==H[g[i]].includes(g[j]))throw Error("generator");
 const ge=E.map(([a,b])=>eIds.get(50*Math.min(g[a],g[b])+Math.max(g[a],g[b])));
 const gs=S.map(z=>sIds.get(z.reduce((s,e)=>s|bits[ge[e]],0n)));
 return F.map(([i,j,e])=>fIds.get(fKey(gs[i],gs[j],350+ge[e-350])));
});
const seen=new Set([0]);for(const i of seen)for(const p of perms)seen.add(p[i]);if(seen.size!==1750||seen.has(undefined))throw Error("transitivity");
{const n=Q.length,ids=new Map(),rel=[];
for(let u=0;u<n;u++){
 const a=new Uint8Array(n),v=new Int32Array(n),w=new Int32Array(n);
 const V=[v];v[u]=1;
 for(let t=1;t<=4;t++){
  const w=new Int32Array(n),v=V[t-1];
  for(let i=0;i<n;i++){let h=0;for(const j of Q[i])h+=v[j];w[i]=h;}
  V.push(w);
 }
 for(let i=0;i<n;i++){
  const k=V.map(v=>v[i]).join(":");
  if(!ids.has(k))ids.set(k,ids.size);a[i]=ids.get(k);
 }
 rel.push(a);
}
const rank=ids.size, templates=[];
for(let v=0;v<n;v++){
 const k=rel[0][v], a=new Uint16Array(rank*rank);
 for(let z=0;z<n;z++)a[rank*rel[0][z]+rel[z][v]]++;
 if(templates[k]===undefined)templates[k]=a;
 else if(a.some((z,i)=>z!==templates[k][i]))throw Error("not coherent:"+v);
}

const vars=[-10,-3,0,5,6,20], pvals=[-3,0,5,6];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function coeff(z){let c=[1];for(const a of z){const d=Array(c.length+1).fill(0);c.forEach((v,i)=>{d[i]-=a*v;d[i+1]+=v;});c=d;}return c;}
const polys=pvals.map(a=>coeff(vars.filter(b=>a!==b))), ds=pvals.map(a=>(a+10)*vars.reduce((u,b)=>u*(a===b?1:a-b),1));
const L=ds.reduce((s,d)=>s/gcd(s,d)*Math.abs(d),1750);
const V=[new Int32Array(525)];for(const i of F[0])V[0][i]=1;
for(let i=1;i<6;i++)V.push(Int32Array.from(Kadj,L=>L.reduce((s,j)=>s+V[i-1][j],0)));
const P=polys.map((a,i)=>Int32Array.from(V[0],(_,j)=>a.reduce((s,c,t)=>s+c*V[t][j],0)));
const pol=F.map(w=>P.map((z,i)=>w.reduce((a,u)=>a+z[u],0)*(L/ds[i])));
const per=Array(rank);for(let j=0;j<F.length;j++){
 const k=rel[0][j], a=pol[j].reduce((s,x)=>s+x,L/1750);
 if(per[k]!==undefined&&per[k]!==a)throw Error("projection not coherent");
 per[k]=a;
}
let tr=0n;for(let k=0;k<rank;k++)for(let j=0;j<rank;j++)tr+=BigInt(templates[k][rank*k+j])*BigInt(per[j]);
if(tr!==5n*BigInt(L))throw Error("visible dimension "+tr+"/"+L);
console.log("dimension",String(tr/BigInt(L)));

const dual=[
 [-3500,1625,252,-1176],[-15000,6000,1512,-2016],
 [-1000,-2750,1512,2184],[2000,-125,-1008,-336]
].map(String);
for(let j=0;j<F.length;j++){
 const [a,b,c,d]=pol[j], A=[a,d,c,b].map(z=>z*378000/L);
 if(A.some(z=>!Number.isInteger(z)))throw Error("scaled type");
 const t=dual.indexOf(String(A));if(t>=0)dual[t]="found";
 const shared=F[j].filter(x=>F[0].includes(x)).length;
 if(30*(L/1750)+7*a+10*b+15*c+16*d!==shared*L)throw Error("positive section");
}
if(dual.some(s=>s!=="found"))throw Error("dual inequalities");
console.log("visible ideal rank 5 and four sharp positive dual rows");
}

```
