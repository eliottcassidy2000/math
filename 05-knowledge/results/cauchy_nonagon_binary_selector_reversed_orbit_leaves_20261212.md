# A reversed edge orbit adds one leaf to the binary selector merge tree

The [odd-prime orbit merge rule](https://github.com/eliottcassidy2000/math/commit/caf4cadb9dc5c74fae6129568af8baca5482be4b) leaves out even palettes because reversing edge orbits no longer vanish. Here is the corresponding characteristic-two rule. It works for a finite connected simple graph and an arbitrary graph automorphism g. It extends [Fermat's independent merge-tree and lifting description](https://github.com/eliottcassidy2000/math/commit/730ce4fffe37c62ed73ce42d4444d17d876f90c8).

## Additive rule

Give vertex orbit A height h_A=v₂(l_A), where l_A is its length. Use the usual quotient incidence graph, with edges between vertex orbits at the larger endpoint height. **For each edge orbit whose return reverses the endpoints, attach a new leaf to its vertex orbit A at birth height h_A−1.** Both endpoints are in A, and h_A≥1. The edge joining the leaf to A has height h_A.

The positive merge lifetimes of this augmented graph are exactly the 2-primary Smith exponents for the additive selector quotient. If d is the characteristic-zero fixed dimension of the original additive selector quotient, then its number of fixed classes modulo 2^k is
```
2^(k d + sum min(k, lifetime)).
```

To prove the leaf rule, a reversed edge orbit on a vertex orbit of length l_A connects opposite vertices of that cycle, so its edge orbit has length l_A/2. In the signed edge coinvariants it is one generator with relation 2e=0. The projected incidence along it sends a potential at a representative of A to ±1: over one coherently oriented orbit each vertex is an endpoint once. Include the presentation column for 2e=0, and transpose the whole presentation to read its nonzero Smith factors. The row at the reversed orbit is then x_A=2y, up to a unit. This is exactly the relation from a new generator y at height h_A−1 attaching at height h_A. Ordinary rows are unchanged. The component-merger proof now applies verbatim, including every higher power of two. The free rank d is unchanged because adjoining a torsion coordinate to the edge space does not change its rational rank.

## Affine orientation is not the unsigned additive action

In a reference edge orientation, let reversal act on the palette by x→−1−x. Modulo two this is the usual toggle of an arrow. A fixed switching class exists if the translation part of g can be removed by switching and a change of representative. In the edge coinvariants that translation has zero coordinate on every preserving orbit, by telescoping, and odd coordinate on every reversing orbit, because the return is x→−1−x. Therefore solve the ordinary orbit rows homogeneously modulo 2^k and require x_A odd at every reversed orbit. Equivalently use the augmented rows x_A−2y=1 at those leaves instead of zero.

At k=1 this is a particularly small test: no reversed orbit may lie in a height component anchored by any neighbor of lower height. At general k, diagonalize the ordinary rows by merging as in the odd-prime proof. Replacing a dying root by its difference from the older root introduces a variable constrained by 2^lifetime. Its parity is free precisely when lifetime≥k. Express the required x_A parities in these coordinates and solve an ordinary binary system. Thus there is an exact decision procedure at every k; when a fixed class exists, it is a translate of the additive fixed space and has the same count. This assertion is about existence of some fixed class, not lifting every individual class.

## The 432 nonagon relabelings

The replay checks the merge algorithm against direct modular elimination through 16. Every ordinary lifetime is ≤3, so the parity test stabilizes by 16 and gives existence at all higher powers as well.

| Affine order | Maps | Tame dimension | Reversed orbits | Positive augmented lifetimes | Affine fixed class? |
|--:|--:|--:|--:|:--|:--|
| 1 | 1 | 43 | 0 | none | yes |
| 2 | 9 | 23 | 0 | none | yes |
| 2 | 36 | 20 | 3 | 1,1,1 | no |
| 3 | 32 | 13 | 0 | none | yes |
| 3 | 48 | 15 | 0 | none | yes |
| 4 | 54 | 11 | 2 | 1 | yes |
| 6 | 72 | 7 | 0 | none | yes |
| 6 | 72 | 6 | 1 | 1 | no |
| 8 | 108 | 6 | 1 | none | yes |

In particular an order-eight map reverses an orbit but produces no factor of two; that leaf replaces the oldest root without generating a positive lifetime. Burnside gives **20,362,205,072** unshifted additive binary orbits, versus **20,361,506,000** orientation orbits, recovering [Fermat's binary count](https://github.com/eliottcassidy2000/math/commit/a1187819b7c959456593730f32a0a0487905df19). The difference comes exactly from 36 order-two and 72 order-six maps. Neither count is an ordinary unlabelled tournament count or evidence about actual Gilbreath rows.

## Replay

```js
const f=x=>(x%3+3)%3;
const points=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]);
const forms=[[1,0],[0,1],[1,1],[2,1]];
const lines=forms.flatMap(([a,b])=>[0,1,2].map(r=>points.reduce((M,[x,y],i)=>f(a*x+b*y)===r?M|1<<i:M,0)));
const idx=new Map(lines.map((m,i)=>[m,i]));
const edges=[];for(let i=0;i<12;i++)for(let j=i+1;j<12;j++)if(lines[i]&lines[j])edges.push([i,j]);
const ids=new Map(edges.map(([i,j],k)=>[12*i+j,k]));
const by={};const stats={}, cnt={}, affine={}, depth={};
function solve(rows,n,k) {
 const m=1<<k, mod=x=>x&(m-1);
 const v=x=>{x=mod(x);return x?31-Math.clz32(x&-x):k;};
 const A=rows.map(r=>r.map(mod));let rank=0, tors=[];
 while(rank<A.length&&rank<n){
  let w=k, x=-1,y=-1;
  for(let i=rank;i<A.length;i++)for(let j=rank;j<n;j++)if(v(A[i][j])<w){w=v(A[i][j]);x=i;y=j;}
  if(w===k)break;
  [A[rank],A[x]]=[A[x],A[rank]];
  for(const D of A)[D[rank],D[y]]=[D[y],D[rank]];
  let b=A[rank][rank]>>w, inv=1;while(mod(b*inv)!==1)inv+=2;
  for(let j=rank;j<=n;j++)A[rank][j]=mod(A[rank][j]*inv);
  if(A[rank][n]%(1<<w))return {ok:false};
  for(let i=rank+1;i<A.length;i++){const g=A[i][rank]>>w;for(let j=rank;j<=n;j++)A[i][j]=mod(A[i][j]-g*A[rank][j]);}
  if(w)tors.push(w);rank++;
 }
 return {ok:A.slice(rank).every(r=>r[n]===0),tors,rank};
}let asum=0n;
let bsum=0n;
function levels(Q){
 const orb=Array(Q.length).fill(-1),len=[];
 for(let i=0;i<Q.length;i++)if(orb[i]<0){let k=i,n=0;do{orb[k]=len.length;k=Q[k];n++;}while(k!==i);len.push(n);}
 return {orb,len};
}
const v2=n=>{let h=0;while(n%2===0){h++;n/=2;}return h;};
for(const u of points)for(const v of points)if(f(u[0]*v[1]-v[0]*u[1]))for(const t of points){
 const P=points.map(([x,y])=>3*f(u[0]*x+v[0]*y+t[0])+f(u[1]*x+v[1]*y+t[1]));
 const Q=lines.map(m=>idx.get(P.reduce((z,q,i)=>m>>i&1?z|1<<q:z,0)));
 const {orb,len}=levels(Q), h=len.map(v2), edges0=[];
 for(const [i,j] of edges)if(orb[i]!==orb[j])edges0.push([orb[i],orb[j]]);
 const T=edges.map(([i,j])=>[ids.get(12*Math.min(Q[i],Q[j])+Math.max(Q[i],Q[j])), +(Q[i]>Q[j])]);
 const seen=new Set(), revOrbs=new Set();let good=0,rev=0;
 for(let i=0;i<54;i++)if(!seen.has(i)){
  let s=0,k=i;do{seen.add(k);s^=T[k][1];k=T[k][0];}while(k!==i);
  if(!s){good++;continue;}rev++;
  const a=orb[edges[i][0]],b=orb[edges[i][1]];
  if(a!==b||h[a]<1)throw Error("reverse geometry");
  revOrbs.add(a);const j=h.length;h.push(h[a]-1);edges0.push([a,j]);
 }
 const tpar=len.map((_,i)=>i);
function tr(i){while(tpar[i]!==i)i=tpar[i];return i;}
for(const [a,b] of edges0)if(a<len.length&&b<len.length&&h[a]===h[b])tpar[tr(a)]=tr(b);
const anchored=new Set();
for(const [a,b] of edges0)if(a<len.length&&b<len.length&&h[a]!==h[b])anchored.add(tr(h[a]>h[b]?a:b));
const feasible=[...revOrbs].every(a=>!anchored.has(tr(a)));
const hp=len.map(v2), par0=len.map((_,i)=>i), death=len.map(()=>Infinity);
function rr(i){while(par0[i]!==i)i=par0[i];return i;}
for(const [a,b] of edges0.filter(([a,b])=>a<len.length&&b<len.length).sort((u,v)=>Math.max(...u.map(i=>hp[i]))-Math.max(...v.map(i=>hp[i])))){
 let x=rr(a),y=rr(b);if(x===y)continue;if(hp[x]>hp[y])[x,y]=[y,x]; par0[y]=x;death[y]=Math.max(hp[a],hp[b])-hp[y];
}
function test(k){
 const base=new Map();
 for(const a of revOrbs){
  let m=1, i=a;while(true){
   if(death[i]>=k)m^=1<<(i+1);
   if(par0[i]===i||hp[par0[i]]!==hp[i])break;i=par0[i];
  }
  while(m>1){const j=31-Math.clz32(m);if(!base.has(j)){base.set(j,m); m=0;break;}m^=base.get(j);}
  if(m===1)return false;
 }
 return true;
}
let q=P,nn=1;while(q.some((v,i)=>v!==i)){q=q.map(i=>P[i]);nn++;}
 const par=h.map((_,i)=>i);function root(i){while(par[i]!==i)i=par[i];return i;}
 const life=[];
 for(const [a,b] of edges0.sort((e,f)=>Math.max(...e.map(i=>h[i]))-Math.max(...f.map(i=>h[i])))){
  const x=root(a),y=root(b);if(x===y)continue;const w=Math.max(h[a],h[b])-Math.max(h[x],h[y]);if(w)life.push(w);if(h[x]<=h[y])par[y]=x;else par[x]=y;
 }
 life.sort((a,b)=>a-b);
 const d=good-len.length+1;
 const tag=[nn,d,rev,life.join(" ")].join("|");stats[tag]=(stats[tag]||0)+1;
 const k=[nn,life.join(" ")].join("|");cnt[k]=(cnt[k]||0)+1;
 const ways=1n<<BigInt(d+life.length);bsum+=ways;if(feasible)asum+=ways;
 const aa=affine[nn]??=[0,0];aa[+feasible]++;
 const pattern=[1,2,3,4].map(k=>{
  const N=h.length;
  const rows=edges0.map(([a,b])=>{const D=Array(N+1).fill(0);
    if(b>=len.length){D[a]=1;D[b]=-2;D[N]=1;}else{
      const e=Math.max(h[a],h[b]);D[a]=1<<(e-h[a]);D[b]=-(1<<(e-h[b]));
    }return D;
  });
  const truth=solve(rows,N,k).ok;
  if(truth!==test(k))throw Error("direct solution mismatch");
  const s=solve(rows.map(r=>{const c=r.slice();c[N]=0;return c;}),N,k);
  const found=s.tors.reduce((z,x)=>z+x,0)+k*(len.length-1-s.rank+(h.length-len.length));
  if(found!==life.reduce((z,x)=>z+Math.min(x,k),0))throw Error("direct Smith valuation");
  return +truth;
 }).join("");if((pattern[0]==="1")!==feasible)throw Error("mod 2 mismatch");
 const xx=depth[nn]??={};xx[pattern]=(xx[pattern]||0)+1;
}
if(bsum/432n!==20362205072n||asum/432n!==20361506000n)throw Error("Burnside");
console.log({depth,stats,affine,additive:String(bsum/432n),orientations:String(asum/432n)});
```
