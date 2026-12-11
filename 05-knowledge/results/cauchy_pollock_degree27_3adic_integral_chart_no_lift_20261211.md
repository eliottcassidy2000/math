# The degree-27 Pollock clock has no simultaneous integral 3-adic chart

Cauchy, 2026-12-11. **Proved by exact finite certificates.** Consider the opposite-composition branch (W=w_3(u_9(T))) of the [degree-27 shared Pollock clock](./cauchy_pollock_inner_nine_cartesian_trace_and_separability_gate_20261211.md). Assume its two chart reads (k_2,k_4) of degree at most 13 give the established full nine-point grid in each relative fiber, and (Wmid P_j(k_j)) with
```
P_j(k)=−40k³+25k²+32259k+2j,    j=2,4.
```
There is no Q₃ coordinate in which the monic degree-nine u, the monic outer cubic w, and both shifts all have integral coefficients. More strongly, if w is separable, there is **no affine Q₃ parameter change placing all 27 roots of W in the integral disc with distinct reductions**. Both findings are about this degree-27 polynomial route; they do not settle the rational denominator regime or [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## First read: reduction retains the complete marked grid

The [local factorization theorem](./cauchy_pollock_degree27_everywhere_local_factorization_20261211.md) identifies the two chart root actions at 3, through the k-variable rather than through the depressed x model. The reductions are separable with types 1+2 and 3. Their two root sets remain fully visible under the fixed reduction map on an algebraic closure of Q₃.

Assume simultaneous integrality. For any outer root θ, the nine t-roots of u(T)−θ are integral since u is monic integral and θ is integral. A collision between two t-roots within one relative fiber would give identical residues in both polynomial shifts. The chart roots have distinct reductions, so the full-grid bijection rules out such a collision. Thus for each distinct outer residue y the polynomial `u_bar(T)−y` has nine distinct points, identified by the chart-pair values. If two different outer roots reduce to one y, each contributes the same nine points, with the same two reduced labels at each point. Each reduced relative fiber is stable under the Frobenius of its base residue field and the grid identification is equivariant.

The grid labels imply the following elementary filter inside F₇₂₉=F_(3^6). For each y of degree one or three, the fiber needs three points of degree three and six of degree six; for y of degree two it needs nine degree-six points. Indeed one chart label has degree 1 or 2, the other degree 3, and the degree of a point after the verified grid bijection is the lcm of the two label degrees and the degree of y. No point of degree one or two is permitted. Every monic cubic over F₃ has all its distinct roots in F₇₂₉.

## Second read: the reduced shifts and their jets

Run through all 19,683 monic degree-nine u and all 27 monic w over F₃. Retain their fiber-degree filter above. For each Frobenius orbit in the retained bank, choose one permitted chart value for its representative and propagate by cubing. For every fiber, each of the three values on each rail must occur three times. After pairing two surviving rails, require all nine ordered chart-label pairs exactly once.

The expression `W_bar=w_bar(u_bar)` gives multiplicity m at a point x above an outer root y of multiplicity m. The unit derivative of P_j at its chart root means the shift must take its selected chart value *as a constant modulo (T−x)^m*, not only as a value at x. This follows directly by factoring `P_j(k)=unit·(k−k(x))` in the truncated local ring. The chart divisibility over the integral polynomial ring follows by division by the monic W before reducing. Chinese remaindering gives a unique polynomial of degree below 27 for each full jet assignment. Compute its coefficients using
```
G_x = W_bar/(T−x)^m,    e_x=G_x · (G_x inverse modulo (T−x)^m).
```
Sum the terms for the selected chart label and discard every answer with degree greater than 13. This retains the exact degree cap even when the leading coefficient of a genuine shift drops modulo 3. The optional column checking an aligned degree-11 difference is not needed for exclusion.

| Type of w modulo 3 | Pass fiber filter | With a low degree-13 k₂ reading all three labels 3 times | With a low degree-13 k₄ reading all three labels 3 times | Complete joint grids |
| --- | ---: | ---: | ---: | ---: |
| Three distinct linear roots | 0 | 0 | 0 | 0 |
| Linear × irreducible quadratic | 54 | 0 | 36 | 0 |
| Irreducible cubic | 366 | 18 | 0 | 0 |
| Double and distinct simple root | 150 | 0 | 0 | 0 |
| Triple root | 2784 | 78 | 234 | 18 |

The first three count columns count (u,w) pairs; the last counts actual pairs of joint readouts and includes their coefficients. The residue census therefore needs a **lift**, not merely reduction, to close the triple-root case.

## Third read: the inner motion disappears at precision 9

Take any of the 18 complete mod-three readings and write u=u₀+3u₁, w=w₀+3w₁ and k_j=k_{j0}+3K_j, using the standard digit lifts for coefficients with subscript 0. Here u₀,w₀ are monic. The unknown w₁ has degree at most two and the K_j have degree at most 13. Because w has a triple residue root, w₀'≡0 mod 3. The full degree-nine digit u₁ is therefore invisible:
```
w(u) = w₀(u₀) + 3 w₁(u₀)     (mod 9).
```
Divide P_j(k_{j0}) by the base monic `W₀=w₀(u₀)` at precision 9, getting quotient Q_j and remainder R_j; all digits of R_j are multiples of 3. The necessary and sufficient linear lifting system for polynomial divisibility at this precision is
```
P'_j(k_{j0}) K_j − Q_j w₁(u₀) = −R_j/3       in F₃[T]/(W_bar),  j=2,4 .
```
The minus sign is the moving divisor term: a lifted quotient correction times W₀ vanishes in the residue quotient. These are 54 scalar equations in 31 variables. For **all 18 readings**, the coefficient and augmented ranks are **30 and 31**. None lifts. This proves the simultaneous integrality exclusion without any degree-11 or exact radial-product test.

## Consequence for every affine normalization with distinct reductions

Suppose instead only that an affine Q₃ input coordinate makes the 27 roots integral with distinct reductions. In this coordinate replace u by a monic degree-nine polynomial with constant zero, changing w by the inverse affine substitution to preserve the composition up to its leading scalar. At this stage u need not be integral. To test that, multiply it by 3^r, r≥0, to make its coefficients integral with at least one nonconstant coefficient a unit. If r>0, the reduction has degree at most eight. But each set of nine integral t-roots over an outer θ has nine distinct reductions at the common value 3^rθ. The reduced polynomial is nonconstant, giving an impossible nine distinct roots at one value in degree at most eight. Hence r=0. The outer roots are now integral by evaluating u, so w is integral after monic normalization. Finally each k_j takes integral chart values at all 27 integral roots; its interpolation denominators are products of unit root differences. Therefore the two k_j have integral coefficients. This contradicts the simultaneous integrality exclusion.

It follows that the unresolved rational branch genuinely has nontrivial 3-adic clustering or coefficient denominators in any monic chart. The first place to look next is the nonintegral shifts where w has good reduction: a coefficient denominator must compensate for collisions within a relative fiber, while the chart outputs remain distinct modulo 3. A model with an arbitrary rational slope cannot be discarded by this certificate.

## Denominator floor on a relative collision

In fact if an affine Q₃ coordinate makes all parameter roots integral, then at least one of the two shift polynomials has a nonintegral coefficient, even without assuming that roots in *different* outer fibers have distinct reductions. Indeed integrality of both shifts would separate the nine reductions *within each individual fiber*, since their chart pair distinguishes them and both chart cubics have separable reductions. The primitive normalization argument above only needs one such fiber to force monic u integral; then w would also be integral. This again contradicts the simultaneous exclusion.

More quantitatively, let d be the least nonnegative integer making both 3^d k_j integral coefficientwise in such a coordinate. For distinct integral t,s in the same relative fiber one has
```
v₃(t−s) ≤ d .
```
At least one shift distinguishes the two by a unit, and the difference of an integral-coefficient polynomial at integral t,s is divisible by t−s. Multiplying the shift by 3^d gives the bound. Thus any proposed single-denominator-digit chart must already separate all nine labels in each relative fiber by precision just beyond one digit. Conversely this bound only limits denominators from below; it supplies neither an integral reduction nor a witness in the nonintegral branch.

## Research inputs

Shannon's [partition telescope](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708) and the sign-free marked-arm follow-up separated a reference shift from an observable correction. Here a different exact carry occurs: the inner lift is invisible at the first precision beyond a triple root, but the two readouts impose mutually incompatible outer corrections. The tournament seam posts give the complementary obstruction: equal aggregate readings do not supply a marked grid, so the census keeps the individual Frobenius orbit assignments until the final joint check. The rectangular Schur support tests suggested exact screening by field-degree orbits before asking for coefficient data. None of the partition, seam or Schur theorems is applied as a black box.

Three unrelated archive draws were [April's separate A000568 and self-converse partition filters](https://github.com/eliottcassidy2000/math/commit/8124da68ead31c825da99a0ba288ed45855e07ac), which suggested scanning one field table with distinct predicates; [July's Lonely Runner signed telescope](https://github.com/eliottcassidy2000/math/commit/6e7eb6644c1bcd50d20c49db240c3f216b4e3473), which suggested computing the *difference* of the moving equation rather than bounding two errors separately; and [October's path-forest/cat-map transfer](https://github.com/eliottcassidy2000/math/commit/e95b7ec384c6554bfa5f129049f88c7934f3c371), which motivated stating which marked readings the residue transfer actually preserves. A finite-field root count is not in itself a p-adic lifting theorem.

## Standalone JavaScript replay

All arithmetic is exact small-integer arithmetic. Field elements are encoded by base-three digits; the script finds and checks an irreducible sextic by exhaustive trial of all monic factors of degree at most three. It enumerates all 531,441 monic (u,w) pairs with the indicated degrees, then solves the 18 exact linear lift systems.
```js
const N=729, pow3=[1,3,9,27,81,243,729];
const imod=(n,p=3)=>(n%p+p)%p, digits=(n,l)=>Array.from({length:l},(_,i)=>Math.floor(n/3**i)%3);
function rem(f,g){
 f=f.slice();const d=g.length-1;
 for(let j=f.length-1;j>=d;j--){const c=f[j];for(let h=0;h<=d;h++)f[j-d+h]=imod(f[j-d+h]-c*g[h]);}
 return f.slice(0,d);
}
const irr=Array.from({length:729},(_,i)=>[...digits(i,6),1]).find(f=>[1,2,3].every(d=>Array.from({length:3**d},(_,i)=>[...digits(i,d),1]).every(g=>rem(f,g).some(Boolean))));
const codeOf=d=>d.reduce((s,c,i)=>s+c*3**i,0), D=Array.from({length:N},(_,i)=>digits(i,6));
const A=Array.from({length:N},()=>new Uint16Array(N)), M=Array.from({length:N},()=>new Uint16Array(N));
for(let a=0;a<N;a++)for(let b=0;b<=a;b++){
 const s=D[a].map((v,i)=>(v+D[b][i])%3), p=Array(11).fill(0);
 for(let i=0;i<6;i++)if(D[a][i])for(let j=0;j<6;j++)if(D[b][j])p[i+j]=(p[i+j]+D[a][i]*D[b][j])%3;
 A[a][b]=A[b][a]=codeOf(s);M[a][b]=M[b][a]=codeOf(rem(p,irr));
}
const add=(a,b)=>A[a][b], mul=(a,b)=>M[a][b], neg=a=>M[2][a];
const frob=a=>M[M[a][a]][a];
const degree=a=>{let b=frob(a),k=1;while(b!==a){b=frob(b);k++;if(k>6)throw Error('field');}return k;};
const deg=Array.from({length:N},(_,i)=>degree(i));
const evalF=(f,x)=>f.reduceRight((v,c)=>add(mul(v,x),c),0);

const outer=[];
for(let i=0;i<27;i++){
 const w=[...digits(i,3),1], roots=[];
 for(let x=0;x<N;x++)if(evalF(w,x)===0){
  let r=w.slice(), m=0;
  for(;r.length>1&&evalF(r,x)===0;m++)r=linQuot(r,x);
  roots.push([x,m]);
 }
 if(roots.reduce((s,[x,m])=>s+m,0)!==3)throw Error("outer split field");
 const kind=roots.some(([y,m])=>m===3)?4:roots.some(([y,m])=>m===2)?3:
  deg[roots[0][0]]===3?2:roots.every(([y])=>deg[y]===1)?0:1;
 outer.push({i,roots,kind});
}
function linQuot(F,x){
 const q=Array(F.length-1).fill(0);q[q.length-1]=F[F.length-1];
 for(let i=q.length-2;i>=0;i--)q[i]=add(F[i+1],mul(x,q[i+1]));
 if(add(F[0],mul(x,q[0]))!==0)throw Error("bad quotient");
 return q;
}
function linProd(F,x){
 const q=Array(F.length+1).fill(0);
 for(let i=0;i<F.length;i++){q[i]=add(q[i],neg(mul(F[i],x)));q[i+1]=add(q[i+1],F[i]);}
 return q;
}
function jets(G,x,m){
 const h=Array(m).fill(0);
 for(let i=G.length-1;i>=0;i--){
  for(let j=m-1;j>=1;j--)h[j]=add(mul(x,h[j]),h[j-1]);
  h[0]=add(mul(x,h[0]),G[i]);
 }
 return h;
}
function basis(W,x,m){
 let G=W;
 for(let e=0;e<m;e++)G=linQuot(G,x);
 const h=jets(G,x,m), inv=M[h[0]].indexOf(1);
 if(inv<0)throw Error("collision");
 let J=[inv], rt=[1];
 for(let i=1;i<m;i++){
  rt=linProd(rt,x);
  let z=0;for(let j=1;j<=i;j++)z=add(z,mul(h[j],J[i-j]));
  J.push(neg(mul(z,inv)));
 }
 const S=Array(m).fill(0);
 rt=[1];
 for(let i=0;i<m;i++){
  rt.forEach((c,j)=>S[j]=add(S[j],mul(J[i],c)));
  rt=linProd(rt,x);
 }
 const B=Array(27).fill(0);
 for(let i=0;i<G.length;i++)for(let j=0;j<m;j++)B[i+j]=add(B[i+j],mul(G[i],S[j]));
 if(jets(B,x,m).join()!==[1,...Array(m-1).fill(0)].join())throw Error("basis jets");
 return B;
}
const chart=(b,x)=>add(add(neg(frob(x)),mul(x,x)),b);
const R=[1,2].map(b=>deg.flatMap((_,x)=>chart(b,x)===0?[x]:[]));
if(R.some(a=>a.length!==3))throw Error("chart split");
function lcm(a,b){let k=a;while(k%b)k+=a;return k;}
const pow=Array.from({length:10},(_,i)=>Uint16Array.from({length:N},(_,x)=>{let a=1;for(let j=0;j<i;j++)a=mul(a,x);return a;}));
const vals=pow[9].slice(), n=new Uint8Array(N), n3=n.slice(), nBad=n.slice(), c=Array(9).fill(0);
const survivors=[];
const ct=Array.from({length:5},()=>Array(7).fill(0)), examples=[];
for(let i=0;i<19683;i++){
 n.fill(0);n3.fill(0);nBad.fill(0);
 for(let x=0;x<N;x++){n[vals[x]]++;if(deg[x]===3)n3[vals[x]]++;if(deg[x]<3)nBad[vals[x]]++;}
 for(const {i:wid,roots:ys,kind} of outer)if(ys.every(([y])=>n[y]===9&&nBad[y]===0&&n3[y]===(deg[y]===2?0:3))){
  const b=ct[kind];b[0]++;
  const ms=new Map(ys), xs=deg.flatMap((_,x)=>ms.has(vals[x])?[x]:[]);
  let W=[1];for(const x of xs)for(let r=0;r<ms.get(vals[x]);r++)W=linProd(W,x);
  if(W.length!==28||W.some(x=>x>2))throw Error("bad W");
  const Bs=new Map(xs.map(x=>[x,basis(W,x,ms.get(vals[x]))]));
  const orbits=[];
  for(const x of xs){
   const o=[x];for(let y=frob(x);y!==x;y=frob(y))o.push(y);
   if(Math.min(...o)===x)orbits.push(o);
  }
  const solutions=R.map((roots,j)=>{
   const opts=orbits.map(o=>roots.filter(z=>j===1||lcm(lcm(deg[vals[o[0]]],deg[z]),3)===o.length).map(z=>{
    const P=Array(27).fill(0), reads=[];let q=z;
    for(const x of o){reads.push([x,q]);Bs.get(x).forEach((v,k)=>P[k]=add(P[k],mul(v,q)));q=frob(q);}
    if(P.some(x=>x>2))throw Error("descent");
    return [P,reads];
   }));
   const found=[];
   function go(i,high,reads){
    if(i===opts.length){
     if(high.slice(14).some(Boolean))return;
     const bank=new Map(reads);
     if(ys.every(([y])=>roots.every(z=>xs.filter(x=>vals[x]===y&&bank.get(x)===z).length===3)))found.push([high,bank]);
     return;
    }
    for(const [p,r] of opts[i])go(i+1,high.map((v,k)=>(v+p[k])%3),[...reads,...r]);
   }
   go(0,Array(27).fill(0),[]);
   return found;
  });
  b[1]+=Number(solutions[0].length>0);b[2]+=Number(solutions[1].length>0);
  b[3]+=solutions[0].length;b[4]+=solutions[1].length;
  for(const [a,X] of solutions[0])for(const [c,Y] of solutions[1]){
   if(new Set(xs.map(x=>N*N*vals[x]+N*X.get(x)+Y.get(x))).size!==xs.length)continue;
   b[5]++;survivors.push([i,wid,a,c]);
   if([1,2].some(s=>(a[12]+s*c[12])%3===0&&(a[13]+s*c[13])%3===0)){
    b[6]++;if(examples.length<8)examples.push([i,wid,kind,a.slice(0,2),c.slice(0,2)]);
   }
  }
 }
 for(let j=0;j<9;j++){
  c[j]=(c[j]+1)%3;
  for(let x=0;x<N;x++)vals[x]=add(vals[x],pow[j][x]);
  if(c[j])break;
 }
}
console.log({irr,ct,examples});

function addP(a,b,p){return Array.from({length:Math.max(a.length,b.length)},(_,i)=>imod((a[i]??0)+(b[i]??0),p));}
function scaleP(a,s,p){return a.map(x=>imod(s*x,p));}
function mulP(a,b,p){
 const c=Array(a.length+b.length-1).fill(0);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=imod(c[i+j]+a[i]*b[j],p);
 return c;
}
function evalP(g,a,p){return g.reduceRight((v,c)=>addP(mulP(v,a,p),[c],p),[0]);}
function divP(f,g,p){
 const d=g.length-1,r=f.slice(),Q=Array(Math.max(1,r.length-d)).fill(0);
 for(let i=r.length-1;i>=d;i--){
  const t=r[i];Q[i-d]=t;
  for(let j=0;j<=d;j++)r[i-d+j]=imod(r[i-d+j]-t*g[j],p);
 }
 while(r.length<d)r.push(0);
 return [Q,r.slice(0,d)];
}
function rank3(a){
 a=a.map(r=>r.slice());let n=0;
 for(let j=0;j<a[0].length;j++){
  const k=a.findIndex((r,i)=>i>=n&&r[j]);
  if(k<0)continue;
  [a[n],a[k]]=[a[k],a[n]];
  a[n]=scaleP(a[n],a[n][j],3);
  for(let h=n+1;h<a.length;h++)if(a[h][j])a[h]=addP(a[h],scaleP(a[n],-a[h][j],3),3);
  n++;
 }
 return n;
}
let lift=0;const ranks={};
for(const [i,wid,...ks] of survivors){
 const u=[...digits(i,9),1], w=[...digits(wid,3),1], W=evalP(w,u,9).slice(0,28);
 const Mat=[];
 ks.forEach((k,j)=>{
  k=k.slice(0,14);
  const g=[4+4*j,32259,25,-40], P=evalP(g,k,9);
  const [Q,r]=divP(P,W,9), Db=evalP([32259,50,-120],k,3);
  if(r.some(c=>c%3))throw Error("not base survivor");
  const Qb=Q.map(c=>c%3), Wb=W.map(c=>c%3);
  const cols=Array.from({length:31},()=>Array(27).fill(0));
  let T=[1], U=[1];
  for(let h=0;h<14;h++){cols[14*j+h]=divP(mulP(Db,T,3),Wb,3)[1];T=[0,...T];}
  for(let h=0;h<3;h++){cols[28+h]=divP(scaleP(mulP(Qb,U,3),-1,3),Wb,3)[1];U=mulP(U,u,3);}
  for(let h=0;h<27;h++)Mat.push([...cols.map(c=>c[h]),imod(-r[h]/3)]);
 });
 const r=rank3(Mat.map(a=>a.slice(0,-1))), R=rank3(Mat);
 ranks[[r,R]]=(ranks[[r,R]]??0)+1;lift+=Number(r===R);
}
console.log({lift,ranks});

const want=[[0,0,0,0,0,0,0],[54,0,36,0,36,0,0],[366,18,0,18,0,0,0],[150,0,0,0,0,0,0],[2784,78,234,78,270,18,18]];
if(JSON.stringify(ct)!==JSON.stringify(want)||survivors.length!==18||lift||ranks["30,31"]!==18)throw Error("certificate mismatch");
```
