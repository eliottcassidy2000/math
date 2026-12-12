# The twisted 81-board has no cut with nine pure-line misses

**Finite exact improvement.** Every vertex cut misses at least **ten** of the 216 pure lines. The known cut with twelve misses leaves the maximum cut in **[408,412]**. At least ten edge deletions are necessary to make any red triangle selector bipartite. This does not change the separate unrestricted selector budget of 222–225.

The proof combines [Euclid's weighted plane inequality](https://github.com/eliottcassidy2000/math/blob/363d70e120ec403525591047529e40b57a00b7f9/05-knowledge/results/euclid_erdos151_ternary_cut_pair_span_fourier_seven_20261212.md), [the Eisenstein norm and Boolean convolution checks](https://github.com/eliottcassidy2000/math/blob/e10f243eb02f657710993782b901f138adbe293f/05-knowledge/results/gauss_erdos151_ternary_vertex_cut_six_pure_misses_20261212.md), and an extension of [Shannon's phase reconstruction](https://github.com/eliottcassidy2000/math/blob/8bb28c83d30c843573b4b9ab4dd0a82857c15e00/05-knowledge/results/shannon_erdos151_ternary_cut_at_least_nine_anchor_phase_reconstruction_20261212.md). The latter excludes eight, so it suffices to reject nine.

## The scalar setup

Let \(f=2\,1_A-1\), \(s=\sum_x f(x)\), and \(M=9\). Complement so \(s>0\). For a projective frequency \(h\), let \(z_h\) count killed directions and \(Q_h=|\widehat{1_A}(h)|^2\), using the unnormalized transform. Only the 32 frequencies with \(z_h\ge2\) are charged in
\[
 1215=7s^2+8\sum_h(z_h-1)Q_h.
\]
For \(3\nmid s\), every charged \(Q_h\equiv1\pmod3\), and their weights sum to 64. The constant bound excludes \(s>13\); the charged bound excludes 11 and 13. The five cases are therefore \(s=1,3,5,7,9\).

For a pair span \(W\), let \(c_W(x)\) be the signed sum on its nine-vertex coset. Its nine odd values have squared sum \(9+8n_W\) for an integer \(n_W\ge0\). The plane Parseval identity is
\[
 8\sum_{h|_W=0}Q_h=9(9+8n_W)-s^2.
\]
The sum on the left runs over the four projective forms annihilating the plane. Euclid's weights \(a_W\) total 14; put \(r_h=z_h-1-\sum_{W:h|_W=0}a_W\ge0\). For \(Q_h=1+3d_h\), the resulting residual identity is
\[
 1215+7s^2-1134-64=72\sum_W a_W n_W+24\sum_h r_h d_h .
\]
The constant 64 comes from \(8\sum_h r_h=8(64-4\cdot 14)\).

## The five exclusions

1. **\(s=1\).** The residual identity leaves 24, so all planes are tight (a nonzero \(n_W\) costs at least 36). Each annihilator then has \(\sum d_h=2\), and the two global equations are \(\sum(z_h-1)d_h=29\) and \(\sum 4r_h d_h=4\). The finite propagation checks 154 nodes, with no nonnegative solution.
2. **\(s=3\).** Write \(b=\sum_{x\in A}x\) in \(\mathbf F_3^4\). If \(b=0\), the residue of \(\widehat{1_A}(h)/3\) at \(1-\omega\) is \(k/3+\sum_{x\in A}h(x)^2\), where \(k=42\). The finite charge minimum over all ten quadratic coefficients is 19 for nonzero constant term (either constant is equivalent by sign). The cost is at least \(9\cdot19>144\). If \(b\ne0\), the norm identity gives \(Q_h=3\,1_{h(b)\ne0}+9d_h\). Indeed if the coefficient is \(u+v\omega\), then \(u+v\equiv0\pmod 3\) and \(Q_h/3\equiv -uv\equiv v^2\equiv h(b)^2\pmod 3\). The budget after this mandatory charge is at most four units of 9. Pair-span positivity leaves 56 possibilities, taking \(b\) up to sign by applying \(x\mapsto-x\). In a tight plane with \(b\notin W\), the three negative cosets are a noncollinear triangle in the quotient with sum \(-b\bmod W\). For each nonzero sum there is one translation orbit: there are 72 noncollinear triples, eight nonzero sums (equally frequent by linear symmetry), and each translation orbit has size nine. Thus on the three live covectors such a plane prescribes affine-linear phase constraints with known offsets. The 56 cases all have inconsistent affine phase constraints, before any pointwise search.
3. **\(s=5\) and \(s=7\).** Enumerate each allowed tuple of nine odd plane-coset sums. The residual identities allow \(n_W\le5\) and \(10\), respectively, and weighted totals \(\sum(z_h-1)d_h=22,15\). Project each tuple to its four charged norm values and intersect those local tables on the named frequencies. Any permutation of the four projective forms is realized by an element of \(\mathrm{PGL}_2(\mathbf F_3)\), so the ordered local table may be placed in any of the actual annihilators. The global energy scan leaves 524 and 776 patterns.
   
   In a tight span, the negative coset set has size two for \(s=5\), one for \(s=7\). In the latter case its position gives the shared phase; in the former its midpoint does. Indeed, the negative sum of two distinct third roots is the remaining third root, and when the two roots coincide the coefficient is minus twice that root. Hence the phase offsets in all tight spans, with the sign of each allowed norm read fixed, are again linear on each annihilator. The overlap equations leave precisely four free coordinates in every case and their read covectors span all four dimensions. Thus the freedom is exactly translation; set the shared phase to zero. Enumerate the remaining high-mode positions by literal signed hyperplane sums. The signed sum on the pure line in direction \(d\) through \(x\) must satisfy
   \[
   27\sum_{y\in x+\langle d\rangle} f(y)
     =s+\sum_{h(d)=0}\big(3A_h(h(x))-s\big),
   \]
   where \(A_h(t)\) is the signed hyperplane sum. For each direction there is only one low mode to choose. For each candidate \(M_d\), use its forced energy \((729-s^2)/8+27M_d-\sum_{\text{high }h(d)=0}Q_h\), and test the right side is always \(\pm27\) or \(\pm81\), with \(3M_d\) occurrences of the latter. No choices can give \(\sum_dM_d=9\). This uses conditional projection consistency, not a claim that passing it would reconstruct a cut.
4. **\(s=9\).** The weighted norm budget is 81. The first moment is zero as before; the homogeneous second-moment form is also zero, since a nonzero homogeneous quadratic has at most 45 zeros, leaving at least ten charged forms with norm at least nine. Thus each norm is a multiple of 27 and the weighted residual budget is three units. Enumerate the 380 charged supports. Eliminate by unique nonzero Fourier sum where this is already decisive; otherwise enumerate the remaining prescribed norms, allowing a low mode to vanish. At a nonzero frequency with exactly two unordered sum decompositions, the two product magnitudes must match to cancel in \(f^2=1\); none can. There are 19,360 norm assignments in the residual check.

Every rejected condition is necessary, and no assumption of a phase period is made. For an attaining upper bound of twelve misses, see the literal witness in Euclid's note.

## Standalone Node.js replay

The opening rank and weighted plane definitions follow Euclid's verifier. The projection and phase checks follow the reasoning above. The nine-miss result requires all five signed imbalances; they are checked separately below.

~~~js

const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)),m=x=>(x%3+3)%3,enc=v=>v.reduce((s,x,i)=>s+x*3**i,0),neg=x=>enc(V[x].map(z=>m(-z))), plus=(x,y)=>enc(V[x].map((z,i)=>m(z+V[y][i]))),dot=(x,y)=>m(V[x].reduce((s,z,i)=>s+z*V[y][i],0));

const P=V.map((_,x)=>x).filter(x=>V[x].find(Boolean)===1);
const norm=x=>V[x].find(Boolean)===2?neg(x):x;
const G=[[1,3,9,27],[1,20,8,54],[2,6,18,54],[2,10,4,27],[3,1,60,20],[3,27,8,10],[6,2,30,10],[6,54,4,20],[10,2,74,6],[10,27,18,3],[20,1,37,3],[20,54,9,6],[27,3,74,1],[27,10,60,2],[54,6,37,2],[54,20,30,1]].map(B=>V.map(v=>v.reduce((a,z,i)=>plus(a,z===0?0:z===1?B[i]:neg(B[i])),0)));
const line=(a,b)=>[a,b,norm(plus(a,b)),norm(plus(a,neg(b)))].sort((a,b)=>a-b);
const key=x=>x.join(",");
const all=new Map();for(let i=0;i<8;i++)for(let j=i+1;j<8;j++){const p=line(S[i],S[j]);all.set(key(p),p);}
const orbs=[];while(all.size){const p=all.values().next().value,o=new Map();for(const F of G){const Q=p.map(x=>norm(F[x])).sort((a,b)=>a-b);o.set(key(Q),Q);}for(const k of o.keys())if(!all.delete(k))throw Error("sum");orbs.push([...o.values()]);}
const data=P.map(h=>{const k=S.filter(x=>!dot(x,h)).length;return {h,k,b:orbs.map(O=>O.filter(L=>L.every(x=>!dot(x,h))).length)};});
 

const weights=[2,4,3,2,4];
if(orbs.map(o=>o.length).join()!=="4,2,8,4,2"||
data.some(({k,b})=>b.reduce((s,z,i)=>s+z*weights[i],0)>4*(k-1))||
orbs.reduce((s,o,i)=>s+o.length*weights[i],0)!==56)throw Error("dual");
for(const s of S)if(data.filter(({h,k})=>k===1&&!dot(h,s)).length!==1)throw Error("single modes");

(()=>{

const HH=data.filter(x=>x.k>=2), W=orbs.flat(), C=W.map(L=>HH.map(({h},i)=>L.every(x=>!dot(x,h))?i:-1).filter(i=>i>=0));
const X=HH.map(x=>[x.k-1,4*(x.k-1)-x.b.reduce((s,v,i)=>s+v*weights[i],0)]);
const uses=HH.map((_,i)=>C.map((c,j)=>c.includes(i)?j:-1).filter(n=>n>=0));
let ans=[],visits=0;
function search(V,g,b){
 visits++;
 let changed=true;while(changed){changed=false;
  for(const K of C){let s=0,u=[];for(let i of K){if(V[i]===-1)u.push(i);else s+=V[i];}
   if(s>2||!u.length&&s!==2)return;
   if(s===2||u.length===1)for(let i of u){let k=u.length===1?2-s:0;V[i]=k;g+=k*X[i][0];b+=k*X[i][1];changed=true;}
  }
 }
 if(g>29||b>4)return;
 let list=V.map((x,i)=>x<0?i:-1).filter(i=>i>=0).sort((a,b)=>uses[b].length-uses[a].length);
 if(!list.length){if(g===29&&b===4)ans.push([...V]);return;}
 let i=list[0];for(let k=0;k<=2;k++){let U=V.slice();U[i]=k;search(U,g+k*X[i][0],b+k*X[i][1]);}
}
search(new Int8Array(HH.length).fill(-1),0,0);
if(visits!==154||ans.length)throw Error('imbalance one');

})();
(()=>{

const H1=data.filter(q=>q.k>=2).map(({h,k})=>{
 const p=[];for(let i=0;i<4;i++)for(let j=i;j<4;j++)p.push(V[h][i]*V[h][j]%3);return {p,k};
});
let best=999;
for(let n=0;n<3**10;n++){
 const a=Array.from({length:10},(_,i)=>Math.floor(n/3**i)%3);
 let t=0;for(let {p,k} of H1){let q=1;for(let i=0;i<10;i++)q+=a[i]*p[i];if(q%3)t+=k-1;}
 best=Math.min(best,t);
}
if(best!==19)throw Error('quadratic charge');

})();
const s3=(()=>{

const HH=data.filter(q=>q.k>=2), W=orbs.flat(), ids=W.map(F=>HH.flatMap(({h},i)=>F.every(x=>!dot(h,x))?[i]:[]));
const cost=HH.map(q=>q.k-1), norms=new Set();
for(let a=-24;a<=24;a++)for(let b=-24;b<=24;b++)norms.add(a*a-a*b+b*b);
let out=[],visits=0;
for(let b=1;b<81;b++)if(V[b].find(Boolean)===1){
 const base=HH.map(({h})=>dot(h,b)?3:0), w=(144-base.reduce((s,x,i)=>s+x*cost[i],0))/9;
 const X=base.slice();
 function gen(i,left){
  visits++;
  if(!left){if(ids.every(I=>I.reduce((s,i)=>s+X[i],0)>=9))out.push({b,X:X.slice()});return;}
  for(let j=i;j<HH.length;j++)for(let q=1;cost[j]*q<=left;q++)if(norms.has(base[j]+9*q)){
   X[j]+=9*q;gen(j+1,left-cost[j]*q);X[j]-=9*q;
  }
 }
 gen(0,w);
}
return {out,visits,hh:HH.map(q=>q.h)};

})();
const s3out=((()=>{

return function(rec){
 const HH=data.filter(q=>q.k>=2).map(x=>x.h), W=orbs.flat(), forms=W.map(F=>HH.filter(h=>F.every(x=>!dot(x,h))));
 const pts=Array.from({length:9},(_,x)=>[x%3,x/3|0]), R=[],S3=(x,y)=>m(2*(x[1]+2*x[2])-y)===0;
 const exp=(a,b,h)=>{for(let x=0;x<3;x++)for(let y=0;y<3;y++)if(plus(x===0?0:x===1?a:neg(a),y===0?0:y===1?b:neg(b))===h)return [x,y];throw Error("basis");};
 function init(v,n){
  let r=0,H=[];
  for(let j=0;j<n;j++){
   let k=v.findIndex((x,i)=>i>=r&&x[j]);if(k<0)continue;
   [v[k],v[r]]=[v[r],v[k]];
   const a=v[r][j];for(let i=j;i<=n;i++)v[r][i]=m(v[r][i]*a);
   for(let l=0;l<v.length;l++)if(l!==r&&v[l][j]){const u=v[l][j];for(let i=j;i<=n;i++)v[l][i]=m(v[l][i]-u*v[r][i]);}
   H.push(j);r++;
  }
  const bad=v.slice(r).some(x=>x[n]!==0);return {H,bad};
 }
 const Q=new Map, grid=V.map((_,h)=>V.map((_,x)=>dot(h,x))), low=S.map(x=>data.find(t=>t.k===1&&!dot(t.h,x)).h);
 for(let a=-27;a<=27;a+=2)for(let b=-27;b<=27;b+=2){let c=3-a-b;if(c<-27||c>27||!(c%2))continue;let q=(3*(a*a+b*b+c*c)-9)/8;if(!Q.has(q))Q.set(q,[]);Q.get(q).push([a,b,c]);}
 const all=[];let visits=0, ovis=0, deg={}, rejected=0, phaseSteps=0, remain=[];
 for(const {b,X} of rec.out){
  const N=new Map(HH.map((h,i)=>[h,X[i]])), ref=new Map(), equations=[], col=new Set;let invalid=false;
  for(const L of forms)if(L.reduce((k,h)=>k+N.get(h),0)===9){
   const A=L.filter(h=>dot(h,b));
   if(!A.length){const nz=L.filter(h=>N.get(h));if(nz.length!==1||N.get(nz[0])!==9){invalid=true;break;}col.add(nz[0]);continue;}
   if(A.length!==3||A.some(h=>N.get(h)!==3)){invalid=true;break;}
   const [a,c,d]=A, t=[m(-dot(a,b)),m(-dot(c,b))];let tri=null;
   for(let i=0;i<9&&!tri;i++)for(let j=i+1;j<9&&!tri;j++)for(let k=j+1;k<9&&!tri;k++)if(t.every((z,l)=>z===m(pts[i][l]+pts[j][l]+pts[k][l])))tri=[i,j,k];
   const offsets=[];
   for(const h of A){
    const [i,j]=exp(a,c,h), w=[3,3,3];for(let u of tri)w[m(i*pts[u][0]+j*pts[u][1])]-=2;
    const p=w.indexOf(-1), rot=w.map((_,i)=>w[m(i+p)]);
    if(p<0||!S3(w,dot(h,b)))throw Error("local b");
    offsets.push(p);
    if(ref.has(h)&&ref.get(h).join()!==rot.join())invalid=true;
    ref.set(h,rot);
   }
   const [u,v]=exp(a,c,d);equations.push({A,u,v,d:m(offsets[2]-u*offsets[0]-v*offsets[1])});
  }
  if(invalid){rejected++;continue;}
  const known=[...ref.keys()], J=new Map(known.map((h,i)=>[h,i])), n=known.length;
  const eq=equations.map(({A:[a,c,d],u,v,d:t})=>{let row=Array(n+1).fill(0);row[J.get(a)]=m(-u);row[J.get(c)]=m(-v);row[J.get(d)]=1;row[n]=t;return row;});
  const basis=[];
  for(let a of known){const mx=[...basis,a].map(x=>[...V[x],0]);if(init(mx,4).H.length>basis.length){basis.push(a);let w=Array(n+1).fill(0);w[J.get(a)]=1;eq.push(w);if(basis.length===4)break;}}
  const {H,bad}=init(eq,n);
  if(bad){rejected++;continue;}
  const free=known.filter((h,i)=>!H.includes(i));deg[free.length]=(deg[free.length]??0)+1;
  const M=new Map(),U=HH.filter(h=>!ref.has(h)&&N.get(h));
  for(let h of HH)if(N.get(h)===0)M.set(h,[0,0,0]); // 3 * [1,1,1] - 3
  const lists=S.map(x=>HH.filter(h=>!dot(h,x)));
  let order=U.slice().sort((a,b)=>lists.filter(L=>L.includes(b)).length-lists.filter(L=>L.includes(a)).length);
  const when=lists.map(L=>L.reduce((s,h)=>Math.max(s,order.indexOf(h)+1),0));
  const stages=Array.from({length:order.length+1},(_,k)=>S.map((_,i)=>i).filter(i=>when[i]===k));
  const Hdom=order.map(h=>(Q.get(N.get(h))??[]).filter(w=>S3(w,dot(h,b))&&(!col.has(h)||w.includes(-3))).map(w=>w.map(a=>3*a-3)));
  const WQ=new Map;function lowopts(i,q){const t=i*10000+q;if(!WQ.has(t))WQ.set(t,(Q.get(q)??[]).filter(w=>S3(w,dot(low[i],b))).map(w=>w.map(a=>3*a-3)));return WQ.get(t);}
  let local=0,found=false, v=new Int8Array(n);
  function apply(i,sum){
   visits++;
   for(let j of stages[i]){
    const P=lists[j], q0=90-P.reduce((s,h)=>s+N.get(h),0), lo=low[j];let mask=0;
    for(let k=0;k<=9;k++)for(let a of lowopts(j,q0+27*k)){
     let c=0,ok=true;for(let x=0;x<81;x++){
      let z=3+a[grid[lo][x]];for(let h of P)z+=M.get(h)[grid[h][x]];
      z=Math.abs(z);if(z!==27&&z!==81){ok=false;break;}if(z===81)c++;
     }
     if(ok&&c===3*k){mask|=1<<k;break;}
    }
    let t=0;for(let k=0;k<=9;k++)if(mask>>k&1)t|=sum<<k;sum=t&1023;if(!sum)return;
   }
   if(i===order.length){ovis++;if(sum>>9&1){found=true;remain.push({b,X,M:[...M]});}return;}
   for(let a of Hdom[i]){M.set(order[i],a);apply(i+1,sum);if(found)return;}
  }
  function g(i){
   if(i<free.length){for(let p=0;p<3;p++){v[J.get(free[i])]=p;g(i+1);if(found)return;}return;}
   phaseSteps++;
   for(let r=0;r<H.length;r++){let x=eq[r][n];for(let h of free){let j=J.get(h);x-=eq[r][j]*v[j];}v[H[r]]=m(x);}
   for(let h of known){let j=v[J.get(h)],a=ref.get(h);M.set(h,a.map((_,k)=>3*a[m(k-j)]-3));}
   apply(0,1);
  }
  g(0);
 }
 return {deg,rejected,phaseSteps,visits,ovis,remain};
};

})())(s3);
if(s3.out.length!==56||s3out.rejected!==56||s3out.remain.length)throw Error("imbalance three");
const s9=(()=>{

const A=S.map(x=>data.find(q=>q.k===1&&!dot(x,q.h)).h),L=data.filter(q=>q.k>=2),norms=new Set();
for(let a=-30;a<=30;a++)for(let b=-30;b<=30;b++)norms.add(a*a-a*b+b*b);
const B0=[];
function gen(t,k,H){
 if(!k){B0.push(H.slice());return;}
 for(let i=t;i<L.length;i++)for(let q=1;q*(L[i].k-1)<=k;q++)if(norms.has(27*q))gen(i+1,k-q*(L[i].k-1),[...H,[L[i].h,27*q]]);
}
gen(0,3,[]);
let unique=0, fits=0, left=[];
for(const B of B0){
 const P=[0,...[...A,...B.map(x=>x[0])].flatMap(x=>[x,neg(x)])],F=Array.from({length:81},()=>[]);
 for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)F[plus(P[i],P[j])].push([P[i],P[j]]);
 const fixed=F.slice(1).some(t=>t.length===1), canZero=A.some((h,i)=>B.reduce((z,[j,w])=>!dot(j,S[i])?z+w:z,0)===81);
 if(fixed&&!canZero){unique++;continue;}
 const V=new Int16Array(81),T=[],cache=new Map;
 V[0]=81;for(const [h,q] of B)V[h]=V[neg(h)]=4*q;
 let rem=[];
 function solve(j,left){
  if(j===8){
   if(left)return;fits++;
   const key=T.map(x=>+!x).join('');
   if(!cache.has(key))cache.set(key,F.slice(1).map(t=>t.filter(([x,y])=>V[x]&&V[y])));
   const P=cache.get(key);if(P.some(t=>t.length===1))return;
   const R=P.filter(t=>t.length===2),wt=([x,y])=>V[x]*V[y]*(x===y?1:4);
   if(R.every(([a,b])=>wt(a)===wt(b)))rem.push(T.slice());
   return;
  }
  const q=81-B.reduce((z,[h,q])=>z+(!dot(h,S[j])?q:0),0);
  for(let u=0;u<=left;u++)if(q+27*u>=0&&norms.has(q+27*u)){T[j]=q+27*u;V[A[j]]=V[neg(A[j])]=4*T[j];solve(j+1,left-u);}
 }
 solve(0,9);
 if(rem.length)left.push({B,rem});
}
return {n:B0.length,unique,fits,left};

})();
if(s9.n!==380||s9.unique!==340||s9.fits!==19360||s9.left.length)throw Error("imbalance nine");
const local=(()=>{

const R=n=>Array.from({length:n},(_,i)=>i), x=R(9).map(i=>[i%3,i/3|0]),labs=[[1,0],[0,1],[1,1],[1,2]];
const m=n=>(n%3+3)%3, P=labs.map(([a,b])=>x.map(([c,d])=>m(a*c+b*d)));
function local(s,cap){
 let keep=new Map(),f=[],nodes=0;
 function go(i,budget,sum){
  nodes++;
  if(i===9){
   if(sum!==s)return;
   let q=P.map(L=>{let u=[0,0,0];for(let t=0;t<9;t++)u[L[t]]+=(f[t]+9)/2;
    const a=u[0]-u[2],b=u[1]-u[2];return (a*a-a*b+b*b-1)/3;});
   if(q.some(x=>x<0||x%1))throw Error("bad local");
   const n=(q.reduce((a,b)=>a+b,0)-(7-s)/2)/3;
   if(n<0||n%1)throw Error("bad increment");
   keep.set(q.join(),[q,n]);
   return;
  }
  const M=9-i-1;
  for(let k=-9;k<=9;k+=2){
   let c=(k*k-1)/8;
   if(c>budget||Math.abs(s-sum-k)>M+2*(budget-c))continue;
   f[i]=k;go(i+1,budget-c,sum+k);
  }
 }
 go(0,cap,0);
 return {nodes,rows:[...keep.values()]};
}
return local;
})();
const global=(()=>{

return function(L,s,Wmax){
 const hh=data.filter(x=>x.k>=2), W=orbs.flat(), C=W.map(L=>hh.map(({h},i)=>L.every(x=>!dot(x,h))?i:-1).filter(i=>i>=0));
 if(C.some(a=>a.length!==4))throw Error("plane");
 const uses=hh.map((_,i)=>C.map((a,j)=>a.includes(i)?j:-1).filter(j=>j>=0));
 const cost=hh.map(z=>z.k-1),pen=hh.map(z=>4*(z.k-1)-z.b.reduce((a,k,i)=>a+k*weights[i],0));
 const ne=orbs.flatMap((g,i)=>g.map(()=>weights[i]));
 const nTarget=s===5?32:60;
 const X=C.map((I,j)=>L.filter(([r,n])=>12*ne[j]*n<=4*nTarget && r.reduce((a,k,t)=>a+cost[I[t]]*k,0)<=Wmax && r.reduce((a,k,t)=>a+pen[I[t]]*k,0)<=nTarget).map(([r,n])=>[r.map(k=>1<<k),n*3*ne[j]]));
 const dom=cost.map(h=>(1<<(1+Math.floor(Wmax/h)))-1);
 const pc=x=>x?1+pc(x&(x-1)):0,low=x=>Math.log2(x&(-x)),high=x=>31-Math.clz32(x);
 let nodes=0, ans=[];
 function go(D,B,Q){
  nodes++;
  const pending=new Set(Q);
  while(true){
   while(pending.size){
    let j=pending.values().next().value;pending.delete(j);
    const I=C[j], good=B[j].filter(([r,n])=>r.every((c,k)=>c&D[I[k]]));
    if(!good.length)return;
    B[j]=good;
    for(let k=0;k<4;k++){let b=0;for(const [r] of good)b|=r[k];const i=I[k];if(b!==D[i]){D[i]=b;for(let z of uses[i])if(z!==j)pending.add(z);}}
   }
   const mins=D.map(low),maxs=D.map(high);
   let wc=mins.reduce((v,x,i)=>v+x*cost[i],0),mx=maxs.reduce((v,x,i)=>v+x*cost[i],0),rp=mins.reduce((v,x,i)=>v+x*pen[i],0);
   const pn=B.map(L=>L.reduce((m,[,n])=>Math.min(m,n),Infinity));
   const pl=pn.reduce((a,b)=>a+b,0);
   if(wc>Wmax||mx<Wmax||rp+pl>nTarget)return;
   for(let j=0;j<B.length;j++){const a=B[j].filter(([,n])=>n<=nTarget-rp-pl+pn[j]);if(!a.length)return;if(a.length<B[j].length){B[j]=a;pending.add(j);}}
   for(let i=0;i<D.length;i++){
    const ub=Math.min(Math.floor((Wmax-wc)/cost[i])+mins[i],pen[i]?Math.floor((nTarget-rp-pl)/pen[i])+mins[i]:31);
    const lb=Math.max(0,maxs[i]-Math.floor((mx-Wmax)/cost[i]));
    let z=D[i]&(~((1<<lb)-1));if(ub<30)z&=(1<<(ub+1))-1;
    if(!z)return;
    if(z!==D[i]){D[i]=z;for(let j of uses[i])pending.add(j);}
   }
   if(!pending.size)break;
  }
  let u=-1,k=99,b=Infinity;
  for(let i=0;i<D.length;i++)if(pc(D[i])>1){const v=uses[i].reduce((a,j)=>a+B[j].length,0);if(pc(D[i])<k||(pc(D[i])===k&&v<b)){u=i;k=pc(D[i]);b=v;}}
  if(u===-1){ans.push(D.map(low));return;}
  for(let r=D[u];r;r&=r-1){const y=D.slice();y[u]=r&-r;go(y,B.slice(),uses[u]);}
 }
 go(dom,X,C.map((_,i)=>i));return {s,nodes,ans,hh:hh.map(q=>q.h),tab:X.map(a=>a.length)};
};

})();
const gauge=(()=>{

const W=orbs.flat(), forms=data.filter(z=>z.k>=2).map(z=>z.h);
const inside=W.map(L=>forms.filter(h=>L.every(x=>!dot(x,h))));
function rank(M,n){let r=0;for(let j=0;j<n;j++){let k=M.findIndex((v,i)=>i>=r&&v[j]);if(k<0)continue;[M[k],M[r]]=[M[r],M[k]];for(let l=r+1;l<M.length;l++)if(M[l][j]){let z=M[l][j]*M[r][j];for(let p=j;p<n;p++)M[l][p]=m(M[l][p]-z*M[r][p]);}r++;}return r;}
return (s,patterns)=>{
 const hist={},rows=[];
 for(let X of patterns){
 const good=inside.filter(J=>J.reduce((a,h)=>a+X[forms.indexOf(h)],0)===(s===5?1:0));
 const use=[...new Set(good.flat())], R=[];
 for(const J of good){const [a,b,c,d]=J;for(const h of [c,d]){
  let A=Array(use.length).fill(0),found=false;
  for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(plus(i===0?0:i===1?a:neg(a),j===0?0:j===1?b:neg(b))===h){
   A[use.indexOf(h)]=1;A[use.indexOf(a)]=m(-i);A[use.indexOf(b)]=m(-j);found=true;
  }
  if(!found)throw Error("basis");R.push(A);
 }}
 const dim=use.length-rank(R,use.length), missing=forms.filter(h=>!use.includes(h)), key=dim+":"+missing.length;
 hist[key]=(hist[key]??0)+1;
 rows.push({X,good:good.length,dim,missing});
 }
 return {hist,rows,forms};
};

})();
const reconstruct=(()=>{

return function(s,rr,M){
 const L=rr.forms, idx=new Map(L.map((h,i)=>[h,i])), Kli=S.map(x=>L.filter(h=>!dot(h,x)));
 const low=S.map(x=>data.find(q=>q.k===1&&!dot(q.h,x)).h), Q=new Map, grid=V.map((_,h)=>V.map((_,i)=>dot(h,i)));
 for(let a=-27;a<=27;a+=2)for(let b=-27;b<=27;b+=2){const c=s-a-b;if(c<-27||c>27||!(c%2))continue;let q=(3*(a*a+b*b+c*c)-s*s)/8;
  if(!Q.has(q))Q.set(q,[]);Q.get(q).push([3*a-s,3*b-s,3*c-s]);}
 let visits=0,full=0,nb=0,nU=0, exhausted=0, survive=[];
 for(let config of rr.rows){
  if(config.dim!==4)throw Error("anchor free count");
  const U=config.missing, energies=new Map(L.map((h,i)=>[h,1+3*config.X[i]])),H=new Map;
  for(let h of L)if(!U.includes(h)){let q=energies.get(h);
   const w=s===5?q===1?[3,1,1]:q===4?[-1,3,3]:null:q===1?[1,3,3]:null;if(!w)throw Error("anchor energy");
   H.set(h,w.map(a=>3*a-s));
  }
  let order=U.slice().sort((a,b)=>Kli.filter(x=>x.includes(b)).length-Kli.filter(x=>x.includes(a)).length);
  const refs=Kli.map(a=>a.filter(h=>U.includes(h)));
  const when=refs.map(a=>a.reduce((m,h)=>Math.max(m,order.indexOf(h)+1),0));
  const stage=Array.from({length:order.length+1},(_,j)=>S.map((_,i)=>i).filter(i=>when[i]===j));
  const B=Kli.map(K=>V.map((_,x)=>s+K.reduce((n,h)=>n+(H.get(h)?.[grid[h][x]]??0),0)));
  const cache=S.map(()=>new Map());
  function t(j){
   let k=refs[j].map(h=>H.get(h).join(",")).join("/");
   if(cache[j].has(k))return cache[j].get(k);
   let n=Kli[j].reduce((r,h)=>r+energies.get(h),0), b=B[j].map((z,x)=>z+refs[j].reduce((r,h)=>r+H.get(h)[grid[h][x]],0));
   let mask=0;
   for(let d=0;d<=M;d++){
    const q=(729-s*s)/8+27*d-n;
    for(let h of Q.get(q)??[]){
     let n=0,ok=true;
     for(let x=0;x<81;x++){
      const z=Math.abs(b[x]+h[grid[low[j]][x]]);
      if(z!==27&&z!==81){ok=false;break;}if(z===81)n++;
     }
     if(ok&&n===3*d){mask|=1<<d;break;}
    }
   }
   cache[j].set(k,mask);
   return mask;
  }
  function rec(i,current){
   visits++;
   for(let j of stage[i]){let b=t(j);if(!b)return;let v=0;for(let n=0;n<=M;n++)if(b>>n&1)v|=current<<n;current=v&((1<<(M+1))-1);if(!current)return;}
   if(i===order.length){full++;if(current>>M&1)survive.push({X:config.X,H:[...H]});return;}
   const h=order[i];for(let w of Q.get(energies.get(h))??[]){H.set(h,w);rec(i+1,current);if(survive.length>100)return;}
  }
  rec(0,1); if(survive.length>100)break;
 }
 return {s,visits,full,nb,nU,exhausted,survive};
};

})();
for(const [s,cap,weight,n] of [[5,5,22,524],[7,10,15,776]]){
 const G=global(local(s,cap).rows,s,weight);
 if(G.ans.length!==n)throw Error("plane energy");
 const ga=gauge(s,G.ans);
 if(ga.rows.some(x=>x.dim!==4||ga.forms.length-x.missing.length<=13))throw Error("not translation gauge");
 const out=reconstruct(s,ga,9);
 if(out.survive.length)throw Error("line projection");
 console.log({s,energyCases:n,projectionNodes:out.visits,noWitness:true});
}
console.log({one:154,three:s3.out.length,nine:s9.n,mExplain:"M=9 impossible"});

~~~
