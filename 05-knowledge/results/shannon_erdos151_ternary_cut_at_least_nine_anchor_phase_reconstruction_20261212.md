# Tight pair spans reconstruct the missing Fourier phases and force nine missed pure lines

**Finite exact improvement.** Every vertex cut on the 81-vertex ternary Cayley board has at least **nine** monochromatic pure lines. Together with the known 12-miss cut, maximum cut is now **408–414**. Any red triangle selector needs at least nine edge deletions to become bipartite. This does not change the separate physical red-edge optimum, currently in 222–225.

Use [the integer Fourier support setup](https://github.com/eliottcassidy2000/math/blob/5100592c18840863c75bfec1655bbcbd8c693d25/05-knowledge/results/shannon_erdos151_ternary_cut_eight_misses_integer_fourier_20261212.md). Here m is the signed total and M the number of missed pure lines. [Gauss's independent Fourier proof](https://github.com/eliottcassidy2000/math/blob/e10f243eb02f657710993782b901f138adbe293f/05-knowledge/results/gauss_erdos151_ternary_vertex_cut_six_pure_misses_20261212.md) gives that M=8 implies |m|=7. We use that result and complement the cut if necessary so m=7.

## Recover phases from tight projections

The integer high-frequency scan at m=7, M=8 leaves 24 possible tuples. In each tuple the k≥2 projective energies are mostly 1, with a few larger entries. Call a pair span W tight when all four characters in W^⊥ have Q_h=1. The exact projection identity implies the nine sums on W-cosets have squared sum 9, hence are all ±1. They sum to 7, so there is exactly one negative coset x_W+W.

For each h in W^⊥ the signed sums on its three hyperplanes are a permutation of (1,3,3). The phase v_h of the sum-1 hyperplane is exactly h(x_W). Thus v_h is a linear readout on the four marked covectors in every tight W^⊥. Impose the two linear relations obtained by expressing two covectors in the first two. Each of the 24 tuples has 18 or 19 tight pair spans; the corresponding homogeneous system has precisely **four** free coordinates and the covered covectors span rank four. The four coordinates are precisely ambient translation: the assignment v_h=h(x) is always a solution, and these assignments form a four-dimensional space. Translate so every covered v_h is zero.

This fixes between 28 and 31 of the 32 high Fourier pairs. The remaining high pairs are enumerated by their exact ordered signed hyperplane sums (a_h,b_h,c_h), with prescribed Q_h, all odd, in [−27,27], and summing to 7. Across all 24 tuples there are only **1,596** possibilities after the translation gauge.

## Reconstruct one selected line direction at a time

Each selected s has exactly one low projective covector h_s killing it, with k=1. For each possible local miss count M_s, its prescribed energy follows from the single-direction Parseval identity; enumerate the at most six possible arrangements of its hyperplane sums (the code allows every triple, even if more). If A_h(t) denotes the chosen signed sum on h=t, projection and exact inverse Fourier give the literal sum over the three vertices of the s-line through x:
```
27 · (sum of f over x+<s>) = m + sum_{h kills s} (3 A_h(h(x))−m).
```
The right member must lie in {−81,−27,27,81} for every x; the ±81 must occur at exactly 3 M_s vertices because each pure line has three vertices. The h_s directions are independent choices for this relaxation (no low mode is used by two different directions). Compute the allowable M_s by this test for each direction, then ask if they can sum to eight. None of the 1,596 possibilities survives. The argument is exact even though it does not impose sufficient conditions for rebuilding the full cut.

```js
const d={"who":[[1,4],[3,5],[4,2],[7,3],[9,5],[10,3],[12,2],[13,1],[16,2],[19,5],[21,2],[22,3],[25,4],[27,5],[28,2],[30,3],[31,1],[34,3],[36,3],[37,2],[39,1],[40,1],[43,3],[46,2],[48,2],[49,1],[52,3],[55,3],[57,4],[58,3],[61,3],[63,4],[64,1],[66,3],[67,1],[70,1],[73,2],[75,2],[76,2],[79,2]],"spans":[[9,27,36,63],[3,27,30,57],[1,9,10,19],[3,19,22,25],[3,9,12,21],[19,27,46,73],[9,57,66,75],[3,48,63,66],[1,27,28,55],[19,37,55,63],[25,27,52,79],[19,52,57,76],[7,9,16,25],[1,3,4,7],[7,27,34,61],[9,34,43,52],[3,55,58,61],[19,43,58,66],[25,43,61,63],[1,34,57,58]],"kills":[[3,9,12,21,27,30,36,39,48,57,63,66,75],[1,9,10,19,27,28,36,37,46,55,63,64,73],[7,9,16,25,27,34,36,43,52,61,63,70,79],[1,3,4,7,27,28,30,31,34,55,57,58,61],[3,19,22,25,27,30,46,49,52,57,73,76,79],[1,3,4,7,9,10,12,13,16,19,21,22,25],[1,9,10,19,34,43,52,57,58,66,67,75,76],[3,19,22,25,37,40,43,48,55,58,61,63,66]],"S":[1,3,4,9,10,27,30,37]};
function check(dat,M,m){
const {who,spans,kills}=dat, high=who.filter(x=>x[1]>1), costs=high.map(x=>x[1]-1);
const W=(216*M-729-7*m*m)/8; if(W<0||W+1e-7<14*(81-m*m)/8)return {M,m,eliminated:"Euclid"};
const Q=new Set();for(let a=-27;a<=27;a+=2)for(let b=-27;b<=27;b+=2){const c=m-a-b;if(c<-27||c>27||!(c%2))continue;Q.add((3*(a*a+b*b+c*c)-m*m)/8);}
const shift=((m*m%3)+3)%3, base=costs.reduce((s,w)=>s+w*shift,0), budget=(W-base)/3;
if(budget<0||budget%1)return {M,m,eliminated:"budget"};
const vec=x=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3), ad=(x,y,t)=>vec(x).reduce((s,z,i)=>s+(z+t*vec(y)[i])%3*3**i,0);function spanFactor(L){let T=[0];for(const h of L)if(!T.includes(h)){T=T.flatMap(x=>[x,ad(x,h,1),ad(x,h,2)]);if(T.length===27)break;}return 27/T.length;};const C=Array(high.length).fill(0), idx=new Map(high.map(([h],i)=>[h,i]));
const B=(81-m*m)/8, sp=spans.map(L=>L.map(x=>idx.get(x))), ds=kills.map(L=>L.filter(x=>idx.has(x)).map(x=>idx.get(x)));
const p=high.map(([h],i)=>sp.flatMap((s,j)=>s.includes(i)?[j]:[]));
const remaining=sp.map(s=>Math.max(...s));let tested=0, good=0, done=0, best=[];
const poss=[...Q].map(q=>(q-shift)/3).filter(v=>v>=0).sort((a,b)=>a-b);
const V=sp.map(s=>s.length*shift),required=(729-m*m)/8;
function rec(i,b){
 if(i===C.length){if(b)return;++tested;
  const possD=ds.map((L,sI)=>{
    const sum=L.reduce((s,j)=>s+shift+3*C[j],0);const H=L.filter(i=>shift+3*C[i]>0).map(i=>high[i][0]), low=kills[sI].find(h=>!idx.has(h));const a=spanFactor(H),b=spanFactor([...H,low]);return Array.from({length:M+1},(_,j)=>j).filter(j=>{const q=required+27*j-sum;return Q.has(q)&&j%(q?b:a)===0;});
  });
  let v=1<<0;
  for(const P of possD) v=P.reduce((s,j)=>s|(v<<j),0);
  if(!(v>>M&1))return;good++;
  best.push({mods:possD,high:high.flatMap(([h],i)=>C[i]?[{h,q:3*C[i]+shift,k:high[i][1]}]:[])});
  return;
 }
 for(const q of poss){if(costs[i]*q>b)break;C[i]=q;
  for(const j of p[i])V[j]+=3*q;
  if(p[i].every(j=>remaining[j]!==i||(V[j]>=B&&(V[j]-B)%9===0)))rec(i+1,b-q*costs[i]);
  for(const j of p[i])V[j]-=3*q;
 }
}
rec(0,budget);
return {M,m,budget,tested,good,best};
}
function anchorStats(d,res){
const v=x=>Array.from({length:4},(_,i)=>Math.floor(x/3**i)%3),id=a=>a.reduce((s,x,i)=>s+(x%3)*3**i,0),lin=(x,y,a,b)=>id(v(x).map((z,i)=>a*z+b*v(y)[i]));
function rank(A){if(!A.length)return 0;let r=0;for(let i=0;i<A[0].length;i++){const k=A.findIndex((a,j)=>j>=r&&a[i]);if(k<0)continue;[A[k],A[r]]=[A[r],A[k]];const p=A[r][i];for(let j=r+1;j<A.length;j++)if(A[j][i]){const q=A[j][i]*p%3;for(let t=i;t<A[0].length;t++)A[j][t]=(A[j][t]+6-q*A[r][t])%3;}r++;}return r;}
return res.best.map(({high})=>{
 const G=new Set(high.map(x=>x.h)),P=d.spans.filter(s=>s.every(h=>!G.has(h))),H=[...new Set(P.flat())].sort((a,b)=>a-b);
 const eqs=P.flatMap(L=>L.slice(2).map(h=>{const [x,y]=L;for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(lin(x,y,a,b)===h)return H.map(z=>z===h?1:z===x?(3-a)%3:z===y?(3-b)%3:0);throw Error("bad");}));
 const free=H.length-rank(eqs),trans=rank(H.map(v));
 if(free!==4||trans!==4)throw Error("anchor rank");
 return {H};
});
}
function reconstruct(d,res,st){
 const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3)), dot=(a,b)=>V[a].reduce((s,x,j)=>s+x*V[b][j],0)%3;
 const m=7, M=8, cache=new Map();
 for(let a=-27;a<=27;a+=2)for(let b=-27;b<=27;b+=2){const c=m-a-b;if(c<-27||c>27||!(c%2))continue;const q=(3*(a*a+b*b+c*c)-m*m)/8;
 if(!cache.has(q))cache.set(q,[]);cache.get(q).push([3*a-m,3*b-m,3*c-m]);}
 const grid=Array.from({length:81},(_,h)=>V.map((_,i)=>dot(h,i)));
 const counts=[];let survives=0;
 for(let j=0;j<res.best.length;j++){
 const hq=new Map(res.best[j].high.map(x=>[x.h,x.q])),known=new Set(st[j].H), high=d.who.filter(x=>x[1]>1).map(x=>x[0]), H=new Map([...known].map(h=>[h,[-4,2,2]]));
 const uns=high.filter(h=>!known.has(h)), opts=uns.map(h=>cache.get(hq.get(h)??1));
 let tried=0, ok=0;
 function test(){tried++;let msum=1;
   for(let s=0;s<8;s++){
     const hs=d.kills[s].filter(x=>H.has(x)),low=d.kills[s].find(x=>!H.has(x));
     const K=d.kills[s].filter(x=>H.has(x)).reduce((z,h)=>z+(hq.get(h)??1),0);
     const bases=V.map((_,x)=>m+hs.reduce((sum,h)=>sum+H.get(h)[grid[h][x]],0));
     let dmask=0;
     for(const n of res.best[j].mods[s]){
       const q=(729-m*m)/8+27*n-K;
       for(const L of cache.get(q)??[]){
         let u=0,ok=true;
         for(let x=0;x<81;x++){const z=Math.abs(bases[x]+L[grid[low][x]]);if(z!==27&&z!==81){ok=false;break;}if(z===81)u++;}
         if(ok&&u===3*n){dmask|=1<<n;break;}
       }
     }
     let nmask=0;for(let n=0;n<=M;n++)if(dmask>>n&1)nmask|=msum<<n;msum=nmask;
     if(!msum)return;
   }
   if(msum>>M&1){ok++;survives++;}
 }
 function dfs(i){if(i===uns.length){test();return;}for(const L of opts[i]){H.set(uns[i],L);dfs(i+1);}}
 dfs(0);counts.push({tried,ok});
 }
 return {counts,survives};
}
const energies=check(d,8,7);
if(energies.good!==24)throw Error("unexpected energy count");
const ans=reconstruct(d,energies,anchorStats(d,energies));
if(ans.survives || ans.counts.reduce((s,x)=>s+x.tried,0)!==1596)throw Error("unexpected phase count");
```
