# Depth six: all 768 branching wheel components retain a prime progression

**Theorem (with finite replay).** Consider a run of sixth absolute differences of actual consecutive-prime **half-gaps**, with primes greater than 5. Suppose the supporting half-gaps all lie in {B,B+1,B+2} or {B+H,B+H+1,B+H+2}, with B≥1 and H≥20. If the sixth differences on the run are all greater than 10 and in the same class modulo 4, then the run length is O(log(2+B+H)), with an absolute implied constant. Under a Cramér-scale gap bound this becomes O(log log X) on [X,2X]. The two-band shape and residue test remain assumptions; this is not a proof of Gilbreath.

This extends the [depth-five potential argument](https://github.com/eliottcassidy2000/math/blob/238eddfbd5cb4b232f182e7d462229c16b8b0d24/research/gilbreath-depth-five-potential-balanced-branching-components.md), with independently implemented sparse graphs and a depth-five control. It also tests whether the more general [finite accumulated-offset lemma](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) is needed. At this depth it is not: a single phase preserves an exact physical stride.

## Finite reduction

Assign initial coefficient pairs (a,b) with a=0 or 1 for the band, and b in {0,1,2}. If adjacent slopes agree, the result is (0,|b₂−b₁|); when they differ use (1,(a₂−a₁)(b₂−b₁)). The largest cancellation against that sign at levels 1 through 6 over all 6⁷ windows is 2,4,6,10,14,20. Thus H≥20 suffices, including zero ties. The sixth-cell slope-zero offsets are 0..10 and the slope-one offsets −20..2. Dropping the numeric cutoff on slope-one cells is a safe enlargement, while all slope-zero cells are forbidden. High/low slope at each node is XOR; compute offsets modulo 4 at H=100 (then subtract H, zero mod 4). This is valid for every H≥20 by the sign calculation.

For each B,H mod 15 and required output offset mod 4, build the graph of six remembered letters and a starting prime residue. Each edge appends a letter, checks those eight prime residues against 3 and 5, and checks the sixth cell. All paths of interest lie inside. Among 900 graphs, 12,568 cyclic components appear; paths meet at most two cyclic components and at most 29 acyclic vertices. The simple cycles have lengths 8 or 16. The 768 branching components have the following size census:

| size | 15 | 16 | 18 | 22 | 24 | 25 | 27 | 30 | 34 | 36 | 40 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| count | 376 | 60 | 26 | 176 | 24 | 10 | 24 | 4 | 40 | 12 | 16 |

Each branching component admits a rational pair of mean edge weights (μ,ν), for the upper-band indicator and the within-band offset, with the remaining weights given by a state potential. For a root path to v, record (t,c,e) = (length, upper count, offset sum). Compare that triple with every alternative one-edge arrival. The replay verifies all discrepancies are multiples of (1,μ,ν). This criterion ensures the potential identity on *every* internal edge, and the gcd of the time discrepancies yields a phase grading. Here the phase period is 8 in every branching component, and at least one phase has constant pair of potential coordinates. Sample there: every 8 transitions the prime increments by exactly 16(B+Hμ+ν) regardless of branch choices. On simple cycles sample one vertex per return instead. A long path spends a fixed proportion of its steps inside a single cyclic component.

The sampled primes therefore form an ordinary increasing arithmetic progression of length m with step S=O(B+H). If a prime ℓ≤m/2 failed to divide S, at least two sampled terms would be divisible by ℓ and could not both equal ℓ. Thus θ(m/2)≤log S, which gives the claimed logarithmic bound by the prime number theorem. This handles actual prime values, not merely wheel-admissible tapes. It is a restriction on a specified class of hot runs, not the general prime-2 wall in [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712).

## Standalone numerical certificate

```js
function scan(D=6, Q=15, cap=15){
const K=6,L=K**D,J=L*Q,T=K*L,firstDiv=L/K;
const pat=Array.from({length:4},()=>[]),w=new Int8Array(D+1);
for(let i=0;i<T;i++){
 let j=i;for(let a=D;a>=0;a--){w[a]=j%6;j=(j/6)|0;}
 const orig=w.slice();
 // binary output, separately from the noisy coordinates
 const z=orig.map(x=>+(x>=3));for(let k=D;k>0;k--)for(let a=0;a<k;a++)z[a]^=z[a+1];
 if(!z[0])continue;
 const v=Int16Array.from(orig,x=>x%3+100*(x>=3));
 for(let k=D;k>0;k--)for(let a=0;a<k;a++)v[a]=Math.abs(v[a+1]-v[a]);
 pat[v[0]%4].push(i);
}
const good=Array.from({length:Q},(_,i)=>i%3&&i%5?1:0);
const head=new Int32Array(J).fill(-1),pre=new Int32Array(J).fill(-1),low=new Int32Array(J),id=new Int32Array(J).fill(-1),seen=new Uint8Array(J);const digits=new Uint8Array(D+1);
const acc={scc:0,cyc:0,branch:0,lengths:{},T:{},phase:{},bad:[],example:{},acy:0,visit:0};const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let b=0;b<cap;b++)for(let h=0;h<Q;h++)for(let rr=0;rr<4;rr++){
 const ds=Array.from({length:6},(_,x)=>2*(b+(x>=3)*h+x%3)%Q),nx=[],arc=[],live=[];
 const mark=x=>{if(!seen[x]){seen[x]=1;live.push(x);}};
 for(const i of pat[rr]){
  let j=i;for(let a=D;a>=0;a--){digits[a]=j%6;j=(j/6)|0;}
  const f=(i/6|0)*Q,t=(i%L)*Q;
  for(let r=0;r<Q;r++)if(good[r]){
   let v=r,ok=true;
   for(let k=0;k<=D;k++){v=(v+ds[digits[k]])%Q;if(!good[v]){ok=false;break;}}
   if(ok){const u=f+r, x=t+(r+ds[digits[0]])%Q;mark(u);mark(x);nx.push(head[u]);head[u]=arc.length;arc.push(x);}
  }
 }
 let time=0,st=[],C=[];
 function dfs(v){low[v]=pre[v]=time++;st.push(v);for(let j=head[v];j>=0;j=nx[j]){
  const u=arc[j];if(pre[u]<0){dfs(u);low[v]=Math.min(low[v],low[u]);}else if(id[u]<0)low[v]=Math.min(low[v],pre[u]);
 }if(low[v]===pre[v]){const l=[];let u;do{u=st.pop();id[u]=C.length;l.push(u);}while(u!==v);C.push(l);}}
 for(const u of live)if(pre[u]<0)dfs(u);
 acc.scc+=C.length;
 const cyc=new Int32Array(C.length),acy=new Int32Array(C.length);
 for(let i=0;i<C.length;i++){
  const list=C[i];let edges=0;for(const u of list)for(let j=head[u];j>=0;j=nx[j]){
   const q=id[arc[j]];if(q===i){edges++;continue;}cyc[i]=Math.max(cyc[i],cyc[q]);acy[i]=Math.max(acy[i],acy[q]);
  }
  if(!edges){acy[i]++;acc.acy=Math.max(acc.acy,acy[i]);continue;}
  cyc[i]++;acc.cyc++;acc.visit=Math.max(acc.visit,cyc[i]);acc.acy=Math.max(acc.acy,acy[i]);const bran=edges>list.length;acc.branch+=+bran;const key=(bran?"b":"s")+list.length;acc.lengths[key]=(acc.lengths[key]??0)+1;
  if(!bran)continue;
  const rt=list[0],P=new Map([[rt,[0,0,0]]]),Z=[rt],eq=[];
  for(let k=0;k<Z.length;k++){
   const v=Z[k],g=(v/(firstDiv*Q))|0,[a,c,e]=P.get(v),step=[a+1,c+ +(g>=3),e+g%3];
   for(let j=head[v];j>=0;j=nx[j]){const u=arc[j];if(id[u]!==i)continue;
    if(!P.has(u)){P.set(u,step);Z.push(u);}else eq.push(step.map((x,i)=>x-P.get(u)[i]));
   }
  }
  const f=eq.find(x=>x[0]!==0),T1=eq.reduce((a,x)=>gcd(a,x[0]),0);
  if(eq.some(([t,c,e])=>t*f[1]!==c*f[0]||t*f[2]!==e*f[0])){acc.bad.push([b,h,rr,list.length]);continue;}
  acc.T[T1]=(acc.T[T1]??0)+1;
  const ph=Array.from({length:T1},()=>new Set());for(const [t,c,e] of P.values())ph[t%T1].add((c*f[0]-t*f[1])+","+(e*f[0]-t*f[2]));
  const m=Math.min(...ph.map(s=>s.size));acc.phase[m]=(acc.phase[m]??0)+1;if(!acc.example[m])acc.example[m]={b,h,rr,T1,m,len:list.length};
 }
 for(const v of live){head[v]=pre[v]=id[v]=-1;seen[v]=0;}
}
return acc;}
const equal=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const C=scan(5);
equal([C.cyc,C.branch,C.acy,C.visit,C.T,C.phase,C.bad],[3880,270,23,2,{8:268,24:2},{1:270},[]]);
const X=scan(6);
equal([X.cyc,X.branch,X.acy,X.visit,X.T,X.phase,X.bad],[12568,768,29,2,{8:768},{1:768},[]]);
equal([X.lengths.s8,X.lengths.s16],[11776,24]);
const sizes=[15,16,18,22,24,25,27,30,34,36,40];
equal(sizes.map(n=>X.lengths["b"+n]),[376,60,26,176,24,10,24,4,40,12,16]);
const worst=Array(6).fill(0),vals=[new Set(),new Set()];
for(let i=0;i<6**7;i++){
 let W=i.toString(6).padStart(7,"0").split("").map(Number).map(x=>[+(x>=3),x%3]);
 for(let d=0;W.length>1;d++)W=W.slice(1).map(([a,b],j)=>{
  a-=W[j][0];b-=W[j][1];if(!a)return[0,Math.abs(b)];
  worst[d]=Math.max(worst[d],-a*b);return[1,a*b];
 });
 vals[W[0][0]].add(W[0][1]);
}
equal(worst,[2,4,6,10,14,20]);
const seq=(a,b)=>Array.from({length:b-a+1},(_,i)=>i+a);
equal(vals.map(s=>[...s].sort((a,b)=>a-b)),[seq(0,10),seq(-20,2)]);
```
