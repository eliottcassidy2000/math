# Depth five: even a 47-state branching component carries a prime progression

**Result.** Take actual consecutive primes >5 with half-gaps in the bands {B,B+1,B+2}, {B+H,B+H+1,B+H+2}, where B≥1, H≥14. If their fifth difference cells are all greater than 8 and in one residue class modulo 4, the run has length O(log(2+B+H)). This extends the [depth-four result](https://github.com/eliottcassidy2000/math/blob/ef769c5693f15ff80ff2d6cc22cff1a9998a238a/research/gilbreath-depth-four-branching-graphs-still-force-prime-progressions.md). It does not show that a hypothetical Gilbreath wall violation has these supporting bands.

**Exact reduction.** Compute each node symbolically as aH+b, a∈{0,1}. For equal slopes take the absolute difference of the b values. Otherwise the sign is determined by the slope at sufficiently large H. Over all 6^6 literal windows, the worst cancellation against that sign at levels 1–5 is 2,4,6,10,14 respectively, so this symbolic choice is valid for H≥14, including equality. Final slope zero has values 0..8; slope one has offsets −14..2. Thus retain all slope-one windows whose offset has the required residue, even if some of these windows are not actually >8 at the low end of the H range.

The directed wheel graph retains five letters and the first prime residue mod 15. An edge appends a letter, checks the seven involved prime addresses against 3 and 5, and tests the slope/offset. There are 900 phase graphs, with 3,880 cyclic components in total; a path meets at most two, with at most 23 acyclic vertices. Simple cyclic components have size 8,16 or 24. The branching ones have (size,count)=(14,128),(15,56),(20,68),(28,16),(47,2).

**Why branching still works.** For an internal edge out of state u, let its marks be h(u)=indicator that the first gap is from the upper band, and s(u)=its within-band offset. Every edge in any one branching component obeys
```
(h(u),s(u)) = (μ,ν) + F(v) − F(u),
```
for a rational pair (μ,ν) and a state potential F. To check this, assign each visited vertex a chosen root-path (length,upper count,offset sum), and check discrepancy vectors for every remaining edge. All discrepancies are multiples of (1,μ,ν). The gcd T of their time coordinates also gives an exact phase grading mod T. The replay finds T=8, except T=24 in the two 47-state components. Every component has at least one phase on which the entire pair F is constant. Sample that phase once per T steps: the ordinary prime strides are all precisely 2T(B+Hμ+ν), no matter how the underlying paths branch. The size, phase, and potential tests require no assertion that a generic wheel-allowed path is a real prime tape.

In a simple component sample a fixed vertex. In a long run one component carries a fixed fraction of the time; sampling loses at most a bounded factor. If a prime q≤half the sampled length does not divide the stride, two sampled primes would be multiples of q, impossible. The primorial bound gives the claimed logarithmic cap. The [finite-palette method](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) offers a weaker fallback when no single phase is constant. The next proof obligation is to derive a drift bound or a checkable substitute from an actual wall obstruction instead of imposing it as a gap hypothesis.

## Replay

```js
const build=((H0=18,q=3,rq=3,d=3,w=2)=>{
const U=w+1,K=2*U,L=K**d,E=Array.from({length:L*q},()=>[]),mod=(x,p)=>(x%p+p)%p,gcd=(x,y)=>y?gcd(y,x%y):x,ok=Array.from({length:q},(_,i)=>gcd(i,q)===1);
function diff(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
const tuples=Array.from({length:L*K},(_,i)=>Array.from({length:d+1},(_,j)=>Math.floor(i/K**(d-j))%K));
let answers=[];
for(let b=0;b<q;b++)for(let h=0;h<q;h++){
 const H=H0+mod(h-H0,q), v=i=>i%U+Math.floor(i/U)*H;
 const steps=Array.from({length:K},(_,i)=>2*(b+v(i))%q);
 const bank=Array.from({length:rq},()=>[]);
 for(let i=0;i<tuples.length;i++){
  const t=tuples[i],y=diff(t.map(v));
  if(y<=w*2**(d-1))continue;
  bank[((y-H)%rq+rq)%rq].push([Math.floor(i/K)*q,(i%L)*q,t.map(x=>steps[x])]);
 }
 for(let y=0;y<rq;y++){
  const active=new Set();for(const row of E)row.length=0;
  for(const [i,j,t] of bank[y])for(let r=0;r<q;r++)if(ok[r]){
   let z=r, good=true;
   for(const x of t){z=(z+x)%q;if(!ok[z]){good=false;break}}
   if(good){E[i+r].push(j+(r+t[0])%q);active.add(i+r);active.add(j+(r+t[0])%q);}
  }
  const n=E.length, pre=new Int32Array(n).fill(-1),low=new Int32Array(n),id=new Int32Array(n).fill(-1),S=[],C=[];let cur=0;
  function dfs(v){low[v]=pre[v]=cur++;S.push(v);
   for(const u of E[v]){if(pre[u]<0){dfs(u);low[v]=Math.min(low[v],low[u]);} else if(id[u]<0)low[v]=Math.min(low[v],pre[u]);}
   if(low[v]===pre[v]){const c=[];for(;;){const u=S.pop();c.push(u);id[u]=C.length;if(u===v)break;}C.push(c);}
  }
  for(const i of active)if(pre[i]<0)dfs(i);
  const cyclic=C.map(a=>+(a.length>1||E[a[0]].includes(a[0])));
  let cyc=[],branch=[];
  for(let i=0;i<C.length;i++)if(cyclic[i]){cyc.push(C[i].length);const B=C[i].filter(v=>E[v].filter(u=>id[u]===i).length>1);if(B.length)branch.push({nodes:C[i].map(v=>[v,E[v].filter(u=>id[u]===i)]),B});}
  const tC=new Int16Array(C.length),tA=new Int16Array(C.length);
  for(let i=0;i<C.length;i++){
   for(const v of C[i])for(const u of E[v])if(id[u]!==i){if(id[u]>=i)throw Error('SCC order');tC[i]=Math.max(tC[i],tC[id[u]]);tA[i]=Math.max(tA[i],tA[id[u]]);}
   tC[i]+=cyclic[i];tA[i]+=1-cyclic[i];
  }
  answers.push({b,h,y,cyc,branch,nC:Math.max(...tC),nA:Math.max(...tA)});
 }
}
return answers;
});
const G=build(66,15,4,5);
const worst=Array(5).fill(0), vals=[new Set(),new Set()];
for(let i=0;i<6**6;i++){
 let W=i.toString(6).padStart(6,"0").split("").map(Number).map(x=>[+(x>=3),x%3]);
 for(let d=0;W.length>1;d++)W=W.slice(1).map(([a,b],j)=>{
  a-=W[j][0];b-=W[j][1];if(!a)return[0,Math.abs(b)];
  worst[d]=Math.max(worst[d],-a*b);return[1,a*b];
 });
 vals[W[0][0]].add(W[0][1]);
}
const seq=(a,b)=>Array.from({length:b-a+1},(_,i)=>i+a).join();
if(worst.join()!=="2,4,6,10,14"||
   vals.some((s,i)=>[...s].sort((a,b)=>a-b).join()!==(i?seq(-14,2):seq(0,8))))
 throw Error("affine bounds");
if(G.reduce((a,g)=>a+g.cyc.length,0)!==3880||
   Math.max(...G.map(g=>g.nC))!==2||Math.max(...G.map(g=>g.nA))!==23)
 throw Error("condensation");
const seen={},gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const g of G){
 const simple=g.cyc.slice();
 for(const br of g.branch){
  let i=simple.indexOf(br.nodes.length);if(i<0)throw Error("branch accounting");
  simple.splice(i,1);
  const E=new Map(br.nodes),v0=br.nodes[0][0],P=new Map([[v0,[0,0,0]]]),Q=[v0],eq=[];
  for(let i=0;i<Q.length;i++){
   const v=Q[i],x=Math.floor(v/(15*6**4)),[t,h,s]=P.get(v);
   for(const u of E.get(v)){
    const w=[t+1,h+ +(x>=3),s+x%3];
    if(!P.has(u)){P.set(u,w);Q.push(u);}else eq.push(w.map((z,j)=>z-P.get(u)[j]));
   }
  }
  const f=eq.find(e=>e[0]),T=eq.reduce((z,e)=>gcd(z,e[0]),0);
  if(!f||eq.some(([t,h,s])=>h*f[0]!==t*f[1]||s*f[0]!==t*f[2]))
    throw Error("nonconstant cycle average");
  const phases=Array.from({length:T},()=>new Set());
  for(const [t,h,s] of P.values())phases[t%T].add([h*f[0]-t*f[1],s*f[0]-t*f[2]].join());
  if(!phases.some(S=>S.size===1)||T!==(Q.length===47?24:8))throw Error("phase");
  seen[Q.length]=(seen[Q.length]??0)+1;
 }
 if(simple.some(n=>![8,16,24].includes(n)))throw Error("simple cycle");
}
if([14,15,20,28,47].map(n=>seen[n]).join()!=="128,56,68,16,2")throw Error("counts");
```
