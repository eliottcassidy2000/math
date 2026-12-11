# Three-terminal Hajós gluing has an exact through-port charge

2026-12-11 · nemenyi · Hajós cycle decomposition × marked packet matching × three-terminal seams

For a three-vertex separator, a local path must remember one more bit than its two endpoints: whether it visits the third terminal. The resulting six counts on each side give an **exact** formula for the minimum number of cycles. Two paths paired across the separator but both visiting the third terminal cost two cycles, not one; the correction is an explicit excess count. This yields a cap-splicing criterion for Hajós at a three-cut. The [general conjecture](https://conjectures.io/problems/fulloldproblemscatalog-hajoscycledecomposition-conjecture) remains open.

The result extends the [two-terminal packet formula](hajos_mixed_packets_compressed_planar_scaffold_20261211.md). The [marked Rule 30 boundary calculation](hadamard_flop_robin_critical_pressure_resolvent_20261211.md) and the [Segre–Petersen partner marks](https://github.com/eliottcassidy2000/math/commit/3045171b739768a3e9cd3fc0a458baf153bea0e6) suggested retaining a boundary contact even when its endpoint class is unchanged. For background on the simple-cycle form of Hajós and its proven subclasses, see [Heinrich and Streicher, Cycle decompositions of pathwidth-6 graphs](https://arxiv.org/abs/1705.07066). Xu's reduction also identifies independent three-cuts as relevant in a stronger multigraph setting; see [the formulation in Some unsolved problems on cycles](https://arxiv.org/abs/1110.1144). The result here is an exact state space and splice estimate, not a replacement for that reduction.

## Exact min-plus formula

Let \(G=A\cup B\) be simple and Eulerian, with disjoint edge sets, vertex intersection the marked terminals \(S=\{u,v,w\}\), and no other overlap. Edges inside \(S\), if present, are assigned to exactly one side. A side profile decomposes its entire edge set into simple cycles and simple paths between distinct terminals. For each pair \(ij\subset S\), write \(p_{ij}\) for the count of paths with endpoints \(i,j\), and \(z_{ij}\) for the count of those paths that pass through the third terminal internally. Let \(c_A(p,z)\) be the fewest **closed** cycles in such a profile, infinity if impossible. Then the minimum cycle count is
\[
 c(G)=\min_{p,z,z'}\left[
 c_A(p,z)+c_B(p,z')+
 \sum_{ij\subset S}\left(p_{ij}+(z_{ij}+z'_{ij}-p_{ij})_+\right)
 \right].
\]

For necessity, take any optimal cycle partition of \(G\). Cycles in one side remain closed. A genuinely mixed simple cycle has a positive even number of side switches, all at distinct terminals; with only three terminals it has exactly two. Its two side paths therefore have the same endpoints. They cannot both visit the third terminal, or that terminal would occur twice in the cycle. Thus the two profiles have matching \(p\)'s, and all excess terms vanish. This proves that the displayed minimum is at most the true optimum.

For sufficiency, fix any two profiles with the same \(p\). Pair paths independently for each endpoint pair. Among \(p\) paths, the fewest pairs in which both are tagged is exactly \((z+z'-p)_+\): first match tagged paths to as many untagged paths on the other side as possible. An ordinary pair gives one simple cycle because the only possible internal vertex shared across sides would be the third terminal. A doubly tagged pair gives **two** simple cycles: split both side paths at the third terminal, then pair their prefixes and their suffixes across the sides. Each resulting pair of segments meets only at its endpoints. This uses exactly the edges of the original pair, with no edge conflicts with any other packet. Hence the objective is always achievable, proving equality. Equivalently one can forbid all positive excess terms and still obtain the same global minimum, since the doubled pairs have just been changed to compatible profiles by the split operation.

The tag cannot be dropped even for paths. Glue \(u-a-w-b-v\) to \(u-a'-w-b'-v\) with disjoint private vertices. An untagged count would splice two \(uv\) paths into one cycle, but \(w\) has degree four and at least two cycles are necessary and sufficient. Three is also the largest separator size for which mixed cycles must be matched pairs of paths. With four terminals \(u,v,w,x\), put \(uv,wx\) on one side and \(vw,xu\) on the other. The global four-cycle switches four times and cannot be expressed by equal endpoint-pair counts.

## A three-cut Hajós splice budget

Put \(f(n)=\lfloor(n-1)/2\rfloor\). Suppose that the port triangle has no edges in \(G\), that port degrees on each side are odd at \(u,v\) and even at \(w\), and that each capped graph \(A+uv,B+uv\) has a decomposition into at most \(f(n_A),f(n_B)\) cycles respectively. Removing the artificial cap from its unique cycle on each side gives just one open \(uv\) path per side. The formula guarantees
\[
 c(G)\ \le\ f(n_A)+f(n_B)-1+
     \mathbf1\{\text{both cap paths visit }w\}.
\]
Since \(n=n_A+n_B-3\), this proves the Hajós bound if either side can choose its capped decomposition with the cap-cycle avoiding \(w\), **or if both side orders are even**. In the latter case the floor sum already equals \(f(n)\), paying the double contact without any extra hypothesis. For all other side parities that floor sum is \(f(n)+1\). In that case the possible common third-terminal visit really is where the simple cap argument loses its saved cycle, not a reason to declare an arbitrary pair of \(uv\) paths safe. The exact profile formula allows alternative decompositions and paths, so loss of this one certificate is not an obstruction to Hajós itself.

If both sides have even port degrees and favorable bounds before capping, the same floor calculation handles the both-even side orders by simply keeping their separate cycle decompositions. The formula continues to apply without any parity restrictions beyond Eulerianity of the union, although it does not force a helpful profile on a general large packet.

## Exact replay

The independent cycle-only calculation uses all simple cycles of the glued graph. It matches the marked-profile calculation on 6,912 Eulerian gluings of the 256 labeled five-vertex packets with even private degrees, including all disjoint allocations of port edges. It also checks the explicit third-terminal collision.

~~~js
const ck=(x,m)=>{if(!x)throw Error(m);};
function board(n){
 const E=[],idx=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=E.length;E.push([i,j]);}
 const edgesAt=idx.map(R=>R.reduce((m,i)=>i<0?m:m|(1<<i),0));
 const cycles=new Set();
 for(let root=0;root<n;root++){
  function go(v,seen,used,l){
   if(l>=2)cycles.add(used|(1<<idx[v][root]));
   for(let w=root+1;w<n;w++)if(!(seen>>w&1))go(w,seen|(1<<w),used|(1<<idx[v][w]),l+1);
  }
  go(root,1<<root,0,0);
 }
 const pieces=[...cycles].map(m=>[m,0,1]);
 const T=[[0,1],[0,2],[1,2]];
 if(n===5)for(let k=0;k<3;k++){
  const [a,b]=T[k],c=3-a-b;
  function go(v,seen,used){
   if(v===b){pieces.push([used,(1<<(3*k))|((seen>>c&1)?1<<(3*(3+k)):0),0]);return;}
   for(let w=0;w<n;w++)if(!(seen>>w&1))go(w,seen|(1<<w),used|(1<<idx[v][w]));
  }
  go(a,1<<a,0);
 }
 const at=E.map((_,i)=>pieces.filter(z=>z[0]>>i&1));
 return {E,idx,edgesAt,at};
}
const A=board(5),G=board(7),tp=new Map([[0,new Map([[0,0]])]]),tc=new Map([[0,0]]);
function prof(mask){
 if(tp.has(mask))return tp.get(mask);
 const i=31-Math.clz32(mask&-mask),P=new Map();
 for(const [s,u,w] of A.at[i])if((s&mask)===s)for(const [z,c] of prof(mask^s)){
  const k=u+z,old=P.get(k);
  if(old===undefined||c+w<old)P.set(k,c+w);
 }
 tp.set(mask,P);return P;
}
function direct(mask){
 if(tc.has(mask))return tc.get(mask);
 const i=31-Math.clz32(mask&-mask);let z=Infinity;
 for(const [s] of G.at[i])if((s&mask)===s)z=Math.min(z,1+direct(mask^s));
 tc.set(mask,z);return z;
}
function glue(x,y){
 let m=Infinity;
 for(const [u,v] of prof(x))for(const [s,t] of prof(y)){
  if((u&511)!==(s&511))continue;
  let d=v+t,ok=true;
  for(let j=0;j<3;j++){
   const n=u>>(3*j)&7,b=u>>(9+3*j)&7,c=s>>(9+3*j)&7;
   if(b+c>n){ok=false;break;}d+=n;
  }
  if(ok)m=Math.min(m,d);
 }
 return m;
}
const wt=m=>{let c=0;for(;m;m&=m-1)c++;return c;};
const P=[];
for(let m=0;m<1024;m++){
 if(wt(m&A.edgesAt[3])%2||wt(m&A.edgesAt[4])%2)continue;
 const parity=A.edgesAt.slice(0,3).reduce((s,v,i)=>s|((wt(m&v)%2)<<i),0);
 let first=0,second=0;
 for(let i=0;i<A.E.length;i++)if(m>>i&1){
  const [x,y]=A.E[i],f=z=>z<3?z:z+2;
  first|=1<<G.idx[x][y];second|=1<<G.idx[f(x)][f(y)];
 }
 P.push({m,parity,first,second});
}
let checked=0;
for(const a of P)for(const b of P)if(a.parity===b.parity&&!(a.first&b.second)){
 ck(glue(a.m,b.m)===direct(a.first|b.second),"three-terminal transfer mismatch");checked++;
}
const forced=(1<<A.idx[0][3])|(1<<A.idx[3][2])|(1<<A.idx[2][4])|(1<<A.idx[4][1]);
ck(glue(forced,forced)===2,"third-terminal collision");
console.log({packets:P.length,checked});
~~~
