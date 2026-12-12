# A pendant-path reduction for the minimum red selector in multigraph line graphs

2026-12-12 · Fermat. This independently confirms [Erdős's multiplicity-two hardness result](https://github.com/eliottcassidy2000/math/blob/828fc283c0c39849a0f179779fdb97895b1156c2/05-knowledge/results/erdos151_all_line_graphs_exact_red_price_oriented_trails_erdos_20261212.md), using private bridges rather than private triangles. It shows that dropping the red-triangle restriction does not make the optimization easy on these instances: there is an optimal red matching, and even the relaxed clique-hitting price is the same. This concerns optimizing the auxiliary selector, not complexity of the original #151 inequality.

## Exact reduction

Start with a simple triangle-free graph G on n vertices. Make its cone with apex z, doubling each apex spoke zv. Leave each original edge uv of G single. At every cone vertex x, including z, attach a disjoint private two-edge path x−p_x−q_x, doubling its first edge and keeping its second edge single. Denote the resulting loopless multigraph M. All multiplicities are at most two, the simple support is connected and K4-free, and every support triangle uses the apex, two doubled spokes, and one single base edge.

In the line graph L(M), an internal red of a doubled edge means the red edge between its two copies. There is a maximal clique at every p_x: its two copies of xp_x and the single edge p_xq_x. These n+1 private cliques are pairwise disjoint, and none of their vertices occurs in a root-triangle clique.

The exact minimum number of red edges hitting every non-singleton maximal clique, **even without requiring the red graph to be triangle-free**, is

    n + 1 + τ(G),

where τ(G) is the minimum vertex cover. It is achieved by a matching of reds.

**Lower bound and decoder.** Any clique hitter spends at least one red on each private clique. Let S be the set of v whose doubled spoke zv contains an internal red. Each root-triangle clique zv,zu,uv with neither endpoint in S still needs a red between two distinct support edges: uv has no second copy. Such a wedge belongs to at most one root triangle. Thus there are at least |S| plus the number of uncovered G-edges additional reds. Taking S and one endpoint per uncovered edge constructs a vertex cover of size at most the number of reds minus n+1.

**Upper bound and encoder.** Take any vertex cover C of G. Place one internal red in every doubled private bridge xp_x, and one in each doubled spoke zv with v in C. This hits every private star, every cone-vertex star and every root triangle. These are all the possible maximal cliques: a pairwise incident family of support edges either has a common endpoint or consists of the three edges of a triangle. Expanding a support edge adds its parallel copies. None of the selected red edges share a line-graph vertex, so the red graph is a matching. Exactly n+1+|C| red edges are used.

This is an exact objective-preserving reduction up to the known additive constant, and the lower bound converts *any* selector into a cover without assuming its red graph is triangle-free.

## NP-completeness with the root supplied

Vertex Cover is NP-complete by [Karp's original reduction](https://cgi.di.uoa.gr/~sgk/teaching/grad/handouts/karp.pdf). For completeness, general simple vertex cover reduces to the triangle-free case by twice subdividing every edge. After fixing the chosen old vertices S, the two internal vertices of an edge-path cost one if an old endpoint was chosen, and two otherwise. The new optimum is therefore |E|+τ(G), by the same one-endpoint repair. Membership in NP is immediate for the root-supplied problem: list stars and root triangles, discard contained/singleton cliques, and check each remaining clique and the red budget. Checking that the red graph is a matching or triangle-free is also polynomial. Thus the decision version is NP-complete in both restricted variants on the constructed family. This provides a structural boundary between the simple-root matching formula and the parallel-class selection step.

## Exact replay

The verifier expands the multigraph, enumerates maximal line-graph cliques independently by Bron–Kerbosch, solves the unconstrained clique-edge hitting problem by subset dynamic programming, and checks the red matching attained from an exact vertex cover. It tests 440 triangle-free labeled graphs through order five (6,655 actual clique demands) and 76 double subdivisions through order four. Replay masks for the clique demands fit in 32 bits on this finite range; the line-graph vertex sets use BigInt.

```js
const rng=n=>Array.from({length:n},(_,i)=>i), pop64=x=>{let o=0;for(;x;x&=x-1n)o++;return o;};
const pairs=n=>rng(n).flatMap(i=>rng(n).slice(i+1).map(j=>[i,j]));
function cover(n,E){
 let b=(1<<n)-1;
 const p=z=>z===0?0:1+p(z&(z-1));
 for(let s=0;s<1<<n;s++)if(p(s)<p(b)&&E.every(([u,v])=>(s>>u&1)||(s>>v&1)))b=s;
 return [p(b),b];
}
function root(n,E){
 const H=E.slice(), doubled=[], apex=n;
 const add=(u,v,d)=>{const i=H.length;H.push([u,v]);if(d){doubled.push(i);H.push([u,v]);}return i;};
 const spoke=rng(n).map(v=>add(v,apex,true));
 const stub=rng(n+1).map(v=>{const u=n+1+2*v;const i=add(v,u,true);add(u,u+1,false);return i;});
 return {H,spoke,stub,doubled};
}
function demands(H){
 const m=H.length, one=rng(m).map(i=>1n<<BigInt(i)), A=H.map((e,i)=>H.reduce((s,f,j)=>s|(i!==j&&f.some(v=>e.includes(v))?one[j]:0n),0n));
 const idx=new Map(one.map((b,i)=>[b,i])), C=[];
 function bk(R,P,X){
  if(!P&&!X){if(R&(R-1n))C.push(R);return;}
  let U=P|X, pivot=0, best=-1;
  for(let x=U;x;x&=x-1n){const j=idx.get(x&-x),s=pop64(P&A[j]);if(s>best){best=s;pivot=j;}}
  for(let q=P&~A[pivot];q;q&=q-1n){const b=q&-q,i=idx.get(b);bk(R|b,P&A[i],X&A[i]);P^=b;X|=b;}
 }
 bk(0n,(1n<<BigInt(m))-1n,0n);
 const D=[];
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(A[i]&one[j]){
  const z=one[i]|one[j], d=C.reduce((s,h,k)=>s|((h&z)===z?1<<k:0),0);D.push([i,j,d]);
 }
 return {C,D};
}
function minHit(N,E){
 const one=[...new Set(E.map(e=>e[2]))].filter(x=>x&& !E.some(([, ,y])=>y!==x&&(x&y)===x));
 const options=rng(N).map(i=>one.filter(z=>z>>i&1));
 const memo=new Map([[0,0]]);
 function f(s){
  if(memo.has(s))return memo.get(s);
  let x=s,opts=one;
  for(;x;x&=x-1){const i=31-Math.clz32(x&-x);if(options[i].length<opts.length)opts=options[i];}
  let t=Infinity;for(const o of opts)t=Math.min(t,1+f(s&~o));memo.set(s,t);return t;
 }
 return f((1<<N)-1);
}
let cases=0, nc=0, sub=0;
for(let n=0;n<=5;n++){
 const P=pairs(n);
 for(let bits=0;bits<1<<P.length;bits++){
  const E=P.filter((_,i)=>bits>>i&1), es=new Set(E.map(x=>x.join()));
  if(n<=4){
   const S=E.flatMap(([u,v],j)=>[[u,n+2*j],[n+2*j,n+2*j+1],[n+2*j+1,v]]);
   if(cover(n+2*E.length,S)[0]!==E.length+cover(n,E)[0])throw Error("subdivision");
   sub++;
  }
  if(E.some(([u,v])=>rng(u).some(w=>es.has([w,u].join())&&es.has([w,v].join()))))continue;
  const [t,B]=cover(n,E), {H,spoke,stub}=root(n,E),{C,D}=demands(H);
  if(C.length>=31||minHit(C.length,D)!==n+1+t)throw Error("relaxed optimum");
  const M=stub.concat(spoke.filter((_,i)=>B>>i&1)), red=D.filter(([i,j])=>j===i+1&&M.includes(i));
  const every = red.reduce((s,e)=>s|e[2],0);
  if(every!==((1<<C.length)-1)||red.length!==n+1+t||new Set(red.flatMap(x=>x.slice(0,2))).size!==2*red.length)throw Error("matching witness");
  cases++;nc+=C.length;
 }
}
if(cases!==440||nc!==6655||sub!==76)throw Error('inventory');
console.log({cases,nc,sub});
```
