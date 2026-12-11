# Hajós packet scaffolds: exact series–parallel recursion and a theta bound

The [cactus reduction](https://github.com/eliottcassidy2000/math/commit/91b63065c7c619dbf1d0752683b3f5ae7bfb0814) separates the optimum over scaffold cycles, which ceases to work as soon as two scaffold cycles share a branch. There is still an exact composition law on **every two-terminal series–parallel scaffold**: store one scalar path multiplicity, plus its minimum cost, at each node. This gives a polynomial algorithm in the total edge count **after the leaf packet profiles are supplied**, and an explicit Hajós sufficient condition for multi-branch theta scaffolds. It does not address the unrestricted [Hajós problem](https://conjectures.io/problems/fulloldproblemscatalog-hajoscycledecomposition-conjecture) or claim a new unpacketized series–parallel bound.

## Two compositions with exact integer profiles

For a two-terminal graph \(Q\) with ports \(u,v\), define \(c_Q(k)\) to be the minimum number of simple cycles in a partition of its edges into those cycles and \(k\) simple \(u\)-\(v\) paths. Infeasible entries are infinity. Adjacent packets and parts have disjoint interiors, and the full scaffold is simple.

**Series** shares exactly one interior join \(w\). A simple cycle is confined to one side of the articulation, and each external path uses one path on either side. Consequently
\[
 c_{\rm ser}(k)=c_1(k)+c_2(k).
\]
Both directions hold without requiring distinct external paths to be internally vertex-disjoint from one another.

**Parallel** shares precisely the two ports. A simple cycle that meets both children uses one port-to-port path from each; a remaining port path is confined to one child, because it cannot visit either global port twice. Thus
\[
 c_{\rm par}(k)=
 \min_{\substack{i,j\ge0,\ 0\le b\le\min(i,j)\\i+j-2b=k}}
         [c_1(i)+c_2(j)+b].
\]
Conversely, pair any \(b\) of the \(i\) left paths with \(b\) of the \(j\) right paths. Each pair gives a simple cycle by interior disjointness **between** the children, and at most one of the children can contain the direct port edge. The latter is the simple-scaffold guard: no fictitious two-edge packet digon appears. This does not combine two paths from inside a leaf based on its scalar profile.

For \(M\) physical edges, the profiles have length at most \(M+1\). A parallel node can avoid cubic loops: each pair \(i,j\) contributes the constant \(2c_1(i)+2c_2(j)+i+j\) to the minimum of \(2c_{\rm par}(k)+k\) on the parity interval \([|i-j|,i+j]\). Two ordinary range-min update trees give \(O(M^2\log M)\) time per parallel node, or the uncomplicated triple loop gives \(O(M^3)\). Backpointers recover the partition if the leaf witnesses are provided.

## Theta: a sharp matching constraint, and the local parity budget

Suppose the scaffold is the union of \(d\) internally disjoint branches between the same two hubs. Branch \(j\) carries a common path count \(k_j\) across each packet. Put \(K=\sum_j k_j\). The exact macro cost is \(K/2\) iff \(K\) is even and \(\max_j k_j\le K/2\); the all-zero case costs zero. Necessity is immediate because every macro cycle takes two **distinct** branches. To pair a feasible configuration, put copies of each branch contiguously in a circular list of length \(K\) and pair antipodal positions. No contiguous block of length at most \(K/2\) meets its own antipodal copy. Therefore the exact theta objective is
\[
 \min_{k:\,K\ {\rm even},\ 2\max k_j\le K}
       \left[\frac K2+\sum_j\sum_{e\in j}c_e(k_j)\right].
\]
For instance put a square packet with opposite ports on each of the six edges of a three-branch theta, each branch of length two. All branch loads equal two and the optimum is **three** cycles (24 edges, longest possible simple cycle length eight). Routing just one branch pair with two copies saves less: it leaves both packets of the third branch local.

For a sufficient Hajós check, put \(L_e=\lfloor(D_e+1)/2\rfloor\) for \(D_e\) interior vertices, and let \(\Delta=\sum_e L_e-\lfloor(N-1)/2\rfloor\) for the full vertex count \(N\). Assume a budget-\(L_e\) decomposition of each even packet and of each odd packet after toggling its actual port edge, as in the [cactus parity note](https://github.com/eliottcassidy2000/math/commit/6f0291adfc49095d8ab6de0afec8c4d052c5fc2e). Every branch is entirely even or entirely odd because the intermediate scaffold vertices have even degree, and the number \(o\) of odd branches is even. Use one path per odd branch, with the toggled-edge savings of one local cycle for each absent port edge, say \(A\) altogether. Among even branches choose \(b\) usable ones, with each packet on them having \(c_e(2)\le L_e-1\); let \(L\) be their total number of scaffold edges. The Hajós bound follows whenever the chosen loads (ones on odd, twos on usable even, zeros otherwise) satisfy the sharp matching constraint and
\[
                      A+L-o/2-b\ \ge\ \Delta.
\]
For an all-even theta with many usable branches, the savings are now determined by paths that can be matched across the whole block, not by a disjoint collection of scaffold cycles. This is a sufficient test using supplied local budgets, not an assertion that all packets admit them.

Three archive draws: [cactus parity and splicing](https://github.com/eliottcassidy2000/math/commit/6f0291adfc49095d8ab6de0afec8c4d052c5fc2e) provided the two kinds of packet opening; the [weighted odd-girth parallel-path reduction](https://github.com/eliottcassidy2000/math/commit/a0ec7301b5291d1f2b583726bcd6a6f7fb513593) suggested summing costs locally before solving the branch constraint; [determinant-voltage repair on covers](https://github.com/eliottcassidy2000/math/commit/3e0d84b) suggested distinguishing legal global lift mechanisms from merely feasible local loads.

## Exact replay

The exhaustive check below compares all interface entries on 744 finite compositions (7,736 entries). It uses a memo radix \(|E|+1\) for the path count. A fixed radix 10, adequate for the lower path counts used in the earlier displayed cases, aliases states when auditing the *full* profile on larger packets.

~~~js
function local(n,E,ports){
 const ad=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{ad[u].push([v,i]);ad[v].push([u,i]);});
 const cycles=new Set(), paths=new Set();
 for(let s=0;s<n;s++){
  function visit(u,seen,mask,len){
   for(const [v,e] of ad[u]){
    if(v===s&&len>=2){cycles.add(mask|1<<e);continue;}
    if(v<s||(seen>>v&1))continue;visit(v,seen|1<<v,mask|1<<e,len+1);
   }
  }visit(s,1<<s,0,0);
 }
 if(ports){
 const [s,t]=ports;
 function walk(u,seen,mask){if(u===t){paths.add(mask);return;}
  for(const [v,e] of ad[u])if(!(seen>>v&1))walk(v,seen|1<<v,mask|1<<e);
 }walk(s,1<<s,0);
 }
 const C=[...cycles],P=[...paths],memo=new Map();
 function f(m,k){if(!m)return k?999:0;if(k<0)return 999;
  const key=(E.length+1)*m+k;if(memo.has(key))return memo.get(key);
  const bit=m&-m;let z=999;
  for(const e of C)if((e&bit)&&(e&m)===e)z=Math.min(z,1+f(m^e,k));
  if(k)for(const e of P)if((e&bit)&&(e&m)===e)z=Math.min(z,f(m^e,k-1));
  memo.set(key,z);return z;
 }
 return Array.from({length:E.length+1},(_,k)=>f((1<<E.length)-1,k));
}

const INF=999,types=[{n:2,E:[[0,1]]},{n:3,E:[[0,2],[2,1]]},{n:4,E:[[0,2],[2,1],[1,3],[3,0]]},{n:4,E:[[0,2],[2,3],[3,0]]},{n:3,E:[[0,2],[2,1],[1,0]]},{n:5,E:[[0,2],[2,3],[3,0],[1,2],[2,4],[4,1]]}];
for(const g of types)g.c=local(g.n,g.E,[0,1]);
function join(A,B,par){const n=A.n+B.n-(par?2:1),ma=x=>par?x:x===1?A.n:x,mb=x=>par?(x<2?x:A.n+x-2):x===0?A.n:x===1?1:A.n+x-1;
const E=A.E.map(e=>e.map(ma)).concat(B.E.map(e=>e.map(mb)));
if(new Set(E.map(e=>e.slice().sort((a,b)=>a-b).join())).size!==E.length)return null;
let c=Array(E.length+1).fill(INF);for(let i=0;i<A.c.length;i++)for(let j=0;j<B.c.length;j++){
 if(A.c[i]===INF||B.c[j]===INF)continue;
 if(!par){if(i===j)c[i]=Math.min(c[i],A.c[i]+B.c[j]);}
 else for(let k=0;k<=Math.min(i,j);k++)c[i+j-2*k]=Math.min(c[i+j-2*k],A.c[i]+B.c[j]+k);
}return {n,E,c};}
let count=0,profiles=0;for(const A of types)for(const B of types)for(const P of [0,1]){let g=join(A,B,P);if(!g)continue;for(const C of types)for(const Q of [0,1]){const h=join(g,C,Q);if(!h||h.E.length>14)continue;const c=local(h.n,h.E,[0,1]);if(c.join()!=h.c.join())throw Error(JSON.stringify({h,c}));count++;profiles+=c.length;}}
const g=types[2];const v=join(g,g,0),w=join(join(v,v,1),v,1);
if(w.c[0]!==3)throw Error("theta");
console.log({count,profiles,theta:w.c[0]});
~~~
