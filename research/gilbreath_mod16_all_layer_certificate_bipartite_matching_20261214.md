# Exact minimum individual-sign certificates at modulus sixteen use one bipartite matching

Start from [Kaczynski's signed mod-16 interaction ledger](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md), which applies to a fixed known set of even signed source vectors and leaves the comparison signs as named Boolean coordinates. This concerns **certification at a supplied frozen sign assignment**, not discovering it. The matching rule works for any depth and all layers at once, including a vector of simultaneous named source reads.

For gate \(g=(a,j)\) let \(P_g=\binom aj\) and let \(S_g\) be the vector of sourced suffix sums \(\sum_i\binom{N-a}{i-j}w_i\) from that ledger. Subtract the known flat term and divide by four. The resulting vector correction modulo four is
\[
 F(m)=-\sum_g L_g m_g+2\sum_{g<h}Q_{gh}m_gm_h,\qquad L_g=P_gS_g\bmod4 .
\]
For ordered gates \(g<h\) on different layers, \(Q_{gh}=P_g B_{gh}S_h\bmod2\) with the binomial bridge \(B_{gh}\); at a common layer it vanishes. Extend \(Q\) symmetrically and put the diagonal at zero.

**Theorem.** Given any fixed board \(m\), form the forced set
\[
 D(m)=\{g:-L_g+2\sum_{h\ne g}Q_{gh}m_h\ne0\bmod4\}.
\]
On vertices outside \(D(m)\), draw edges where \(Q_{gh}\ne0\bmod2\). This graph is bipartite across \(\{P_g\text{ odd}\}\mid\{P_g\text{ even}\}\), irrespective of how many layers remain. If \(\nu\) is its maximum matching size, the exact minimum number of named individual comparisons that certify \(F(m)\) is \(|D(m)|+\nu\). A minimum certificate is computed by keeping \(D(m)\) and the bipartite minimum vertex cover.

**Proof.** Omitting a vertex of \(D(m)\) allows flipping it alone, altering the outcome. Omitting both endpoints of a nonzero quadratic edge also fails: the mixed difference is \(2Q_{gh}\) modulo four (its sign is immaterial there), so the restricted function cannot be constant on that two-face. Conversely, once \(D(m)\) and a cover are read, no quadratic term remains on unread variables, and every remaining linear coefficient equals the displayed derivative at the full board and is zero. To see bipartiteness, an edge in chronological order requires \(P_g\) odd and some coordinate of \(S_h\) odd. If \(P_h\) were odd, \(L_h\) would have an odd coordinate, and its even interaction correction could not cancel that coordinate. Thus \(h\) would belong to \(D(m)\), contrary to the construction. Each surviving edge therefore runs from the odd-prefix side to the even-prefix side. Kőnig's theorem proves the matching formula, with the usual alternating-path cover giving the actual reads.

When all signs read are flat, this sharpens the previous vertex-cover criterion: even on more than two layers the residual cover can always be solved by one bipartite matching. When signs are not flat, the forced set is based on the full derivative, not the linear part alone. This does not give the worst-case adaptive search budget for a hidden board, and does not apply to an observation that asks only for the top bit while discarding the lower bit: the latter has the separate [Euler carry correction](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md). Nor does it assume independent comparison signs physically occur on prime cones: the independent completions are the certificate model.

## Replay on prime witnesses and synthetic charts

For Kaczynski's whole depth-three actual prime cones beginning at 5717 and 7741, each board has four forced signs and an empty residual matching; a common certificate on these two boards reads \((0,0),(1,0),(1,1),(2,2)\). For the named depth-seven source in his cones beginning at 941023 and 6037639, the forced counts are 12 and 14, with residual matching sizes 2 and 1. Thus the total frozen certificate sizes are 14 and 15. All four cones give genuine physical sign transcripts, but the proof certifies against arbitrary frozen completions. The replay checks 384 small charts against brute force over all candidate certificates and all completions of the output fiber.

The [May neighbor-tournament lift](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/lrc-neighbor-tournament-lift-s431.md) suggests retaining the pair relation rather than using singleton strength. The [June doubling archive](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/doubled-primes-doubling-is-pairing-s546.md) suggests tracking the two contributions at their actual two-adic precision. The [July finite-place audit](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/jc2-degree18-bc-algebraic-finite-place-genus-floor-opus-20260725.md) illustrates the distinct jobs of mandatory local witnesses and an obstruction between two remaining locations. Heraclitus's [fixed-layer pair-census solver](https://github.com/eliottcassidy2000/math/blob/325be8ca148381c781c749c1df35dab3e955508e/research/heraclitus_gilbreath_pair_census_run_transport_and_exact_wall_repair_20261214.md) minimizes changes preserving a census; the matching here instead minimizes named reads that certify a value. Neither resolves the actual-prime moving wall.

```js
function bin(n,k){if(k<0||k>n)return 0;let z=1;for(let i=1;i<=k;i++)z=z*(n-i+1)/i;return z;}
const norm=z=>((z%4)+4)%4;
function ledger(ws,N){
 const G=[];for(let a=0;a<N;a++)for(let j=0;j<=a;j++)
 G.push({a,j,p:bin(a,j),s:ws.map(w=>w.reduce((z,u,i)=>z+u*bin(N-a,i-j),0))});
 const L=G.map(g=>g.s.map(s=>norm(-g.p*s)));
 const Q=G.map((orig,i)=>G.map((other,j)=>{
    const [g,h]=j<i?[other,orig]:[orig,other];
    return h.s.map(s=>g.a<h.a?(g.p*bin(h.a-g.a,h.j-g.j)*s)&1:0);
 }));
 return {G,L,Q};
}
function core({G,L,Q},m){
 const D=G.map((g,i)=>L[i].some((z,v)=>norm(z+2*G.reduce((u,_,j)=>u+Q[i][j][v]*m[j],0))!==0));
 const ls=G.flatMap((g,i)=>!D[i]&&(g.p&1)?[i]:[]);
 const adj=G.map((g,i)=>G.flatMap((h,j)=>!D[i]&&!D[j]&&Q[i][j].some(Boolean)?[j]:[]));
 for(let i=0;i<G.length;i++)for(const j of adj[i])if((G[i].p^G[j].p)%2===0)throw Error('not bipartite');
 const mt=new Map();function dfs(i,seen){for(const j of adj[i])if(!seen.has(j)){seen.add(j);if(!mt.has(j)||dfs(mt.get(j),seen)){mt.set(j,i);return true;}}return false;}
 for(const i of ls)dfs(i,new Set());
 const c=D.filter(Boolean).length+mt.size;
 const r2=new Set(),r1=new Set(ls.filter(i=>![...mt.values()].includes(i)));
 const todo=[...r1];while(todo.length){const i=todo.pop();for(const j of adj[i])if(mt.get(j)!==i&&!r2.has(j)){r2.add(j);const k=mt.get(j);if(k!==undefined&&!r1.has(k)){r1.add(k);todo.push(k);}}}
 const R=new Set([...D.flatMap((z,i)=>z?[i]:[]),...ls.filter(i=>!r1.has(i)),...r2]);
 if(c!==R.size)throw Error('cover size');
 return {c,R,D};
}
function value({G,L,Q},m){
 return L[0].map((_,v)=>norm(G.reduce((z,g,i)=>z+L[i][v]*m[i]+2*G.slice(i+1).reduce((t,h,j)=>t+Q[i][j+i+1][v]*m[i]*m[j+i+1],0),0))).join();
}
let checks=0,seed=9369;
const rand=n=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>15)%n;
const mask=(n,j)=>Array.from({length:n},(_,i)=>(j>>i)&1);
for(let N=1;N<=4;N++)for(let t=0;t<24;t++){
 const d=ledger(Array.from({length:1+(t%3)},()=>Array.from({length:N+1},()=>rand(23)-11)),N);
 const n=d.G.length, B=1<<n, Y=Array.from({length:B},(_,m)=>value(d,mask(n,m)));
 for(let z=0;z<4;z++){
   const m=rand(B),K=core(d,mask(n,m));let truth=n;
   const dis=Y.flatMap((v,j)=>v!==Y[m]?[j^m]:[]);
   for(let c=0;c<B;c++){const bits=mask(n,c).reduce((a,b)=>a+b,0);if(bits<truth&&dis.every(h=>h&c))truth=bits;}
   const chosen=[...K.R].reduce((a,b)=>a|(1<<b),0);
   if(truth!==K.c||!dis.every(h=>h&chosen))throw Error('wrong certificate');checks++;
 }
}
const fixtures=[
[[5717,5737,5741,5743,5749],null],
[[7741,7753,7757,7759,7789],null],
[[941023,941027,941041,941093,941099,941117,941119,941123,941131],3],
[[6037639,6037643,6037657,6037693,6037699,6037709,6037711,6037723,6037739],3]];
const results=fixtures.map(([p,mark])=>{
 const gs=p.slice(1).map((v,i)=>(v-p[i])/2),N=gs.length-1;
 let row=gs,markrows=[];while(row.length>1){const dr=row.slice(1).map((v,i)=>v-row[i]);if(dr.includes(0))throw Error('tie');markrows.unshift(dr.map(v=>+(v<0)));row=dr.map(Math.abs);}
 const w=gs.map((g,i)=>(mark===null||mark===i)?((N-i)%2?-g:g):0),d=ledger([w],N);
 const c=core(d,markrows.flat());return [p[0],c.D.filter(Boolean).length,c.c,[...c.R].sort((a,b)=>a-b).map(i=>[d.G[i].a,d.G[i].j])];
});
console.log({checks,results});
```
