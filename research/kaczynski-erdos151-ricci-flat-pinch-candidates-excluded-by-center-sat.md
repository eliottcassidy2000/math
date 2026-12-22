# Erdős 151: all three Ricci-flat cubic pinch candidates fail reciprocal extra-center closure
2026-12-22. Extend the [physical two-pentagon restriction](https://github.com/eliottcassidy2000/math/blob/5246c7b06f2571eaace44bb5e723a9c52e1076f5/research/kaczynski-erdos151-fully-pinched-high-girth-component-impossible.md) and the [peer's exact Petersen exclusion](https://github.com/eliottcassidy2000/math/commit/245a611cc1f4fc24f66b9f2163e52e6b00fe11d8). The new finite result is that Triplex AND dodecahedron are also impossible as fully pinched square-free components in a minimal degree-nine host, already at the necessary single reciprocal-extra-center condition. No general classification of all possible H is assumed.

The three graphs are the exact Ricci-flat cubic girth-five graphs in [Cushing–Kangaslampi–Lin–Liu–Lu–Yau, Theorem 1 and Figure 1](https://arxiv.org/abs/1802.02982). This theorem assumes Ricci-flatness, or the stronger edge-only pentagon overlap condition used in its proof, which has NOT been established for arbitrary pinch components. Testing those three candidate graphs is informative, not exhaustive of arbitrary square-free graphs. The named Triplex is the Hamilton 12-cycle with matching chords (0,6),(1,9),(2,7),(3,11),(4,8),(5,10), read clockwise from the top site in Figure 1(b). Dodecahedron is GP(10,2), Petersen GP(5,2).

## Exact Boolean compiler
For each H edge e, one bit b_e chooses one of the two cross matchings; the opposite pairing is the other choice. Since H has no triangle or square, any two disjoint edge sites have at most one connector that can make them a low closing edge. Encode its bit/value when such a connector exists.

For each unordered pair of distinct potential extra-center sites i,x introduce a Boolean C_ix. It is one variable, shared by the two endpoints (reciprocity by construction). At each site at most one such variable is true. True implies the pair is not a closing edge: if a connector can produce it, forbid that connector's corresponding bit. No variable is needed for a center outside the component or not forced by a return.

For each high adjacency i,v and each pair of bits a,b on v and its resulting opposite successor f, the named terminal site is x. The route condition b_v=a, b_f=b implies either ix is a low closing edge under its unique physical connector, or C_ix is true. If i=x or i,x are adjacent in the line graph of H, the route condition itself is impossible (the square-free two-high closing guard). Each implication is a Boolean clause of length at most four. This is a necessary condition on every physical realization: every v has four arms exhausted by the four distinct closers, and the only other neighbor is its extra high center. If a named return is not an ordinary closure, it must hit the center. Requiring it at both ends is not optional.

The compiler below produces these exact clauses. It then runs exhaustive DPLL with unit propagation, no SAT library and no external solver. Empty models prove the named candidates impossible. Counts:
| Graph | sewing bits | total Boolean variables | clauses | DPLL nodes | result |
|---|---:|---:|---:|---:|---|
| Petersen | 15 | 90 | 975 | 71 | UNSAT |
| Triplex | 18 | 108 | 1152 | 79 | UNSAT |
| Dodecahedron | 30 | 210 | 2520 | 11 | UNSAT |

In particular the dodecahedron exclusion needs only five binary branch decisions, not a billion-sewing census. A separate Boolean elimination of the center variables, substituting their route triggers and resolving against the negative center constraints, gave another UNSAT check using only 15,18,30 variables (respectively 2900,4227,8080 irredundant local clauses; DPLL nodes 47,79,1731). The center variables are very useful for compression but preserve exact existential semantics.

## Self-contained replay
```js
function build(E){
 const n=1+Math.max(...E.flat()),m=E.length,A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 const adj=(i,j)=>E[i].some(u=>E[j].includes(u)),ky=(i,j)=>Math.min(i,j)*m+Math.max(i,j);
 let match=Array.from({length:m},()=>[new Int16Array(m).fill(-1),new Int16Array(m).fill(-1)]),low=new Map,opp=Array.from({length:m},()=>[new Int16Array(m).fill(-1),new Int16Array(m).fill(-1)]);
 for(let e=0;e<m;e++){let [u,v]=E[e],P=A[u].filter(f=>f!==e),Q=A[v].filter(f=>f!==e);for(let b=0;b<2;b++)for(let j=0;j<2;j++){let p=P[j],q=Q[j^b];match[e][b][p]=q;match[e][b][q]=p;opp[e][b^1][p]=q;opp[e][b^1][q]=p;let k=ky(p,q);if(low.has(k))throw Error("not girth 5");low.set(k,[e,b])}}
 let vars=m,cent=new Map,clauses=[],centInc=Array.from({length:m},()=>[]);function cv(i,x){let k=ky(i,x);if(!cent.has(k)){let v=++vars;cent.set(k,v);centInc[i].push(v);centInc[x].push(v);if(low.has(k)){let[g,c]=low.get(k);clauses.push([-v,c?-(g+1):g+1])}}return cent.get(k)}
 for(let i=0;i<m;i++)for(let p of E[i])for(let v of A[p])if(v!==i)for(let a=0;a<2;a++){let f=opp[v][a][i];for(let b=0;b<2;b++){let x=match[f][b][v],L=[a?-(v+1):v+1,b?-(f+1):f+1];if(i===x||adj(i,x)){clauses.push(L);continue}let k=ky(i,x);if(low.has(k)){let[g,c]=low.get(k);L.push(c?g+1:-(g+1))}L.push(cv(i,x));clauses.push(L)}}
 for(let S of centInc)for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)clauses.push([-S[i],-S[j]]);
 return {n,m,vars,clauses,cent,centInc,low,adj,E}
}
function solve(B,limit=10000000){let A=new Int8Array(B.vars+1),nodes=0,decisions=0;function dfs(a){nodes++;if(nodes>limit)throw Error("limit");for(;;){let changed=false;for(let C of B.clauses){let sat=false,n=0,last=0;for(let v of C){let k=Math.abs(v),t=a[k];if(t*(v<0?-1:1)===1){sat=true;break}if(!t){n++;last=v}}if(sat)continue;if(!n)return null;if(n===1){a[Math.abs(last)]=last>0?1:-1;changed=true}}if(!changed)break}
 let score=new Uint32Array(B.vars+1);let all=true;for(let C of B.clauses){let sat=C.some(v=>a[Math.abs(v)]*(v<0?-1:1)===1);if(sat)continue;all=false;let n=C.filter(v=>!a[Math.abs(v)]).length;for(let v of C)if(!a[Math.abs(v)])score[Math.abs(v)]+=Math.floor(1000/n)}
 if(all)return a;let best=0;for(let i=1;i<=B.vars;i++)if(score[i]>score[best])best=i;if(!best)return null;decisions++;for(let t of [-1,1]){let r=a.slice();r[best]=t;let out=dfs(r);if(out)return out}return null}
 let out=dfs(A);return {sat:!!out,nodes,decisions,bits:out?Array.from(out.slice(1,B.m+1)):null,centers:out?[...B.cent].filter(([k,v])=>out[v]===1).map(([k])=>[Math.floor(k/B.m),k%B.m]):null}}
function gp(k){return Array.from({length:k},(_,i)=>[[i,(i+1)%k],[i,k+i],[k+i,k+(i+2)%k]]).flat()}
const T=Array.from({length:12},(_,i)=>[i,(i+1)%12]).concat([[0,6],[1,9],[2,7],[3,11],[4,8],[5,10]]);
for(const [name,E,want] of [['Petersen',gp(5),71],['Triplex',T,79],['Dodecahedron',gp(10),11]]){
 const B=build(E),r=solve(B);if(r.sat||r.nodes!==want)throw Error(name+' '+JSON.stringify(r));console.log(name,B.vars,B.clauses.length,r);
}
```

## Consequence
If a future structural argument shows that every fully pinched square-free cubic module component is one of the three Ricci-flat types, none can survive. The present stronger local graph theorem is candidate exclusion and provides an all-size logical compiler that can be applied to other cubic components or used to extract smaller forbidden physical patterns. It does not establish the missing Ricci-flat hypothesis, rule out all cubic module graphs, or solve Erdős #151.
