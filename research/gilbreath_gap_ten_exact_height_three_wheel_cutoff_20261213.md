# Raw prime gap cap 10: exact local-congruence depth for height three

**Theorem (finite, for actual prime blocks).** Suppose the primes in a block are all >17 and every raw gap is at most 10. Starting with the normalized gaps g=(gap/2)−1, absolute differences have values at most 2 from **cut 31** onwards. This is not yet a binary cutoff; height 2 is not excluded by this theorem.

**Sharp congruence model.** At cut 30 height 3 still occurs on an admissible offset pattern with these exact raw gaps, so no collection of ordinary local residue exclusions can improve 31. Assuming Dickson, gap-cap-10 blocks of consecutive primes attain height 3 at cut 30 infinitely often.

## From one motif to every possible shallow tape

[Euler's fixed five-slot lifetime](https://github.com/eliottcassidy2000/abstract-structures/commit/af557d4fbef85d95774a7c3a92a525b211354f2c) kills one motif modulo 7. [Hadamard's actual 210-wheel tape](https://github.com/eliottcassidy2000/math/commit/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e) proves that larger motifs can escape that wheel. [Shannon's sparse splice](https://github.com/eliottcassidy2000/math/commit/d066f60eff67d9a668ddac78a58184ea063b2dca) additionally shows why frequency of the gap 10 alone is not a certificate. Here we recognize *all* shallow motifs, not merely periodic ones. This extends [Weil's Lucas gate](https://github.com/eliottcassidy2000/math/commit/e2474c140c74238ee2ae8c2cf09ec2b23126358e) from the original gap cap to the cap at the second difference row, retaining actual comparison signs until reaching that row.

1. Height 4 at cut 2 would need a triple of starting values all in {0,4}, by the max-ancestor lemma below. With raw gaps 2 and 10, a repeat hits a multiple of 3 across the three prime vertices. Alternation makes the outside heights equal, so cut 2 is at most 3.

**Max-ancestor lemma.** If an apex is H, all entries in its base lie in {0,H}. More generally any cone whose output is H can be proved by induction with the following boundary strengthening: a width-r word with summit H has adjacent width-(r−1) subwords summits H and 0. By induction the H-subword consists entirely of extremes, leaving at most one unknown base endpoint. The summit of the zero-subword is a curried composition x↦|x−b| from that endpoint, and the b values computed off the endpoint are all extremes. Each such map preserves the open interval (0,H). The endpoint therefore had to be an extreme as well, since the zero-subword's summit is zero. The base case is immediate. This is also the maximum-propagation principle in [Gauss's audit](https://github.com/eliottcassidy2000/math/commit/0c970d77f5d4afa5a2bda0e004c170a2c0baeaa3).

2. With Q=30030, retain state (r,a,b), where r is the rightmost prime residue mod Q and a,b are the preceding two normalized gaps. All three implied vertices must be units. An appended gap c moves to (r+2(c+1),b,c); keep the transition only if its new cut-2 value ||c−b|−|b−a|| lies in {0,3}. Thus every length-m cut-2 strip over {0,3}, and every residue-allowed lift of it, corresponds to a path of m edges. The same construction works for {0,2} and {0,4}. The positive apex condition over the binary strip is an extra XOR: include edge j only when j is a bitwise submask of m−1, by Lucas. This is exact on the integer tape.
3. [Replay below] computes SCCs and longest paths. At Q=2310 the graph has 1440 states; all three languages are acyclic, with longest lengths 27,39,19 for heights 2,3,4 respectively. At Q=30030 there are 14400 states, still acyclic, with lengths 27,33,18. In particular 11 destroys all infinite shallow tracks at cut 2, not just one's favorite motif.
4. For m=30 there are 96 cut-2 paths over {0,3} on the 30030 graph. Exactly 56 have apex 3. **All 56** use all 17 offset classes; hence no translate is possible above the 17 guard. Two additional paths escape the 17 guard but have apex 0 (they meet a multiple of 19 anyway). So cutting off the shallow language and cutting off the apex give different exact thresholds. At m=30 the total step count is 2+(30−1)=31. Nonincrease of the cap proves the bound at all later cuts.

## Sharpness and the next cut

At width 31 of the starting gap row, take the normalized gap word
```text
1043434340404340404321012343432
```
Its 29-cell second row is 33000003000303000300000000000 and its cut-30 apex is 3. The resulting 32 positions have span 216. For the primes (2,3,5,7,11,13,17,19,23,29,31), the numbers of covered offset classes are respectively (1,2,4,6,10,12,16,18,21,24,21); larger primes have more classes than sites. The word therefore passes every prime wheel with one joint translation phase for each finite collection of primes, by CRT. Conditional realization by consecutive primes follows from the same [CRT plus admissible tuples construction](https://github.com/eliottcassidy2000/math/blob/7842a565ef56f5aab433375306cc175cd14ad73c/research/gilbreath_four_zero_chart_mod3_or_gate_20261213.md#3-sharpness-against-fixed-local-congruences-conditional-on-prime-tuples): assign fresh primes larger than the span to all undesignated offsets and use Dickson on the designated linear forms. The 30/31 cutoff is sharp *unconditionally as a residue-admissibility calculation*, not an unconditional prime example.

The cutoff for height 2 does not follow by inspecting just the second row's {0,2} language: a cone arriving at height 2 can have had a leaf of height 3 there. What now suffices is a bounded-width {0,2} test on the newly capped cut 31, or a faster proof controlling those intermediate 3s while transporting the integer marks. This is one precise bounded-gap instance of the shallow-block issue in [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1#S5.SS3), not a reduction for unbounded raw gaps.

## Reproduce the finite step

Node/JavaScript, no libraries. The graph builder keys states by the *rightmost* residue. Offsets reconstructed in the last routine are anchored at the leftmost site, so checking prime 17 by the set of offsets is translation-invariant.

```js
function graph(Q,D,k,cap=4){const gcd=(a,b)=>b?gcd(b,a%b):a;const ok=Array.from({length:Q},(_,i)=>gcd(i,Q)===1);const G=new Map;function add(r,w){if(w.length===k){G.set([r,...w].join(","),[]);return;}for(let a=0;a<=cap;a++){const s=(r+2*(a+1))%Q;if(ok[s])add(s,[...w,a]);}}for(let r=0;r<Q;r++)if(ok[r])add(r,[]);
function apex(w){for(;w.length>1;)w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));return w[0]}
for(const [id,e] of G){const [r,...w]=id.split(",").map(Number);for(let a=0;a<=cap;a++){const s=(r+2*(a+1))%Q;if(!ok[s])continue;const h=apex([...w,a]);if(h===0||h===D)e.push([[s,...w.slice(1),a].join(","),a,h]);}}
return G}
function SCC(G){const idx=new Map, low=new Map, stack=[], seen=new Set, out=[];function go(v){low.set(v,idx.size);idx.set(v,idx.size);stack.push(v);seen.add(v);
 for(const [w] of G.get(v)){if(!idx.has(w)){go(w);low.set(v,Math.min(low.get(v),low.get(w)));}else if(seen.has(w))low.set(v,Math.min(low.get(v),idx.get(w)));}
 if(low.get(v)===idx.get(v)){const C=[];let w;do{w=stack.pop();seen.delete(w);C.push(w);}while(w!==v);out.push(C);}}
for(const v of G.keys())if(!idx.has(v))go(v);return out;}
function result(Q,D,k){const G=graph(Q,D,k);const cs=SCC(G);let hot=0, cyc=0, size=0,longest=0;for(const c of cs){const v=new Set(c),e=c.flatMap(x=>G.get(x).filter(([w])=>v.has(w)));if(e.length){cyc++;size=Math.max(size,c.length);if(e.some(z=>z[2]))hot++}}
if(!cyc){const L=new Map;for(const [v] of cs) L.set(v,Math.max(0,...G.get(v).map(([u])=>1+L.get(u))));longest=Math.max(...L.values());}
return [Q,D,k,G.size,cyc,hot,size,longest];}
function census(Q,D,m){const g=graph(Q,D,2),c=SCC(g),L=new Map;for(const [v] of c)L.set(v,Math.max(0,...g.get(v).map(([w])=>1+L.get(w))));const H={};const W=[];function go(v,j,h,A,start){if(j===m){let blocked=[17,19,23,29,31].filter(p=>new Set(A.map(a=>a%p)).size===p).join(",")||"-";const key=blocked+"|"+h;H[key]=(H[key]||0)+1;if(blocked==="-"&&h&&W.length<5)W.push([start,A]);return;}for(const [w,a,x] of g.get(v))if(L.get(w)>=m-j-1)go(w,j+1,h^+(!!x&&((j&(m-1))===j)),[...A,A.at(-1)+2*(a+1)],start);}
for(const [v,l] of L){if(l<m)continue;const [r,a,b]=v.split(",").map(Number),v2=2*(a+b+2);go(v,0,0,[0,2*(a+1),v2],(r-v2+Q)%Q);}return {m,H,W}}
for (const Q of [210,2310,30030]) for (const D of [2,3,4])
  console.log(result(Q,D,2));
for (let m=33;m>=29;m--) console.log(JSON.stringify(census(30030,3,m)));
const counts=census(30030,3,30).H;
const sum=(f)=>Object.entries(counts).filter(([k])=>f(k)).reduce((n,[,v])=>n+v,0);
if(sum(()=>true)!==96 || sum(k=>k.endsWith("|1"))!==56 ||
   sum(k=>k.endsWith("|1")&&!k.split("|")[0].split(",").includes("17"))!==0) throw Error("cut 31");
const certified=census(30030,3,29).W;
if(certified.length!==2) throw Error("sharp witness");
```
