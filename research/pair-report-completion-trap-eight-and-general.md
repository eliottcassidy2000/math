# Pair reports: the first completion trap at eight addresses, and the general threshold

A report partitions n labeled addresses into pairs. Two reports pass the pair check when no pair is reused. Consequently r partial reports are r edge-disjoint perfect matchings of K_n, and their unused graph is (n−1−r)-regular. Completion is equivalent to factoring that unused graph into perfect matchings. This generalizes [Hardy's six-address triangular-prism example](https://github.com/eliottcassidy2000/math/blob/fd6fe8c20c58f0af43803654d476859bedee18a5/research/hoffman-six-address-code-three-branch-completion-obstruction.md). It is about abstract report design, not about doubling individual deck reads or about the exact 24-read observer.

## Eight addresses: the first blocked depth is five

All partial designs through four reports extend. At five there are 137,592 unordered sets of named matchings. Their two-regular unused graphs are:

| unused cycle type | number of partial designs | possible unordered completions |
|---|---:|---:|
| 8 | 95,760 | 1 |
| 4+4 | 17,640 | 2 |
| 3+5 | 24,192 | 0 |

The completion counts in the last column follow by alternating colors around the unused cycles and forgetting the names of the two new reports. They independently give 95,760+2·17,640=131,040 incidences with full designs, equal to 6,240·binom(7,5). The proportions are also counts per named residual graph: 38 partial factorizations per 8-cycle, 56 per pair of 4-cycles, 36 per 3+5 pair, by symmetry of relabeling.

## The first blocked depth for all sufficiently large even n

If n=4t+2 (t≥1), use all 2t+1 cross matchings between two odd groups of size 2t+1. The residual graph is the union of their two cliques, which has no perfect matching. The present reports are the usual cyclic shifts of the complete balanced bipartite graph.

If n=4t (t≥2), take a small group of size 2t−1 and a large group of size 2t+1. Keep as reports the complete bipartite crossing edges plus the edges of one large-group cycle. There is an explicit factorization of these used edges. Label the large group by Z/(2t+1), and the small group by j=2,…,2t. In report i use the large-group edge {i,i+1} and, for every small label j, the cross edge to large label i+j. Each such report is perfect, and together they use every required edge exactly once. After 2t+1 reports the unused graph is (2t−2)-regular, with no edge between the two odd groups, and hence has no perfect matching.

Conversely, the [Csaba–Kühn–Lo–Osthus–Treglown factorization theorem](https://arxiv.org/abs/1401.4159) gives a perfect-matching decomposition of every D-regular graph of sufficiently large even order n whenever D≥2 ceil(n/4)−1. Apply it to the actual unused graph, not just to the original complete graph. Every report set with r≤n−2 ceil(n/4) therefore completes. The two explicit constructions are exactly one report later. Thus the first blocked depth is **n/2** for n≡2 mod 4 and **n/2+1** for n≡0 mod 4, for all sufficiently large n. The constructions themselves work at every listed t, with the exact small thresholds n=6 and n=8 supplied separately. This asymptotic lower bound makes no claim about the remaining small sizes.

## Exact eight-address replay

```js
const n=8,E=Array.from({length:n},()=>[]);let w=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=1<<w++;
const M=[];
function mat(V,R){
 if(!V.length){M.push(R);return;}
 for(let j=1;j<V.length;j++)mat(V.filter((_,i)=>i!==0&&i!==j),R|E[V[0]][V[j]]);
}
mat(Array.from({length:n},(_,i)=>i),0);
const L=Array.from({length:w},(_,i)=>M.filter(m=>m>>i&1));
const cache=new Map([[0,true]]);
function ok(R){
 if(cache.has(R))return cache.get(R);
 const i=31-Math.clz32(R&-R),a=L[i].some(m=>(m&R)===m&&ok(R^m));
 cache.set(R,a);return a;
}
function type(R){
 const seen=new Set(),out=[];
 for(let s=0;s<n;s++)if(!seen.has(s)){
  let c=0,S=[s];seen.add(s);
  while(S.length){const i=S.pop();c++;for(let j=0;j<n;j++)if((R&E[i][j])&&!seen.has(j)){seen.add(j);S.push(j);}}
  out.push(c);
 }
 return out.sort().join("+");
}
const all=(1<<w)-1,H=Array(8).fill(0),bad=Array(8).fill(0),C={};
function go(start,mask,k){
 const R=all^mask;H[k]++;if(!ok(R))bad[k]++;
 if(k===5){const t=type(R);C[t]=(C[t]??0)+1;}
 for(let i=start;i<M.length;i++)if(!(M[i]&mask))go(i+1,mask|M[i],k+1);
}
go(0,0,0);
if(H.join()!=="1,105,3150,32970,120120,137592,43680,6240"||
 bad.join()!=="0,0,0,0,0,24192,0,0"||C["8"]!==95760||C["4+4"]!==17640||C["3+5"]!==24192)throw Error(JSON.stringify({H,bad,C}));
```
