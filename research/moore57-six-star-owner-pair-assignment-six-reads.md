# Matching the three reconstructed right bundles to their left owner pairs

The [odd-anchor shadow](https://github.com/eliottcassidy2000/math/blob/0dd19180792b93944127be58ceb74fe185c608dc/research/moore57-latin-bundle-three-ordinary-reads-and-signed-cycle-law.md) gives the three named right groups. It does not directly mark their pairs of left owners. In the displayed full or punctured Latin charts, each right bundle has a two-packet nonexceptional anchor confined to that bundle. Its two packets have opposite orientations. Use only such **orientation-blind** pooled reads in this step; a triple-anchor query can carry orientation information and is explicitly outside the lower-bound model below.

For a chosen right bundle g and a left pair anchor i,j, the residual integer count is |{i,j} ∩ owner(g)|. The three owner pairs are disjoint and jointly exhaust the six named owners. There are 90 ordered assignments, and 45 distinct observable pair tests in this model. The same reduction applies if a nonexceptional anchor meets two entire owner pairs, by subtraction from the known total of two; an anchor meeting all three is constant.

**Exactly six adaptive orientation-blind reads are necessary and sufficient.** A finite minimax test gives the result. At a candidate set S and depth d, choose a query if each of its nonempty answer branches is feasible in depth d−1. The bound 3^d is used only to prune impossible branches, and a non-splitting query is never useful. All 90 assignments are replayed on the computed six-level decision tree. Their stopping depths 3, 4, 5, 6 occur 3, 6, 19, 62 times respectively. Every first query has answer populations 36, 48, 6 (counts zero, one, two).

```js
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push((1<<i)|(1<<j));
const states=[];for(const a of pairs)for(const b of pairs)if(!(a&b))states.push([a,b,63^a^b]);
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};const all=(1n<<90n)-1n;
const Q=[];for(let g=0;g<3;g++)for(let p=0;p<15;p++){const masks=[0n,0n,0n];for(let i=0;i<90;i++)masks[pop(BigInt(states[i][g]&pairs[p]))]|=1n<<BigInt(i);Q.push({g,p,masks});}
const memo=new Map(),choice=new Map();let nodes=0;
function feasible(S,d){const n=pop(S);if(n<=1)return true;if(n>3**d||d===0)return false;const key=d+":"+S;if(memo.has(key))return memo.get(key);nodes++;
 const cand=Q.map((q,i)=>({i,T:q.masks.map(m=>m&S).filter(Boolean).map(t=>[t,pop(t)]).sort((a,b)=>b[1]-a[1])})).filter(x=>x.T.length>1&&x.T[0][1]<=3**(d-1)).sort((a,b)=>a.T[0][1]-b.T[0][1]);
 for(const {i,T} of cand)if(T.every(([t])=>feasible(t,d-1))){memo.set(key,true);choice.set(key,i);return true;}memo.set(key,false);return false;}
const first=Q[0].masks.map(m=>pop(m));
let opt=5; while(!feasible(all,opt))opt++;
let depth=Array(opt+1).fill(0);for(let i=0;i<90;i++){let T=all,d=opt;for(;pop(T)>1;d--){const q=Q[choice.get(d+":"+T)];T&=q.masks[pop(BigInt(states[i][q.g]&pairs[q.p]))];}depth[opt-d]++}
if (opt!==6 || first.join()!=="36,48,6" || depth.join()!=="0,0,0,3,6,19,62") throw Error("replay");
console.log({first,opt,nodes,depth});
```

This proves the sharp cost for the standalone owner-matching step; it provides a separation from the orientation readout, not a lower bound for arbitrary joint reconstruction using exceptional triples. In particular it is safe to concatenate with the three- or six-read orientation decoders, but joint optimization could be cheaper.
