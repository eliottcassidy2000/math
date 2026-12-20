# Three erased Paley vertices: exact adaptive costs with one or two lies

Start with [Parmenides's three-vertex puncture](https://github.com/eliottcassidy2000/abstract-structures/blob/2a8e47ef2f990ee52d19e954858bdd9729350f99/abstract-concepts/paired-gap-parity-charges-and-three-vertex-paley-face-reads.md): erase the same three labelled vertices and every face touching them. The four surviving original face bits are trusted. Each of their ten possible patterns leaves twelve unsigned labelled tori. An extra read asks for one original face bit on a named erased face, with repetition permitted.

| Wrong answers allowed | Sharp adaptive attempts, no announced erasures |
|---:|---:|
| 0 | 4 |
| 1 | **8** |
| 2 | **11** |

Every fiber has the same three depths. Up to e additional announced erasures add exactly e attempts: retry an erased read, and for the lower bound erase the first e attempts. Recovery concerns the unsigned face word. Converse is not chosen by these probes.

## Decision-tree certificate

Keep disjoint masks S_i of candidates at disagreement count i≤t. For a query with yes mask C, the new yes-state is (S_i∩C)∪(S_{i−1}∖C), and the no-state uses the complementary query. Candidates above budget disappear. Stop only when at most one candidate survives. The 31 eligible physical face coordinates give 27 nonconstant query types up to swapping the two answers in each fiber. Repetition means equal types are interchangeable for this computation.

At horizon h, sum over candidates the sizes of their possible lie transcripts: a candidate in S_i contributes Σ_{j≤t−i} binom(h,j). Padding a strategy to length h gives this many distinct full answer strings for that candidate; answer strings for different candidates must be disjoint. Hence the sum cannot exceed 2^h. This is only a pruning bound, not a claimed sufficient condition. Try every query whose two successor volumes fit, and require both successor states to win. The replay exhausts and rejects horizons 7 and 10 respectively, then solves horizons 8 and 11. Taking the first winning branch at every state yields actual strategies.

Ordinary distance is sufficient to price a fixed list, but not to price the adaptive tree: the menu must split the candidates left by that particular damaged face pattern. This is the vertex-punctured unsigned observer, not the [bounded arc corruption problem](https://github.com/eliottcassidy2000/math/blob/0682f80d428215975b3f12f59a2ef7a84fc9d22b/research/hardy-paley7-fixed-read-banks-unknown-radius.md).

## Replay
```js
const board=function(){
const N=7,tri=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)tri.push([i,j,k]);
const a=(i,j)=>[1,2,4].includes((7+j-i)%7);
const pack=p=>tri.reduce((s,[i,j,k],m)=>a(p[i],p[j])===a(p[j],p[k])&&a(p[j],p[k])===a(p[k],p[i])?s|(1n<<BigInt(m)):s,0n);
const b=new Set;function go(p,q){if(!q.length)b.add(pack(p));else for(const x of q)go([...p,x],q.filter(y=>y!==x));}go([],[0,1,2,3,4,5,6]);
const w=[...b], pc=(x)=>{let d=0;while(x){d++;x&=x-1n;}return d;};

const index=tri.map((_,i)=>i).filter(i=>tri[i][2]>=4);
const mask=tri.reduce((s,[i,j,k],m)=>k<4?s|(1n<<BigInt(m)):s,0n);
const g=new Map;for(const W of w){const x=W&mask;const a=g.get(x)??[];a.push(W);g.set(x,a);}
const ds=new Set;let depths={},types={};
for(const A of g.values()){
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)ds.add(index.reduce((a,x,z)=>a|(((A[i]^A[j])>>BigInt(x)&1n)?1<<z:0),0)>>>0);
 const col=index.map(i=>A.reduce((z,b,j)=>z|((b>>BigInt(i)&1n)?1<<j:0),0));
 const memo=new Map;function d(u){if(!u||(u&(u-1))===0)return 0;if(memo.has(u))return memo.get(u);let b=99;for(const c of col){let a=u&c,v=u^a;if(a&&v)b=Math.min(b,1+Math.max(d(a),d(v)));}memo.set(u,b);return b;}
 const x=d((1<<A.length)-1);depths[x]=(depths[x]??0)+1;
}
const D=[...ds].sort((u,v)=>pc(BigInt(u))-pc(BigInt(v))), core=D.filter((x,i)=>!D.slice(0,i).some(y=>(x&y)===y));const counts={};core.forEach(u=>{const v=pc(BigInt(u));counts[v]=(counts[v]??0)+1});
return {index,triples:index.map(i=>tri[i]),groups:g.size,fibers:[...g.values()],depths,counts,diffs:D.length,core};
};

const q=board(),out=[];
const pc=Array.from({length:4096},(_,i)=>i.toString(2).replace(/0/g,"").length);
const cap=Array.from({length:13},(_,n)=>{let a=[1],b=1;for(let i=1;i<=2;i++){b=b*(n+1-i)/i;a.push(a[i-1]+b)}return a});
for(const t of [1,2]){
 let per=[],h0=t===1?7:10;
 for(const A of q.fibers){
  if(A.length!==12)throw Error("fiber");
  let cols=[...new Set(q.index.map(i=>A.reduce((z,w,j)=>z|((w>>BigInt(i)&1n)?1<<j:0),0)).map(x=>Math.min(x,4095^x)))].filter(Boolean);
  let mem=new Map,calls=0;
  const need=(S,h)=>S.reduce((n,x,i)=>n+pc[x]*cap[h][t-i],0);
  function go(S,h){
   calls++;if(S.reduce((n,x)=>n+pc[x],0)<=1)return true;
   if(!h||need(S,h)>2**h)return false;
   let key=S.join(":")+"|"+h;if(mem.has(key))return mem.get(key);
   let cand=[];
   for(const c of cols){
    let u=S.map((x,i)=>(x&c)|((S[i-1]??0)&~c)),v=S.map((x,i)=>(x&~c)|((S[i-1]??0)&c));
    let score=Math.max(need(u,h-1),need(v,h-1));if(score<=2**(h-1))cand.push([u,v,score]);
   }
   cand.sort((a,b)=>a[2]-b[2]);
   for(let [u,v] of cand)if(go(u,h-1)&&go(v,h-1)){mem.set(key,true);return true}
   mem.set(key,false);return false;
  }
  const S=[4095,...Array(t).fill(0)];
  if(go(S,h0)||!go(S,h0+1)||cols.length!==27)throw Error("depth");
  per.push(calls);
 }
 if(per.length!==10)throw Error("group count");
 out.push(per);
}
```
