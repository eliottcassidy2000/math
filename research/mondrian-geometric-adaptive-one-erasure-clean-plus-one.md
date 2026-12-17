# Feedback costs exactly one extra tile for a geometric erasure

Keep the 24-tile contact diagram and outside rectangle. The target is the published layout, and an integer rival can have full-area error at most E. Below 5987 the [two clipped contact graphs](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md) determine all exact-side disagreement supports: every rival hits a cut and every cut is attained by a geometrically legal unit move on one axis.

**Result.** Whenever there is a rival, one flagged erasure costs exactly one additional adaptive read over the minimum clean fixed bank, throughout E≤5986. This uses distinct physical tile reads. In particular, at E=5986 the sharp adaptive budget is **10**, versus **12** fixed. It is a certification of the given target, not decoding all layouts. A bad unflagged value is a different model.

A clean bank meets every minimal cut. The clean minimum is r. Have the adversary erase one probe and then return the target values. At acceptance the r-success lower bound still applies, so at least r+1 probes are necessary. For the upper bound, enumerate clean banks of size r, without enumerating any layouts. Follow an ordered clean bank. Before each read q, with successful prefix S, ensure that there exists a clean bank of size r containing S but excluding q. If q is erased, finish with that alternative; if it succeeds, proceed along the prescribed order. Any nonmatching value from a nonerased report rejects the target. This ordering criterion is necessary and sufficient for attaining r+1 in this setting: any strategy on a no-erasure target transcript induces precisely such a path and alternate completions.

At the top cap one order is **6,8,10,11,14,15,16,19,20**. The rows below give the reads to perform after an erasure, in addition to those already successful:
```
erased   remaining reads
  6      7,9,10,11,14,15,16,19,20
  8      9,10,11,14,15,16,19,20
 10      11,12,14,15,16,19,20
 11      13,14,15,16,19,20
 14      15,16,19,20,22
 15      16,17,19,20
 16      17,19,20
 19      20,21
 20      21
```
Across the listed cut breakpoints the adaptive budgets are:
```
E       0  3465 3960 4200 4608 4620 4800 4950 5040 5280 5376 5600 5632 5760 5775
budget  0     2    3    3    3    4    5    6    7    8    8    9    9   10   10
```
The replay branches on an unmet cut to enumerate minimum clean banks, then on a tile present in some but not all compatible banks. The reported size-r order is a checkable certificate for each breakpoint.

```js
function replay(){
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}

const pop0=pop;
const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
function cuts(G,s,step=1){
 const a=vertices(G),e=G.map(g=>g.map(x=>a.indexOf(x))), result=new Map;
 for(let f=1;f<1<<(a.length-2);f++){
   const f0=f<<1;let d=0,v=0;
   for(let i=0;i<24;i++){
    const [x,y]=e[i];if(((f0>>x)^(f0>>y))&1){d|=1<<i;v=Math.max(v,step*s[i]);}
   }
   if(!result.has(d)||result.get(d)>v)result.set(d,v);
 }
 return result;
}
const X=cuts(V,h),Y=cuts(H,w);
function minimal(ds){let chosen=[];for(const s of [...new Set(ds)].sort((a,b)=>pop(a)-pop(b)))if(!chosen.some(v=>(v&s)===v))chosen.push(s);return chosen;}

const raw=[...X,...Y].filter(([m,e])=>e<=5986), critical=[0,...new Set(raw.map(x=>x[1]))].sort((a,b)=>a-b);
function bases(D,k){
  const seen=new Set, hit=new Set;
  function dfs(s,n){
    if(seen.has(s))return;seen.add(s);
    const d=D.find(d=>!(d&s));
    if(!d){hit.add(s);return;}
    if(!n)return;
    for(let b=d;b;b&=b-1)dfs(s|(b&-b),n-1);
  }
  dfs(0,k);return [...hit];
}
function adaptive(D,k){
 const B=bases(D,k), seen=new Set();
 function go(s){
  if(seen.has(s))return null;seen.add(s);
  if(D.every(d=>d&s))return [];
  const U=B.filter(b=>pop(s|b)<=k);if(!U.length)return null;
  let common=(1<<24)-1, combined=0;
  for(const b of U){common&=b;combined|=b;}
  for(let Q=combined&~(common|s);Q;Q&=Q-1){
    const q=Q&-Q, z=go(s|q);
    if(z)return [1+Math.log2(q),...z];
  }
  return null;
 }
 const v=go(0);return [v,B.length,seen.size];
}
return critical.map(c=>{
 const D=minimal(raw.filter(([m,e])=>e<=c).map(x=>x[0]));
 if(!D.length)return [c,0,0];
 let k=1;while(!bases(D,k).length)k++;
 const r=k;
 for(;k<=24;k++){
  const [v,n,s]=adaptive(D,k);if(v)return [c,r,k+1,v,n,s];
 }
});

}
const T=replay();
if(T.map(x=>x[2]).join()!=='0,2,3,3,3,4,5,6,7,8,8,9,9,10,10'||T.slice(1).some(x=>x[2]!==x[1]+1))throw Error('adaptive erasure spectrum');
```

## Same feedback gain for uncapped residue reads

With width/half-height reports mod 8192 and no area cap, use the full two terminal-collapsed contact graphs. The [fixed-bank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/11724ed80d8235211961fbcf53540d736492a839/research/mondrian-24-sparse-residue-reads-versus-directed-certificates.md) identifies their cut generators and proves 12 clean reads are necessary and sufficient, versus 15 fixed with an erasure. Exactly the same replacement criterion gives **13 adaptive**, sharp by the one-erasure lower bound. In the replay above replace the filtered cut family by `const D=minimal([...X.keys(),...Y.keys()]);`, then check `adaptive(D,12)`. It yields 21504 minimum clean banks and this successful order:
```
1,3,5,7,9,10,11,14,15,16,19,21
```
Verifiable fallback list, in the same notation as above:
```
1     2,4,6,7,9,10,11,14,15,17,19,20
3     4,6,7,9,10,11,14,15,17,19,20
5     6,7,9,10,11,14,15,17,19,20
7     8,9,10,11,14,15,17,19,20
9     10,11,12,14,15,17,19,20
10     11,14,15,17,18,19,20
11     13,14,15,17,19,20
14     15,17,19,20,22
15     16,17,19,20
16     17,19,20
19     20,21
21     24
```
