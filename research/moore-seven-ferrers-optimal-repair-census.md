# Optimal Ferrers repairs in Hoffman–Singleton: trees versus hexagon false positives

Extending the [exact six-pin threshold](https://github.com/eliottcassidy2000/math/blob/4395e030d2fc659c5190bf8a02b946d8abfb22e2/research/moore-seven-hoffman-singleton-ferrers-exact-six-pin-repair.md), enumerate all six-pin repairs with named sites; a configuration is an unordered independent moved set and a disjoint unordered unchanged set, not a sequence or a choice of nonzero colors.

| Moved | Unchanged | No induced hexagon | Lasting balance |
|---:|---:|---:|---:|
| 0 to 4 | 6 to 2 | 0 | 0 |
| 5 | 1 | 2,100 | 2,100 |
| 6 | 0 | 30,450 | 23,450 |

Each of the 1,050 eligible five-move sets has exactly two unchanged completions (the replay verifies the per-host count, below). All 25,550 lasting repairs leave a **single tree**, not merely a graph with no induced cycle of length divisible by three. The mixed repairs give one 13-vertex tree type; the pure repairs give one type each at 7, 11, 13 vertices, with multiplicities 350, 12,600, 10,500. The two 13-vertex types differ: the mixed type has a vertex of degree six (six arms of length two), while the pure type does not. The 7,000 false positives all retain 15 vertices and 18 edges. They are invisible to the hexagon bank but rejected by a longer *induced* cycle of length divisible by three.

The 350 smallest survivors admit a direct construction. Choose six of the seven neighbors of a root. The root's Moore radius-two tree gives disjoint second-layer groups, one per first neighbor, so deleting the six closed stars leaves exactly the seventh neighbor and its six outward leaves. No extra edges join these leaves by girth five. The moved set determines the root by uniqueness of the common neighbor of any two of its vertices, yielding 50·7=350 distinct choices. For any diameter-two Moore graph of degree d≥3 the same construction gives the universal lasting upper bound d−1 moves.

A quick conditional lower bound at degree 57 follows by counting the exact one-star coverage. For a vertex v, the number R of hexagons through v is binom(d,2)(d−1)(d−2): choose its two cycle neighbors x,y, then the next vertices a,b from x,y respectively. Each a has exactly one forbidden b adjacent to it, by the unique common neighbor of a and y; each other a,b has a unique common neighbor to close the hexagon. Outside cycles through v, a hexagon contains at most two neighbors of v, and they must be opposite (shorter distances would yield triangles or squares). For any two fixed neighbors there are d−1 internally disjoint three-edge routes between them, one for each first step avoiding v, so binom(d−1,2) ways to form such a hexagon. Therefore exactly (d−1)R−binom(d,2)binom(d−1,2)=(d−3/2)R hexagons hit a closed star. With n=d²+1, a necessary coverage bound for k moved and l unchanged pins is (6d−9)k+6l≥n, using nR/6 total hexagons. At degree 57 this gives at least ten pins and at most 56, **conditional** on the graph existing.

## Exact replay

Run in Node. Fix the explicit pentagon–pentagram chart as in the source. Enumerate independent moved sets and discard their closed neighborhoods. To enumerate unchanged completions, choose any surviving hexagon and branch on each of its vertices; deduplicate at the leaves. With one unchanged pin left the intersection of all surviving hexagons is exactly the choice bank. No configuration can exhaust the hexagons early at total pin cost less than six by the prior lower bound. Then scan induced paths by testing every added vertex's adjacency to the path: a closure is allowed only to the first and last vertices. Fix the first vertex to be the least label of the cycle. The surviving graphs are checked directly for connectivity and tree edge count, then canonicalized by sorted rooted-tree strings minimized over all roots.

```js
console.log((()=>{

const n=50,bit=Array.from({length:n},(_,i)=>1n<<BigInt(i)),A=Array(n).fill(0n);
const add=(i,j)=>{A[i]|=bit[j];A[j]|=bit[i]};
for(let a=0;a<5;a++)for(let b=0;b<5;b++){add(5*a+b,5*a+(b+1)%5);add(25+5*a+b,25+5*a+(b+2)%5);for(let c=0;c<5;c++)add(5*a+b,25+5*c+(b+a*c)%5);}
const ix=new Map(bit.map((b,i)=>[b,i])), V=(m)=>{let a=[];while(m){let l=m&-m;m^=l;a.push(ix.get(l));}return a},nb=A.map(V);
const C=new Set;
for(let i=0;i<n;i++)for(const j of nb[i])for(const k of nb[j])if(k!==i)
for(const a of nb[k])if(a!==j)for(const b of nb[a])if(b!==k&&b!==i&&!(A[i]&bit[b])){
const c=A[i]&A[b];C.add(bit[i]|bit[j]|bit[k]|bit[a]|bit[b]|c);}
const N=A.map((x,i)=>x|bit[i]), all=(1n<<50n)-1n, R=[];
for(let k=0;k<=6;k++){let hexPass=0, fullPass=0, hosts=0, hist={}, example={}, shapes={}, rejected={};
function countLive(ban,sets){
 const uniq=new Set;
 function hit(S,b,m){
  if(!S.length){if(!b)uniq.add(m);return}
  if(!b)return;
  if(b===1){let x=S[0];for(let i=1;i<S.length&&x;i++)x&=S[i];while(x){let j=x&-x;x^=j;uniq.add(m|j);}return}
  let x=S[0];while(x){let j=x&-x;x^=j;hit(S.filter(v=>!(v&j)),b-1,m|j);}
 }
 hit(sets,6-k,0n);if(uniq.size)hosts++; if(k===5&&uniq.size&&uniq.size!==2)throw 'not two';
 for(const u of uniq){hexPass++; const f=all^(ban|u), vs=V(f);
 function longBad(){
  for(const start of vs){
   const st=bit[start], allowed=f&~(st-1n);
   function path(last,mask,len){
    let ys=A[last]&allowed&~mask;
    while(ys){const y=ys&-ys;ys^=y;const j=ix.get(y), joins=A[j]&mask;
     if(joins === bit[last]){if(path(j,mask|y,len+1))return true;}
     else if(joins===(bit[last]|st)&&len+1>=9&&(len+1)%3===0)return true;
    }return false;
   } if(path(start,st,1))return true;
  }return false;
 }
 const bad=longBad(); if(!bad){fullPass++; let root=(i,j)=>"("+V(A[i]&f).filter(h=>h!==j).map(h=>root(h,i)).sort().join("")+")";const seen=new Set, bfs=[vs[0]];while(bfs.length){let i=bfs.pop();if(seen.has(i))continue;seen.add(i);bfs.push(...V(A[i]&f).filter(h=>!seen.has(h)));} if(seen.size!==vs.length || vs.reduce((a,i)=>a+V(A[i]&f).length,0)!==2*(vs.length-1)) throw "not tree"; let key=vs.length+":"+vs.map(i=>root(i,-1)).sort()[0];shapes[key]=(shapes[key]??0)+1;let s=vs.length+":"+vs.reduce((a,i)=>a+V(A[i]&f).length,0)/2;hist[s]=(hist[s]??0)+1;example[s]??={banned:V(ban),unmoved:V(u),free:vs};} else {let key=vs.length+":"+vs.reduce((a,i)=>a+V(A[i]&f).length,0)/2;rejected[key]=(rejected[key]??0)+1;}
 }
}
function go(m,S,start,d){if(!d){countLive(m,S);return}for(let j=start;j<=50-d;j++)if(!(bit[j]&m))go(m|N[j],S.filter(x=>!(x&N[j])),j+1,d-1);}
go(0n,[...C],0,k);R.push({k,hexPass,fullPass,hosts,hist,example,shapes,rejected});}
return R;
})());
```
