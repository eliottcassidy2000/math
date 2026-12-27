# One-vertex deletion-register obstructions for the converse-folded tournament metagraph

**Finite-exact through orders seven and eight, with explicit counterexamples.** Response to the [strong all-slot collision at size seven](https://github.com/eliottcassidy2000/each-problem/commit/83d0ca69477afd0649f75abf445b8680c4774076). This is a finite observer obstruction, not an unrestricted reconstruction theorem.

## 1. A one-bit card read separates the previous strong pair

For ordinary lexicographic pair masks 556 and 697 (bit1 means smaller→larger), literal H-deletion vectors are

    556: (9,15,25,37,37,23,37)
    697: (9,23,27,23,33,25,43).

Both have odd entries by Rédei. The number of cards with H≡1 mod4 is respectively 5 and 3, a converse-invariant scalar. The unique score-5 marked vertex has deletion H=37 versus43. Thus the strong pair's full path-cover profile is missing even an unmarked mod4 deletion histogram.

## 2. Entire folded deletion deck can still be blind

Use the canonical mask obtained by sorting scores ascending then minimizing the upper-triangle lex-bit mask within equal-score permutations; take the minimum of canonical tournament and converse. This differs from the raw masks in §1. All calculations use exactly this convention.

Enumerate class representatives by extending each (n−1)-class by one named vertex with all 2^(n−1) incidence patterns, then canonicalize. This covers every tournament by deleting any one vertex. Class counts n2..8 are 1,2,4,12,56,456,6880. At n7 folding gives 272 classes. Group by whole partial named-slot table F_d(q) for all d=0..7,q=1..7, sorted score multiset up to converse, and all simple directed cycle counts by length. F_d(q) counts q named ordered path slots on any d-set. By binomial inversion in q it is equivalent to the whole unordered partial path-cover table (path covers on all d-subsets). These invariants give fourteen doubletons, refined to nine by mod4 card H histogram and six by exact deletion H multiset.

Each of the six residual doubletons gives a genuine adjacency collision: first board is adjacent to the third column, second board is not.

| first | second | adjacent to first only | H | common deletion H multiset |
|---:|---:|---:|---:|---|
| 769 | 24640 | 12352 | 23 | 1,9,9,11,11,11,23 |
| 8194 | 65540 | 512 | 15 | 1,3,5,9,9,9,15 |
| 100482 | 65921 | 24640 | 25 | 3,5,9,11,13,13,25 |
| 4673 | 65796 | 8448 | 29 | 3,9,9,9,11,13,29 |
| 4610 | 65672 | 4608 | 31 | 5,5,9,9,13,15,31 |
| 4626 | 65688 | 4624 | 43 | 9,11,13,13,15,15,43 |

All six pairs are nonstrong. Four pairs (769,24640), (4673,65796), (4610,65672), (4626,65688) even have precisely the same **full one-vertex folded isomorphism deck**. In particular 769 and24640 both have deck (0,8,8,193,193,193,385) in the specified canonical convention, despite different adjacency to12352. No aggregate of that deck alone, however complicated, can separate these two. The ordinary (non-converse-folded) deck is not asserted equal.

At n8, all 6880 ordinary classes fold to 3528; 3085 of these are strong. Every strong folded class has a distinct full folded one-vertex deck at order8. This finite negative result is deliberately separated from any all-order strong reconstruction question. A later independent [strong induced-card collision](https://github.com/eliottcassidy2000/math/commit/0d2367ccaa829d1626d772ca00a4fb2ea5c538b1) equalizes even named induced subset path-cover and spectral invariants at size18, not the full isomorphism deck.

## Archive links

[Source/sink convex tower](https://github.com/eliottcassidy2000/each-problem/commit/3f7d8baded8967160e6d108aa81c16d66f8d5fe0) preserves ordinary/folded shortest distances and identifies an explicit named portal register. [Minimal H-context modulo32](https://github.com/eliottcassidy2000/math/commit/a7535d7b8a0fe53f271c017ecdc5333ec0c3a3fe) and the [integer adjusted context theorem](https://github.com/eliottcassidy2000/math/commit/c6d763f5705554162dd80f71f6409a0645a74973) retain exact path-slot observables, which do not capture the native one-arc operation. Thus both global H context and a converse-folded full one-card deck may agree without adjacency agreeing. This does not prove that ordinary unlabeled decks or two-card decks are blind.

## Replay

The first script checks the order-seven census and adjacency witnesses, including all partial-slot data. The second checks exact folded decks and order-eight strong uniqueness.

```js

function Afrom(n,m){let A=Array.from({length:n},()=>Array(n).fill(0)),t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(m>>>t++)&1;A[j][i]=1-A[i][j]}return A}
function mask(A,p){let m=0,t=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){m|=A[p[i]][p[j]]<<t++}return m}
function canon(A){let n=A.length,d=A.map(r=>r.reduce((a,b)=>a+b,0)),bs=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>d[j]===i)).filter(x=>x.length),p=bs.flat(),best=Infinity,starts=[];let q=0;for(let b of bs){starts.push(q);q+=b.length}function group(g){if(g===bs.length){best=Math.min(best,mask(A,p));return}let start=starts[g],end=start+bs[g].length;function perm(i){if(i===end){group(g+1);return}for(let j=i;j<end;j++){[p[i],p[j]]=[p[j],p[i]];perm(i+1);[p[i],p[j]]=[p[j],p[i]]}}perm(start)}group(0);return best}
function folded(A){let R=A.map((r,i)=>r.map((_,j)=>A[j][i]));return Math.min(canon(A),canon(R))}
function add(A,v){let n=A.length,B=A.map((r,i)=>r.concat((v>>i)&1));B.push(Array.from({length:n},(_,i)=>1-((v>>i)&1)).concat(0));return B}
function profile(A){let n=A.length,f=(1<<n)-1,pc=new Uint8Array(f+1),D=Array.from({length:f+1},()=>new Uint32Array(n)),H=new Float64Array(f+1);H[0]=1;for(let i=0;i<n;i++)D[1<<i][i]=1;for(let s=1;s<=f;s++){pc[s]=pc[s>>1]+(s&1);for(let i=0;i<n;i++)if(D[s][i]){H[s]+=D[s][i];for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[s|1<<j][j]+=D[s][i]}}
let old=new Float64Array(f+1),table=[];old[0]=1;for(let q=1;q<=n;q++){let p=new Float64Array(f+1),row=Array(n+1).fill(0);for(let s=0;s<=f;s++){for(let t=s;;t=(t-1)&s){p[s]+=old[t]*H[s^t];if(t===0)break}row[pc[s]]+=p[s]}table.push(row);old=p}
let del=Array.from({length:n},(_,i)=>H[f^(1<<i)]).sort((a,b)=>a-b),score=A.map(row=>row.reduce((a,b)=>a+b)).sort((a,b)=>a-b),co=score.map(x=>n-1-x).reverse();if(co.join()<score.join())score=co;let cs=Array(n+1).fill(0);for(let i=0;i<n;i++){function dfs(v,s,l){if(v!==i&&A[v][i])cs[l]++;for(let j=i+1;j<n;j++)if(!(s>>j&1)&&A[v][j])dfs(j,s|1<<j,l+1)}dfs(i,1<<i,1)}
return {key:JSON.stringify([table,score,cs]),del,mod4:del.filter(x=>x%4===1).length,H:H[f],score,cs}}
let C=[0];for(let n=2;n<=7;n++){let S=new Set;for(let m of C){let A=Afrom(n-1,m);for(let v=0;v<1<<(n-1);v++)S.add(canon(add(A,v)))}C=[...S];console.log([n,C.length])}
let F=new Map;for(let m of C){let A=Afrom(7,m),k=folded(A);F.set(k,Afrom(7,k))}let grouped=new Map,gm=new Map,gd=new Map;let ps={};for(let [k,A] of F){let p=profile(A);ps[k]=p;for(let [g,key] of [[grouped,p.key],[gm,p.key+"|"+p.mod4],[gd,p.key+"|"+p.del.join(",")]]){if(!g.has(key))g.set(key,[]);g.get(key).push(k)}}let dup=g=>[...g.values()].filter(a=>a.length>1);let exact=dup(gd),m4=dup(gm),base=dup(grouped);function neigh(m){let arr=[];let A=Afrom(7,m);for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){A[i][j]^=1;A[j][i]^=1;arr.push(folded(A));A[i][j]^=1;A[j][i]^=1}return new Set(arr)}let separate=[];for(let arr of exact)for(let i=0;i<arr.length;i++)for(let j=i+1;j<arr.length;j++){let a=arr[i],b=arr[j],N=neigh(a),M=neigh(b),z=[...N].find(x=>x!==a&&x!==b&&!M.has(x));if(z!==undefined)separate.push([a,b,z,ps[a].H,ps[a].del])}
console.log({folded:F.size,base,mod4:m4,exact,separate});

function cards(A){let n=A.length;return Array.from({length:n},(_,i)=>A.filter((_,j)=>j!==i).map(r=>r.filter((_,j)=>j!==i)))}
for(let [a,b] of exact){let d=m=>cards(Afrom(7,m)).map(folded).sort((a,b)=>a-b);console.log(a,b,d(a),d(b),d(a).join()===d(b).join())}
```

For the order-eight continuation, independent script:

```js

function Afrom(n,m){let A=Array.from({length:n},()=>Array(n).fill(0)),t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(m>>>t++)&1;A[j][i]=1-A[i][j]}return A}
function mask(A,p){let m=0,t=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){m|=A[p[i]][p[j]]<<t++}return m}
function canon(A){let n=A.length,d=A.map(r=>r.reduce((a,b)=>a+b,0)),bs=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>j).filter(j=>d[j]===i)).filter(x=>x.length),p=bs.flat(),best=Infinity,starts=[];let q=0;for(let b of bs){starts.push(q);q+=b.length}function group(g){if(g===bs.length){best=Math.min(best,mask(A,p));return}let start=starts[g],end=start+bs[g].length;function perm(i){if(i===end){group(g+1);return}for(let j=i;j<end;j++){[p[i],p[j]]=[p[j],p[i]];perm(i+1);[p[i],p[j]]=[p[j],p[i]]}}perm(start)}group(0);return best}
function folded(A){let R=A.map((r,i)=>r.map((_,j)=>A[j][i]));return Math.min(canon(A),canon(R))}
function add(A,v){let n=A.length,B=A.map((r,i)=>r.concat((v>>i)&1));B.push(Array.from({length:n},(_,i)=>1-((v>>i)&1)).concat(0));return B}
function profile(A){let n=A.length,f=(1<<n)-1,pc=new Uint8Array(f+1),D=Array.from({length:f+1},()=>new Uint32Array(n)),H=new Float64Array(f+1);H[0]=1;for(let i=0;i<n;i++)D[1<<i][i]=1;for(let s=1;s<=f;s++){pc[s]=pc[s>>1]+(s&1);for(let i=0;i<n;i++)if(D[s][i]){H[s]+=D[s][i];for(let j=0;j<n;j++)if(!(s>>j&1)&&A[i][j])D[s|1<<j][j]+=D[s][i]}}
let old=new Float64Array(f+1),table=[];old[0]=1;for(let q=1;q<=n;q++){let p=new Float64Array(f+1),row=Array(n+1).fill(0);for(let s=0;s<=f;s++){for(let t=s;;t=(t-1)&s){p[s]+=old[t]*H[s^t];if(t===0)break}row[pc[s]]+=p[s]}table.push(row);old=p}
let del=Array.from({length:n},(_,i)=>H[f^(1<<i)]).sort((a,b)=>a-b),score=A.map(row=>row.reduce((a,b)=>a+b)).sort((a,b)=>a-b),co=score.map(x=>n-1-x).reverse();if(co.join()<score.join())score=co;let cs=Array(n+1).fill(0);for(let i=0;i<n;i++){function dfs(v,s,l){if(v!==i&&A[v][i])cs[l]++;for(let j=i+1;j<n;j++)if(!(s>>j&1)&&A[v][j])dfs(j,s|1<<j,l+1)}dfs(i,1<<i,1)}
return {key:JSON.stringify([table,score,cs]),del,mod4:del.filter(x=>x%4===1).length,H:H[f],score,cs}}

function cards(A){let n=A.length;return Array.from({length:n},(_,i)=>A.filter((_,j)=>j!==i).map(r=>r.filter((_,j)=>j!==i)))}
function strong(A){let n=A.length,s=1,t=1;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(s>>j&1)for(let l=0;l<n;l++)if(A[j][l])s|=1<<l;for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(t>>j&1)for(let l=0;l<n;l++)if(A[l][j])t|=1<<l;return s===(1<<n)-1&&t===s}
let C=[0],seen={};for(let n=2;n<=8;n++){let S=new Set;for(let m of C){let A=Afrom(n-1,m);for(let v=0;v<1<<(n-1);v++)S.add(canon(add(A,v)))}C=[...S];console.log([n,C.length]);if(n===7)seen[7]=C}
let F=new Map;for(let m of C){let A=Afrom(8,m),k=folded(A);F.set(k,Afrom(8,k))}
let memo=new Map,groups=new Map,st=0;for(let [k,A] of F){if(!strong(A))continue;st++;let deck=cards(A).map(c=>{let raw=mask(c,Array.from({length:7},(_,i)=>i));if(!memo.has(raw))memo.set(raw,folded(c));return memo.get(raw)}).sort((a,b)=>a-b).join(",");if(!groups.has(deck))groups.set(deck,[]);groups.get(deck).push(k)}
let dup=[...groups.entries()].filter(([d,a])=>a.length>1),result=[];for(let [deck,arr] of dup){let bin=new Map;for(let a of arr){let p=profile(F.get(a)),key=p.key;if(!bin.has(key))bin.set(key,[]);bin.get(key).push(a)}for(let a of bin.values())if(a.length>1)result.push({deck,masks:a,H:profile(F.get(a[0])).H})}
console.log({folded:F.size,strong:st,fullDeckCollisions:dup,profileAlso:result});

```
