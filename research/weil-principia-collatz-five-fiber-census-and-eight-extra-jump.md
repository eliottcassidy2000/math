# Five-fiber census at seven extra halvings, and a jump to seven at eight

The [five-way budget result](https://github.com/eliottcassidy2000/abstract-structures/blob/be4155fecf88d9df909ddd03e38f71c12fe6ee40/abstract-concepts/collatz-inverse-fiber-four-and-five-way-sharp-halving-budgets.md) says that seven extras support five predecessors but never six. The exact number of *five-word endpoint classes* at depth r and total valuation r+7 is now:
```
0 for r<5; 1 at r=5; 3 at r=6; 4 for every r≥7.
```
The four classes have four different absolute predecessor-gap profiles. And the multiplicity jumps from five to **at least seven** on allowing eight extras. The budget eight is minimal both for multiplicity six and for multiplicity seven, using the cited seven-extra exclusion; at budget eight the first six-way depth is 5 and first seven-way depth is 6. This does not assert that the all-depth maximum at eight extras is seven.

## Five-word fibers

The canonical reversal guide below retains only adjacent distinctions after sorting reversed valuation words. In the seven-extra case it visits 34,948 states; 21 are live. Deleting self-loops leaves four accepting paths, of lengths 5, 6, 6, 7. Every path has exactly one loop location, at the initial state. Thus all additional odd steps are a common suffix of valuation ones, and the generating function is x^5(1+x)^2/(1−x). There is no overcount of endpoint classes since a seven-extra fiber cannot have six words.

Here are the four cores, sorted by length then by odd representative. The last column records the four positive differences from the least predecessor; these gaps are fixed on the whole endpoint class and through every allowed common suffix.
    
| Depth | Endpoint | Actual positive predecessors | Marked gap profile |
|---|---:|---|---|
| 5 | 449 | 7537, 7541, 7555, 7559, 7567 | 4,18,22,30 |
| 6 | 1043 | 11697,11699,11701,11705,11719 | 2,4,8,22 |
| 6 | 1421 | 15941,15947,15949,15959,15967 | 6,8,18,26 |
| 7 | 2879 | 21549,21553,21555,21561,21567 | 4,6,12,18 |

## An eight-extra seven-word core

At depth 6 all of the following use exactly 14 halvings and reach 449:

| Start | Valuation word |
|---:|---|
| 10037 | 5,3,2,2,1,1 |
| 10049 | 2,2,6,2,1,1 |
| 10053 | 4,3,1,4,1,1 |
| 10059 | 1,2,5,4,1,1 |
| 10073 | 2,1,4,3,3,1 |
| 10079 | 1,1,1,1,9,1 |
| 10089 | 2,1,1,1,4,5 |

The first six are already a depth-5, 13-halving fiber of 299. At depth 4, no eight-extra fiber exceeds five; the composition scan below checks shorter depths as well. Compatible odd lifts of an endpoint permit adding an arbitrary common valuation-one suffix, preserving multiplicity and the number of extras; this says nothing about an arbitrary moving endpoint of an actual orbit.

## Receipt

The state consists of m excesses e, the m−1 sorted-adjacent distinction bits, and carries H_i relative to the first word. If M=max(e), M'=max(e'), then
```
3 H_i' = 2^(1+M'−M) H_i + 2^(M'−e'_0) − 2^(M'−e'_i).
```
Require integer carries at each depth, since a later match must also match all fewer trailing ternary digits. Ordered suffixes not yet differing read their next excesses in nondecreasing order. Once the first mismatch occurs, no later step can change that order. Absolute carry H_i at a full equal-budget terminal state is exactly the difference of the actual associated predecessors (by the endpoint affine formula). The finite graph has no nonsingleton cycles: excesses and flags are monotone, and fixed excesses give a coordinate-wise affine contraction. The code returns skeleton lengths, loop positions measured from zero, and gap profiles.

```js
function g(k,S){
const full=(1<<(k-1))-1,start=Array(2*k).fill(0),Q=[start],ids=new Map([[start.join(),0]]),E=[],F=new Set;
for(let i=0;i<Q.length;i++){const u=Q[i],M=Math.max(...u.slice(0,k)),v=Array(2*k).fill(0);E[i]=[];if(u[k]===full&&u.slice(0,k).every(x=>x===S))F.add(i);
for(let N=M;N<=S;N++)for(let a=u[0];a<=N;a++){v[0]=a;
function go(j,f,yes){if(j===k){if(!yes)return;v[k]=f;const key=v.join();if(!ids.has(key)){ids.set(key,Q.length);Q.push(v.slice())}E[i].push(ids.get(key));return;}
const base=2**(1+N-M)*u[k+j]+2**(N-a);for(let b=(f>>(j-1)&1)?u[j]:Math.max(u[j],v[j-1]);b<=N;b++){const s=base-2**(N-b);if(s%3)continue;v[j]=b;v[k+j]=s/3;go(j+1,f|((b!==v[j-1])<<(j-1)),yes||b===N);}}
go(1,u[k],a===N);}}
const live=new Set(F);for(let more=true;more;){const n=live.size;for(let i=0;i<E.length;i++)if(E[i].some(j=>live.has(j)))live.add(i);more=live.size!==n}
const out=[];function walk(i,path,l){if(E[i].includes(i))l=l.concat(path.length-1);if(F.has(i))out.push({loops:l, words:Array.from({length:k},(_,j)=>path.slice(1).map((v,h)=>1+Q[v][j]-Q[path[h]][j]).reverse()),spacings:Q[i].slice(k+1).sort((a,b)=>a-b)});for(const j of E[i])if(i!==j&&live.has(j))walk(j,[...path,j],l);}
walk(0,[0],[]);
return [Q.length,live.size,out];
}
const [states,live,result]=g(5,7);
if(states!==34948 || live!==21 || result.length!==4)throw "graph";
const signature=result.map(v=>[v.words[0].length,v.loops,v.spacings])
 .sort((a,b)=>a[0]-b[0]||a[2][0]-b[2][0]);
if(JSON.stringify(signature)!==JSON.stringify([
 [5,[0],[4,18,22,30]],
 [6,[0],[2,4,8,22]],
 [6,[0],[6,8,18,26]],
 [7,[0],[4,6,12,18]]
]))throw "five-way signature";
function finite(r,E){
 const M=3n**BigInt(r), B=new Map;
 function visit(j,e,C){
  if(j===r){if(!e){const k=C%M;B.set(k,(B.get(k)||0)+1);}return;}
  const A=j+E-e;
  for(let i=0;i<=e;i++)visit(j+1,e-i,(3n*C+(1n<<BigInt(A)))%M);
 }
 visit(0,E,0n);
 return Math.max(...B.values());
}
if(JSON.stringify([1,2,3,4,5,6].map(r=>finite(r,8)))!=="[1,2,4,5,6,7]")throw "eight-extra";
```

The [Principia inverse-fiber frontier](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) still requires a smaller predecessor of a given seed, not merely many predecessors somewhere. The [six-extra triple generating function](https://github.com/eliottcassidy2000/math/blob/68f2e848378ba143dc8c3f1aaf6bc92c321475da/research/euclid-collatz-six-extras-triple-generating-function.md) is the counting baseline. The [overlapping switch bank](https://github.com/eliottcassidy2000/math/blob/5ddf41ff126d55807c3d536fea8d74d13d0adb8f/research/weil-principia-collatz-overlapping-unit-transfers.md) retains independent marks whereas the low-budget exceptional cores here are not claimed to be switch cubes. Finally the [signed-table first hit](https://github.com/eliottcassidy2000/math/commit/f18b1ed15f1eae4c60950eff9522219e9cbb019f) is a different observer: equal endpoints alone leave all first-drop positions unmarked.
