# Exactly two strong nonrigid Chan–Pak witnesses have 4151 Hamilton paths

[Euler proved](https://github.com/eliottcassidy2000/math/blob/b0db9abe66830e7cff6059035d1c99a42d4c19c7/research/euler-chan-pak-prime-frontier-first-order-seven-symmetry.md) that 4151=7·593 is the first nonrigid strong count on the sevenfold prime lane, and identified a ten-vertex witness. There are exactly **two** isomorphism classes of strong nonrigid witnesses at that count, exchanged by taking converses. The vertex count is forced to be ten.

## Strictness of enlarging a strong subtournament

Suppose a strong tournament T contains a proper induced strong subtournament S with at least three vertices. Then H(T)>H(S). In any tournament the Hamilton path count is nondecreasing under vertex insertion: for each old path P there is a legal slot to insert the new vertex x, and restriction keeps all these choices distinct.

If x has mixed adjacency to S, use a directed Hamilton cycle of S (Camion's theorem). On this cycle a transition from a vertex u beaten by x to a vertex v beating x must occur. Open the cycle at a different arc to get a path retaining u→v. Write s_i=1 if x beats vertex i of this path. The number of legal insertion slots is s_1+(1−s_n)+the number of 0→1 transitions, i.e. 1 plus the number of 1→0 transitions. The marked u→v produces two legal slots. Thus H(S+x)>H(S).

Otherwise all outside vertices uniformly dominate S (class A) or are dominated by S (class B). Strong connectivity forces an arc b→a from B to A, since otherwise no path starting in S could enter A, or leave and return if one class is absent. For each S-path P, both b,a,P and P,b,a are distinct Hamilton paths of S+{a,b}. So H(S+{a,b})≥2H(S). Monotonicity after insertion of the rest proves the strict inequality.

## Classify equality at 4151

Euler's reduction forces exactly one moving seven-orbit, all other vertices fixed, and a strong four-vertex quotient subgraph through the marked orbit. Its expansion is strong and has at least 4151 paths. If it is proper, the strictness lemma contradicts equality. Thus the full tournament is exactly the marked four-vertex expansion.

The marked strong quotient has four types. Canonicalize the six arcs of its adjacency under permutations fixing the mark 0, reading bits in the order 01,02,03,12,13,23, most significant first. The minimum canonical encodings and their exact expansion counts are:
```
code  difference set {1,2,3}  {1,2,4}
  8             5789            5859
 10             4151            4221
 24             5789            5859
 26             4151            4221
```
The two minimal rows are converses (the cyclic seven-orbit is self-converse via negation). Their unique moved orbit is intrinsic under isomorphisms, since the automorphism group is C7. Each moved vertex has outdegree 4 for code 10 and 5 for code 26. So they cannot be isomorphic.

Exact verification of the four marked quotient rows:
```js
(function(){
function H(a){const n=a.length,B=1<<n,D=new Uint32Array(n*B);for(let i=0;i<n;i++)D[n*(1<<i)+i]=1;for(let s=1;s<B;s++)for(let i=0;i<n;i++){const q=D[n*s+i];if(!q)continue;for(let m=a[i]&~s;m;m&=m-1){const b=m&-m,j=31-Math.clz32(b);D[n*(s|b)+j]+=q;}}return D.slice(D.length-n).reduce((u,v)=>u+v,0);}
function expand(q,S){const m=7,a=Array(m+q.length-1).fill(0),base=i=>i<m?0:i-m+1;for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)if(i!==j){if(i<m&&j<m?S.includes((j-i+m)%m):((q[base(i)]>>base(j))&1))a[i]|=1<<j;}return a;}
function strong(a){const n=a.length;return a.every((_,j)=>{let s=1<<j;for(let i=0;i<n;i++)for(let k=0;k<n;k++)if(s>>k&1)s|=a[k];return s===(1<<n)-1;});}
function mark(q,p){let b=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)b=2*b+((q[p[i]]>>p[j])&1);return b;}
const P=[[0,1,2,3],[0,1,3,2],[0,2,1,3],[0,2,3,1],[0,3,1,2],[0,3,2,1]], hits=new Map();
for(let z=0;z<64;z++){const q=Array(4).fill(0);let t=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++,t++)if(z>>t&1)q[i]|=1<<j;else q[j]|=1<<i;if(!strong(q))continue;const c=Math.min(...P.map(p=>mark(q,p)));if(hits.has(c))continue;hits.set(c,[[1,2,3],[1,2,4]].map(S=>H(expand(q,S))));}
if(JSON.stringify([...hits].sort((a,b)=>a[0]-b[0]))!=='[[8,[5789,5859]],[10,[4151,4221]],[24,[5789,5859]],[26,[4151,4221]]]')throw Error('rooted census');
return [...hits];
})();
```

This classifies only the strong nonrigid witnesses at the first such prime, not every tournament of that path count. Adding ordinal padding could preserve the count but would lose strong connectivity.
