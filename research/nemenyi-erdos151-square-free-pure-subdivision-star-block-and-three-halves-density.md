# Cubic pure-subdivision stars are sealed: N <= 3P/2 in the square-free partial branch

2026-12-22. Use the new [two-return patch/page-cap theorem](https://github.com/eliottcassidy2000/math/commit/bf3f63a7f3bee4d889897bdccf31048e811bd1bb) in the degree-nine physical triangular-pinch reduction. In a square-free component H, the cubic-to-cubic edges J form a matching of size m, every such edge needs at least three distinct degree-one neighboring modules (n1>=3m), and there is no 6-cycle or nonisolated pentagon. We sharpen the N<=5P/3 bound via a new small patch, not a global selector.

Let C be the cubic modules, n3=|C|, and form K on C by suppressing each degree-two module whose two neighbors are cubic (call these pure subdividers). K is simple and triangle-free: parallel edges would yield an H-square, triangles an H-hexagon. Let k be its edge count. **Every degree-three K-vertex has all three K-neighbors of degree one:** any such component of K is precisely K1,3. Other components have max degree two. Thus k<=n3.

## The forbidden extended subdivided star

Suppose U has three pure subdivided neighbors A,B,C and A has a second pure subdivided neighbor D. The five cubic hubs are distinct (the subdivision would otherwise make a square or hexagon). Mark the eight edges
```
01,02,03,14,25,36,47,78
```
where U=0, A=4, B=5, C=6, D=8, and 1,2,3,7 are the degree-two intermediate modules. Their remaining third corners are private. The hubs are cubic. No extra edge can join an intermediate (its two actual edges are already accounted for). The only extra possible edges among the known hubs are 85 and 86: any others have distance two or four, creating a triangle or nonisolated pentagon. Direct cubic edges are a matching by the input theorem, so at most one of 85 and 86 occurs. The three possible induced charts have exactly 256,512,512 sewing words. All 1280 fail weak distinct-neighbor capacity (no K4 or page test needed).

At every marked actual pinch there are four high-face neighbors, and the forced union of ordinary lows and named novel returns must have size<=5 outside those four. Stub labels are distinct edges because all possible direct chords among known vertices were enumerated. Far endpoints may coincide. An unmarked physical corner's own matching is never used. In particular stubs at the pure subdividers are private; the same conservative test admits even more possible external configurations than these actually have.

```js
function cap(F,n){
 const E=F.map(e=>e.slice()),m=E.length,d=Array(n).fill(0);
 E.forEach(([u,v])=>{d[u]++;d[v]++});
 let t=n;
 for(let u=0;u<n;u++)for(let a=d[u];a<3;a++)E.push([u,t++]);
 const A=Array.from({length:t},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 const H=E.map(([u,v],i)=>new Set([...A[u],...A[v]].filter(x=>x!==i)));
 let pass=0;
 for(let mask=0;mask<2**m;mask++){
  let M=[],O=[],L=E.map(()=>new Set),R=E.map(()=>new Set);
  for(let e=0;e<m;e++){
   let[u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);
   M[e]={};O[e]={};
   for(let a=0;a<2;a++){
    let i=p[a],x=q[a^((mask>>e)&1)],y=q[a^1^((mask>>e)&1)];
    M[e][i]=x;M[e][x]=i;O[e][i]=y;O[e][y]=i;
    L[i].add(x);L[x].add(i);
   }
  }
  for(let i=0;i<E.length;i++)for(let v of H[i]){
   let f=O[v]?.[i],x=M[f]?.[v];
   if(x===undefined||x===i||H[i].has(x)||L[i].has(x))continue;
   R[i].add(x);R[x].add(i);
  }
  if(R.some((r,i)=>i<m&&r.size+L[i].size>5))continue;
  pass++;
 }
 return [2**m,pass];
}
const E=[[0,1],[0,2],[0,3],[1,4],[2,5],[3,6],[4,7],[7,8]];
const ans=[[],[[8,5]],[[8,6]]].map(F=>cap([...E,...F],9));
if(JSON.stringify(ans)!=='[[256,0],[512,0],[512,0]]')throw Error('census');
console.log(ans);
```

## New density bound

Write n_j for number of degree-j H modules, l=n2−k (nonpure degree-two modules), and q for edges connecting cubic and noncubic modules. Then q=3n3−2m <= n1+2k+l = n1+2n2−l. Since k<=n3, we have l=n2−k>=n2−n3. Therefore
```
3n3 <= 2m+n1+2n2−l
     <= 2m+n1+n2+n3,
n3 <= m + n1/2 + n2/2 <= 5n1/6+n2/2.
N <= n0 + 11n1/6 + 3n2/2 <= 3P/2,
P=3n0+2n1+n2.
```
So the worst-case coefficient improves to 1.5. Equality requires n0=n1=m=0, k=n3=n2/2, and every nonpure degree-two module has precisely one cubic neighbor. The K graph must be a disjoint union of cycles (no path or star component can have k=n3). This reduces the next equality test to a cyclic pure-subdivision carrier with one remaining nonpure port per cubic hub. This equality is necessary, not claimed physically realizable.

Archive mechanisms: [subdivided-star square-sum guarded gap menu](https://github.com/eliottcassidy2000/math/commit/3a8548f41e8b74bdf58834fec7f4477137e8cf62) retains actual subdivider-to-leaf contacts (the present graph cannot forget the pure intermediates); [July Fibonacci-box K4-matching synthesis and ternary triple tree](https://github.com/eliottcassidy2000/math/commit/c348170fd7158ae032f137b281c82f9bdb1277ac) prompts labeling the three branch choices; [March summand graph/Fermat/Zeckendorf complementarity](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201) suggests recording which internal dependencies are truly eliminated before counting boundary carriers. These are structural transfers, not implications from the other conjectures.

Scope: established square-free physical partial-pinch reduction only, not unrestricted #151 or even the entire degree-nine case.
