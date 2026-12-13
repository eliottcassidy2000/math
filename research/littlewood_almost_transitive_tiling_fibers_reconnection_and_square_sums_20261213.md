# The 1,1,1,5 fibers, a recursive cycle of Ferrers pieces, and induced square-sum paths

This builds on the [March tiling census](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e) and [October graceful/square-sum exchange study](https://github.com/eliottcassidy2000/math/commit/93d11d92b1f01fa0c9aa00a88497137cc262603c). The new connection is a sharp metric transition *inside* the five-tiling family's natural all-order extension, and an induced arithmetic realization of a spanning path of its quotient.

## Which map has fibers 1,1,1,5?

A tiling fixes the arcs along a labeled Hamilton spine and picks the remaining nonconsecutive arc directions. Forget the spine and labels, retaining the tournament isomorphism class T. The fiber is the Hamilton paths of T modulo Aut(T): two spine normalizations coincide exactly when their ordered lists differ by an automorphism. The action on ordered lists is free, so the fiber size is H(T)/|Aut(T)|.

At n=4, the total order gives (H,|Aut|)=(1,1); putting a 3-cycle before or after an isolated singleton gives (3,3) in each of two distinct classes; reversing the longest arc in a total order gives (5,1). These already account for all 2³ tilings, so the proof also verifies completeness. In the reverse-bit convention for (02,03,13), the strong class has masks {2,3,5,6,7}. A **single-bit** move induces a square with a pendant edge (2–3–7–6–2 and 7–5). The **whole complement** instead sends three of those masks to the three singleton classes and pairs the remaining two within the strong class. At the level of isomorphism classes this projects to a three-leaf star and one internal pair, not the single-bit square. These are distinct metagraph operations.

## A recursive fiber with a sharp reconnection threshold

For n≥4 form T_n on 0,...,n−1 by reversing only (0,n−1). Its automorphisms are trivial: the score partition consists of singleton classes and two doubletons, each with its endpoints distinguished by its own arc. There is the natural-order spine, and every other Hamilton spine has the unique form
```
(S in increasing order), n−1, 0, (complement S in increasing order)
```
for S a subset of the m=n−2 interior vertices. A path not using n−1→0 has strictly increasing labels and is necessarily natural. Therefore 2^m+1 tilings.

For a nonnatural spine put a=|S|+1 in *one-based spine positions*, so the gate is between positions a and a+1. All backwards bits are in the crossing rectangle i≤a<j. The mandatory backwards bits are (i,a+1) for i<a and (a,j) for j>a+1. The optional backwards bits form a Ferrers diagram: for i<a and j>a+1 the bit is 1 iff the selected label at i exceeds the complementary label at j. It has a−1 rows and n−a−1 columns; rows are nested initial segments ordered by increasing selected label. Within the same a, a single-bit flip adds or deletes one diagram cell, equivalently exchanging two adjacent unequal membership bits. So the piece is a connected ideal lattice of a rectangle, with |piece|=binom(m,a−1). The full weight enumerator is x + x^m sum_k [m choose k]_x, using Gaussian coefficients by inversions. Appending an interior membership bit gives the usual q-Pascal recursion, adding m−k inversions when that last vertex belongs to S.

Consider the graph on this fiber joining distinct tilings of Hamming distance at most d, with integer d≥1. For n≥5 the graph has n pieces for 1≤d<n−3: the n−1 Ferrers pieces, plus one isolated natural spine. For d=n−3 the graph connects, and **contracting those n pieces gives exactly C_n**. More explicitly, if a<b then the mandatory columns and rows outside the shared crossing rectangle force (a−1)+(n−b−1)+2(b−a−1)=n+b−a−4 distinct disagreements. Thus the first possible links are consecutive gates. When b=a+1 the lower bound is attained: take the optional first column full and all other columns empty in piece a; take the optional last row full and all other rows empty in piece b. These make the common block agree, including the mandatory row and column intersection. The natural-order tiling has just backwards edge (1,n); distance n−3 is possible only in a weight-m tiling containing that edge, exactly the two empty-diagram extreme gates. This closes the cycle. At n=4 the same partition gives C4 after contraction at d=1, but the middle piece's internal edge already appears at that threshold, producing the pendant edge upstairs.

So growth is not described by “one big connected fiber”: there are binomial pieces of different sizes, Gaussian rank polynomials within them, and a linearly growing barrier to move between them. The n=4 square is its minimal first-reconnection quotient.

## An induced square-sum realization of the graceful spanning path

Delete one edge of the quotient cycle and order its t+1=n vertices along the resulting path. Use the classical graceful zigzag 0,t,1,t−1,... (the [graceful exchange archive](https://github.com/eliottcassidy2000/math/commit/93d11d92b1f01fa0c9aa00a88497137cc262603c) uses this labeling): edge differences are t,t−1,...,1 and edge sums alternate t,t+1. Those two sums actually describe *exactly* the path on 0,...,t: every vertex has at most two partners with such sums, and counting the two families of unordered pairs gives t edges total.

Choose an exponent e≡t (mod 2) with a=3^e and r=(a−1)/2≥2t+2; put b=(r²−at)/2. Here b is a positive integer since r≡t (mod 2). Send a zigzag label x to ax+b. Differences, divided by a, stay graceful. To check **induced** square-sum adjacency, every square s² from a pair of distinct labels satisfies s²≡r² modulo a. Since 3∤r, the two factors s−r and s+r cannot both be divisible by 3, so s≡±r modulo a. Every possible nonnegative square root is below a, using 2b+a(2t−1)=r²+a(t−1)<a². Thus the only possible roots are r and r+1, occurring exactly when the old labels sum to t and t+1. If e is minimal with the given parity, a=O(t), so the largest displayed natural label is O(t²). Example for t=3: 44–125–71–98 have consecutive square sums 169,196,169 and no extra square-sum edges between them; their differences divided by 27 are 3,2,1.

This transports a specific graceful tree (the path) and gives an actual induced square-sum graph. It does not make the full quotient cycle graceful or prove the graceful-tree conjecture, and it changes the label set rather than seeking a square-sum permutation of an initial interval.

## Replay (Node)

```js
const result=(()=>{
function check(ok,msg){if(!ok)throw Error(msg);}
function board(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)E.push([i,j]);
 const tiling=p=>E.reduce((m,[i,j],e)=> (p[i]>p[j]&&!(p[i]===n-1&&p[j]===0))?m|(1n<<BigInt(e)):m,0n);
 const arr=[{name:"ordinary",a:-1,m:1n<<BigInt(E.findIndex(([i,j])=>i===0&&j===n-1))}];
 for(let S=0;S<1<<(n-2);S++){
   const A=[],B=[];let inv=0;
   for(let i=1;i<n-1;i++)if(S>>(i-1)&1){A.push(i);inv+=B.length;}else B.push(i);
   const p=[...A,n-1,0,...B];arr.push({name:S,a:A.length+1,m:tiling(p),inv});
 }
 const wt=x=>{let c=0;for(;x;x&=x-1n)c++;return c;};
 check(new Set(arr.map(x=>x.m)).size===arr.length,"aut");
 for(let i=1;i<arr.length;i++)check(wt(arr[i].m)===n-2+arr[i].inv,"inversion weight");
 const Q=new Set(),sub=new Map(),ed=[];
 for(const x of arr)sub.set(x.a,[]);
 for(let i=0;i<arr.length;i++)for(let j=i+1;j<arr.length;j++){
   const x=arr[i],y=arr[j],d=wt(x.m^y.m);
   if(d===1)ed.push([x.name,y.name]);
   if(x.a===y.a&&d===1)sub.get(x.a).push([x.name,y.name]);
   if(x.a===y.a)continue;
   check(d>=n-3,"separation");
   if(d===n-3)Q.add([x.a,y.a].sort((a,b)=>a-b).join(":"));
 }
 const want=new Set(["-1:1","-1:"+(n-1)]);for(let a=1;a<n-1;a++)want.add(a+":"+(a+1));
 check(Q.size===n&&[...Q].every(x=>want.has(x)),"cycle");
 for(let a=1;a<n;a++){const part=arr.filter(x=>x.a===a),reach=new Set([part[0].name]);let k;
  do{k=reach.size;for(let [u,v] of sub.get(a))if(reach.has(u)||reach.has(v)){reach.add(u);reach.add(v);}}while(reach.size!==k);
  check(reach.size===part.length,"connected Ferrers block");
 }
 return {n,ed: n===4?ed:ed.length,Q:[...Q],size:arr.length};
}
function sqpath(t){
 let a=3n,e=1;while((a-1n)/2n<2n*BigInt(t)+2n||e%2!==t%2){a*=3n;e++;}
 let r=(a-1n)/2n,b=(r*r-a*BigInt(t))/2n;
 check(b>0n&&2n*b===r*r-a*BigInt(t),"affine scales");
 const zig=Array.from({length:t+1},(_,i)=> i%2===0?i/2:t-(i-1)/2);
 const L=zig.map(x=>a*BigInt(x)+b);
 check(new Set(zig.slice(1).map((x,i)=>Math.abs(x-zig[i]))).size===t,"graceful");
 for(let i=0;i<=t;i++)for(let j=i+1;j<=t;j++){
  const s=Number(L[i]+L[j]), z=Math.round(Math.sqrt(s));check((z*z===s)===(j===i+1),"induced square sums");
 }return L.map(String);
}
for(let t=1;t<=100;t++)sqpath(t);
return {checks:Array.from({length:8},(_,i)=>board(i+4)),small:sqpath(3)};
})();
console.log(JSON.stringify(result));
```
