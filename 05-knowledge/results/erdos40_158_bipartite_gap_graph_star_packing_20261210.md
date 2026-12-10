# Star packing and optimal-height bicliques for B₂[2] gap graphs

This continues [Euler's finite induced gap-graph construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796905535457809) for paths toward Erdős #40/#158. A double sum of four increasing integers x,x+d,x+e,x+d+e gives an edge between distinct positive gaps d,e. The gap palette is the prescribed subset of possible labels. If the graph is defined only on gaps that really occur, restrict the first statement to nonisolated labels; isolated vertices are otherwise understood as allowed marked palette labels.

**General bipartite graphs.** For a bipartite graph with sides of sizes a≤b and M edges, there is a finite B₂[2] set with 2(M+a) integers of height O(a³(b+1)²) realizing exactly the desired induced edges. Balanced dense bipartite graphs improve from the per-edge construction's O(n⁶) to O(n⁵). Here B₂[2] bounds unordered representations of a sum by two, allowing repeated summands.

**Complete bipartite graphs.** K_(a,b) has a much smaller realization: O(sqrt(ab)) integers, height O(ab), optimal in order both for the number of integers and for height.

## One star per left vertex

Take a Sidon set L={0,l₁,…,l_b} of height O((b+1)²), and a Sidon tag set {t_i:1≤i≤a} of height O(a²). Both include their least element 0 after translation and allow repeats in the Sidon sum test. For instance take u_j=2p j+(j² mod p) with p an odd prime larger than the desired length and of comparable size. Equality of two sums first recovers the ordinary sum of indices, then the sum of squared indices mod p, hence the unordered pair mod p and hence exactly.

Set K=2a+1. The left palette is d_i=i and the right palette is e_j=K l_j. At tag i take the block

    B_i = T t_i + {0,d_i} + {0 and e_j for all neighbors j of i}.

Take T>3 times the maximum untagged block endpoint. Two equal sums determine the same unordered tag pair by reading the leading digit. For distinct blocks i,j, the parent-digit sum mod K determines both parent choices because 0,d_i,d_j,d_i+d_j are distinct and below K. The Sidon leaf sum determines its unordered leaf pair. The two possible assignments of those leaves to the two blocks give at most two representations. If there are two, the large tag difference forces one rectangle gap outside the palette. Within a single block the parent sum determines whether the summands are in the same row or in different rows. There can be two representations only in different rows, from swapping two distinct leaves. The gaps are d_i and the difference of the leaf pair. A nonzero Sidon leaf difference equals a marked gap e_j only for the pair 0,e_j: otherwise the difference equality rearranges into a nontrivial Sidon-sum equality with the leaf 0. This proves exactly the bipartite adjacency.

If d_i now denotes the degree of vertex i in the following count only, and c_ij its number of common neighbors with j, the number of double-sum centers (indexed by the doubled center, i.e. the sum) is exactly

    ∑_i binom(d_i+1,2) + 4 ∑_(i<j) binom(c_ij+1,2).

The 1 comes from the shared leaf 0. The factor 4 is the four independent parent choices in a cross-block sum. All those sums are distinct by the same tag and Sidon arguments. The height bound follows from T=O(a(b+1)²).

## Complete bipartite graphs pack both sides at once

Take two Sidon sets L,R of cardinalities of order sqrt(a),sqrt(b), with at least a and b distinct nonzero differences, respectively. Such differences are automatically distinct within each Sidon set. Set A=L+T R with T>2 max L. The two coordinate sums each give one unordered pair. If both pairs are nonrepeating there are exactly two cross-matchings, giving a rectangle with gaps from the low and scaled high difference palettes; if either repeats there is only one representation. Choose any a low differences and b high differences. Their induced graph is K_(a,b), with no same-side edges. The Sidon height in each coordinate is quadratic in its size, so height of A is O(ab).

In any realization each desired edge consumes a different double-sum value: a sum with exactly two representations determines a single rectangle and hence one unordered pair of gaps. Therefore a realization of K_(a,b) has height at least ab/2, since all sums lie in [0,2H]. It also needs Ω(sqrt(ab)) elements because it has at least ab pairs of summands among its representations. Both orders are attained above. This is a finite scale result, not an implication for the infinite density problems.

## Finite replay

Checks all 512 three-by-three bipartite graphs and all complete bipartite sizes from 1×1 through 8×8. In the small construction, each duplicate sum is checked to have four distinct endpoints.

~~~js
function isPrime(p){for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;}
function sidon(n){let p=n+1;while(!isPrime(p))p++;return Array.from({length:n},(_,i)=>2*p*i+(i*i)%p);}
function gen(a,b,adj) {
 const K=2*a+1,L=sidon(b+1),G=L.map(x=>K*x), I=sidon(a),C=G.at(-1)+a,T=3*C+1;
 const blocks=adj.map((row,i)=>[G[0],...row.map(j=>G[j+1])].flatMap(x=>[T*I[i]+x,T*I[i]+x+i+1]));
 const A=blocks.flat().sort((x,y)=>x-y),palette=[...Array.from({length:a},(_,i)=>i+1),...G.slice(1)];
 const reps=new Map();
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){let k=A[i]+A[j],v=reps.get(k)||[];v.push([A[i],A[j]]);reps.set(k,v);}
 const out=new Set();let collisions=0;
 for(const p of reps.values()){
  if(p.length>2)throw Error('not B2[2]');
  if(p.length<2)continue;collisions++;
  const xs=p.flat().sort((a,b)=>a-b);if(new Set(xs).size!==4)throw Error('degenerate');
  const [d,e]=[xs[1]-xs[0],xs[2]-xs[0]];
  if(palette.includes(d)&&palette.includes(e))out.add([d,e].join(','));
 }
 const want=adj.flatMap((row,i)=>row.map(j=>[i+1,G[j+1]].join(',')));
 if(out.size!==want.length||want.some(x=>!out.has(x)))throw Error('induced palette');
 const bin2=n=>n*(n-1)/2;
 let expected=adj.reduce((z,row)=>z+bin2(1+row.length),0);
 for(let i=0;i<a;i++)for(let j=i+1;j<a;j++)expected+=4*bin2(1+adj[i].filter(x=>adj[j].includes(x)).length);
 if(expected!==collisions)throw Error('second-sum count');
 return A.at(-1);
}
let maxHeight=0;
for(let mask=0;mask<512;mask++){
 const adj=Array.from({length:3},(_,i)=>[0,1,2].filter(j=>(mask>>(3*i+j))&1));
 maxHeight=Math.max(maxHeight,gen(3,3,adj));
}

function complete(a,b){
 const grow=m=>{let r=2;while(r*(r-1)/2<m)r++;return sidon(r)};
 const L=grow(a),R=grow(b),M=2*L.at(-1)+1;
 const A=L.flatMap(x=>R.map(y=>x+M*y)).sort((x,y)=>x-y);
 const ds=S=>{let z=[];for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)z.push(S[j]-S[i]);return z};
 const X=ds(L).slice(0,a), Y=ds(R).slice(0,b).map(y=>y*M);
 let sums=new Map(),seen=new Set();
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){let t=A[i]+A[j],p=sums.get(t)||[];p.push([A[i],A[j]]);sums.set(t,p);}
 for(let p of sums.values())if(p.length>1){
   if(p.length!==2)throw Error('B2');
   const s=p.flat().sort((x,y)=>x-y);
   const x=s[1]-s[0],y=s[2]-s[0];
   if(X.includes(x)&&Y.includes(y))seen.add(x+','+y);
 }
 if(seen.size!==a*b)throw Error('complete palette');
 return A.at(-1);
}
for(let a=1;a<=8;a++)for(let b=1;b<=8;b++)complete(a,b);
~~~
