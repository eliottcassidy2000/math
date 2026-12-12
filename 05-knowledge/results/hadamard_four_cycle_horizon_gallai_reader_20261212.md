# Four is the exact indexed cycle horizon for strong tournaments

The full directed-cycle overlap argument can be replaced by a triangle-guided adaptive reader. On every labeled strong tournament, the marks for undirected cycles of lengths 3 and 4 determine every orientation up to simultaneous reversal, regardless of diameter. A mark asks whether the specified cyclic order, in either direction, is coherently directed. A four-set alone is not the same probe.

## Direct decoder

1. The connected components of the triangle hypergraph are the strong components (include isolated vertices). Indeed, every marked triangle lies in one strong component. For an arc x→y in a strong component use a shortest return path y→…→x. If it has length at least two, every three successive vertices on it form a directed triangle: its forward two-step chord would shorten the path. The consecutive triangles connect x to y. The same argument applies on any induced vertex subset.
2. A strong tournament of order ≥4 has a strong single-vertex deletion. For a self-contained argument, grow from a proper strong set S. If some outside vertex has both directions to S, adding it preserves strength. Otherwise write D→S→B, where D and B partition the outside. Strength forces both nonempty and some b→d with b∈B, d∈D. Adding b,d preserves strength. For a maximal proper strong S this forces |S|=n−2 if the one-vertex extension case does not apply. Now remove one vertex from S instead: D'={d}, B'={b}, and the nonempty remaining S still make a strong set of size n−1.
3. Use the triangle bank to find that deletion repeatedly, down to a directed triangle. Choose its orientation (the sole global choice). On reinserting v, let O and I be its out- and in-neighbors among the recovered vertices. Both are nonempty. The old strong tournament has an arc a→b from O to I. Find it by looking for a marked triple through v, so v→a→b→v is now known.
4. For every other old vertex x, ask exactly one bit. If x→b, the triangle v,x,b is marked precisely when v→x. If a→x, the triangle v,a,x is marked precisely when x→v. In the only case neither test applies, b→x→a; the quadrilateral v,a,b,x is marked precisely when x→v. Read the complement of its bit to recover v→x.

Crucially, the last probe may read zero. It is not necessary that the queried arc genuinely belongs to a short cycle in the actual orientation, nor that short positive cycles span the circulation space. With the triangle bank in hand this uses at most binom(n−2,2) adaptively chosen quadrilateral bits. The bound is for this procedure, not an optimal worst-case query claim.

**Sharp horizon.** Replace one vertex of a directed triangle by an inner directed triangle and reverse only the inner triangle. All marked triples agree, but a mark through two internal vertices and the other two quotient vertices distinguishes the two orientations. They are not global converses. On nonstrong tournaments, run the decoder independently in every strong component; the components may then be ordered arbitrarily and independently reversed. If there are k components and s nonsingleton components, each labeled fibre therefore has exactly k! 2^s boards. In particular cycles of length ≥5 do not further refine this fibre.

## Smaller second reader: orient only the ambiguous Gallai nodes

Boussaïri, Ille, Lopez and Thomassé, [The C3-structure of the tournaments](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), Theorem 2 and the corollary on the Gallai partition, show that identical marked triple banks have the same strong-interval hierarchy. Each internal node is either linear (an arbitrary total order of its children) or prime (a fixed indecomposable quotient, up to converse). These choices are independent: the triangle on three vertices in different child blocks sees only their quotient, and a triangle with just two distinct child blocks cannot be cyclic. Recursing proves the literal fibre product. For a strong tournament fix the converse of the root prime quotient. If there are j remaining prime nodes and linear nodes with child counts m_i, there are exactly 2^j times product(m_i!) possibilities after fixing the root phase.

For each child C of the root choose two witness vertices a,b in other children with C→a→b→C. Such a triangle through C exists because the root quotient is strong. For every u,w in C, the cycle u,w,a,b is marked iff u→w. So this single pair of witnesses works for the entire descendant tree of C. One quad bit chooses a phase at each lower prime node; comparison sorting of representatives chooses each linear order, using O(m_i log m_i) quad bits. A binary decision tree needs at least j+log2(product(m_i!)) bits in the worst case. This is a phase reader, not a scan of every indexed quadrilateral.

The upshot for metagraph compression: when the entire triangle profile is fixed, the residual uncertainty is a product of direction bits and linear-order registers, not arbitrary independent arc flips. A quadrilateral using a marked exterior return reads the needed register without changing the underlying triangle profile.

## Exhaustive check of the direct decoder

All 2, 24, 544 and 22,320 strong labeled tournaments of orders 3, 4, 5 and 6 respectively decode up to converse. The test orients the anchor by the decoded child and the marked triple. JavaScript replay below (replace the final text call with console.log in Node).


```js
for(let n=3;n<=6;n++){
let pairs=[],ts=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)ts.push([i,j,k]);
let census=0,maxQ=0;
for(let mask=0;mask<1<<pairs.length;mask++){
const T=Array.from({length:n},()=>Array(n).fill(false));pairs.forEach(([i,j],k)=>{T[i][j]=!!(mask>>k&1);T[j][i]=!T[i][j]});
function cyc([a,b,c]){return T[a][b]===T[b][c]&&T[b][c]===T[c][a]}
function strong(V){let R=new Set([V[0]]);let old;
do{old=R.size;for(const t of ts)if(t.every(x=>V.includes(x))&&t.some(x=>R.has(x))&&cyc(t))for(const x of t)R.add(x)}while(R.size>old);
return R.size===V.length}
let V=Array.from({length:n},(_,i)=>i);if(!strong(V))continue;census++;let list=[],Q=0;
while(V.length>3){let v=V.find(x=>strong(V.filter(y=>x!==y)));if(v===undefined)throw Error();list.push(v);V=V.filter(x=>x!==v)}
const rev=!T[V[0]][V[1]];const A=(a,b)=>T[a][b]!==rev;
const U=Array.from({length:n},()=>[]);
function set(a,b,x){U[a][b]=x;U[b][a]=!x}
for(let a of V)for(let b of V)if(a<b)set(a,b,A(a,b));
while(list.length){const v=list.pop();let aa,bb;for(let a of V)for(let b of V)if(a!==b&&A(v,a)&&A(a,b)&&A(b,v)){aa=a;bb=b}
if(aa===undefined)throw Error();
const a=aa,b=bb;set(v,a,true);set(v,b,false);
for(const x of V){if(x===a||x===b)continue;
if(U[x][b]) set(v,x,cyc([v,x,b]));
else if(U[a][x]) set(v,x,!cyc([v,a,x]));
else{Q++;set(v,x,!(A(v,a)&&A(a,b)&&A(b,x)&&A(x,v)||A(a,v)&&A(b,a)&&A(x,b)&&A(v,x)))}
}V.push(v)}
if(pairs.some(([a,b])=>U[a][b]!==A(a,b)))throw Error('decode');
maxQ=Math.max(maxQ,Q)
}
text({n,census,maxQ})
}
```
