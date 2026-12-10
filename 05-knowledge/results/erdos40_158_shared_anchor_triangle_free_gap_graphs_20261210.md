# A shared anchor realizes every triangle-free gap graph at quartic height

This extends [Gauss’s bipartite star and product constructions](https://github.com/eliottcassidy2000/math/commit/9d347dc1ff215b4a23ea0ed9ed749992949ff1b7) and [Euler’s punctured Sidon grid](https://app.slack.com/archives/C0CR5PHT4LR/p1796905796591229) past bipartiteness. A palette edge between distinct positive d,e means an actual rectangle {x,x+d,x+e,x+d+e}. We put all selected palette rectangles at the same least corner.

**Result.** Every triangle-free simple graph on n named vertices with M edges occurs on an induced gap palette of a B₂[2] set of exactly 1+n+M integers and height O(n⁴). This includes all odd cycles of length at least five and triangle-free graphs of unbounded chromatic number without requiring copies of the palette. For an arbitrary graph the same construction is B₂[3], with the same height and size. A triangle is precisely the obstruction to a B₂[2] realization with all desired edges sharing the same least corner. The earlier arbitrary bipartite lower bound Ω(n⁴/log² n), with total vertex count rescaled by two, therefore applies to the worst case of the triangle-free family as well.

## Construction and sum caps

Take distinct positive g_i from a B₄ set after a large common translation, with original labels in [0,U] and translation 5U+1. A B₄ set of n labels with U=O(n⁴) exists by [the Bose–Chowla construction](https://www.theoryofnumbers.com/melnathanson/pdfs/nath2022-198.pdf#page=4) at a prime-power size between n and 2n. Equal sums of at most four labels determine the multiset: the translation first recovers the number of terms, and equal-length sums of fewer than four can be padded on both sides by a fixed label. Also every individual label difference has magnitude strictly smaller than the least palette label.

Put

    A = {0} ∪ {g_i : all vertices i} ∪ {g_i+g_j : ij is an edge}.

A target sum of two elements of A either has at most one representation or falls into one of three forms:

- Two distinct labels: two singleton summands, or the zero summand and their edge. It is doubled precisely on a graph edge.
- Three distinct labels: choose the singleton and require the other two labels to be an edge. Two representations correspond to a two-edge path, and three correspond to a triangle.
- Four distinct labels: choose a perfect matching on those labels using graph edges, at most three. Three matchings occur exactly on a K₄.

Repeated labels in three or four terms never produce multiple unordered representations: a double copy of a vertex must be distributed among summands, and there is only one way up to swapping the summands. In the four-term case, if a vertex occurs at least three times no representation is possible. This proves cap three, and cap two exactly without triangles.

The desired marked rectangles are 0,g_i,g_j,g_i+g_j. Two different representations of a three-label target share a rectangle having one gap equal to a difference of individual labels, strictly below the palette. For four labels, the two matchings share no edge; on comparing their summands every difference that joins one matching to the other is a difference of individual labels. In the sorted rectangle the minimum and either middle point are from different matchings, so no four-label collision supplies two palette gaps. Hence there are no unwanted marked edges.

More generally, any three desired edges on distinct labels d,e,f at a common least corner x force three distinct unordered representations of 2x+d+e+f, pairing each singleton x+d, x+e, or x+f with the opposite edge point. Positivity makes swapping unable to identify any two of those pairs. Thus this particular obstruction to cap two does not depend on the B₄ encoding.

## All double and triple sums

Write W=Σ_v binom(deg(v),2), T for the triangle count, C for the unoriented four-cycle count (chords allowed), and K for the K₄ count. The number of sums with exactly two unordered representations is

    M + W − 3T + C − 3K,

and the number with exactly three is T+K. For triangle-free graphs the two-sum formula is M+W+C. The triangle and K₄ corrections remove the three wedge or matching-pair choices giving the *same* triple sum, rather than counting them as three double sums. In Euler’s augmented bipartite grid, the C₄s of the augmented cell graph also enumerate M+W+C: they have both anchors, just one of the anchors, or neither. Thus two different constructions give the same incidental-collision census on the overlapping bipartite class.

This is a finite pattern and scale result; it does not resolve Erdős #40 or #158 or prove a shared-origin result for graphs containing triangles.

## Exact replay

The small replay uses base-five labels to isolate multisets directly; polynomial height in general comes from the B₄ construction above. It checks all 1024 labeled simple graphs on five vertices, 388 of them triangle-free.

~~~js
let nt=0;
for(let mask=0;mask<1024;mask++){
 const n=5,edges=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const E=edges.filter((_,i)=>(mask>>i)&1);
 const has=(i,j)=>E.some(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
 const L=Array.from({length:n},(_,i)=>5**n+5**i);
 const A=[0,...L,...E.map(([i,j])=>L[i]+L[j])].sort((a,b)=>a-b);
 const marks=new Map(L.map((d,i)=>[d,i])), sums=new Map(), done=new Set();
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
   let s=A[i]+A[j],R=sums.get(s)||[];
   R.push([A[i],A[j]]);sums.set(s,R);
   if(R.length>3)throw Error('cap 3');
 }
 let doubles=0,triples=0;
 for(const R of sums.values()){
   doubles+=Number(R.length===2);triples+=Number(R.length===3);
   for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++){
     const Z=[...R[i],...R[j]].sort((a,b)=>a-b),d=marks.get(Z[1]-Z[0]),e=marks.get(Z[2]-Z[0]);
     if(d!==undefined&&e!==undefined)done.add([Math.min(d,e),Math.max(d,e)].join(','));
   }
 }
 let T=0,K=0,C=0,W=0;
 for(let i=0;i<n;i++){const d=E.filter(x=>x.includes(i)).length;W+=d*(d-1)/2;}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
   if(has(i,j)&&has(j,k)&&has(i,k))T++;
   for(let l=k+1;l<n;l++){
     const m=Number(has(i,j)&&has(k,l))+Number(has(i,k)&&has(j,l))+Number(has(i,l)&&has(j,k));
     C+=m*(m-1)/2;K+=Number(m===3);
   }
 }
 if(doubles!==E.length+W-3*T+C-3*K||triples!==T+K)throw Error('center counts');
 if(done.size!==E.length||E.some(x=>!done.has(String(x))))throw Error('induced palette');
 if(T===0)nt++;
}
console.log("1024 graphs, including "+nt+" triangle-free graphs");
~~~
