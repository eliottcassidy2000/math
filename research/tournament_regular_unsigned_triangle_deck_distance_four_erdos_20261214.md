# The unsigned triangle deck of regular tournaments has exact distance four

**PROVED at every odd order \(n\ge5\).** Two distinct unsigned cyclic-triangle reports of labeled regular tournaments differ in at least **four** flags. Four is attained at every such order, and the attaining reports give different labeled induced Hamiltonian-path counts. Consequently the full unsigned report of an unknown regular tournament determines all labeled induced path counts despite \(s\) wrong triangle flags and \(e\) known erasures whenever \(2s+e<4\). No uniform guarantee for these outputs is possible when \(2s+e\ge4\). This protects **path counts, not the old arrows**: orientations may differ even at distance zero.

This is a noise question about the original unsigned deck, rather than the [newcomer code for recovering orientations](https://github.com/eliottcassidy2000/abstract-structures/commit/2d16f67092445cd8e880bd870569fdb311b5faff). The [Boussaïri–Ille–Lopez–Thomassé interval reversal theorem](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf) implies that equal decks are connected by module reversals. Reversing every maximal run of module vertices in a path gives a bijection on every labeled induced subset because the outside contacts to a module are uniform. Thus decoding the deck suffices. Conversely a changed triple changes its own path count between one and three, so the two outputs have exactly the same distinguishability threshold.

## Fixed vertex sums force the lower bound

Let \(n=2d+1\) and let every vertex have outdegree d. At a fixed vertex v, the cyclic triangles using v count the arcs from its out-neighbors to its in-neighbors. Each of its d out-neighbors has d outgoing arcs; none of these goes to v, and exactly \(\binom d2\) of them stay within the out-neighbor set. The cyclic-triangle degree at v is therefore \(d(d+1)/2\), independent of the board. Thus all report words have the same vertex-incidence sum vector, and in particular the same weight. Distinct reports have even distance; distance two would remove one labeled triple and insert a different one with the identical vertex-incidence vector, impossible. This uses the integer incidence sums, not an orientation of any one triangle.

## An attaining pair at every odd order

Write \(n=2m+5\), \(h=m+1\). Begin with a regular cyclic tournament on \(2h+1\) temporary vertices \(0,1,\dots,2h\): each vertex wins against its next h labels cyclically. Delete vertex 0. The labels \(1,\ldots,h\) have outdegree \(m+1\) in the remaining board; the labels \(h+1,\ldots,2h\) have outdegree m. Set \(x=h+1\), \(y=h\). For each \(a=2,\dots,h\), reverse the existing arc \(h+a\to a-1\) (its cyclic forward distance was h). The matching leaves two groups:
- \(L=\{h+2,\ldots,2h\}\) now has outdegree \(m-1\) per vertex;
- \(R=\{1,\ldots,h-1\}\) now has outdegree \(m+2\) per vertex.

Add a directed triangle on new labels \(a_0,a_1,a_2\). Give all of L uniform wins against the triangle and all of R uniform losses. Give x wins against \(a_1,a_2\), and y the complementary contacts (a win only against \(a_0\)). The completed tournament is regular of degree \(m+2\): the new triangle vertices each have one internal win, m wins against R, and one win across x,y; the other degrees also sum to \(m+2\).

Reverse just the three arcs of the added triangle. This preserves regularity. The triangle itself stays cyclic; an outside vertex with uniform contacts gives no flag change. Each of x,y has exactly two split-contact pairs in the triangle, and each of those two flags toggles. Thus precisely four distinct flags change. This construction works also at n=5 (\(L,R\) are then empty). At n=1 and n=3 the regular report code has only one word.

## Decoder and erasure witnesses

For one wrong flag with no erasures, sum the reported edges incident to each vertex and subtract the constant degree \(d(d+1)/2\). The discrepancy is \(+1\) or \(-1\) at exactly the three labels of the flipped flag, and zero elsewhere. This identifies the flag and its correction without a tournament search. For at most three erasures and no wrong flag, enumerate the at most eight assignments and use the incidence sums: there is at most one feasible assignment because two distinct equal-incidence reports cannot differ in ≤3 flags. For one wrong flag and one erasure, test both assignments of the erasure and allow one correction of a nonerased flag; once again the distance argument gives uniqueness. Existence follows from the promised input. For the converse at \(2s+e\ge4\), erase up to e of the four differing coordinates of the attaining pair and split the remaining differing flags between the two candidate reports. Both candidates fit the error budget and have different required outputs.

The original binary deck becomes error-correcting only on this constrained regular stratum. It need not do so for arbitrary input tournaments or for the unknown arrow orientation.

~~~js
function boards(m) {
 const h=m+1,n=2*m+5,A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=1;i<=2*h;i++)for(let j=1;j<=2*h;j++)
  if(i!==j)A[i-1][j-1]=+(((j-i+2*h+1)%(2*h+1))<=h);
 function win(i,j){A[i][j]=1;A[j][i]=0;}
 for(let a=2;a<=h;a++)win(a-2,h+a-1);
 const T=[2*h,2*h+1,2*h+2],x=h,y=h-1;
 for(let i=0;i<3;i++){
  win(T[i],T[(i+1)%3]);
  for(let a=h+2;a<=2*h;a++)win(a-1,T[i]);
  for(let a=1;a<h;a++)win(T[i],a-1);
  if(i===0){win(T[i],x);win(y,T[i]);}
  else{win(x,T[i]);win(T[i],y);}
 }
 const B=A.map(r=>r.slice());
 for(const i of T)for(const j of T)if(i!==j)B[i][j]^=1;
 return [A,B];
}
const cyc=(A,i,j,k)=>A[i][j]+A[j][k]+A[k][i]===0||A[i][j]+A[j][k]+A[k][i]===3;
for(let m=0;m<=48;m++){
 const [A,B]=boards(m),n=A.length;
 if([A,B].some(H=>H.some(r=>r.reduce((a,b)=>a+b,0)!==m+2)))throw Error("degree");
 let e=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
  if(cyc(A,i,j,k)!==cyc(B,i,j,k))e++;
 if(e!==4)throw Error([m,e]);
}
~~~
