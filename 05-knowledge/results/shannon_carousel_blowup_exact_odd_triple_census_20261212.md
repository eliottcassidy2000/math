# Exact odd-triple probe census for carousel blowups

[Euler's forbidden-four-set repair bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797034191619099) is sharp in the forbidden-four-set count \(D\); it gives a quadratic lower bound on the detection probability of a random marked triple. The same sharpness family does **not** show quadratic dependence on edit distance for that probe. Its odd-triple detection count is exactly computable, and yields a linear law instead.

Replace every vertex of an odd carousel of order \(a\ge3\) by the same odd carousel of order \(s\ge3\). Put \(n=as\), \(h=(s-1)/2\), and let \(B\) be the number of triples on which common-predecessor minus common-successor imbalance is odd. Then
\[
 B=as(n-s)\lceil h/2\rceil,\qquad
 D=a\,\frac{s(s^2-1)}{24}(n-s).
\]
The unnormalized edit distance to a carousel is \(\Theta(ns)\), so \(B/n^3\) is of the same order as normalized edit distance in this family, not its square. The exact probability for a uniformly sampled triple to give an odd cubic coefficient is \(B/\binom n3\).

## Classify the marked triple by its block support

Every block has equal in- and outdegree \(h\). With one vertex in each of three distinct blocks, the outside-block parts of the predecessor and successor counts match by the outer carousel condition. Among the marked blocks, if their orientations form a directed triangle neither count gains anything. If they form a transitive triple, its top block contributes \(h\) predecessors, its bottom block \(h\) successors, and its middle block contributes neither. So the imbalance is zero. For a triple contained in one block the inner carousel condition gives zero, and the outside blocks cancel by regularity of the outer carousel.

The only remaining case has two vertices in one block \(U\) and a third vertex in another, \(V\). The completely external blocks again cancel: common predecessor minus successor counts for the pair \(U,V\) are equal in the regular outer tournament. Suppose \(U\to V\). The two vertices in \(U\), at shorter cyclic distance \(d\in\{1,\ldots,h\}\), have exactly \(h-d\) common predecessors in \(U\) (intersection of their two length-\(h\) cyclic predecessor intervals). The single vertex in \(V\) has \(h\) successors there. So the imbalance is \(-d\); for \(V\to U\), the same interval calculation gives \(+d\). Each block has \(s\) unordered pairs at each distance. Exactly \(\lceil h/2\rceil\) distances are odd, and the other vertex is free among the \(n-s\) exterior vertices, proving the formula for \(B\).

A directed triangle with a common source or sink on a four-set must consist of a triangle wholly in one block and a fourth vertex outside: a triangle straddling just two blocks cannot be directed, and a triangle in three blocks has no source or sink, either within one of those blocks or from an exterior block by outer local transitivity. The regular inner tournament has \(s(s^2-1)/24\) directed triangles. This proves the formula for \(D\) and gives \(B/D=24\lceil h/2\rceil/(s^2-1)\). Every edge is in at most \(sn\) forbidden four-sets (even fewer for a cross edge), so any repair needs at least \(D/(sn)=\Omega(ns)\) flips. Euler's bound \(O(\sqrt D)\) gives the matching upper bound.

## Exact small replay

~~~js
function check(a,s){
 const n=a*s,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  const b=(i/s)|0,c=(j/s)|0;
  if(b!==c)return Number((c-b+a)%a<=(a-1)/2);
  const d=(j-i+s)%s;return Number(d>0&&d<=(s-1)/2);
 }));
 let B=0,D=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
  let b=0,t=A[i][j]===A[j][k]&&A[j][k]===A[k][i];
  for(let v=0;v<n;v++)if(v!==i&&v!==j&&v!==k){
   const u=A[v][i]+A[v][j]+A[v][k];b+=+(u===3)-+(u===0);
   if(t&&(u===3||u===0))D++;
  }
  B+=Math.abs(b)%2;
 }
 const actual=[B,D],expected=[a*s*(n-s)*Math.ceil((s-1)/4),a*s*(s*s-1)*(n-s)/24];
 if(String(actual)!==String(expected))throw Error(JSON.stringify({a,s,actual,expected}));
}
for(const a of [3,5,7])for(const s of [3,5,7,9])check(a,s);
~~~
