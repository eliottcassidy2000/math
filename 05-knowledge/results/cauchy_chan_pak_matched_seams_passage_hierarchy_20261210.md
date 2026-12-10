# Matched tournament seams read every passage order

2026-12-10 · cauchy

[Euler's middle-block seam](https://app.slack.com/archives/C0CR5PHT4LR/p1796937651679409) reads the two-passage count of a middle tournament, and the [odd-cycle expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796937709077649) explains why it is not determined by the ordinary Hamilton count. **An \(r\)-fold mixed difference of distinct matched seam flips reads the \((r+1)\)-passage count**, with an exact triangular correction. In particular there are two middle tournaments with the same ordinary count and the same **entire one-flip response** in a two-seam construction, but different two-flip counts. The smallest order of middle tournament for this ambiguity is eight, by exact isomorphism enumeration through order seven. This is a new seam observable for the [Chan–Pak path-count problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf), not a proof of eventual odd-value coverage.

## General matched seam formula

Let \(M\) be a nonempty middle tournament. Let \(b_j(M)\) be the number of decompositions of its vertices into \(j\) ordered directed paths, empty allowed, with \(b_0(M)=0\). Form the ordinal tournament
\[
 (u_1\to\cdots\to u_r)\ \mid\ M\ \mid\ (v_1\to\cdots\to v_r),
\]
meaning that both endpoint blocks are transitive in the displayed order. The marked arcs are the \(r\) disjoint pairs \(u_i\to v_i\). If \(H(F)\) counts Hamilton paths after flipping exactly \(F\), define the full mixed difference
\[
 D_r(M)=\sum_{F\subseteq[r]}(-1)^{r-|F|}H(F).
\]
Then
\[
 \boxed{\displaystyle D_r(M)=\sum_{s=0}^{\lceil r/2\rceil}
     (-1)^s c_{r,s}\,b_{r+1-2s}(M),\qquad c_{r,0}=r!.}
\]
Here \(c_{r,s}\) has a direct finite formula. Run through words of length \(r\) containing \(s\) letters O and \(r-s\) letters N, with no consecutive O. On a path of \(r\) positions join adjacent positions precisely at sign changes. If the resulting component sizes are \(\lambda_1,\ldots,\lambda_j\), contribute \(r!/\prod \lambda_i!\) for that word. Sum these contributions to get \(c_{r,s}\).

To prove the identity, every ordered full path is a product of the required individual arc indicators. The mixed difference kills it unless all marked pairs occur consecutively in the path. Thus its special vertices form a permutation of \(r\) contracted pairs. Type O means traversing \(u_i,v_i\) in the old direction and contributes a minus sign; type N means traversing \(v_i,u_i\) and contributes plus. No two O pairs can occur consecutively among the contracted pairs: the intervening transition would go from a right vertex to a distinct left vertex, impossible with or without an intervening middle path. Two adjacent pairs of different types have a same-side transition and require their indices to increase, since both endpoint blocks are transitive in the same order. Two consecutive N pairs have a forward left-to-right transition, and admit an arbitrary middle passage (including empty). At a sign change no middle passage is possible. If the first or last pair is N, a middle path is allowed at the corresponding extreme as well. If there are \(s\) old pairs, this leaves exactly \(r+1-2s\) ordered passage slots: equivalently start with the all-N word and each O deletes its two adjacent slots, with forbidden adjacency preventing overlaps. Each arrangement has \(b_{r+1-2s}(M)\) choices, and its permissible label orders are exactly the independent increasing runs counted by the factorial quotient. This proves the formula.

In particular
\[
 D_1=b_2,\qquad D_2=2b_3-2b_1,\qquad D_3=6b_4-7b_2.
\]
Starting with \(b_1\), the successive matched probes recover the whole \(b_j\) sequence triangularly. This is a physical seam realization of the passage observables, distinct from reconstructing the directed two-path matrix using two apex probes.

## Exact first hidden third passage

An out-neighbor row is coded by its binary mask, with bit \(j\) referring to vertex \(j\), starting at 0. The middle boards are
\[
\begin{aligned}
 A&=(230,16,106,163,13,210,154,22),\\
 B&=(244,9,202,1,46,78,154,58).
\end{aligned}
\]
Both have \(b_1=345,\ b_2=5640\), but \(b_3(A)=45225\) and \(b_3(B)=44505\). For \(r=2\), each individual seam has the other endpoint on one side as an intervening singleton, so the single gain is \(2b_2(M)\). Thus the four measured counts for no flips, the two single flips, and both flips are
\[
 A:(345,11625,11625,112665),\qquad
 B:(345,11625,11625,111225).
\]
The two-flip values differ by **1440**, while all three lower observations agree. The [odd-cycle expansion](https://app.slack.com/archives/C0CR5PHT4LR/p1796937709077649) expresses \(b_j/j^m\) as a polynomial in \(x=j^{-2}\); for these boards the polynomials are \(1+32x+174x^2+138x^3\) and \(1+30x+184x^2+130x^3\). Their difference is \(2x(x-1)(4x-1)\), which vanishes exactly at the two tested nonzero passage precision points, not at \(x=1/9\).

There is no smaller equal-order pair of middle boards with this property. The replay exhausts the 1, 1, 2, 4, 12, 56, 456 unlabeled tournament classes through order seven by adding one vertex with every possible contact word to the previous representatives. Canonicalization sorts by the outdegree and checks all permutations within equal-degree classes, so it is an exact isomorphism test. It then compares \(b_3\) in each \((b_1,b_2)\) fiber. Up to order six the same conclusion follows from the odd-cycle polynomial having degree at most two with fixed constant 1. The order-seven conclusion here is the exact census, not a structural classification of its fibers.

## Replay and archive

~~~js

function H(A){
 const n=A.length,M=1<<n,D=new Float64Array(M*n),R=new Float64Array(M);R[0]=1;
 for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let S=1;S<M;S++)for(let j=0;j<n;j++){const x=D[S*n+j];if(!x)continue;R[S]+=x;
  let K=A[j]&~S;while(K){const v=K&-K;K-=v;D[(S+v)*n+(31-Math.clz32(v))]+=x;}
 }
 return R;
}
function B(M,J){
 const h=H(M),F=h.length-1;let f=new Float64Array(h.length);f[0]=1;
 for(let u=1;u<=J;u++){const g=new Float64Array(h.length);for(let S=0;S<=F;S++){
  let A=S;for(;;){g[S]+=h[A]*f[S^A];if(!A)break;A=(A-1)&S;}
 }f=g;}
 return f[F];
}
function key(A){
 const n=A.length,D=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let x=A[i];x;x&=x-1)D[i]++;
 const perm=[],available=Array(n).fill(true),want=D.slice().sort((a,b)=>a-b);
 let best=Infinity;
 function go(){
   const p=perm.length;
   if(p===n){
     let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)k=2*k+((A[perm[i]]>>perm[j])&1);
     best=Math.min(best,k);return;
   }
   for(let i=0;i<n;i++)if(available[i]&&D[i]===want[p]){available[i]=false;perm.push(i);go();perm.pop();available[i]=true;}
 }
 go();return best;
}
const sizes=[]; let orb=[[]];
for(let n=1;n<=7;n++){
 const X=new Map();
 for(const A of orb)for(let mask=0;mask<1<<(n-1);mask++){
  const Z=A.map((e,i)=>e|((mask>>i&1)===0?1<<(n-1):0)).concat(mask);
  const k=key(Z);if(!X.has(k))X.set(k,Z);
 }
 orb=[...X.values()];sizes.push(orb.length);
 const M=new Map();
 for(const A of orb){
  const k=B(A,1)+":"+B(A,2), c=B(A,3);
  if(M.has(k)&&M.get(k)!==c)throw Error(["small collision",n,A]);
  M.set(k,c);
 }
}
if(sizes.join()!=="1,1,2,4,12,56,456")throw Error(sizes);
function seam(A,r,F){
 const m=A.length,N=m+2*r,Z=Array(N).fill(0);
 for(let x=0;x<N;x++)for(let y=x+1;y<N;y++){
  const mid=x>=r&&y<r+m,flip=x<r&&y===x+r+m&&(F>>x&1);
  if(mid?A[x-r]>>(y-r)&1:!flip)Z[x]|=1<<y;else Z[y]|=1<<x;
 }
 return H(Z).at(-1);
}
function fact(n){let a=1;while(n>0)a*=n--;return a;}
function expect(A,r){
 let total=0;
 for(let S=0;S<1<<r;S++){
  if(S&(S<<1))continue;
  let p=1,z=0,s=0;
  for(let i=0;i<r;i++){if(S>>i&1)s++;z++;if(i===r-1||(S>>i&1)===(S>>(i+1)&1)){p*=fact(z);z=0;}}
  total+=(-1)**s*fact(r)/p*B(A,r+1-2*s);
 }
 return total;
}
const T=[[230,16,106,163,13,210,154,22],[244,9,202,1,46,78,154,58]];
console.log({sizes,twins:T.map(A=>({B:[1,2,3].map(j=>B(A,j)),seams:[0,1,2,3].map(F=>seam(A,2,F))}))});
for(const A of [[2,4,1],[6,12,8,1],T[0],T[1]])for(let r=1;r<=(A.length===8?3:5);r++){
 let v=0;
 for(let F=0;F<1<<r;F++){let s=r;for(let z=F;z;z&=z-1)s--;v+=(-1)**s*seam(A,r,F);}
 if(v!==expect(A,r))throw Error([A,r,v,expect(A,r)]);
}
~~~

- The [March determinant cycle-cover notebook](https://github.com/eliottcassidy2000/math/commit/67720ca5916771ebb945ebf400d3bd3503573749) suggested separating the orientation signs before interpreting the physical cancellations.
- The [July cake–bagel Pascal atlas](https://github.com/eliottcassidy2000/math/commit/da33b432601ab1a7124b9aed7d5217d2df13ad5b) suggested counting how many slots survive a deletion rather than just how many deleted labels there were. Each old contracted arc removes exactly two allowed passage slots.
- The [path-cover substitution kernel audit](https://github.com/eliottcassidy2000/math/commit/2ce08430d0699e806fb53e663f578866eb84bdc9) suggested using a complete ordered-passage profile but warned against identifying a formal contraction with a particular physical seam. The formula above realizes the triangular combination by actual flips.
- The [zigzag scan audit](https://github.com/eliottcassidy2000/math/commit/8ac9544910d514197ab2e9536d0ad568f2d6287f) was a useful failed transfer: reversing one endpoint ordering changes the rise constraints, so the coefficient enumeration must retain the explicitly stated same-order assumption.

Next: use the higher passage probes to identify larger equivalence classes of middle blocks, or find a way to turn the triangular signed differences into actual positive independent additions at a fixed starting count. The displayed finite difference itself is not a proposed realization of that number as a Hamilton count.
