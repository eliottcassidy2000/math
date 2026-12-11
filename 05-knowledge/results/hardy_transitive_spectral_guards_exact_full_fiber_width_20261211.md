# Exact width of full cyclotomic sign fibers at every odd part

For the marked all-plus pair of full spectra on an odd transitive parent, write n+1=Lm with m odd and L≥2 a power of two. Put w=ω(m), the number of distinct primes dividing m. The full fiber of 2^τ(m) physical binary attachments exists **if and only if L≥2w**. Thus for w≥1 the least dyadic multiplier is 2^ceil(log₂(2w)). For m=1 a full pair already exists at L=2. In the stated range the optimum exact adaptive guard cost is τ(m), or τ(m)−1 beyond the center.

[Heraclitus](https://github.com/eliottcassidy2000/math/commit/013553838488bf388ce1017703b289f2c488fef6) proved the necessary bound at all widths and sharpness for two and three primes. The missing step is not more local CRT tags: it is reusing a tag's *predecessor instruction* instead of encoding the entire active-prime subset at its largest prime.

## Reconstruct the active subset from predecessor tags

Order the odd primes p₁<...<p_w. For a divisor a of m, call each nonzero prime exponent active and let S be that index set. Retain the [tagged flat filters](https://github.com/eliottcassidy2000/math/commit/013553838488bf388ce1017703b289f2c488fef6): at active prime p_j, a choice h∈{1,...,(p_j−1)/2} marks the unordered pair ±h at its first nonzero local digit. Distinct choices of (valuation,tag) have disjoint coefficient supports. At inactive primes use the order-one filter.

For j∈S set

    tag_S(j) = 1 + max({i∈S : i<j} ∪ {0}).

There are only j possible tags, and p_j≥2j+1 so every tag exists. Assign the nonempty subsets with largest active prime p_j to physical paired residue block ±(j−1), except that the singleton group at j=1 uses class 0. The trivial divisor uses the center class. These blocks are available for L≥2w.

Suppose different active subsets S,T share their largest index j and hence their block. Starting from j, follow the descending list of active indices. At the first divergence they still share the current index but have different predecessors there. Their tags at this common prime differ, so their local supports and hence their tensor supports are disjoint. If the active subset is the same but the divisor is different, one of the nonzero valuations differs and supplies the disjointness instead. This certifies all pairs of field directions with just w blocks, including class 0. Within the ordinary paired blocks put the flat filter and its negative star on the two respective rails. The center has the full order-one filter and occupies another block. Thus every direction is antistar, has physical coefficients 0,±1, misses the constant site, and is disjoint from all the others. Orthogonality of distinct cyclotomic field components gives zero cross-products. Complete the unused reciprocal pairs by a fixed star-symmetric sign word. All independent signs now give identical trace and norm and different binary attachments.

The earlier lower bound is independent of this construction: a full physical cube forces disjoint directions, the order-one direction owns the center class, and directions of any two different elementary prime orders cannot share a paired residue class by CRT. This gives L/2≥w. Below threshold the exact adaptive guard depth remains a separate question; [partial-fiber loss at L=2](hardy_transitive_full_spectrum_low_width_fiber_obstruction_20261211.md) is not by itself a better decision-tree bound.

## Exact replay

This adapts Heraclitus' integral negacyclic replay to predecessor tags. In particular it checks sixteen disjoint directions for m=3·5·7·11 at L=8 (previous largest-prime-only tagging bound did not reach this case). Arbitrary exponents are covered by the proof.

~~~js
function verify(P,L){
 const m=P.reduce((a,[p,k])=>a*p**k,1),N=L*m;
 const inv=(a,n)=>{for(let i=1;i<n;i++)if(a*i%n===1)return i;throw Error("inv")};
 const E=P.map(([p,k])=>{const t=p**k;return (m/t)*inv(m/t%t,t);});
 const put=(A,e,c)=>{e=((e%(2*N))+2*N)%(2*N);if(e>=N){e-=N;c=-c;}A[e]+=c;};
 const star=A=>{const B=Array(N).fill(0);for(let i=0;i<N;i++)if(A[i])put(B,-i,A[i]);return B;};
 let tuples=[[]];for(const [p,k] of P)tuples=tuples.flatMap(a=>Array.from({length:k+1},(_,i)=>a.concat(i)));
 const all=[];
 for(const t of tuples){
  const j=t.findLastIndex(x=>x>0),r=j<0?N/2:j;
  if(j>0&&!(r>0&&r<L/2))throw Error([P,L,t,r]);
  const tags=t.map((_,i)=>2+t.slice(0,i).findLastIndex(x=>x>0));
  let terms=[[0,1]];
  for(let z=0;z<P.length;z++){
   const [p,k]=P[z], a=t[z],l=[];
   if(a===0){for(let i=0;i<p**k;i++)l.push([i,1]);}
   else for(let i=0;i<p**(k-a);i++)for(const s of [-1,1])
     l.push([i*p**a+s*p**(a-1)*tags[z],s]);
   terms=terms.flatMap(([u,c])=>l.map(([v,d])=>[((u+E[z]*v)%m+m)%m,c*d]));
  }
  const B=Array(N).fill(0);for(const [e,c] of terms)put(B,r+L*e,e%2?-c:c);
  if(j>0){const Z=star(B);for(let i=0;i<N;i++)B[i]-=Z[i];}
  if(B[0]||B.some((v,i)=>Math.abs(v)>1)||star(B).some((v,i)=>v!==-B[i]))throw Error("sign");
  all.push(B);
 }
 if(all[0][N/2]!==1||all.slice(1).some(B=>B[N/2]))throw Error("center");
 const A=all.map(B=>B.flatMap((b,i)=>b?[[i,b]]:[]));
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++){
   const C=Array(N).fill(0);
   for(const [u,b] of A[i]){
    if(all[j][u])throw Error("overlap");
    for(const [v,d] of A[j])put(C,u+v,b*d);
   }
   if(C.some(Boolean))throw Error("cross term");
 }
 return {m,L,directions:A.length};
}
return [verify([[3,1]],2),verify([[3,2],[5,2]],4),verify([[3,1],[5,1],[7,1]],8),verify([[3,1],[5,1],[7,1],[11,1]],8)];
~~~
