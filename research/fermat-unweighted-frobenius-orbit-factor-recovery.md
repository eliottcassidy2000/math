# Fermat factors survive the unweighted quotient by Frobenius

The [polarized projective graph](https://github.com/eliottcassidy2000/math/commit/12ea52b0efd984db804bcf505295a90408fd7dd4) recovers all prime powers of N, and the [nonscalar elliptic Frobenius construction](https://github.com/eliottcassidy2000/math/commit/786f33bac3204913882e3545ccff0e9cf99f5f26) distinguishes prime and composite Fermat levels on primitive projective lines. This note removes substantially more data: collapse every Frobenius orbit to an unmarked vertex, forget its size and phase, and record only whether **some** representative pair is adjacent. No loops, parallel edges, or edge weights are kept.

**Result.** At \(N=F_j=2^{2^j}+1\), \(j\ge1\), use Riemann's elliptic Frobenius weights \(2,2^{-1}\) on \(E[N]\). The resulting simple quotient is complete exactly when N is prime. If it is not complete, from the simple graph and the projective period \(m=2^j\) one recovers the full factorization. If there are at least two distinct primes, the period is also recoverable from the simple graph alone. This is a statement about how much structure survives forgetting labels, not a practical primality test or a new Fermat prime.

## The forbidden relative phases

Write \(N=\prod p^{a_p}\). Over each primary ring, Frobenius is diagonal in the two eigenlines and its projective ratio has order m even modulo p: the order of 2 modulo p is \(2m\) because \(2^m=-1\bmod p\). In particular \(p\ge2m+1\). The prime count \(w=\omega(N)\) is less than m, since otherwise \(N\ge(2m+1)^m>2^m+1\). Every nonfixed orbit of the local projective points, and of their CRT product, has length m; for smaller exponents the projective ratio minus 1 is a unit mod p. There are exactly \(F=2^w\) individually fixed projective points in the product.

The Weil graph links two points precisely when their reductions in \(\mathbb P^1(\mathbb F_p)\) differ at every prime. Fix representatives x,y of two distinct Frobenius orbits and compare x with all twists \(T^i y\), \(0\le i<m\). At each p, equal fixed eigenline reductions forbid **every** phase. Distinct fixed reductions or mixed fixed/nonfixed reductions forbid none. If both reductions are nonfixed, equality forbids at most one phase, because the action on those reduced points is free. With \(w<m\) the singleton bans cannot cover the clock. Thus adjacency fails exactly when the two orbit vertices share the same fixed reduction in at least one primary coordinate. Fixed reduction here is not the same as an individually fixed point: a higher-depth line can reduce to an eigenline without being fixed upstairs.

## Recover the lost coordinates from just the simple graph

For each p and each of its two reduced eigenlines, call the set of orbit vertices with that reduction a cylinder \(C_{p,+},C_{p,-}\). The closed non-neighborhood of a vertex with at least one fixed reduced coordinate is the union of the cylinders corresponding to those coordinates. Vertices without such coordinates are universal, with singleton closed non-neighborhood. If \(w\ge2\), each cylinder has more than one vertex, includes vertices fixed in exactly that reduced coordinate, and is not contained in any cylinder of another coordinate. Consequently the cylinders are **exactly** the inclusion-minimal nonsingleton closed non-neighborhoods. Cylinders from the same prime are the uniquely disjoint pairs; any two from different primes intersect. For \(w=1,a_p>1\) the same recovery finds the two larger-than-one cylinders. When \(w=a_p=1\) the two cylinders are singletons and the quotient is complete. These observations prove the completeness claim, even if N were a prime power.

Let c be the number of vertices of the quotient, V the number before quotienting, and \(c_p\) the size of either recovered cylinder at p. Burnside's count uses F fixed points globally and F/2 within a cylinder. The latter contains \(V/(p+1)\) original points (one of \(p+1\) equal reduction classes). Thus
\[
 V=mc-(m-1)F,\qquad
 p+1=\frac{mc-(m-1)F}{mc_p-(m-1)F/2}.
\]
The graph gives \(2w\) cylinders in the noncomplete case. Once the distinct primes have been read, \(N=V/\prod_{p\mid N}(1+1/p)\), recovering the exponents as well. In the complete case knowing m gives \(N=m(c-2)+1\).

If \(w\ge2\), choose two intersecting cylinders from different primes p,q and let \(c_{pq}\) be their intersection size in the quotient. The intersection above the quotient contains \(V/((p+1)(q+1))\) original points, F/4 of them fixed. Put \(\beta=(m-1)F/m\). The three exact counts satisfy
\[
 (c_p-\beta/2)(c_q-\beta/2)=(c-\beta)(c_{pq}-\beta/4).
\]
The quadratic terms cancel, so
\[
 \beta=\frac{c\,c_{pq}-c_p c_q}{c/4+c_{pq}-(c_p+c_q)/2},\qquad
 m=\frac{F}{F-\beta}.
\]
The denominator is \((V/m)(1/2-1/(p+1))(1/2-1/(q+1))>0\). Thus even the clock order is encoded in the unweighted comparison.

For the known composite sixth Fermat number \(F_5=641\cdot6{,}700{,}417\), the constructed isogeny class in Riemann's note has quotient order 134,427,140. The two cylinder sizes are 209,390 and 22, and cylinders from opposite coordinates intersect in one vertex. These integer reads give \(\beta=31/8\), \(m=32\), and decode the two primes. No search for the large graph is needed for those values; they are obtained by the formulas and checked against the known factors.

## Finite replay

The composite miniature controls use arbitrary split local projective ratios of a common order rather than asserting the miniature levels are Fermat numbers. The script constructs the actual simple orbit graphs, compares 84,382 unordered pairs, recovers the cylinders and primes, and for multiple factors recovers m from intersection sizes without supplying m to that computation.

```js
function one(ps,m){
 const pow=(a,n,p)=>{let b=1;for(;n;n--){b=b*a%p;}return b;};
 const local=ps.map(([p,a])=>{
  const n=p**a,g=Array.from({length:n},(_,i)=>i).find(x=>x%p&&pow(x,m,n)===1&&Array.from({length:m-1},(_,j)=>j+1).every(j=>pow(x,j,p)!==1));
  if(!g)throw Error("no ratio");
  const inv=pow(g,m-1,n),next=[],red=[];
  for(let x=0;x<n;x++){next.push(g*x%n);red.push(x%p);}
  for(let x=0;x<n/p;x++){next.push(n+inv*x%(n/p));red.push(p);}
  return {p,a,next,red};
 });
 const base=local.reduce((A,L)=>A.flatMap(v=>L.next.map((_,i)=>[...v,i])),[[]]),seen=new Set,orb=[];
 for(const x of base)if(!seen.has(String(x))){
  const R=[];let y=x;
  do{seen.add(String(y));R.push(y.map((v,i)=>local[i].red[v]));y=y.map((v,i)=>local[i].next[v]);}while(String(y)!==String(x));
  if(R.length!==1&&R.length!==m)throw Error("period");
  orb.push(R);
 }
 const C=orb.length,F=2**ps.length,na=orb.map((a,i)=>new Set([i]));
 let pairs=0;
 for(let x=0;x<C;x++)for(let y=0;y<x;y++){
  const a=orb[x][0],b=orb[y][0];
  const agree=a.some((z,i)=>z===b[i]&&(z===0||z===ps[i][0]));
  const adjacent=orb[y].some(t=>t.every((z,i)=>z!==a[i]));
  if(adjacent===agree)throw Error("wrong simple adjacency");
  if(!adjacent){na[x].add(y);na[y].add(x);}
  pairs++;
 }
 const unique=[...new Map(na.filter(s=>s.size>1).map(s=>[[...s].sort((a,b)=>a-b).join(","),s])).values()];
 const cyl=unique.filter(s=>!unique.some(t=>t.size<s.size&&[...t].every(i=>s.has(i))));
 const V=m*C-(m-1)*F;
 if(cyl.length===0){
  if(ps.length!==1||ps[0][1]!==1||V!==ps[0][0]+1)throw Error("complete");
 }else{
  const ps2=cyl.map(s=>V/(m*s.size-(m-1)*F/2)-1).sort((a,b)=>a-b);
  if(String(ps2)!==String(ps.flatMap(([p])=>[p,p]).sort((a,b)=>a-b)))throw Error("factor decode");
  for(const s of cyl)if(cyl.filter(t=>t!==s&&[...s].every(i=>!t.has(i))).length!==1)throw Error("pairing");
  if(ps.length>1){
   const u=cyl[0],v=cyl.find(v=>v!==u&&[...u].some(i=>v.has(i))),c1=u.size,c2=v.size,c12=[...u].filter(i=>v.has(i)).length;
   const b=4*(C*c12-c1*c2)/(C+4*c12-2*(c1+c2));
   if(F/(F-b)!==m)throw Error("intrinsic order");
  }
 }
 return {pairs,C,cyl:cyl.map(s=>s.size).sort((a,b)=>a-b)};
}
return [
 one([[5,1]],4),one([[5,2]],4),one([[5,1],[13,1]],4),
 one([[5,2],[13,1]],4),one([[5,1],[13,1],[17,1]],4),
 one([[17,1],[41,1]],8)
];
```

Archive cues: [the first-excess Sidon repair class](https://github.com/eliottcassidy2000/math/commit/8a646a896cdd1c15ddb13ef6f3ca7b8a37eb1e53) suggested distinguishing realization from the projection alone; [the signed-overlap clock census](https://github.com/eliottcassidy2000/math/commit/f776dbcf3682c60ecb95245a74db6ae88f7da597) suggested making relative phase the variable before forgetting it; [the coherent semilinear cut test](https://github.com/eliottcassidy2000/math/commit/2dae833a8df849490ceb6d6403a1668f308d04a1) suggested isolating which sign data disappear under the quotient. The elliptic realization is inherited from Riemann's use of [Waterhouse's trace classification](https://www.numdam.org/item/ASENS_1969_4_2_4_521_0/).
