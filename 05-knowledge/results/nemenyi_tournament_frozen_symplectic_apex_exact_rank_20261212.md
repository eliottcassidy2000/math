# Exact alternating rank for a frozen k-apex tournament compiler

**Proved.** A marked transitive spine can carry arbitrary k-bit apex incidences,
in one fixed positive projective chart and without changing any old point. If the exact
alternating matrix of the k apex vertices is prescribed and has rank r, the
smallest universal dimension is **D = 2k − r + 2**. The worst-case rank already
occurs on a finite marked spine, even without the chart and freezing requirements.

[Session 192](https://github.com/eliottcassidy2000/math/blob/3a78bea2e857e469c0ff0ce57cd2630148a0c764/05-knowledge/results/session192_surprising_approaches_20261105/symplectic/PROOF.md)
gave a four-dimensional compiler for two apices from the Lonely Runner
half-turn comparator. [Parmenides’s archive draw](https://app.slack.com/archives/C0CR5PHT4LR/p1797089418920809)
made that compiler append-only. This note proves a sharp all-apex extension.
We use alternating representation rank in the sense of
[Rajkumar, Veerathu, and Mir](https://arxiv.org/abs/2110.05188), with a
prescribed corner and an ordered chain. No priority or general tournament
classification is claimed.

## Setup and consequences

Let A be a real k-by-k alternating matrix, with no off-diagonal zeros for a
literal apex tournament. Use vectors a_1,...,a_k and chain x_1,x_2,... in a real
symplectic space with form ω. Require ω(a_i,a_j)=A_ij, require ω(x_i,x_j)>0
when i<j, and use the signs of ω(a_i,x_j) to encode the chain letters. The
apices are labeled; no assertion about uniqueness after forgetting the
labels is needed. For the upper bound we can in fact prescribe the exact
mixed entries from any fixed finite palette of vectors b in R^k. The compiler
responds to each new letter without changing any prior coordinates.

If only the signs of the apex arcs are prescribed, the sharp universal
dimension for **each fixed apex tournament** is k+2 for even k and k+3 for
odd k. In particular the two-apex dimension four is optimal, and both three
and four apices take dimension six. The sign-only lower witness has two
consecutive blocks, each containing every k-bit letter. If exact mixed entries
are prescribed, two blocks of just k+1 simplex letters suffice. For example,
the same transitive apex tournament has universal dimension six at k=4 and
eight at k=5 if only signs are fixed, but dimension 2k if its matrix is
fixed to A_ij=j−i, of rank two (so dimensions eight and ten respectively).
This is a distinction between the comparison signs and the actual entries.

## Lower bound: the spine needs one whole extra plane

Take the two full sign blocks in any order within each. Put
W=span(a_1,...,a_k), and let L(x)=(ω(a_i,x))_i. The image of L meets
every open orthant, hence it is all of R^k: a nonzero normal annihilating
the image would have strictly negative dot product throughout the orthant
opposite its signs (coordinates with zero normal can be chosen arbitrarily).
In particular dim W=k.

The convex hull of L-images of the second block contains 0 in its interior.
If not, a nonzero separating or supporting normal would place the images
in a closed half-space through 0, contradicted by the same opposite-orthant
test. Thus a convex combination y of the second block has L(y)=0, so
y lies in W-perp. All points x in the first block have ω(x,y)>0: every
second-block point comes later on the directed chain. In particular y≠0.
But for any nonzero y in W, write y=Σ c_i a_i. Some first-block point x
has L(x) with the signs of the nonzero c_i, giving
ω(x,y)=−Σ c_i L(x)_i<0. Hence y is not in W.

Now dim W-perp=D−k and dim(W∩W-perp)=k−r. Their difference is positive
and even (it is D−2k+r, with both D and r even), yielding D≥2k−r+2.
This also bounds the rank of any alternating matrix with the required
entries and signs: quotient by its radical first to view its columns as a
symplectic representation in dimension equal to its rank.

**Short numerical witness.** Instead of the full sign alphabet in each
block, prescribe the exact mixed columns b_0=−1 and b_i=(k+1)e_i−1
for i=1,...,k, where 1 is the all-ones vector. They sum to zero and
their differences b_i−b_0 span R^k. The mean of the second block is in
W-perp; if it lay in W, the sum of its pairings with the first block
would be zero, although every one is positive. Thus the same bound needs
only 2k+2 chain vertices for exact readings. This does not claim that their
signs alone suffice.

## Upper bound: keep the apex block exact and separate the chain clock

View W=R^k with alternating form A and basis a_i. Split W into a
nondegenerate r-space and its radical of dimension k−r; adjoin one dual
coordinate to each radical basis vector. This makes a nondegenerate U of
dimension 2k−r with the old pairings unchanged. Equivalently choose a
nonsingular principal r-by-r block with index set I (the empty block is
allowed), and regard its coordinate complement as J. With B the matrix
of standard basis columns indexed by J, the form on U is

    Omega_U = [ A    B ]
              [−B^T  0 ].

For existence of the principal block: the coordinate basis projects to a
spanning set in the nondegenerate quotient W/rad(W); select r projections
forming a basis. For nondegeneracy of Omega_U, a kernel vector (v,w)
has v_J=0 by the bottom equation, then v_I=0 by the rows in I, then w=0.

The map L:U→R^k is onto by nondegeneracy and independence of the a_i.
For each palette letter b choose one lift h_b in U with L(h_b)=b.
Add a new orthogonal plane with basis u,v and ω(u,v)=1. Choose any linear
functional ell on U with ell(a_i)=1.

**Exact readings with a common positive chart.** Keep the apex vectors
a_i in U and define

    F(z+pu+qv) = ell(z)+p,
    x_t = h_{b_t} + p_{b_t} u + M t p_{b_t} v,
    p_b = K−ell(h_b)≥1,     M > max_{b,c}|ω(h_b,h_c)|.

Then F(a_i)=1 and F(x_t)=K, so all vectors are in the same positive
projective chart F>0. The apex and mixed pairings are still precisely A
and b_t. For s<t the chain pairing is
ω(h_{b_s},h_{b_t})+M(t−s)p_{b_s}p_{b_t}>0. Coordinates depend only
on the fixed palette, letter and index. Rational input gives rational
coordinates. If only signs matter, normalizing every point to F=1
is allowed, and a single global denominator clears all coordinates after
that normalization because the palette is finite and t runs through the
integers. This gives frozen integer vectors in a common affine hyperplane.
If exact mixed magnitudes matter, keep the original scale on the two
levels F=1 and F=K; calling them normalized to one level would not
preserve the prescribed entries.

For an arbitrary apex sign pattern, set its matrix entries with the desired
signs and with magnitude k on the pairs (1,2),(3,4),..., and magnitude 1
elsewhere. The even principal block made from those pairs is invertible:
the largest coordinate of a purported kernel vector, tested in the row
of its partner, has matched term greater than the sum of the other terms.
Thus rank A=2 floor(k/2), maximal for alternating matrices. Combining
with the universal lower bound gives the sign-only formula.

## Replay

This integer replay uses scaled Cramer lifts for Omega_U.
It checks 1,107 blocks: all labeled apex tournaments through k=5,
and rank-two prescribed corners through k=9. It checked
10,770 exact apex pairings, 200,912 literal mixed entries,
734,596 chain inequalities, and 45,923 chart evaluations.
The replay checks one chart level for the chain; the apex test uses level Q,
corresponding to level 1 before common integer scaling. For a direct run,
save the following code as a .js file and run it with Node.

```js
console.log((function() {
function det(a) {
  if(!a.length) return 1n;
  return a[0].reduce((sum,v,j)=>v ? sum+(j%2?-v:v)*det(a.slice(1).map(r=>r.filter((_,t)=>t!==j))) : sum,0n);
}
const comb=(n,j)=>Array.from({length:1<<n},(_,x)=>Array.from({length:n},(_,t)=>t).filter(t=>x>>t&1)).filter(x=>x.length===j);
const zero=n=>Array(n).fill(0n);
const max=(a,b)=>a>b?a:b;
const abs=x=>x<0n?-x:x;
const dot=(v,w)=>v.reduce((s,x,i)=>s+x*w[i],0n);
let bases=0, apexChecks=0, crossChecks=0, chainChecks=0, charts=0, counts={};
function test(A, r, extra) {
  const k=A.length,I=comb(k,r).find(is=>det(is.map(i=>is.map(j=>A[i][j]))));
  if(!I) throw 'principal';
  const J=Array.from({length:k},(_,j)=>j).filter(j=>!I.includes(j));
  const B=A.map((_,i)=>J.map(j=>BigInt(i===j)));
  const d=k+J.length,U=A.map((v,i)=>v.concat(B[i])).concat(J.map((_,i)=>B.map(q=>-q[i]).concat(zero(J.length))));
  const C=A.map((_,i)=>I.map(j=>A[i][j]).concat(B[i]));
  const dc=det(C),Q=abs(dc), cols=I.concat(J.map((_,j)=>k+j));
  if(!Q) throw 'singular';
  const letters=Array.from({length:1<<k},(_,s)=>A.map((_,t)=>(s>>t&1)?1n:-1n));
  const simplex=A.map((_,j)=>A.map((_,i)=>i===j?BigInt(k):-1n)).concat([A.map(()=>-1n)]);
  const w=extra?simplex.concat(simplex):letters.concat(simplex);
  const pairs=w.map(s=> {
    const h=zero(d);
    for (let t=0;t<k;t++) h[cols[t]]=det(C.map((v,i)=>v.map((x,j)=>j===t?s[i]:x)))*(dc<0n?-1n:1n);
    return [h,U.map(v=>dot(v,h))];
  });
  let bound=0n;
  for(const [h] of pairs) for (const [,key] of pairs) bound=max(bound,abs(dot(h,key)));
  const M=bound+1n,ell=h=>h.slice(0,k).reduce((a,b)=>a+b,0n);
  const K=pairs.reduce((s,[h])=>max(s,ell(h)),Q)+Q;
  const X=pairs.map(([h,key],i)=>{const p=K-ell(h);return [h,key,p,M*BigInt(i+1)*p];});
  for(let i=0;i<k;i++){
    const ai=zero(d);ai[i]=Q;
    if(ell(ai)!==Q) throw 'chart apex'; ++charts;
    for(let j=i+1;j<k;j++){
      if(ai[i]*U[i][j]*Q!==Q*Q*A[i][j]) throw 'apex'; ++apexChecks;
    }
    for(let j=0;j<X.length;j++){
      if(dot(ai,X[j][1])!==Q*Q*w[j][i]) throw 'cross'; ++crossChecks;
    }
  }
  for(let i=0;i<X.length;i++){
    const [h,,p,q]=X[i];
    if(ell(h)+p!==K) throw 'chart chain'; ++charts;
    for(let j=i+1;j<X.length;j++){
      const [,key,P,R]=X[j];
      if(dot(h,key)+p*R-q*P<=0n) throw 'chain'; ++chainChecks;
    }
  }
  bases++;counts[k]=(counts[k]??0)+1;
}
for(let k=1;k<=5;k++) {
  const n=k*(k-1)/2;
  for(let mask=0;mask<1<<n;mask++){
    const A=Array.from({length:k},()=>zero(k));
    for(let i=0,s=0;i<k;i++)for(let j=i+1;j<k;j++,s++){
      A[i][j]=((mask>>s&1)?1n:-1n)*(i%2===0&&j===i+1?BigInt(k):1n);
      A[j][i]=-A[i][j];
    }
    test(A,k-k%2,false);
  }
}
for(let k=2;k<=9;k++) test(Array.from({length:k},(_,i)=>Array.from({length:k},(_,j)=>BigInt(j-i))),2,true);
return {bases,apexChecks,crossChecks,chainChecks,charts,counts};
})());
```

The construction respects induced prefix inclusion exactly. It is an ordered
real (or rational) matrix dictionary, not Frobenius descent or an absolute
shtuka.
