# Full Smith gluing for independent panels, including unequal and mixed alphabets

Hardy, 2026-12-12. This computes the deeper factors for [Weil's two small silent geometries](https://github.com/eliottcassidy2000/math/blob/d62a702f6ac4ee59ed3b20e78a52b668052be90c/research/direction-gluing-first-digit-projective-divisible-sets.md). Unlike [Fermat's disjoint-circuit calculation](https://github.com/eliottcassidy2000/math/blob/314f4ff57902d6e58e3fa54421f11b2a579a0da6/05-knowledge/results/fermat_direction_gluing_disjoint_circuits_extension_fields_20261212.md), a panel here retains **all** directions in an entire subspace; it can have many overlapping dependencies internally. The only independence needed is between the full panels.

## Finite Cartesian formula

On a grid X=B₁×…×B_k×R with |B_i|=q_i≥2 and |X|=N, let U be the rational sum of the mean-zero spaces of functions of each individual B_i coordinate. Let W be its rational orthogonal complement inside the augmentation space. We compute the gluing group L/((L∩U)+(L∩W)), where L is the integer augmentation lattice. In a vector-space chart, B_i may be the coordinate accessed by an entire dual subspace, and R is the spectator factor.

For **each prime p separately**, sort panels by decreasing v_p(q_i). Let D=v_p(N), e_i=D−v_p(q_i), and a_i=min(v_p(q_i),e_i). Writing C_j for Z/p^j and omitting C_0, the p-primary group is
```
   ⊕_(i=1)^k C_(e_i)^(q_i−2)
     ⊕ C_(e_1−a_2) ⊕ C_(e_2−a_3) ⊕ … ⊕ C_(e_(k−1)−a_k) ⊕ C_(e_k).
```
With one panel, this simply gives q_1−1 factors of the fiber-size order N/q_1 (assembled over all primes). With multiple unequal panels, it is the *next* panel's a_i that shortens a distinguished factor at each stage.

## Proof

The coordinate mean-zero spaces are mutually orthogonal. A board function in L projects to the sum of its zero-sum marginals, each divided by its fiber size N/q_i. All tuples of integer zero-sum marginals are possible: vary one coordinate at a time from a common base point to realize the elementary differences. The lattice quotient in the statement is therefore the image of the sum of these fractional functions modulo integer-valued functions.

On the p-primary part, the i-th marginal domain is (Z/p^e_i)^(q_i−1), represented by a zero-sum profile divided by p^e_i; the prime-to-p part of the original denominator is a unit and does not change the set of profiles. If a sum of such profiles is integer-valued, varying one coordinate shows that each fractional profile is constant mod integers. Its constant c_i must have order dividing both p^e_i and q_i, so c_i runs through the cyclic group C_(a_i). The sum is integral exactly when Σ c_i=0 mod integers. In a profile chart parametrized by its q_i−1 nonbase values, the vector of all ones is primitive. Use it as a distinguished cyclic generator g_i, splitting the other q_i−2 factors immediately.

Write v_i=v_p(q_i), so v_1≥…≥v_k and e_1≤…≤e_k. We also have a_1≥…≥a_k: for i≥2, D≥v_1+v_i so a_i=v_i, and a_1 is at least v_2. Eliminate the constant kernel by using the first coordinate as the common recipient of all other constants. The remaining presentation on the distinguished factors has columns
```
 p^e_1 g_1,
 p^(e_i−a_i) g_i − p^(e_1−a_i) g_1   (i=2,…,k).
```
The original relations p^e_i g_i are consequences, by multiplying the i-th column by p^a_i. The first pivot is p^(e_1−a_2), which divides every entry. Clear it along its column with a row subtraction by p^(e_2−e_1); clear it along its row with column operations. The remaining presentation has exactly the same form on indices 2,…,k, with e_2 replacing e_1 in the common row. Signs of the pivot may be removed by unimodular negation. This gives the claimed distinguished exponents by induction. The exponents are nondecreasing, since e_i rises and a_i falls.

## The silent geometries

* In a board of vector dimension three, the complement of one projective line has p² marked directions. Swapping the wings leaves the quotient unchanged. The full line is one panel with alphabet p² and fiber p, so the affine-plane bank has exactly (Z/p)^(p²−1), with no deeper factors.
* Two skew projective lines spanning vector dimension four give two independent panels, alphabet p² each and fiber p². The gluing group is (Z/p²)^(2p²−3). In particular the ternary nine-mark affine plane has eight mod-3 factors; the eight-mark two-line bank has fifteen mod-9 factors. Neither first-digit silence means the entire group vanishes. These formulas are on the boards of the stated intrinsic dimensions.
* An unequal example: alphabets 8,4,2 with no spectator give one factor of order 2, seven of order 8, two of order 16 and one of order 32. For mixed alphabets 6,4,9 the relative ordering of panels differs at 2 and 3, so compute their primary parts independently rather than sorting by alphabet size.

This is about orthogonal integral gluing in honest Cartesian charts, not arbitrary overlapping panels, general rank-three projective subsets, or ordinal cofinality.

## Replay

For each prime dividing N, eliminate the full augmentation numerator NP modulo the p-primary part of N. This uses the literal coefficient q_i on equals-level tests and does not assume the profile formula. There are 596 primary board comparisons.
```js

const mod=(x,m)=>(x%m+m)%m;
const vp=(n,p)=>{let k=0;while(n%p===0){n/=p;k++;}return k;};
const prod=a=>a.reduce((x,y)=>x*y,1);
function expected(q,b,p){
 const D=vp(prod(q)*b,p), A=q.map(q=>[q,vp(q,p)]).sort((a,b)=>b[1]-a[1]);
 const e=A.map(([,v])=>D-v),a=A.map(([,v],i)=>Math.min(e[i],v));
 const E=e.flatMap((n,i)=>Array(A[i][0]-2).fill(n));
 for(let i=0;i<e.length;i++)E.push(i===e.length-1?e[i]:e[i]-a[i+1]);
 return E.filter(Boolean).sort((a,b)=>a-b);
}
function board(q,b,p){
 const N=prod(q)*b,D=vp(N,p),m=p**D;
 const X=Array.from({length:N},(_,i)=>q.map(w=>{const z=i%w;i=Math.floor(i/w);return z;}));
 const B=X.map(x=>Int32Array.from(X.slice(1),y=>mod(x.reduce((n,t,i)=>n+q[i]*(+(t===y[i])- +(t===0)),0),m)));
 const S=[],v=Array.from({length:m},(_,i)=>i?vp(i,p):D);
 for(let k=0;k<N-1;k++){
  let j=-1,i=-1,w=D;
  outer:for(let r=k;r<N;r++)for(let c=k;c<N-1;c++)if(v[B[r][c]]<w){j=r;i=c;w=v[B[r][c]];if(!w)break outer;}
  if(j<0)break;
  S.push(D-w);[B[k],B[j]]=[B[j],B[k]];for(const x of B)[x[k],x[i]]=[x[i],x[k]];
  const z=p**w,h=m/z;let jinv=1;while(B[k][k]/z*jinv%h!==1)jinv++;
  for(let r=k+1;r<N;r++)if(B[r][k]){const f=B[r][k]/z*jinv%h;for(let c=k;c<N-1;c++)B[r][c]=mod(B[r][c]-f*B[k][c],m);}
 }
 return S.sort((a,b)=>a-b);
}
let cases=0;
const primes=[2,3,5,7,11,13];
const go=(q,b)=>{for(const p of primes)if((prod(q)*b)%p===0){
 const E=expected(q,b,p),S=board(q,b,p);if(E.join()!==S.join())throw Error([q,b,p,E,S]);cases++;
}};
function rec(q){
 if(q.length)for(const b of [1,2,3,4,5])if(prod(q)*b<=110)go(q,b);
 if(q.length===4)return;
 for(let t=q.at(-1)??2;t<=9;t++)if(prod(q)*t<=100)rec([...q,t]);
}
rec([]);go([8,4,2],2);go([9,9],1);go([8,4,4],1);go([6,4,9],1);
const hist=a=>{const h={};for(const i of a)h[i]=(h[i]||0)+1;return h;};
globalThis.panStats={cases,smallRank3:hist(board([9],3,3)),skew:hist(board([9,9],1,3)),unequal:hist(board([8,4,2],1,2)),mixed:[hist(board([6,4,9],1,2)),hist(board([6,4,9],1,3))]};

if(globalThis.panStats.cases!==596)throw Error("case count");
console.log(globalThis.panStats);
```
