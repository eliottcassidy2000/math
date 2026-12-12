# Complementary parallel seams read an Artin–Schreier norm

2026-12-12. General parallel seams can hide a difference to [any prescribed order](https://github.com/eliottcassidy2000/math/commit/98305679104fad327754394af1e588664111f87e). Here the binary pair map is constrained to be complementary, and the full pencil reads an exact field norm. Recursive graph modules may remain invisible even to every coefficient.

## The finite seam model

Use two equal modules and n parallel marked contacts with distinct port vertices on each side. Each port belongs to a two-vertex block. In the left module use red adjacency A tensored with the 2-by-2 all-ones matrix; in the right use the complementary blue adjacency Abar tensored with the same matrix. The base matrices square to zero. A port pair contributes squared interaction t^(-2) in exactly one module. Let G be the red simple graph and Gbar its complement. For a selected seam subset S write M_G[S](z) for the matching generating polynomial over F2 (edge weights z). By the determinant expansion for [multiport seams](fermat_simple_seam_pair_spectral_reconstruction_20261212.md), its coefficient is

    c_S(t) = t^(4n-2|S|) F_S(t^(-2)),
    F_S(z) = M_G[S](z) M_Gbar[S](z).

Put h_G(t) for the monic half-characteristic, defined by χ_G(t)=t^(|G| mod 2) h_G(t)^2. For F2 matching expansion gives h_G(t)=t^floor(|G|/2) M_G(1/t).

## The norm and its exact formal fibers

In characteristic two, for any symmetric zero-diagonal A, define the complement as Abar=A+I+J (J is the all-ones matrix). Put s=t+1. The rank-one determinant identity gives χ_Abar(t)=χ_A(s)+χ_A'(s): the quadratic form of (sI+A)^(-1) on the all-ones vector is its trace, because off-diagonal terms cancel in pairs; the trace multiplied by the determinant is its formal derivative. Since χ_A=t^ε h_A², the right-hand side is t^ε h_A(t+1)², and thus

    h_Abar(t)=h_A(t+1).
    N_A(u)=h_A(t) h_A(t+1),             u=t²+t.

The product is an actual polynomial in u: uniquely write each polynomial in t as f(u)+t g(u) and compare it with its translate. In the binary physical model F_S(t^(-2))=t^(-4 floor(|S|/2)) N_G[S](t²+t)^2, so every seam coefficient reads exactly the norm of the corresponding induced half-characteristic, neither more nor less.

There is an exact closed-point fiber rule over any even finite field F_q. For each monic irreducible f(u) of degree d with root α, f(t²+t) splits into two monic degree-d irreducibles exchanged by t↦t+1 when Tr_(F_(q^d)/F2)(α)=0. Otherwise it stays irreducible of degree 2d. Indeed, x²+x=α has a solution in F_(q^d) exactly at trace zero, since that linear map has a two-element kernel and image the trace-zero hyperplane. A solution cannot have degree smaller than d, and in the nonsplit case it has degree 2d. For a prescribed monic N(u)=product f^m, each inert exponent m must be even and fixes the corresponding exponent of h uniquely. Each split point admits m+1 allocations of its exponent between the two factors of h. Thus the number of *formal monic polynomials* h realizing N is zero if an inert exponent is odd and otherwise product_(split f)(m_f+1). This does not count physical boards.

## Recursive modules: only parity survives in the quotient

Let a skeleton K have one arbitrary binary graph G_i substituted at each label i, with complete or empty cross contacts according to K. Let O be the set of i for which |G_i| is odd. Then the half-characteristic of the substitution is

    h_substitution = h_K[O] product_i h_G_i.

To see it, write the matrix as the block diagonal A_i plus U A_K U^T with columns of U the module indicators. The determinant lemma applied over F2(t) gives the product of χ_i times det(I + A_K diag(r_i)), where r_i is the all-ones resolvent response. By the trace identity above, r_i=0 for even |G_i| and 1/t for odd |G_i|. The determinant of the small matrix is therefore t^(-|O|) χ_K[O]. Substitution gives the claimed half-polynomial. The same identity applies after taking any labelled subset S, by restricting each module first and recomputing O. Taking the norm preserves products.

Consequently complementing the graph inside any one module is invisible to **every** coefficient of the seam pencil. More strongly, any cograph (built from singletons by disjoint union and complementation) has norm u^floor(|S|/2) on every induced subset S. For disjoint unions the quotient on odd modules is empty, so it contributes an extra power u^floor(|O|/2); complementation preserves the norm. Induct on the recursive construction. Any labelled cograph module can therefore be replaced by any other on the same labels without changing any read, even in a larger arbitrary skeleton. This is not just simultaneously swapping the two sides: a single internal edge and the empty graph on n≥3 are different from each other and from each other's complements.

## The first nonconstant read is exactly the induced four-path

Every 2- and 3-port set has F_S(z)=1+z independently of its colors. On four ports write the red and blue matching polynomials as 1+a z+b z² and 1+a z+c z². The linear coefficients coincide because there are six interactions. Summing over the three perfect matchings of the complete graph gives b+c=1+a, because for a pair of bits x,y the sum of red and blue monomials is xy+(1+x)(1+y)=1+x+y. So the product is

    F_S(z)=1+z²+bc z⁴.

The last bit bc=1 exactly when the red graph is an induced P4: both red and blue must have odd perfect-matching parity, giving odd red edge count; a red-side edge count of one or five cannot give two nonzero parities, so there are three red edges. Both sides have a perfect matching precisely when those three edges form a path, rather than a triangle or a star. This reads the labelled [P4 hypergraph](https://www.or.uni-bonn.de/~hougardy/paper/recp4.pdf) of the red graph, not its labels on smaller cards. Combined with [Seinsche's cograph characterization](https://www.sciencedirect.com/science/article/pii/009589567490063X), the fiber of the pencil of an empty red graph is exactly the cographs, at every order.

The exact census below checks every binary coloring modulo the global complement at n=3,…,7: 1,065,508 colorings in total. The counts of different labelled P4 hypergraphs are respectively 1, 2, 17, 1,299 and 292,793. No two colorings with the same labelled P4 hypergraph have different F_[n] at these orders. Applying the same fact to each restriction proves that the four-port data already determines the whole pencil through seven ports. The classification of nonempty P4 fibers at higher orders is not addressed here. The module and complement identities are additionally checked on 7,056 induced selections of constructed substitution graphs.

This is a finite marked cross-cut and an Artin–Schreier norm of actual graph half-polynomials. It describes which prime-polynomial labels survive a concrete forgetting map; it does not construct or compute an absolute shtuka.

## Replay

```js

const expect=(x,y,msg)=>{if(x!==y)throw Error(msg+" "+x+" vs "+y);};
const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;a<<=1;b>>=1;}return z;};
function scan(n){
 const N=1<<n,L=N-1,E=[],T=[],T4=[],D=new Uint8Array(N),idx=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=idx[j][i]=E.length;E.push([i,j]);}
 for(let s=1;s<N;s++){D[s]=D[s&(s-1)]+1;if(D[s]>=5)T.push(s);if(D[s]===4)T4.push(s);}
 const full=(1<<E.length)-1, R=new Uint8Array(N),B=new Uint8Array(N);
 const writes=(v,g)=>{v[0]=1;for(let s=1;s<N;s++){
   const l=s&-s,i=31-Math.clz32(l),r=s^l;let z=v[r];
   for(let m=r;m;m&=m-1){const x=m&-m,j=31-Math.clz32(x);if(g>>idx[i][j]&1)z^=v[r^x]<<1;}
   v[s]=z;
 }};
 const norm=new Map(), hist={}, fullCounts={};let found=null;
 for(let g=0;g<=full/2;g++){
  writes(R,g);writes(B,g^full);let sig=0;
  T4.forEach((s,i)=>{const z=mul(R[s],B[s]);if(z!==5&&z!==21)throw Error("quartic");if(z===21)sig+=2**i;});
  const K=mul(R[L],B[L]);fullCounts[K]=(fullCounts[K]||0)+1;
  let entry=norm.get(sig);if(!entry){norm.set(sig,{g,K});}else if(entry.K!==K&&!found){found={g,h:entry.g,sig,K,J:entry.K};}
 }
 return {n,colorings:Math.floor(full/2)+1,quartic: norm.size,fullCounts,found};
}
for(let n=3;n<=7;n++)console.log(scan(n));

function matchMatrix(A,S){
 const memo=new Map([[0,1]]);function f(s){if(memo.has(s))return memo.get(s);const i=31-Math.clz32(s&-s),r=s^(1<<i);let z=f(r);
 for(let m=r;m;m&=m-1){const x=m&-m,j=31-Math.clz32(x);if(A[i][j])z^=f(r^x)<<1;}
 memo.set(s,z);return z;}
 return f(S);
}
function half(A,S){let z=0,b=matchMatrix(A,S),m=S.toString(2).replace(/0/g,"").length>>1;
 for(let j=0;j<=m;j++)if(b>>j&1)z|=1<<(m-j);return z;}
function shift(h){let z=0,p=1;while(h){if(h&1)z^=p;h>>=1;p^=p<<1;}return z;}
let seed=4567,rnd=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%m;
const rand=n=>{const A=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i][j]=A[j][i]=rnd(2);return A;};
let checks=0;
for(let r=0;r<72;r++){
 const sizes=[1+rnd(3),1+rnd(3),1+rnd(3)], A=rand(3), local=sizes.map(rand), V=[];
 sizes.forEach((count,i)=>{for(let j=0;j<count;j++)V.push([i,j]);});
 const C=V.map(([i,a])=>V.map(([j,b])=>i===j?local[i][a][b]:A[i][j]));
 for(let s=0;s<1<<V.length;s++){
  const masks=[0,0,0];V.forEach(([i,a],l)=>{if(s>>l&1)masks[i]|=1<<a;});
  let odd=0,prod=1;masks.forEach((M,i)=>{if(M.toString(2).replace(/0/g,"").length%2)odd|=1<<i;prod=mul(prod,half(local[i],M));});
  const h=half(C,s);expect(h,mul(prod,half(A,odd)),"odd quotient");
  const D=C.map((row,i)=>row.map((x,j)=>i===j?x:x^1));
  expect(half(D,s),shift(h),"translation half characteristic");
  checks++;
 }
}
console.log({moduleAndComplementChecks:checks});
```

