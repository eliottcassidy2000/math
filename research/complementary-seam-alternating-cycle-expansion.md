# Complementary seam norms are hard-core sums of alternating cycles

In [Fermat's complementary binary seam](https://github.com/eliottcassidy2000/math/commit/0f1b7ed222c4413cd9081bec155e3d8a0c861acb), every pair of ports is red or blue, and the full reading on a set S is the product F_S(z) of the red and blue ordinary matching generating polynomials, computed modulo two. Equivalently it reads N_S(u)=h_S(t)h_S(t+1) with u=t²+t and t=1/z. This note gives an all-order motif dictionary for that entire polynomial.

For an even set T with at least four vertices, let c(T) be the parity of the number of undirected alternating-color Hamilton cycles on T. A cycle is counted once, without orientation or a root. Put c(T)=0 for all other sets. Then the exact answer is
```
N_S(u) = sum over families of pairwise disjoint sets T in S
          [product of c(T)] u^(floor(|S|/2) - sum_T |T|/2).
```
The empty family is allowed. In particular **no alternating paths of length two or more survive in parity**, even when the red or blue graph has many such paths. The whole marked pencil is equivalent to the collection of cycle parities c(T): peel off the constant term attributable to smaller disjoint cycles to read c(S) for each even S.

## Why paths disappear

Expanding a product of two matchings gives the union of one red and one blue matching. No edge belongs to both, and any vertex has degree at most two, so the connected pieces are alternating paths and alternating even cycles, plus unused vertices. Fixing the vertex sets of the pieces makes those counts multiply. A single edge has weight z regardless of its color.

For an alternating spanning path on an odd number of vertices at least three, close its two ends into an odd cycle. Its end edges are different colors, so the closing edge makes exactly one vertex incident to two edges of the same color. Deleting either edge at this unique defect gives the two distinct alternating paths in the corresponding pair. This is an involution, so odd-card spanning paths have even count.

For even order n=2m≥4, assume inductively that paths on proper sets other than a single edge have canceled. Apart from possibly one spanning path, all contributions agree with the stated cycle expansion after summing the single edges on the unused vertices. That sum is (1+z)^floor(l/2) on l vertices: choose 2k vertices, then the count of pairings is odd, and binom(l,2k) modulo two equals binom(floor(l/2),k). Thus after dividing by (1+z)^m, every disjoint-cycle term is a monomial in w=z²/(1+z). The entire product F_S(z)/(1+z)^m is also a polynomial in w, because of Fermat's Artin–Schreier norm N_S and u=1/w. A spanning-path term would instead add z^(2m−1)/(1+z)^m, with odd z-valuation. No nonzero polynomial in w has odd valuation at z=0, so its coefficient is zero. Induction finishes, including spanning paths on arbitrarily large cards.

## Two consequences for the read bank

1. If |S| is odd, N_S is exactly the XOR of all its one-vertex-deleted N-polynomials (no shifts or scale factors). If |S| is even that XOR is zero. Each disjoint cycle family covers an even number of vertices, and occurs once for each unused vertex in the deletion sum; that count has the parity of |S|. For odd |S| the polynomial exponent is unchanged, and for even |S| the terms cancel.
2. With all proper cards known, an even card can add at most one bit: its spanning alternating cycle parity. At four ports that bit is the induced P4 indicator, but in general the expansion is a read from *all* relevant even cycle cards. This does not settle whether c(T) is a function of the four-card hypergraph at every order. [Hayward, Hougardy and Reed's recognition theorem](https://www.or.uni-bonn.de/~hougardy/paper/recp4.pdf) addresses graph realizations of that hypergraph rather than this norm.

## Archive checks and exact replay

- [The Artin–Schreier norm read](https://github.com/eliottcassidy2000/math/commit/0f1b7ed222c4413cd9081bec155e3d8a0c861acb) provides the invariant variable. Its valuation is precisely what rules out the even-card path term.
- [Cauchy's P4-component factorization](https://github.com/eliottcassidy2000/math/commit/c1ac2a5690e3f91ac3b44b3d15cb03d625612758) gives a different decomposition by the four-path hypergraph. The formula here decomposes the *matching pair* by connected support, not the red graph.
- [Arbitrarily delayed mixed seam reads](https://github.com/eliottcassidy2000/math/commit/98305679104fad327754394af1e588664111f87e) can be driven by paths in the general model. The path cancellation here shows why complementarity is a real structural restriction, not a rephrasing of the general parallel-seam result.

The replay checks 230,666 nonempty cards from 1,598 literal boards through ten ports. It uses direct undirected alternating-cycle enumeration and separately computes both colored matching polynomials.

```js
console.log((() => {
const mul=(a,b)=>{let z=0;for(;b;b>>>=1,a<<=1)if(b&1)z^=a;return z;};
const shift=a=>{let b=1,z=0;for(;a;a>>>=1,b^=b<<1)if(a&1)z^=b;return z;};
function audit(A){
 const n=A.length,N=1<<n,H=N-1,pc=new Uint8Array(N);
 for(let s=1;s<N;s++)pc[s]=pc[s&(s-1)]+1;
 const mask=A.map((a,i)=>H^a^(1<<i));
 function hp(A){
  const P=new Uint16Array(N);P[0]=1;
  for(let S=1;S<N;S++){
   const lo=S&-S,i=31-Math.clz32(lo),T=S^lo;
   let h=P[T]<<(pc[T]%2);
   for(let x=T&A[i];x;x&=x-1)h^=P[T^(x&-x)];
   P[S]=h;
  }return P;
 }
 const P=hp(A),Q=hp(mask),ct=new Uint8Array(N), R=new Uint16Array(N);R[0]=1;
 for(let S=1;S<N;S++){
   const lo=S&-S,a=31-Math.clz32(lo);
   if(pc[S]>=4&&pc[S]%2===0){
    function paths(t,last,first,col){
     if(!t){if(first<last&&((A[last]>>>a)&1)===col)ct[S]^=1;return;}
     for(let x=t;x;x&=x-1){
      const b=x&-x,j=31-Math.clz32(b);
      if(((A[last]>>>j)&1)===col)paths(t^b,j,first,col^1);
     }
    }
    for(let x=S^lo;x;x&=x-1){const b=x&-x,j=31-Math.clz32(b);paths(S^lo^b,j,j,((A[a]>>>j)&1)^1);}
   }
   // R is a polynomial in u, and unmatched vertices contribute the parity-floor shift.
   const T=S^lo;let v=R[T]<<(pc[T]%2);
   for(let X=T;;X=(X-1)&T){
    const U=X|lo;if(ct[U])v^=R[S^U];if(!X)break;
   }
   R[S]=v;
   const norm=mul(P[S],Q[S]);let t=0,w=1;
   for(let i=0;i<=pc[S]/2;i++){if(v>>>i&1)t^=w;w=mul(w,6);}
   if(t!==norm||Q[S]!==shift(P[S]))throw Error([n,S,t,norm]);
   if(pc[S]>1){let y=0;for(let x=S;x;x&=x-1)y^=R[S^(x&-x)];if(y!==(pc[S]%2?R[S]:0))throw Error("deletion");}
 }
 return [N-1,ct[H],R[H]];
}
let seed=667;
function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>27&1;}
let boards=0,cards=0;
for(let n=2;n<=10;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const total=n<=5?2**E.length:100;
 for(let a=0;a<total;a++){
  const A=Array(n).fill(0);E.forEach(([i,j],k)=>{if(n<=5?a>>>k&1:rand()){A[i]|=1<<j;A[j]|=1<<i;}});
  cards+=audit(A)[0];boards++;
 }
}
return {boards,cards};
})());
```
