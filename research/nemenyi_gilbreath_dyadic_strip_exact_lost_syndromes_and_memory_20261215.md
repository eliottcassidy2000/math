# What a local strip loses at a dyadic Gilbreath depth

The [sharp persistent-strip horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/14943350d7e53958d7a16716bb70ee05300063f7/abstract-concepts/gilbreath-persistent-strip-sharp-memory-horizon.md) exhibits one lost endpoint parity. At a dyadic read, in the binary model with independent seed bits subject only to pins, we can count **every** lost equation, recover the exact missing marks, and give the optimal live memory for recognizing a reported row. This is a statement about exact projections of a row; an iterative strip implementation with earlier masks can additionally lose information before that row is obtained.

## The residue-ray equations

Let x be a binary row of length N, where some named input coordinates are pinned and every unpinned coordinate is independently free. Put d=2^k<N and y=D^d x, so y_i=x_i XOR x_(i+d) for 0≤i<N−d. On each path of indices r,r+d,r+2d,..., connect every pair a,b of successive **pinned vertices** on that path. The complete output relation is exactly

```
XOR of y_a,y_(a+d),...,y_(b−d) = x_a XOR x_b
```

for these pairs. The equations have pairwise disjoint supports and are independent. They are necessary by telescoping; sufficient because one can integrate along each path by propagating x_(i+d)=x_i XOR y_i, choosing a start value if there are no pins and otherwise anchoring at one of them. This also constructs a full seed in linear time. An output pin is handled simply by substituting its value in the corresponding equation; if a row becomes empty and has right-hand side one, no output fits.

## Exact losses under every width-w projection

A contiguous w-window can impose exactly those equations whose entire remaining support is inside it: for any other equation, pick an unobserved value to satisfy it, independently of the other equations. Therefore intersecting the **exact** w-window projections loses precisely one syndrome for each support of span greater than w (span counts from first to last occupied coordinate inclusive). If there are K such equations, the joined strips admit exactly 2^K times as many outputs as the genuine row. Restoring one syndrome per long equation is sufficient and optimal among linear checks because K independent constraints were lost. With output pins, apply this to the surviving free-coordinate supports, still at their original positions.

In a left-to-right recognition pass on y, at a cut keep one accumulated bit per equation touching both sides. The exact number of live distinguishable prefix states is 2^C, where C is the number of such open equations (a failed prefix can use a separate rejecting state). Each bit can be independently set by an extendible prefix because the supports are disjoint. Any two different states require different suffix parities, so some common continuation separates their acceptance. This is a cut-by-cut lower bound, not just a bound on the size of a generic-state dynamic program.

## Pins from several depths without Gaussian elimination

A pinned cell at *any dyadic depth* is an edge constraint x_i XOR x_(i+d)=s on the original seed labels. A pinned input coordinate is an edge to a ground vertex of value zero. Ordinary connected-component propagation with parity labels detects a contradiction or assigns one free bit per ungrounded component; a contradictory cycle is a checkable witness. Thus arbitrary simultaneous dyadic pins can be handled in near-linear time by parity union-find, or linear time by a static graph traversal. Even a query at a non-dyadic depth can be tested against that pinned system: XOR over its Lucas submask support, and it is forced exactly when each ungrounded component contributes an even number of those sites. This is a specialized fast case of the [general global binary syndrome](https://github.com/eliottcassidy2000/math/blob/e6d471164cae93e88806973a8e52628fb89eddaf/research/gilbreath_exact_global_binary_screen_by_pascal_syndrome_20261215.md); adding arbitrary non-dyadic *constraints* need not preserve the graph representation.

## Prime-label example, only a partial-observation example

Set x_i=((p_i−1)/2) mod 2 for the actual odd primes starting with 3. The prime half-gap parity is D x, so a dyadic D^d x is the half-gap parity at depth d−1. Take the first 384 odd primes (ending at 2659), d=128, and pin only the first and final 128 prime-label bits. On the resulting 256 reported positions there are 128 equations y_i XOR y_(i+128)=s_i; 75 right-hand sides are one. All contiguous 128-windows lose all 128 equations, admitting a factor 2^128 too many rows, and the central cut really needs 128 bits for an exact streaming recognizer. The hidden middle **actual** prime-label bits give one accepted row. Alternative accepted or rejected binary fillings need not come from primes. No cooling cap, height information, or wall value follows from this observation model.

Replay: 476,524 exact local-projection membership checks on small pinned binary instances, plus the prime-label example. The horizon convention follows the [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md).

```js
function eqs(n,d,pins){let Q=[];for(let r=0;r<d;r++){let prev=-1;for(let j=r;j<n;j+=d)if(pins[j]>=0){if(prev>=0){let m=0;for(let u=prev;u<j;u+=d)m|=1<<u;Q.push([m,pins[prev]^pins[j],j-d-prev+1]);}prev=j;}}return Q;}
const bit=x=>{let out=0;while(x){x&=x-1;out^=1;}return out;};
let seed=724,tests=0;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>9)%n;};
for(let i=0;i<1200;i++){let n=2+rand(9),d=2**rand(1+Math.floor(Math.log2(n-1))),p=Array.from({length:n},()=>rand(3)-1),L=n-d,A=new Set(),Q=eqs(n,d,p);
 for(let x=0;x<1<<n;x++)if(p.every((v,j)=>v<0||v===(x>>j&1)))A.add((x^(x>>d))&((1<<L)-1));
 for(let w=1;w<=L;w++){let mask=(1<<w)-1, P=Array.from({length:L-w+1},(_,j)=>new Set([...A].map(y=>(y>>j)&mask)));
  for(let y=0;y<1<<L;y++){let brute=P.every((S,j)=>S.has(y>>j&mask));let fast=Q.every(([m,a,l])=>l>w||bit(y&m)===a);
   if(brute!==fast||(w===L&&fast!==A.has(y)))throw Error("projection");tests++;}}
}
let P=[];for(let p=3;P.length<384;p+=2){let ok=true;for(let j=3;j*j<=p;j+=2)if(p%j===0)ok=false;if(ok)P.push(p);}
const x=P.map(p=>((p-1)/2)&1),rhs=x.slice(0,128).map((v,j)=>v^x[j+256]),y=x.slice(0,256).map((v,j)=>v^x[j+128]);
console.log({tests,primeEnd:P[383],oddAnchorSyndromes:rhs.reduce((a,b)=>a+b,0),verified:y.slice(0,128).every((v,j)=>(v^y[128+j])===rhs[j])});
```
