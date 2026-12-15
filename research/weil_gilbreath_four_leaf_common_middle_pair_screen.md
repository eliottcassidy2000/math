# A four-leaf Gilbreath join protects both shared heights

This extends [Riemann's shared-middle test](https://github.com/eliottcassidy2000/math/blob/2eb90ac74c7a161cd93e5e16fa8fa350326448ad/research/gilbreath_shared_middle_two_fold_centered_screen.md) and compares with [Heraclitus's persistent pairs](https://github.com/eliottcassidy2000/math/blob/6ac3856b06920322353256a3f14d4bd7456760c4/research/heraclitus_gilbreath_persistent_pair_transfer_matrix_20261215.md). Start with centered gcd/parity/range sets at depth two. The exact height row is not supplied. All further tests here are local overapproximations, not a uniform Gilbreath or prime-gap claim.

For a depth-t target, write four ancestor values a,b,c,d from depth t−3 and retain the *pair* (b,c) as the common label. For each such pair, let m=|b−c| and require m in its screened depth-(t−2) set. Independently try the two outer endpoints, checking their intermediate and next heights:
```
left:   l=|a−b| and L=|l−m|
right:  r=|c−d| and R=|m−r|
output: |L−R|
```
Keep outputs passing the centered target screen. Union over (b,c) only afterward. Inside this footprint the grouped construction is exact for the stated set constraints because a and d appear in disjoint arms once b,c are fixed. True entries survive by induction; truncating to the last three scalar rows loses no actual candidate. At t=5 the method is exact for all screened cones on the four seeded depth-two variables. It is not necessarily exact for a larger cone. It dominates the repeated temporary shared-middle relaxation with the same initial data, since any surviving three-fold witness yields the two retained intermediate heights and their shared ancestor.

This method and persistent pair transfer preserve different local information **and neither dominated the other in the prime replay**. On consecutive primes below 15,000 through depth 20:

- Relative to the repeated two-fold shared-middle screen: 4,479 narrower sets, 4,470 lower upper bounds, and 761 additional height-at-most-one certificates.
- Relative to persistent pairs: the four-leaf method narrows 3,917 sets, while persistent pairs narrows 245. For height-at-most-one certificates the respective gains are 717 and 34. Both methods start with the same unary depth-two screens.
- On the previously identified 307,311,313,317,331,337,347 window, persistent pairs gives {1,3,5}; the four-leaf screen gives the exact screened set {1,3}. The largest upper-bound drop against the repeated two-fold baseline is eight, on the depth-six window 14549,14551,14557,14561,14563,14591,14593,14621: {1,3,5,7,9,11} becomes {1,3}, with actual height 1.

The direct four-leaf join takes at most O((H+1)^4) scalar work per cell at cap H, but stores O(n(H+1)) scalar sets' entries per row, not O(n(H+1)^2) pair entries. Euclid's [matrix-product formulation](https://github.com/eliottcassidy2000/abstract-structures/blob/f244aa7470e10d5964eefb4b5b998e824b885811/abstract-concepts/gilbreath-shared-middle-extrema-and-matrix-product.md) also applies with the middle label replaced by the ordered pair (b,c); the Boolean product enumerates compatible upper pairs. A cap-only calculation for a fixed (b,c) needs only filtered extrema of L and R, although a hole-preserving output must retain complete difference support. Compare [the general persistent-strip memory horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/14943350d7e53958d7a16716bb70ee05300063f7/abstract-concepts/gilbreath-persistent-strip-sharp-memory-horizon.md): this is a wider *temporary* footprint, not a wider persistent strip. Taking the intersection with persistent pair output is safe; using that intersection to seed the next round is a separate optimization.

## Reproducible finite check

```js
const N=15000,D=20,s=new Uint8Array(N),p=[];
for(let j=2;j<N;j++)if(!s[j]){if(j>2)p.push(j);for(let k=j*j;k<N;k+=j)s[k]=1;}
const g=p.slice(1).map((x,i)=>(x-p[i])/2),abs=Math.abs,G=(a,b)=>b?G(b,a%b):abs(a);
function domain(i,d){
 let k=0,lo=g[i],hi=lo,m=0;
 for(let j=0;j<=d;j++){let x=g[i+j];k=G(k,x-g[i]);lo=Math.min(lo,x);hi=Math.max(hi,x);if(!(j&~d))m^=x;}
 if(!k)return new Set([0]);let S=new Set();
 for(let x=m&(k&-k)?k:0;x<=hi-lo;x+=2*k)S.add(x);return S;
}
function pair(A,B,S){let r=new Set();for(const a of A)for(const b of B)if(S.has(abs(a-b)))r.add(abs(a-b));return r;}
const U=[],V=[],cmp={pairTighter:0,threeTighter:0,notNested:0,pairNewBinary:0,threeNewBinary:0};let ribbon,different;let actual=g,counts={strict:0,upper:0,lower:0,newBinary:0},first,largest,drop=0;
for(let d=1;d<=D;d++){
 actual=actual.slice(1).map((x,i)=>abs(x-actual[i]));if(d===1)continue;
 U[d]=[];V[d]=[];const ax=Array.from({length:actual.length},(_,i)=>domain(i,d)),next=[];if(d===2&&Math.max(...g)>=64)throw Error('packed base too narrow');if(d===2)ribbon=ax.slice(1).map((b,i)=>new Set([...ax[i]].flatMap(x=>[...b].map(y=>64*x+y))));
 for(let i=0;i<actual.length;i++){
  const S=ax[i];let A,B;
  if(d===2)A=B=S;
  else if(d===3)A=B=pair(U[d-1][i],U[d-1][i+1],S);
  else {
   A=new Set();
   for(const y of U[d-2][i+1]){
    const L=new Set(),R=new Set();
    for(const x of U[d-2][i])if(U[d-1][i].has(abs(x-y)))L.add(abs(x-y));
    for(const x of U[d-2][i+2])if(U[d-1][i+1].has(abs(x-y)))R.add(abs(x-y));
    for(const z of pair(L,R,S))A.add(z);
   }
   if(d===4)B=A;
   else {
    const P=V[d-3],Q=V[d-2],R=V[d-1];B=new Set();
    for(const b of P[i+1])for(const c of P[i+2]){
     const m=abs(b-c);if(!Q[i+1].has(m))continue;
     const L=new Set(),W=new Set();
     for(const a of P[i]){const l=abs(a-b),x=abs(l-m);if(Q[i].has(l)&&R[i].has(x))L.add(x);}
     for(const e of P[i+3]){const r=abs(c-e),x=abs(r-m);if(Q[i+2].has(r)&&R[i+1].has(x))W.add(x);}
     for(const z of pair(L,W,S))B.add(z);
    }
   }
  }
  if(!B.has(actual[i])||[...B].some(x=>!A.has(x)))throw Error("check");
  if(B.size<A.size){
   counts.strict++;
   const a=Math.max(...A),b=Math.max(...B);
   counts.upper+=+(b<a);counts.lower+=+(Math.min(...B)>Math.min(...A));counts.newBinary+=+(b<=1&&a>1);
   const ex={d,primes:p.slice(i,i+d+2),two:[...A].sort((a,b)=>a-b),three:[...B].sort((a,b)=>a-b),actual:actual[i]};
   first??=ex;if(a-b>drop){drop=a-b;largest=ex;}
  }
  if(d>2){
   const F=new Set();
   for(const xy of ribbon[i]){const a=xy>>6,b=xy&63;if(S.has(abs(a-b)))F.add(abs(a-b));}
   const threeTighter=[...F].some(x=>!B.has(x)),pairTighter=[...B].some(x=>!F.has(x));
   cmp.threeTighter+=+threeTighter;cmp.pairTighter+=+pairTighter;cmp.notNested+=+(threeTighter&&pairTighter);
   const f=Math.max(...F),b=Math.max(...B);
   cmp.pairNewBinary+=+(f<=1&&b>1);cmp.threeNewBinary+=+(b<=1&&f>1);
   if(p[i]===307&&d===5)different={fourLeaf:[...B],persistentPair:[...F]};
   if(i+1<ribbon.length){
    const R=new Set(),right=new Map();
    for(const yz of ribbon[i+1]){const y=yz>>6,z=yz&63;const row=right.get(y)??[];row.push(abs(y-z));right.set(y,row);}
    for(const xy of ribbon[i]){const x=xy>>6,y=xy&63,a=abs(x-y);if(S.has(a))for(const b of right.get(y)??[])if(ax[i+1].has(b))R.add(64*a+b);}
    next.push(R);
   }
  }
  U[d].push(A);V[d].push(B);
 }
 if(d>2)ribbon=next;
}
console.log({N,D,counts,first,drop,largest,cmp,different});
```
