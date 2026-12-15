# Exactly how many tags a zero-middle Gilbreath join needs

[Euler's 389–431 example](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md) needs one bit only in the branch where the shared difference is zero. Here is an exact tag count with **singleton outer heights** and a consecutive-prime example requiring three bits even if only the final apex support is retained.

Let the outer heights be a,d, and condition the two middle heights on b=c=y. The two upper inputs are then (L,R)=(|y−a|,|y−d|). Let Y be the set of allowed y after requiring the lower unary masks, both first-arm heights, and both upper unary masks. All definitions concern this *one conditioned branch*, not remaining branches or globally feasible prime histories.

A tag with h possible values is a common deterministic label for the left and right arms. The receiver joins by label equality, then applies any specified final unary filter. Without a final filter, the compatible pair relation must be a union of at most h all-one rectangles. One may assign each genuine pair to a covering rectangle in a prescribed order; conversely labels induce such rectangles on the available values. There is no additional central access to y. This makes the bit cost the ceiling of log₂ h. It is the same marking convention as the [shared-middle matrix product](https://github.com/eliottcassidy2000/abstract-structures/blob/f244aa7470e10d5964eefb4b5b998e824b885811/abstract-concepts/gilbreath-shared-middle-extrema-and-matrix-product.md).

## Exact pair support: a path-forest formula

If a=d, the relation is diagonal, so one tag per distinct distance is necessary and sufficient. If a≠d, the bipartite graph of genuine pairs is a disjoint union of paths. Each vertex has degree at most two. There are no duplicate source witnesses: two distinct y with the same distances to both centers would have to be reflections of each other about both centers. On a cycle, consecutive shared vertices alternately reflect the current y about a and about d. Two consecutive reflections translate by the same nonzero displacement ±2(d−a). Such a cycle cannot close on a finite integer line. Thus there is no 4-cycle in particular, and every all-one rectangle with more than one edge is a star. The minimum number of rectangles is the minimum number of vertices needed to cover the edges, namely **sum over the paths of ceil(number of edges / 2)**. The formula gives the construction by alternating along each path and works after arbitrary unary restrictions on each arm.

## Only the apex, with equal endpoints: exact coloring

For a=d the genuine difference on this branch is 0. Assume that the final centered filter admits 0. When it admits only 0, one tag suffices. Otherwise write the filter as the multiples of s>0 up to H. On the distinct common arm heights, join two vertices when their difference is nonzero and is admitted by that filter. Putting them in one tag would create a false apex. A valid tag assignment is exactly a proper coloring of this graph. It splits by residue mod s; two heights within a residue class conflict exactly when they are within H. Sorting in each class and reusing colors outside the active width-H interval shows that the exact number of tags is the maximum number of these heights in any closed interval of width H in one class. Thus the final filter can save bits, but it need not.

## Actual consecutive-prime screens

- On 47713, 47717, 47737, 47741, 47743, 47777, 47779, the depth-two outer screens are both {0}. In the zero-middle branch the paired arm heights are exactly (h,h) for h∈{1,3,5,7,9}. The final centered filter contains every even difference from 0 through 16. All five heights conflict pairwise, so *five tags, or three fixed bits*, are necessary and sufficient even to preserve just the apex support of that branch.
- On 37879, 37889, 37897, 37907, 37951, 37957, 37963 the depth-two singleton outer values are 0 and 19. The ten pairs (2j,19−2j), j=0,…,9, are an induced matching. Exact *pair support* there needs ten tags, or four bits. This example makes no claim that apex-only recovery needs four bits.
- On 33029, 33037, 33049, 33053, 33071, 33073, 33083 the paths do compress: (1,3), (1,1), (3,1), (5,3) form one path of four edges, and two tags suffice.

In the included scan below 100,000 at centered depths 1–15, there are 2,124 nonempty zero branches with both outer heights singleton. These figures concern the relaxed filtered inputs, not a density of exact heights. Compare [persistent strip memory](https://github.com/eliottcassidy2000/abstract-structures/blob/14943350d7e53958d7a16716bb70ee05300063f7/abstract-concepts/gilbreath-persistent-strip-sharp-memory-horizon.md) and [four-leaf common-middle pairing](https://github.com/eliottcassidy2000/math/blob/51ff3256ca8f457192ee02717ef6f5c2f2180b66/research/weil_gilbreath_four_leaf_common_middle_pair_screen.md); the present cost is an exact join tag for a particular conditioned footprint, not streaming memory or an infinite-wall argument.

```js
const N=100000,D=15,S=new Uint8Array(N),p=[];
for(let k=2;k<N;k++)if(!S[k]){if(k>2)p.push(k);for(let j=k*k;j<N;j+=k)S[j]=1;}
const g=p.slice(1).map((x,i)=>(x-p[i])/2),G=(a,b)=>b?G(b,a%b):Math.abs(a);
function screen(d,i){
 let u=0,lo=g[i],hi=lo,z=0;
 for(let j=0;j<=d;j++){const a=g[i+j];u=G(u,a-g[i]);lo=Math.min(lo,a);hi=Math.max(hi,a);if((j&d)===j)z^=a;}
 if(!u)return {A:[0],step:0};
 const A=[];for(let x=z&(u&-u)?u:0;x<=hi-lo;x+=2*u)A.push(x);return {A,step:2*u};
}
function tags(E){
 const A=new Map;for(const [l,r] of E){
  const x=l+':L',y=r+':R';
  if(!A.has(x))A.set(x,new Set);if(!A.has(y))A.set(y,new Set);
  A.get(x).add(y);A.get(y).add(x);
 }
 let seen=new Set,t=0,long=0;
 for(const x of A.keys())if(!seen.has(x)){seen.add(x);let m=0,st=[x];while(st.length){const a=st.pop();m+=A.get(a).size;for(const b of A.get(a))if(!seen.has(b)){seen.add(b);st.push(b);}}
 t+=Math.ceil(m/4);long=Math.max(long,m/2);}
 return {t,long};
}
const U=[];for(let d=1;d<=D+3;d++)U[d]=Array.from({length:g.length-d},(_,i)=>screen(d,i));
let count=0,even=0,max=0,filtered=0,long=0,example,longExample,filteredExample;
for(let d=1;d<=D;d++)for(let i=0;i<g.length-d-3;i++){
 const [A,B,C,F]=U[d].slice(i,i+4).map(x=>x.A);
 if(A.length!==1||F.length!==1||!U[d+1][i+1].A.includes(0))continue;
 const [M,N3]=[U[d+1][i].A,U[d+1][i+2].A], [L,R]=[U[d+2][i].A,U[d+2][i+1].A],T=U[d+3][i];
 const E=[];for(const y of B)if(C.includes(y)){const l=Math.abs(A[0]-y),r=Math.abs(F[0]-y);if(M.includes(l)&&L.includes(l)&&N3.includes(r)&&R.includes(r))E.push([l,r]);}
 if(!E.length)continue;count++;
 const out=tags(E);
 if(out.long>long){long=out.long;longExample={primes:p.slice(i,i+d+5),d,A,B,C,F,E};}
 if(out.t>max){max=out.t;example={primes:p.slice(i,i+d+5),d,A,B,C,F,E,T};}
 if(A[0]===F[0]&&T.A.includes(0)){
  even++;const X=[...new Set(E.map(e=>e[0]))].sort((a,b)=>a-b);
  let k=1;for(const x of X)if(T.step)k=Math.max(k,X.filter(y=>x<=y&&T.A.includes(y-x)).length);
  if(k>filtered){filtered=k;filteredExample={primes:p.slice(i,i+d+5),d,A,B,C,F,E,T,X};}
 }
}
console.log({count,even,max,filtered,long,example,longExample,filteredExample});

```
