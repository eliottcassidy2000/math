# The sharp two-erasure budget for fixed binary star probes

In [Shannon's fixed-star hyperplane model](https://github.com/eliottcassidy2000/math/commit/fa73d56e497c8c5cf8fb2a439c86b34882e0fde3), a bank survives any two missing reports precisely when every physically bad hyperplane misses at least three probe slots. The same margin is the stated trimmed-gcd criterion for one arbitrary wrong report. For n≥2 let

    r = min { j : n+j ≤ 2^j−1 },   N₀=n+r,   T=2^r−1.

The exact minimum number of slots is **N₀** when n is odd. When n is even it is **N₀**, except that it is **N₀+1** if T−N₀ equals 1 or 2. Repetitions of probe slots are permitted, as in the referenced model. This is a sharp statement for the hyperplane margin/gcd decoder, not a lower bound for every imaginable adaptive algebraic protocol.

## Coding translation and lower bound

For even n, project the stars to the quotient by the all-ones vector and homogenize their coordinates by a final one. The hyperplane margin at least three is exactly minimum nonzero weight at least three for the resulting length-N, dimension-n binary linear code, and the code contains the all-ones word. Conversely any such code can be put in that homogenized form by choosing the all-ones word as its last generator row, then lifting each quotient star.

For odd n, write C for the code of evaluations of the homogeneous normals; it also has dimension n and minimum distance at least three. The extra requirement is that every c∈C with the designated nonzero linear functional ℓ(c)=1 must be at distance at least three from the all-ones word. Conversely any such C and ℓ can be compiled into stars by choosing the isomorphism w↦c so that ℓ(c)=w·1. This is possible for any designated nonzero functional on C.

For either parity, a binary parity-check matrix H of rank j=N−n has minimum distance at least three exactly when its columns are nonzero and pairwise distinct. Thus N≤2^j−1. In even order the all-ones condition additionally says that the columns sum to zero. The full set of nonzero binary j-columns sums to zero for j≥2, but deleting one or two distinct nonzero columns cannot preserve the sum. This gives both claimed lower bounds.

## Attaining the even budget

In F₂^r there are zero-sum sets of every size k from 3 to T−3, and of size T. Here is a direct construction. By taking complements assume k≤T/2. Pack extra points four at a time in cosets of span(e₁,e₂), which each have sum zero. Depending on k mod 4, use starting seeds of sizes 0, 3, 5 or 6. For size 3 take the three nonzero points of that plane. For size 5 use four coordinate vectors and their sum; for size 6 use two disjoint coordinate triangles. Keep all additional cosets outside the plane (first two seeds) or outside the chosen four-space (last two). There is room for all k≤T/2 when r≥5; in dimensions three and four the same seeds and complementation give all sizes directly.

At the minimal r, N₀>2^(r−1)−1 by minimality, so the chosen set automatically spans. In the two exceptional cases pass to dimension r+1; let x be an extra independent direction. Start from all nonzero points of F₂^r:
- If N₀=T−1, replace e₁,e₂ by x+e₁,x+e₂. The new size is T.
- If N₀=T−2, replace e₁,e₂,e₃ by x,x+e₁+e₂+e₃. The new size is T−1.

Both preserve zero sum and span the enlarged space: the remaining old points already span the old space, and either new point gives an outside direction. This includes the n=2 case.

## Attaining the odd budget

Take any N₀ distinct nonzero spanning columns of dimension r, and denote their sum by s=H1. For ℓ, only codewords c within two of 1 must be assigned zero. They are c=1+e with wt(e)≤2 and He=s.

- If s=0, only e=0 is possible, so the one bad word cannot span C.
- If s≠0, there is at most one unit-vector solution. The weight-two solutions correspond to disjoint pairs of columns differing by s. There are at most ceil(N₀/2) bad words, strictly fewer than n for odd n≥7 because r≤n−2. A nonzero functional vanishing on their span therefore exists.
- At n=3, use six of the seven nonzero three-dimensional columns. Their syndrome s is the missing column, and the three weight-two solutions partition the six coordinates. The three bad words sum to zero, leaving a proper span.
- At n=5, take columns 1,2,3,4,5,6,8,9,10 in binary coordinate encoding. Their sum is the missing column 12. There are no unit solutions and at most four weight-two solutions, again leaving a proper span.

The first budgets n=2 through 10 are 6,6,7,9,10,11,12,13,15.

## Replay

Check actual binary codeword margins for the constructed banks at every n from 2 through 17: **262,124 nonzero codewords**. In the odd cases the code searches for a nonzero functional killing the exact bad list. The rank and combinatorial arguments, rather than the finite table, prove optimality.

```js
const bits=n=>Array.from({length:n},(_,i)=>i);
const xor=a=>a.reduce((v,x)=>v^x,0);
const pop=x=>{let w=0;for(;x;x&=x-1)w++;return w;};
function zero(r,k){
 const T=(1<<r)-1,all=bits(T).map(i=>i+1);
 if(k===T)return all;
 if(k>T/2){const rem=new Set(zero(r,T-k));return all.filter(x=>!rem.has(x));}
 let [a,b]=[[[],4],[[1,2,4,8,15],16],[[1,2,3,4,8,12],16],[[1,2,3],4]][k%4];
 while(a.length<k){a.push(b,b+1,b+2,b+3);b+=4;}
 if(a.length!==k||a.some(x=>x>T))throw Error([r,k,a]);
 return a;
}
function design(n){
 let r=1;while(n+r>(1<<r)-1)r++;
 const T=(1<<r)-1,L=n+r,k=T-L;
 if(n%2)return [r,n===5?[1,2,3,4,5,6,8,9,10]:bits(L).map(i=>i+1)];
 if(k!==1&&k!==2)return [r,zero(r,L)];
 const x=1<<r,remove=k===1?[1,2]:[1,2,4],add=k===1?[x+1,x+2]:[x,x+7];
 return [r+1,[...bits(T).map(i=>i+1).filter(i=>!remove.includes(i)),...add]];
}
function kern(H,r){
 let A=Array(r).fill(null),B=[];
 for(let i=0;i<H.length;i++){
  let x=H[i],s=1<<i;
  while(x){const j=31-Math.clz32(x);if(!A[j]){A[j]=[x,s];break;}x^=A[j][0];s^=A[j][1];}
  if(!x)B.push(s);
 }
 return B;
}
let checks=0,out=[];
for(let n=2;n<=17;n++){
 const [r,H]=design(n),N=H.length,B=kern(H,r);
 if(B.length!==n||new Set(H).size!==N||H.includes(0))throw Error([n,H]);
 if(n%2===0&&xor(H))throw Error("even");
 const V=Array(1<<n).fill(0);for(let x=1;x<V.length;x++){let z=x&-x;V[x]=V[x^z]^B[31-Math.clz32(z)];}
 const bad=V.flatMap((v,x)=>N-pop(v)<3?[x]:[]);
 let l=0;if(n%2){for(l=1;l<V.length;l++)if(bad.every(x=>!(pop(x&l)%2)))break;
  if(l===V.length)throw Error([n,bad]);}
 for(let x=1;x<V.length;x++){
  const w=pop(V[x]);if(w<3||(n%2&&pop(x&l)%2&&N-w<3))throw Error([n,x,w]);checks++;
 }
 out.push([n,N]);
}
console.log({checks,out});
```
