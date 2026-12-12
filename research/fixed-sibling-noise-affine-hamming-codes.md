# Fixed sibling gcd probes are binary codes containing the all-ones word

[Kaczynski's noiseless deterministic sibling theorem](https://github.com/eliottcassidy2000/math/commit/91977be0fefd534b139de0811f584091ba402c20) needs exactly n fixed one-vertex charts for every n-vertex core. [Ramanujan's factor-vote rule](https://github.com/eliottcassidy2000/math/commit/e2ba36122c2d7af258dd04b2cc62f3d40e8f1de0) allows adversarial replacements on random siblings. Their combination has a coding-theoretic answer for **fixed binary spokes in even order n≥2**.

For up to e report replacements, the exact universal minimum number of probes for the factor-vote decoder is the shortest length of a binary linear code of dimension n, minimum distance at least 2e+1, and containing the all-ones word. Repeated probes are permitted and count separately. If sites must be distinct, the necessity still holds and the code-to-probe construction may have repetitions. This is not a lower bound for all decoders that use physical probe labels.

**One wrong report.** Let s be the smallest integer with n+s≤2^s−1. The exact probe cost is n+s, except that it is n+s+1 if n+s is 2^s−2 or 2^s−3. For example, the costs at n=2,4,6,8,10,12,24,26 are respectively 6,7,10,12,15,17,30,31. The exceptions are due to one global parity check, not a failure of the usual Hamming sphere bound.

## Exact dictionary

For an even core B let c be all ones, Q the annihilator of c, and V(z)=Q(z)(zI−B)^(-1)c. As in the noiseless theorem, after dividing by the forced divisor the chart at spoke u has residual F_u=Q+u·V. Over the residue field of any irreducible pi, V is nonzero and c·V=0.

Let the binary code of the r chosen spokes consist of all words
```
(beta + u_i·v : 1<=i<=r),   beta in F2, v in c-perp.
```
Suppose the map from (beta,v) is injective and the code distance is at least d. For any pi choose a binary linear functional from its residue field to F2 that does not kill at least one component of V. Applied to all residuals, it gives a nonzero affine coefficient v in c-perp and a binary intercept. If pi divides a residual that coordinate of the binary word is necessarily zero. Consequently at least d of the original charts avoid pi. Taking d=2e+1 is precisely the condition for the factor-vote rule to avoid adding any accidental prime power. True prime powers cannot be erased from the threshold r−e.

For the converse fix a nonzero even v and any binary beta. Kaczynski's low-rank witnesses realize the affine word literally as the residual evaluations at z=0 (beta=0) or z=1 (beta=1). Briefly the empty graph covers v=c, and the three-vertex path plus isolates, transported by an orthogonal change fixing c, covers nonzero even v≠c. If any such word has weight below 2e+1, a linear factor divides at least r−2e honest residuals and e adaptive replacements can elevate it to r−e supports. The only remaining nonzero input with v=0 is the constant-one word; its weight is r. Thus injectivity and minimum distance are necessary.

Conversely, start with any such code. Take a generator basis beginning with all ones, and use the other n−1 generator entries in coordinate i as the n−1 coordinates of spoke u_i (last spoke coordinate zero). In the basis e_j+e_n for c-perp, the code is exactly the affine evaluation above. This proves equivalence for all e.

## Exact one-error lengths and exceptions

For distance three a parity-check matrix with s=r−n independent rows has pairwise distinct nonzero columns. To contain the all-ones word those columns sum to zero. Thus r≤2^s−1 and the missing columns, among all nonzero s-bit vectors, must also sum to zero. A missing set of size one or two is impossible.

To prove sufficiency with the least feasible s, write N=2^s−1 and k=N−(n+s). For n≥2 and s minimal, n+s≥2^(s−1)+1, so k≤2^(s−1)−2. A zero-sum k-subset exists for every k in that range except 1 or 2. For k=0 take nothing. For k=3,4,5,6 take a seed in a fixed four-dimensional subspace: in bit notation the options are
```
{1,2,3}, {4,5,6,7}, {1,2,4,8,15}, {1,2,3,4,8,12}.
```
For larger k choose its residue-matching seed of size 0, 3, 5, or 6, and add disjoint affine two-plane cosets outside that four-space. Each such coset has four points and sum zero. There is enough room because for s≥5 the outside holds 2^s−16 points, at least 2^(s−1)−2. For s=3 the allowed range only includes k=0; for s=4 the four seeds suffice. The retained columns span all s dimensions, because their count exceeds the size of any proper nonzero hyperplane bank.

When k=1 or 2 increase length and check rank both by one. For k=1 the new length is N. Start with all points of the old hyperplane except zero, and trade a four-point affine plane for a four-point plane outside it. Here n even forces s even≥4; the old points left still span the hyperplane, and a new point supplies the missing dimension. For k=2 the new length is N−1. Use the six-point seed and four-cosets outside its four-space in the new ambient space, or just the seed when s=3. This gives the right size, since N−1=2^s−2 is 2 mod 4. A zero-sum set of that size cannot lie in an old s-dimensional hyperplane: it would omit exactly one nonzero point there. Smaller rank is excluded by cardinality. These constructions and the one-/two-omission obstruction prove the claim.

## Archive transfers and replay

- [Deterministic sibling probes](https://github.com/eliottcassidy2000/math/commit/91977be0fefd534b139de0811f584091ba402c20) supply the affine evaluation and the low-rank converse. The code interpretation recovers the noiseless length n at distance one.
- [Adaptive factor voting](https://github.com/eliottcassidy2000/math/commit/e2ba36122c2d7af258dd04b2cc62f3d40e8f1de0) supplies the threshold r−2e. Here the word's nonzero reports directly count missing supports.
- [Sparse Pfaffian read banks](https://github.com/eliottcassidy2000/math/commit/b01b5316f2b53f9df15411970f45b4b8415de4cd) also realize error-correcting codes from matrix reads, but the parity-check sum is essential here, and the reports are full polynomials rather than selected Pfaffian signs.

The replay checks the parity columns at all even orders through 512 and 13,029 literal two-deletion gcd comparisons at orders 2, 4, and 6 (all cores at 2 and 4, strided sample at 6). Two-deletion gcd stability is the one-replacement certificate, not the decoder's only implementation.

```js
console.log((() => {
const xor=a=>a.reduce((x,y)=>x^y,0),rng=(n,f)=>Array.from({length:n},(_,i)=>f?f(i):i);
function rank(a){const z=[];for(let v of a){while(v&&z[31-Math.clz32(v)])v^=z[31-Math.clz32(v)];if(v)z[31-Math.clz32(v)]=v;}return z.filter(Boolean).length;}
function pack(s,k){
 if(!k)return [];
 const seed=([[],[1,2,4,8,15],[1,2,3,4,8,12],[1,2,3]][k%4]).slice();
 if(k===4)return [4,5,6,7];
 for(let i=16;seed.length<k&&i<2**s;i+=4)seed.push(i,i+1,i+2,i+3);
 if(seed.length!==k)throw Error([s,k,seed]);
 return seed;
}
function build(n){
 let s=1;while(n+s>2**s-1)s++;
 let N=2**s-1,r=n+s,k=N-r,col;
 if(k===1){col=rng(N,i=>i+1).filter(x=>x<4||x>7);
  col.push(...rng(4,i=>2**s+i));s++;r++;
 }else if(k===2){col=pack(s+1,N-1);s++;r++;
 }else{const omitted=pack(s,k);col=rng(N,i=>i+1).filter(x=>!omitted.includes(x));}
 if(col.length!==r||new Set(col).size!==r||col.includes(0)||xor(col)||rank(col)!==s)throw Error([n,s,r,col]);
 return {r,col};
}
const deg=a=>31-Math.clz32(a);
function mod(a,b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a;}
function gcd(a,b){while(b)[a,b]=[b,mod(a,b)];return a;}
function h(A){
 const n=A.length;if(!n)return 1;
 const del=(M,i)=>M.filter((_,j)=>i!==j).map(x=>(x&((1<<i)-1))|((x>>(i+1))<<i));
 const R=del(A,n-1);
 let x=h(R)<<((n-1)%2);
 for(let i=0;i<n-1;i++)if(A[n-1]>>i&1)x^=h(del(R,i));
 return x;
}
function probe(n){
 const {r,col}=build(n), basis=[(1<<r)-1];let trials=0;
 for(let a=1;basis.length<n&&a<1<<r;a++){
  if(xor(col.filter((_,i)=>a>>>i&1)))continue;
  if(rank([...basis,a])>basis.length)basis.push(a);
 }
 if(basis.length!==n)throw Error("kernel dimension");
 const U=rng(r,i=>basis.slice(1).reduce((s,v,j)=>s+(((v>>>i)&1)<<j),0));
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let mask=0;mask<1<<E.length;mask+=n<=4?1:127){
  const A=rng(n,()=>0);E.forEach(([i,j],k)=>{if(mask>>>k&1){A[i]^=1<<j;A[j]^=1<<i;}});
  const ext=u=>h(A.map((row,i)=>row|((u>>i&1)<<n)).concat(u));
  const g=rng(1<<n,ext).reduce(gcd), H=U.map(ext);
  for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
    if(H.filter((_,k)=>k!==i&&k!==j).reduce(gcd)!==g)throw Error([n,mask,i,j]);trials++;
  }
 }
 return [n,r,trials];
}
for(let n=2;n<=512;n+=2)build(n);
return [2,4,6,8,10,12,24,26].map(n=>n<=6?probe(n):[n,build(n).r]);
})());
```
