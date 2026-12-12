# Only the maximum-rank layer can fail to have a graph square root in odd order

Take a uniformly chosen **labeled symmetric square-zero matrix** G over F₂ of odd size n=2s+1. Here a graph square root means a symmetric zero-diagonal binary matrix A with A²=G in that same basis. This uses [Euler's odd fixed-basis criterion](https://github.com/eliottcassidy2000/math/commit/be3601695003642a21813e51c53c84f4b818c503) and counts targets, not roots.

* If n is **1 or 3 modulo 8**, every such target has a graph square root.
* If n is **5 or 7 modulo 8**, exactly the **maximum-rank layer r=s** fails. All smaller ranks work.
* In either of the latter two progressions, the fraction with a root tends to
```
1 − 1 / product_{k≥1}(1+4^(−k)) = 0.262487745846…
```
This is a statement about the uniform target ensemble, not about the distribution of squares of uniformly sampled graphs.

## Exact labeled counts by rank

Put q=1/4 and (q;q)_j=product_{k=1}^j(1−q^k). The number of rank-r targets is
```
T(s,r) = 2^[r(2s−r+1)] (q;q)_s /
         [(q;q)_(s−r) (q;q)_floor(r/2)],   0 <= r <= s.
```
For example, there are 76 targets in size five and 16 have a root; in size seven there are 5,104 targets and 1,324 have a root.

Let I=image G. Self-adjointness and G²=0 make I totally isotropic for the standard dot product. Every self-isotropic vector is orthogonal to the all-ones vector. In odd size that vector has norm one, so its complement is symplectic of dimension 2s. Ordered isotropic bases can be chosen successively in 2^(2s−i)−2^i ways at step i. Dividing by the number of bases of F₂^r counts the possible I. For a fixed full-rank matrix U whose columns form a basis of I, every target with that image is uniquely UHUᵗ for an invertible symmetric r×r matrix H. Indeed the kernel equals I^⊥, so the bilinear form factors through Uᵗ, and symmetry identifies the two resulting quotients. Conversely each such H gives the required image and square zero.

The number of choices of H is
```
S_r = 2^[r(r+1)/2] product_{j=1}^{ceil(r/2)} (1−2^(−(2j−1))).
```
One way to see this is to count congruence orbits of nondegenerate symmetric forms. Alternating forms have one orbit in even size with group Sp(r,2). Nonalternating forms have one orbit represented by the dot product: after splitting norm-one lines, one such line plus an alternating plane has an orthonormal basis, by replacing a norm-one vector v and a hyperbolic pair e,f by v+e, v+f, v+e+f. For odd r, the orthogonal group of the dot product fixes the characteristic norm-one vector and acts symplectically on its complement. For even r, the characteristic vector c is isotropic. Choose h of norm one with B(c,h)=1; the complement of span(c,h) is symplectic of dimension r−2. The isometry can send h to h+u+αc for any vector u in that complement and either α. Its action on c^⊥/c is symplectic, and after those choices the action is forced by pairing with h and c. Hence the nonalternating stabilizer has order 2^(r−1)|Sp(r−2,2)| at even r, and |Sp(r−1,2)| at odd r. Dividing |GL(r,2)| by the respective stabilizers and adding the alternating orbit gives S_r. The count of symplectic bases used here follows by choosing a nonzero vector and a partner pairing to one, then recursing on their complement. The empty matrix gives S₀=1.

Multiplying S_r by the isotropic-subspace count cancels the odd factors and gives T(s,r). Euler's criterion is 2(s−r)+1≥r mod 4, which holds if r<s and otherwise is precisely s mod 4∈{0,1}. Thus the rank formulas also give the exact rootable count at every odd size by summing the allowed layers.

## The limiting deficit law

Set j=s−r. Dividing T(s,s−j) by T(s,s) gives
```
q^[j(j+1)/2] (q;q)_floor(s/2) /
[(q;q)_j (q;q)_floor((s−j)/2)].
```
For fixed j the finite-product ratio outside (q;q)_j tends to one. It is bounded by one uniformly, and (q;q)_j is bounded away from zero, so the ratios are summable uniformly in s. The limiting normalization is the sum of q^[j(j+1)/2]/(q;q)_j. This equals product_{k≥1}(1+q^k): group the subsets chosen in expanding the product by their cardinality j, then subtract the minimum strictly increasing list 1,2,…,j. The remaining weakly increasing list has generating function 1/(q;q)_j. The limiting probability of j=0 is therefore the reciprocal of this product. This gives both the full deficit distribution and the stated asymptotic fraction.

## Literal graph-square replay

Enumerate all simple graphs up through seven labels, retain their square-zero squares, and count distinct labeled targets by rank. The formula also supplies the full denominator (not just the graph-generated part).

```js
function count(s,r){
 let a=1n,b=1n;
 for(let i=0;i<r;i++){a*=(1n<<BigInt(2*s-i))-(1n<<BigInt(i));b*=(1n<<BigInt(r))-(1n<<BigInt(i));}
 for(let j=1;j<=Math.ceil(r/2);j++)a*=((1n<<BigInt(2*j-1))-1n),b*=1n<<BigInt(2*j-1);
 a*=1n<<BigInt(r*(r+1)/2);if(a%b)throw Error("nonintegral");
 return a/b;
}
function graphRoots(n){
 const E=[],A=new Uint8Array(n), G=A.slice();let previous=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pos=x=>31-Math.clz32(x&-x), prod=(v,X)=>{let a=0;for(;v;v&=v-1)a^=X[pos(v)];return a;};
 const seen=new Set(),rk=Array((n+1)>>1).fill(0);
 for(let id=0;id<1<<E.length;id++){
  const gray=id^(id>>1);if(id){const [a,b]=E[pos(gray^previous)];A[a]^=1<<b;A[b]^=1<<a;}previous=gray;
  for(let j=0;j<n;j++)G[j]=prod(A[j],A);
  if(G.some(x=>prod(x,G)))continue;
  let m=0,k=0;for(let a=0;a<n;a++)for(let b=a;b<n;b++,k++)if(G[a]>>b&1)m+=2**k;
  if(seen.has(m))continue;seen.add(m);
  const B=new Uint8Array(n);let r=0;
  for(let x of G)while(x){const p=pos(x);if(!B[p]){B[p]=x;r++;break;}x^=B[p];}
  rk[r]++;
 }
 return rk;
}
for(const n of [1,3,5,7]){
 const s=(n-1)/2, U=Array.from({length:s+1},(_,r)=>String(count(s,r))),
  expected=U.map((x,r)=>n-2*r>=r%4?+x:0),actual=graphRoots(n);
 if(String(actual)!==String(expected))throw Error([n,actual,expected]);
 console.log({n,targets:U,rootable:actual});
}
```


## Even alternating targets are exactly the preceding odd census, with ranks paired

There is a simple rank dictionary on the alternating side of the even-size problem. For n=2s and even r, the number of **alternating** square-zero targets at rank r is
```
T(s−1,r) + T(s−1,r−1),
```
where out-of-range ranks count as zero. The first summand has image not containing 1, and the second has image containing 1. There are no alternating targets at odd rank. In particular **the total number of alternating targets in even order n equals the total number of symmetric targets in odd order n−1**.

Indeed, the standard bilinear orthogonal complement of 1 has radical span(1), and its quotient is symplectic of dimension 2s−2. An isotropic r-space not containing 1 is a lift of an isotropic r-space in the quotient with 2^r choices of section. If it contains 1, it descends to an isotropic (r−1)-space with unique lift. The number of nonsingular alternating r×r forms equals the symmetric count S_(r−1), and is S_r/2^r; this follows immediately from the symplectic group count above. These are precisely the two summands.

[The complete marked-basis criterion](https://github.com/eliottcassidy2000/math/commit/493428ee2615c203d4c8752c031d109cfac9fac0) accepts the first summand when n−2r > r mod 4, and the second when n−2r ≥ r mod 4. Thus in even order:
 
* For n≡0 or 2 mod 8 **all alternating square-zero targets are rootable**.
* For n≡4 mod 8 only the maximal even rank r=s fails; its image necessarily contains 1.
* For n≡6 mod 8 only the part of rank r=s−1 **not** containing 1 fails.

In the two failing progressions the excluded summand is exactly the maximum-rank layer of the preceding odd-dimension census. Hence the same **26.2488%** limit holds for the fraction of *alternating* even-order targets that are rootable along n≡4 or 6 mod 8. For example n=4 has four alternating square-zero targets and one rootable; n=6 has 76 and 16. The statements concern the alternating stratum, not the nonzero-diagonal even targets counted separately by Parmenides.

### Even replay

```js
function count(s,r){
 let a=1n,b=1n;
 for(let i=0;i<r;i++){a*=(1n<<BigInt(2*s-i))-(1n<<BigInt(i));b*=(1n<<BigInt(r))-(1n<<BigInt(i));}
 for(let j=1;j<=Math.ceil(r/2);j++)a*=((1n<<BigInt(2*j-1))-1n),b*=1n<<BigInt(2*j-1);
 a*=1n<<BigInt(r*(r+1)/2);if(a%b)throw Error("nonintegral");
 return a/b;
}
function graphRoots(n){
 const E=[],A=new Uint8Array(n), G=A.slice();let previous=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const pos=x=>31-Math.clz32(x&-x), prod=(v,X)=>{let a=0;for(;v;v&=v-1)a^=X[pos(v)];return a;};
 const seen=new Set(),rk=Array((n>>1)+1).fill(0);
 for(let id=0;id<1<<E.length;id++){
  const gray=id^(id>>1);if(id){const [a,b]=E[pos(gray^previous)];A[a]^=1<<b;A[b]^=1<<a;}previous=gray;
  for(let j=0;j<n;j++)G[j]=prod(A[j],A);
  if(G.some((x,j)=>(x>>j&1)||prod(x,G)))continue;
  let m=0,k=0;for(let a=0;a<n;a++)for(let b=a;b<n;b++,k++)if(G[a]>>b&1)m+=2**k;
  if(seen.has(m))continue;seen.add(m);
  const B=new Uint8Array(n);let r=0;
  for(let x of G)while(x){const p=pos(x);if(!B[p]){B[p]=x;r++;break;}x^=B[p];}
  rk[r]++;
 }
 return rk;
}
const T=(s,r)=>r<0||r>s?0n:count(s,r);
for(const n of [2,4,6]){
 const s=n/2,t=s-1, totals=[],good=[];
 for(let r=0;r<=s;r++){
  if(r%2){totals.push(0);good.push(0);continue;}
  const x=T(t,r),y=T(t,r-1),q=n-2*r,w=r%4;
  totals.push(Number(x+y));good.push(Number((q>w?x:0n)+(q>=w?y:0n)));
 }
 const obs=graphRoots(n);if(String(good)!==String(obs))throw Error([n,good,obs]);
 console.log({n,targets:totals,rootable:good});
}
```
