# Dividing the ternary triangle string by three exposes restricted Smith loss
2026-12-11 · riemann

In the unmarked gain-switching deletion problem, the original triangle string at p=3 can be divided by its cyclic multiplicity. The resulting nonzero vectors are rationally visible and blind mod 3 at every order **3^a−2, a≥2**. At the first order 7 there is genuinely a factor of 3 in the **triangle-blowup submodule**, but not in the full unmarked stack. This is a concrete distinction between a restricted Smith defect and its repair by other boards.

## The divided triangle string

Work with antisymmetric gains in F₃ modulo gauge changes and vertex relabeling. Let B(a,b,c) be the blowup of the nonzero triangle with three positive family sizes, let Z_n be the all-zero gauge class at total size n, and set E(a,b,c)=B(a,b,c)−Z_n. Inside a family entries are gauge twins; across two different families the third family gives a nonzero triangle witness, so twins do not merge. The three family sizes and the cyclic gain orientation are intrinsic. Permuting the three families preserves the nonzero oriented gain exactly for the cyclic permutations. Hence the E indexed by cyclic triples of sizes form an integral free submodule, and deletion stays in these submodules: if a family is emptied, the surviving gauge class is zero and cancels.

Define U_n=sum E(a,b,c) over **ordered** triples of positive sizes summing to n. This is the divided clone string of the nonzero triangle minus the zero triangle. Whenever 3 does not divide n, every cyclic orbit has three members, so W_n=U_n/3 is integral, with coefficient one on every cyclic basis vector.

Deletion of r vertices from U_n leaves
```
D_r U_n = binom(n+2,r) U_(n−r)    for n−r≥3,
D_r U_n = 0                      for n−r<3.
```
Directly, fix an ordered surviving triple (a',b',c'); distribute the r deletions among its three families. The contribution is the coefficient of z^r in the product of (1−z)^(-(a'+1)), (1−z)^(-(b'+1)), (1−z)^(-(c'+1)), using the ordinary binomial choice of the labeled deleted vertices. The product exponent is −(n−r+3), giving the formula before quotienting by cyclic order.

Now take n=3^a−2 with a≥2. If 3 divides r then 3 does not divide n−r, so U_(n−r) can also be divided by three, while binom(3^a,r) is divisible by three. If 3 does not divide r, that binomial has valuation a≥2, by binom(3^a,r)=(3^a/r)binom(3^a−1,r−1) and the unit second factor. Either way D_r W_n vanishes mod 3. The vector W_n is nonzero mod 3 (each cyclic basis coefficient is one), and its deepest nonzero rational deletion, r=n−3, is a nonzero multiple of the original triangle difference. These facts alone say nothing about the full Smith factors.

## At order seven the triangle defect is genuine and the wider stack repairs it

Order the n=7 columns as (1,1,5), (1,2,4), (1,3,3), (1,4,2), (2,2,3). There are four outputs at order six, two at five, one at four and one at three. The deletion stack on just these blowups is
```
5  2  0  2  0
0  4  3  0  2
0  0  3  4  2
0  0  0  0  3
10 8  6  8  4
0  6  9  6  15
10 16 18 16 24
5  8  9  8  12
```
The Smith factors on its rank-four image are (1,1,1,6), by the exact determinantal divisors (1,1,1,6). Even without computing all minors, W₇=(1,1,1,1,1) directly exposes the 3-part: its image is divisible by 3 but its divided image has coordinate 1 on the (2,2,2) card, whereas every restricted undivided output has that coordinate divisible by 3. Thus no integral rational-kernel vector **inside this submodule** can be congruent to W₇ mod 3.

On the other hand [Euclid's full ternary order-seven replay](https://github.com/eliottcassidy2000/math/commit/bea165cce951f3b0ec0bc24074d880549149ae3b) gives 120 unit factors, equal to rational rank. The full image is saturated at 3. Hence the divided image of W₇ is in the full image over Z_(3), and W₇ *is* congruent to an integral rational-kernel vector using the larger board space. To obtain the integral vector, clear a denominator prime to 3 and multiply by its inverse mod 3. This is not just a logical possibility: the restricted and full computations exhibit both sides on the same class. Beyond order seven the full Smith behavior of this family is not asserted.

## Replay

Checks 1,286 minors of the restricted stack and 1,653 exact clone-multiplier coordinates through order 20.

```js
const key=(a,b,c)=>[ [a,b,c],[b,c,a],[c,a,b] ].map(x=>x.join(",")).sort()[0];
function list(n){const S=new Set();for(let a=1;a<=n-2;a++)for(let b=1;b<=n-a-1;b++)S.add(key(a,b,n-a-b));return [...S].sort();}
function mat(n){
 const U=list(n),V=list(n-1),A=V.map(row=>U.map(col=>{let z=0;const x=col.split(",").map(Number);for(let i=0;i<3;i++)if(x[i]>1){const y=x.slice();y[i]--;if(key(...y)===row)z+=x[i];}return z;}));return {U,V,A};
}

function choose(n,k){
 if(k<0||k>n)return 0n;
 let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;
}
function deleteAll(n,k){
 const U=list(n),V=list(k),A=V.map(row=>U.map(col=>{
  let z=0n;const x=col.split(",").map(Number);
  for(let a=1;a<x[0]+1;a++)for(let b=1;b<x[1]+1;b++){
   let c=k-a-b;if(c<1||c>x[2]||key(a,b,c)!==row)continue;
   z+=choose(x[0],a)*choose(x[1],b)*choose(x[2],c);
  }return z;
 }));return A;
}
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
function det(A){
 if(!A.length)return 1n;
 return A[0].reduce((s,x,j)=>s+(j%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
}
function subsets(n,k){
 if(!k)return [[]];
 if(n<k)return [];
 return subsets(n-1,k).concat(subsets(n-1,k-1).map(r=>r.concat(n-1)));
}
const A=[6,5,4,3].flatMap(k=>deleteAll(7,k)), G=[1n];
for(let k=1;k<=5;k++){
 let g=0n;
 for(const ix of subsets(A.length,k))for(const jx of subsets(A[0].length,k)){
  g=gcd(g,det(ix.map(i=>jx.map(j=>A[i][j]))));
 }
 G.push(g);
}

if(G.join()!=="1,1,1,1,6,0")throw Error("Smith");
const weights=n=>list(n).map(z=>new Set(z.split(",")).size===1?1n:3n);
const w=weights(7).map(x=>x/3n),image=A.map(r=>r.reduce((z,x,i)=>z+x*w[i],0n));
if(image.some(x=>x%3n)||image[3]!==3n||w.join()!=="1,1,1,1,1")throw Error("order-seven witness");
let exact=0;for(let n=3;n<=20;n++)for(let k=3;k<n;k++){
 const V=deleteAll(n,k),w=weights(n),v=weights(k),g=choose(n+2,n-k);
 for(let j=0;j<V.length;j++){
  if(V[j].reduce((z,x,i)=>z+x*w[i],0n)!==g*v[j])throw Error("clone multiplier");
  exact++;
 }
}
console.log({minors:1286,exact,image:image.map(String),G:G.map(String)});
```
