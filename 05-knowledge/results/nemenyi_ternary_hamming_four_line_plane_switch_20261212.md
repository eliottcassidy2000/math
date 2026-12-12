# A four-direction switch for minimum ternary Hamming fills

The [three-direction construction](https://github.com/eliottcassidy2000/math/commit/31ed3af8dd6f80b0d652fa3701614f376dcd2e53) has an obstruction in each cube: a full axis-line tiling of a three-dimensional grid never uses all three directions. A fourth direction removes that obstruction. A reversible plane switch gives exactly
\[
F_9=50\,669\,002\,109\,568\,848\,110\,084\,377\,724
\]
specified tilings of the \(9^4\) block. Of these,
\[
1\,461\,524\,808\,539\,091\,505\,440\,578\,400
\]
use every direction in the same block. These are counts of the switch family, not a classification of all four-dimensional line tilings.

## Switch full planes, and recover the old slices

Write the axes of \([q]^4\) as \(X,Y,Z,W\), with \(q\ge2\). Start with independent three-dimensional tilings in the \(q\) slices indexed by \(W\), using the known \(A_q=3(2^q-1)\) full-line tilings per slice. An \(X\)-line is indexed by its \((y,z)\) position. Choose any set \(S\) of positions whose \(X\)-line occurs in **every** slice. At each \((y,z)\in S\), the \(X,W\) plane is a union of \(q\) parallel \(X\)-lines; replace them by the \(q\) parallel \(W\)-lines. Planes for distinct positions are disjoint. This operation is reversible within the family: the set of \(W\)-lines gives the switched planes, and putting back \(X\)-lines reconstructs the old slices. In particular no two construction descriptions count the same tiling.

For nonempty \(S\), let \(r\) and \(c\) be its sizes of projection to \(Y\) and \(Z\). In a compatible 3D slice, the only possibilities are the all-\(X\) tiling, an \(X,Y\) mixture, or an \(X,Z\) mixture. An \(X,Y\) mixture must use \(X\) in all \(c\) layers indexed by \(Z(S)\), so there are \(2^{q-c}-1\) with any \(Y\)-line. Similarly \(2^{q-r}-1\) use \(Z\). Therefore
\[
N(S)=2^{q-r}+2^{q-c}-1.
\]
For given choices of \(r\) rows and \(c\) columns, the number of \(S\) spanning them is
\[
E(r,c)=\sum_{j=0}^r(-1)^j\binom rj(2^{r-j}-1)^c.
\]
Here the power requires every selected column to be nonempty, and inclusion-exclusion requires every row. Thus
\[
F_q=A_q^q+\sum_{r,c=1}^q \binom qr\binom qc\,E(r,c)
                  (2^{q-r}+2^{q-c}-1)^q.
\]

For all four directions to occur, take \(S\ne\varnothing\) and require a slice using \(Y\) and a slice using \(Z\). Such slices retain those directions after the switch. They also force some \(X\)-line to remain: the \(X\)-positions of the two slices are nonempty proper unions of full columns and full rows, respectively, so the sets are unequal. They cannot both have had all their \(X\)-positions in the common switched set. Thus the exact all-four summand uses
\[
N(S)^q-2^{q(q-r)}-2^{q(q-c)}+1
\]
in place of \(N(S)^q\). The two excluded powers count slices with no \(Z\) and no \(Y\), and the all-\(X\) stack was subtracted twice.

## Apply the four switches to the Hamming boundary

Fix four distinct projective lines through a point of \(\operatorname{PG}(d-1,3)\), \(d\ge3\). Each shortened subcode \(C_\ell\) has dimension two. The four shortened subcodes sum directly: coordinates off the common point belong to just one of the four lines, and a word supported on the common point alone is zero. Every coset of the sum is a \(9^4\)-word grid with the four permitted fibre directions. Switch tilings independently in its \(M/6561\) cosets.

The [minimum nine-word fibre fills](https://github.com/eliottcassidy2000/math/commit/21ba72205a1a9e3ed0628d2cdf6b2a8f596904fe) give 108 independent choices per fibre. As in the three-direction proof, each chosen line has private coordinates and all four of its coordinates appear among its boundary triangles; this recovers each affine fibre from the resulting fill. The frozen-coordinate charts of distinct fibres are disjoint by the perfect Hamming code's radius-one separation. Hence the number of **different** minimum fills in the four-line switch family is exactly
\[
F_9^{M/6561}\,108^{M/9}.
\]
The triangle budget is unchanged, \(15(M/9)=5M/3\). The previously counted three-direction block family, stacked without switches, contributes \(1533^9\) choices per \(9^4\) block. The new constant is about 8.36% larger per block. This is the same boundary and triangle budget, not a statement about all minimum fills.

## Exact replay

The short enumeration independently builds all slice tilings and performs every legal switch for \(q=2,3\), checking reconstruction and both counts.

```js
function choose(n,k){
 if(k<0||k>n)return 0n;
 let d=1n;for(let i=1;i<=k;i++)d=d*BigInt(n-i+1)/BigInt(i);return d;
}
function count(q){
 const p=k=>2n**BigInt(k), power=x=>x**BigInt(q);
 const old=power(3n*p(q)-3n);
 let all=old,four=0n;
 for(let r=1;r<=q;r++)for(let c=1;c<=q;c++){
  let a=0n;
  for(let j=0;j<=r;j++)a+=(-1n)**BigInt(j)*choose(r,j)*(p(r-j)-1n)**BigInt(c);
  const mult=choose(q,r)*choose(q,c)*a;
  const Y=p(q-c),Z=p(q-r),N=Y+Z-1n;
  all+=mult*power(N);
  four+=mult*(power(N)-power(Y)-power(Z)+1n);
 }
 return {old,all,four};
}
for(let q=2;q<=9;q++){
 const {old,all,four}=count(q);
 console.log(q,String(old),String(all),String(four));
}

// Independent finite check: build actual 3D slice line sets and switch them.
function brute(q) {
 const bits=(a,b)=>1<<(a*q+b), s3=new Map(), Q=(1<<q)-1;
 for(let ax=0;ax<3;ax++)for(let bx=ax+1;bx<3;bx++){
  const axis=3-ax-bx;
  for(let p=0;p<=Q;p++){
   const w=[];
   for(let layer=0;layer<q;layer++){
    const dir=((p>>layer)&1)?ax:bx;
    for(let m=0;m<q;m++){
     const u=[-1,-1,-1];u[axis]=layer;u[3-axis-dir]=m;
     w.push(u.join(","));
    }
   }
   w.sort();s3.set(w.join(";"),w);
  }
 }
 let all=new Set(), four=new Set();
 function stack(v){
  if(v.length<q){for(const T of s3.values())stack([...v,T]);return;}
  let a=(1<<(q*q))-1;
  const axes=W=>W.split(",").map(Number);
  for(const T of v){
   let n=0;
   for(const W of T){const [x,y,z]=axes(W);if(x===-1)n|=bits(y,z);}
   a&=n;
  }
  for(let m=a;;m=(m-1)&a){
   const F=[];
   for(let w=0;w<q;w++)for(const W of v[w]){
    const [x,y,z]=axes(W);
    if(x!==-1||!(m&bits(y,z)))F.push([x,y,z,w].join(","));
   }
   for(let y=0;y<q;y++)for(let z=0;z<q;z++)if(m&bits(y,z))
    for(let x=0;x<q;x++)F.push([x,y,z,-1].join(","));
   const f=F.slice().sort().join(";");
   if(all.has(f))throw Error("nonunique switch reconstruction");
   all.add(f);
   if(new Set(F.map(W=>axes(W).indexOf(-1))).size===4)four.add(f);
   if(m===0)break;
  }
 }
 stack([]);
 const r=count(q);
 if(BigInt(all.size)!==r.all||BigInt(four.size)!==r.four)throw Error("small count failed");
}
brute(2);brute(3);
const r=count(9);
if(r.all!==50669002109568848110084377724n||r.four!==1461524808539091505440578400n)
 throw Error("9-grid count failed");
```
