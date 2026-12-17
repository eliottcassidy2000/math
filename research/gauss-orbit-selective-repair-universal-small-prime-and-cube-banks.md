# All-prime orbit-selective reads beyond four active directions

The [four-direction shared-row code](https://github.com/eliottcassidy2000/abstract-structures/blob/16d2114acb40f2772f01bc8fa117ee6e7eb414e4/abstract-concepts/orbit-selective-complement-four-prime-rank-binary-code.md) and [orbit conflict rule](https://github.com/eliottcassidy2000/math/blob/6b2cbea10575b414a084577f1dc70af7edec1946/research/ramanujan-joined-crt-complement-repair-conflict-coloring.md) call for independent active columns over every prime.

## A finite prime test

For a binary k-column bank with a common all-ones row, first check rank k mod 2. It supplies a nonzero maximal minor containing the common row by completing that row to a basis mod 2. Double each of the other rows and subtract the common row: the result is a sign matrix, so Hadamard bounds the original determinant by k^(k/2)/2^(k−1). Any prime where rank drops divides this determinant. Thus only primes up to that bound (plus the initial check at 2) ever need testing. In particular **2,3 suffice for five directions**, and **2,3,5 for six**. If all rank checks pass the integer row lattice is primitive. We do not assert a unit minor among the physical rows.

## Boolean cube bank

Encode n distinct orbit labels as Boolean vectors of length d=ceil(log2 n). Each subset S of bit positions of size at most r gives one binary read: include exactly those labels with all bits in S equal to 1. The empty subset is the common all-ones read. This gives sum_{j=0}^r binom(d,j) rows and works with **2^(r+1)−1 active labels at every prime**. In particular, one common read, d singles and binom(d,2) pairs universally handle seven directions, with no prime tests or order data used to design the bank.

Proof over any field: a nonzero dependence on t labels annihilates every squarefree monomial of degree at most r. For r=0, annihilating the constant requires t≥2. For r>0 take a bit nonconstant on the support, possible as a singleton is impossible. Multiply each monomial in the other bits of degree ≤r−1 by x_i or 1−x_i. The two nonempty slices are therefore degree-(r−1) dependencies and each has at least 2^r terms. This proves t≥2^(r+1) in every characteristic. Hence all smaller selections are independent at every prime and have primitive integer row lattices. On the full cube and r<d, the alternating signed (r+1)-subcube is a dependence of exactly that size in every field, even when signs collapse mod 2.

The earlier [Reed–Muller tiling cube](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) gives the flat-annihilation lead. The [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) explains why this test must be integral. These are orbit-selective reads, not a claim that physical runner speeds realize them or that the row count is optimal.

## First all-prime bank with no unit minor: seven columns

For **six or fewer** active columns with a common all-ones row, a primitive bank always contains a unit maximal minor using the common row. This is a finite result, unlike the arbitrary-degree cube bank. Normalize the remaining rows by complementing each one whose first entry is 1. Subtract the first column from every other column and expand minors containing the shared row. These minors are exactly the signed top determinants of a binary matrix with k−1 columns. If the original bank has full rank at every prime, so does the reduced matrix, since the shared row can be extended to a row basis in every characteristic.

For reduced dimensions four and five, enumerate every odd nonunit basis, which a counterexample must have by the check at two. Duplicates and zero rows can be dropped. Extend only by rows that create no unit minor. Prune at once when a unit appears, and track the gcd of maximal minors. A counterexample would have gcd one along this recursion. The exact search below finds none: dimension four has 5 initial bases and none can be extended; dimension five has 2,472 bases and 54,204 visited nodes. The dimensions at most three use the [previous size-three determinant bound](https://github.com/eliottcassidy2000/abstract-structures/blob/16d2114acb40f2772f01bc8fa117ee6e7eb414e4/abstract-concepts/orbit-selective-complement-four-prime-rank-binary-code.md).

For **seven** columns, use one all-ones row and seven additional rows starting with 0, whose remaining six bits are encoded by 37,25,22,40,35,52,49 (low bit first). The absolute maximal minors containing the all-ones row are 5,6,4,3,4,3,2 in inclusion order of the other rows. The sole maximal minor omitting the all-ones row is zero. Their gcd is one and none is a unit. Thus all-prime rank can require genuine integer combinations of physical reads, even in this small binary model. This is a different issue from [repairing the unique five-column mod-3 exception](https://github.com/eliottcassidy2000/math/blob/5c2f9bd1bdb9130d02234dbf1aa1338b9028e154/research/heraclitus-five-orbit-crt-repair-quadratic-turan-law.md).

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function det(a){
 let M=a.map(r=>r.slice()),n=M.length,s=1,p=1;
 for(let i=0;i<n-1;i++){let k=i;while(k<n&&!M[k][i])k++;if(k===n)return 0;
 if(k!==i){[M[k],M[i]]=[M[i],M[k]];s=-s;}
 const v=M[i][i];for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++)M[j][l]=(v*M[j][l]-M[j][i]*M[i][l])/p;p=v;
 }return s*M[n-1][n-1];
}
function* subsets(A,k,i=0,s=[]){if(k===0){yield s;return;}for(;i<=A.length-k;i++)yield*subsets(A,k-1,i+1,[...s,A[i]]);}
function scan(d){
 const V=Array.from({length:2**d-1},(_,i)=>i+1),rows=[[],...V.map(i=>Array.from({length:d},(_,j)=>i>>j&1))];
 const map=new Map();let n=0,nadd=0,nnode=0,high=0;
 const D=a=>{const k=a.toSorted((x,y)=>x-y).join();if(!map.has(k))map.set(k,Math.abs(det(a.map(t=>rows[t]))));return map.get(k);};
 for(const a of subsets(V,d)){
  const h=D(a);if(h<3||h%2===0)continue;n++;
  const B=V.filter(t=>!a.includes(t)&&a.every((_,i)=>D([...a.slice(0,i),...a.slice(i+1),t])!==1));nadd+=B.length;high=Math.max(high,B.length);
  function go(j,C,g){
   nnode++;for(let k=j;k<B.length;k++){
    const t=B[k];let g2=g,safe=true;
    for(const u of subsets(C,d-1)){const v=D([...u,t]);if(v===1){safe=false;break;}g2=gcd(g2,v);}
    if(!safe)continue; if(g2===1)return [...C,t];const f=go(k+1,[...C,t],g2);if(f)return f;
   }}
  const x=go(0,a,h);if(x)return {n,nadd,nnode,high,x};
 }
 return {n,nadd,nnode,high,x:null};
}
const a=scan(4),b=scan(5);
if(a.n!==5||a.nnode!==5||a.x||b.n!==2472||b.nnode!==54204||b.x)throw Error("small dimensions");
const C=[37,25,22,40,35,52,49];
const ds=[...subsets(C,6)].map(a=>Math.abs(det(a.map(t=>Array.from({length:6},(_,i)=>t>>i&1)))));
if(ds.join()!=="5,6,4,3,4,3,2"||ds.reduce(gcd)!==1)throw Error("first counterexample");
```
