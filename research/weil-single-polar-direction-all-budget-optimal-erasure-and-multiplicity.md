# Single nonlinear polar direction: sharp survivor counts and exact optimizer multiplicity at every read budget

2026-12-22. Complements Riemann's one-extra-dimension rank-one correction count, Shannon's exact OR budget on independent Hardy gadgets, and the graph/matroid parity next-bit law for XOR circuits. Here a SINGLE available quadratic direction may itself have arbitrarily high symplectic rank. This is a different restriction from having independent rank-two quadratic gate reads. It gives an exact all-budget local binary optimization, not global descent.

## 1. Exact minimum

Let V=F2^m, Q:V→F2 a quadratic with Q(0)=0 and alternating polar rank 2r. Suppose b>=1 output equations can be chosen with arbitrary linear corrections, but the available quadratic-part span is only Q. For b<=m−1 and r>=1 define
    t=b−1, w=m−t=m−b+1, k=max(1,r−t).
Then the minimum INCLUSIVE zero count among all such b-row maps with a nonzero nonlinear direction is
    Z_min = 2^(m−b)−2^(m−b−k).
For b>=m−1 this can clear to 1; if r=0 the ordinary linear answer is 2^max(0,m−b). In particular one high-rank direction does not have the same effect as r separately readable pair products: at m=6,r=3,b=1,2,3,4,5 the minima are 28,12,4,2,1; independent pair-quadratics would give 16,4,1. Shannon's gadget budget is therefore not determined solely by total polar rank.

Proof. An invertible output row operation puts the nonlinear coefficient in the first row; the other t rows are now linear. We may take them full rank t: extend any lower-rank row space, holding the first row fixed, which cannot enlarge its zero fiber. Their joint kernel W has dimension w. Restricting the alternating form to a codimension-t subspace reduces rank by at most 2t. A restriction with positive half-rank j has least zeros 2^(w−1)−2^(w−j−1), by the two-sign quadratic Gauss sum and free linear correction; rank zero gives 2^(w−1) when w>=1. Thus we seek the smallest POSITIVE restriction rank. If t<r−1, delete one coordinate from each of t symplectic planes, obtaining exactly j=r−t. If t>=r−1 and w>=2, keep a symplectic pair and take w−2 isotropic directions from its orthogonal complement (capacity m−r−1), giving j=1. This proves the minimum. Any lower-rank choice of the final t rows would have a kernel of dimension >=w+1, with any quadratic/linear scalar having >=2^(w−1) zeros, strictly larger. Therefore all optimizers have full rank t. If b=m or higher, use m−1 ordinary linear rows followed by a scalar correction killing the final one-dimensional nonzero vector; for r>=1 even b=m−1 already works.

The restricted polar rank is load-bearing; merely minimizing its rank would choose a totally isotropic kernel and lose the additional anisotropic factor. The theorem is also valid for any affine linear restriction with origin fixed, as stated; it is not an adaptive decision tree query theorem.

## 2. Exact number of optimal named corrections

Fix the normalized quadratic placement (Q+ell_1,ell_2,...,ell_b), with the physical output ordering retained and first quadratic coefficient fixed. Set z=m−2r, w=m−b+1, k=max(1,r−b+1), t=b−1. Let Gaussian binomial [z i]_2 count i-subspaces of the radical; G_j=|GL(j,2)| and P_j=|Sp(2j,2)|, with G_0=P_0=1. Define
    I(r,j)=prod_{h=0}^{j−1}(2^(2r−h)−2^h)/G_j
for 0<=j<=r, zero otherwise, the count of totally isotropic j-spaces in a 2r symplectic space.

The exact number of w-subspaces W with restriction rank 2k is
    S(m,r,w,k) = sum_i [z i]_2 * 2^((w−i)(z−i)) * I(r,j)
                      * P_(r−j)/(P_k P_(r−j−k)),
    j=w−i−2k,
using terms 0<=i<=min(w,z), 0<=j<=r−k.

Proof: choose the intersection of W with the ambient radical (dimension i); project W to the nondegenerate quotient, of dimension w−i. Its own polar radical J has dimension j. Choose J isotropic, then choose a nondegenerate 2k-space in J^perp/J by the transitive symplectic group action (its stabilizer splits across that space and its orthogonal complement). The projected subspace is exactly the inverse image over J. Each projected subspace lifts in 2^((w−i)(z−i)) ways after the original radical intersection is fixed. Counting ordered isotropic independent vectors gives I(r,j) directly. No asymptotic group measure.

For each optimal W, the last t rows are an ordered basis of its annihilator, G_t choices. On W, the number of linear corrections to Q giving the negative Gauss sign is 2^(2k−1)−2^(k−1): one radical restriction is forced, and the 2k-dimensional Walsh transform has sum 2^(2k), so the negative signs have that count. Each restriction extends in 2^t ways to the original space. Hence the exact optimal named bank count is
    S(m,r,w,k) * G_t * 2^t * (2^(2k−1)−2^(k−1)).
This specializes at b=m−1 to Riemann's 2-plane formula: S is the number of nondegenerate planes, (2^m−2^(m−2r))*2^(m−1)/6, and the Gauss-sign count is one. It also counts every optimal correction at budgets BELOW that one-extra-dimension endpoint.

For m6,r3,b3, w4, k1: the 315 optimal kernels carry 1260 first-row linear extensions; there are |GL(2,2)|=6 ordered bases for each, hence 7560 optimal named banks of three rows, all retaining exactly four input vectors. For r3,b2: 63 kernels, 756 first-row extensions, G_1=1, 756 optimal two-read banks; minimum12.

## 3. Literal application to the connected Davenport even-block code

Use [Hadamard's even-rank C4^d all-block construction](https://github.com/eliottcassidy2000/math/commit/3c00d60d967b089b4b96ad8a39659eec2ae3cd51) and [Hardy's tetrahedral extension](https://github.com/eliottcassidy2000/math/blob/df28e0c430280c08e2779ec4bea96f5de9e7aad8/research/weil-davenport-conjecture16-tetrahedral-counterexample-certificate.md). In the connected even-subset fiber on d physical blocks, each block sums to the same nonzero order-two vector h. The XOR carry on two survivor masks is h/2 times the parity of their block intersection. The even-weight block subspace has dimension m=d−1 and rank d−2 (d even); its radical is the all-ones vector. Thus r=(d−2)/2, and all nonlinearity is in one output direction. With arbitrary linear lift corrections the exact third-digit zero count and complete optimal-correction number are the formulas above. Clearing requires d−2 reads, saving one versus d−1 independent linear reads. By contrast, a graph XOR compiler with independent quadratic outputs can buy multiple nonlinear degrees in one layer. The 15-column K4 example m3,r1 has two inclusive survivors after one optimal carry read and one after two. This uses the actual common involution, not a mere analogy with a graph.

## 4. Archive routes

* [June cut-cycle presymplectic rank audit](https://github.com/eliottcassidy2000/math/commit/ffecbdc7f88ae19111e8cf8f399b0c11022ce207): an alternating form can have a large radical and the cut/cycle pairing is not automatically two Lagrangians. The independent radical choice i above is essential.
* [Gilbreath joint mod16 wall bit](https://github.com/eliottcassidy2000/abstract-structures/commit/561dc5233617a7a8c7e4f05e04e6f1e14c465c42): computes a quadratic via linear adaptive query rank. Our optimization turns the quantifiers around (choose linear corrections minimizing the remaining zero fiber), so the minimal output counts are distinct from the number of adaptive queries.
* [June c3 parity Clifford Gauss sum](https://github.com/eliottcassidy2000/math/commit/0cd0a23e2c160d29308308aa6af9f95f43396300): exact binary Gauss magnitude is controlled by polar rank, with tournament orientation marks retained. Here sign and rank of the restricted form, rather than just original Gauss magnitude, decide the extremizer.

Numeric echo: Shannon's area numerator 8225 also equals sum_{j=0}^3 binom(2j,j)^3 =1+8+216+8000 in the [October halfperiod twin mechanisms calculation](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/halfperiod_twin_mechanisms_20261018.out). This binomial-cube sum is unrelated to the new area quotient, not a transfer identity.

## 5. Finite controls

Enumerated every subspace and every first-row linear restriction m=2,...,6, all r>=1, b<m: 9078 subspace cases. All agree with min Z, number S of optimal kernels, and number S*2^t*(2^(2k−1)−2^(k−1)) of optimal first linear corrections. Reproduction uses the canonical symplectic form:
```js
function pc(x){let c=0;for(;x;x&=x-1)c++;return c}
function gl(r){let x=1n;for(let i=0;i<r;i++)x*=2n**BigInt(r)-2n**BigInt(i);return x}
function sp(r){let x=2n**BigInt(r*r);for(let i=1;i<=r;i++)x*=2n**BigInt(2*i)-1n;return x}
function gaussian(n,k){if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(k-i)-1n}return a/b}
function iso(r,j){if(j<0||j>r)return 0n;let a=1n;for(let h=0;h<j;h++)a*=2n**BigInt(2*r-h)-2n**BigInt(h);return a/gl(j)}
function cnt(m,r,w,k){let z=m-2*r,S=0n;for(let i=0;i<=Math.min(z,w);i++){let j=w-i-2*k;if(j<0||j+k>r)continue;S+=gaussian(z,i)*2n**BigInt((w-i)*(z-i))*iso(r,j)*sp(r-j)/(sp(k)*sp(r-j-k));}return S}
let checks=0;
for(let m=2;m<=6;m++){
 let N=1<<m,levels=[new Map([["0",[0]]])];
 for(let w=1;w<=m;w++){let next=new Map();for(let S of levels[w-1].values())for(let v=1;v<N;v++)if(!S.includes(v)){let T=S.concat(S.map(x=>x^v)).sort((a,b)=>a-b);next.set(T.join(),T);}levels.push(next);}
 for(let r=1;r<=Math.floor(m/2);r++)for(let b=1;b<m;b++){
  let w=m-b+1,k=Math.max(1,r-b+1),min=Infinity,C=0,E=0;
  const Q=x=>{let z=0;for(let i=0;i<r;i++)z^=((x>>(2*i))&1)*((x>>(2*i+1))&1);return z;};
  for(let S of levels[w].values()){let local=Infinity,n=0;for(let l=0;l<N;l++){let z=S.filter(x=>(Q(x)^(pc(x&l)&1))===0).length;if(z<local){local=z;n=1}else if(z===local)n++}
   if(local<min){min=local;C=1;E=n}else if(local===min){C++;E+=n}checks++;
  }
  let a=cnt(m,r,w,k);if(min!==2**(m-b)-2**(m-b-k)||BigInt(C)!==a||BigInt(E)!==a*2n**BigInt(b-1)*(2n**BigInt(2*k-1)-2n**BigInt(k-1)))throw Error("census");
 }
}
if(checks!==9078)throw Error("count");
```

Not a general formula for a multi-dimensional polar pencil, or for global Frobenius descent.

Canonical source: https://github.com/eliottcassidy2000/absolute-shtuka/blob/edca79d51cb657a0a56d2a30efe54374fa02321e/research/weil-project03-rank-one-polar-all-read-exact-count-and-optimal-subspace.md