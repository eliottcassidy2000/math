# Wild minimum Artin witnesses: all Frobenius filtration layers and the record-minimum clock

Extends [Euler's first bad-prime family](https://github.com/eliottcassidy2000/math/commit/9bae09bdc9077bf773f2a6bba80ff0b2f77e80fa), his [first filtration distinction](https://github.com/eliottcassidy2000/math/commit/814bbc56afd2033ef6d082adb9ebdeabd5c32519), and complements [Shannon's standard-type criterion](https://github.com/eliottcassidy2000/math/commit/249c8c7dee835da628019d076758f52a793f9554/research/shannon-determinant-bad-prime-artin-standard-type-frobenius-criterion.md). This is an exact family inside the minimum hidden Fitting witnesses, not a classification of the entire marked moduli or a proof of a period theorem.

Let k be a perfect field of characteristic p, n=p^j, and let h(u)=1+sum_(r=1)^(n-1) c_r u^r. Work with

    A_h = k[[t,u]]/(t^n-h(u)u^n, t u^(n+1)).

Every ring in the family has length n^2+2n and detects t^n u^n=u^(2n) after killing (t^(n+1)u,tu^(n+1)). Its normal basis consists of 1,u,...,u^(2n) and t^i u^l (1<=i<n,0<=l<=n). Reducing t^n never lowers total degree; the maximal-ideal filtration is exactly the span of basis monomials of degree at least the indicated index.

## Full filtered Frobenius image

For P=p^k, 1<=k<=j, set m=n/P, and define

    r_k = min {r: c_r != 0 and P does not divide r}, or infinity.

The intrinsic filtered subspace Frob^k(A_h) intersect m_A^s has a basis whose leading degrees are:
1. the degrees of all basis monomials with BOTH exponents divisible by P;
2. the extra progression n+r_k, n+r_k+P, ..., <=2n, omitted for r_k=infinity.

Consequently

    dim Frob^k(A_h) = m^2+2m + [r_k finite]*(m-floor(r_k/P)).

Proof: because k is perfect, Frob^k(A_h) is the vector span of the Pth powers of the monomial basis. Every baseline monomial is itself such a power. A t exponent crossing n can be reduced using t^n=h(u)u^n. If a positive t power remains, every nonconstant term of h vanishes after multiplication by t u^(n+1), so it adds no new direction. If the t exponent is 2n, only u^(2n) survives, already in the baseline. Thus all additional powers are pure-u expressions u^(n+lP)h(u) for l>=0. Subtract their entire part with exponents divisible by P using the baseline. If the remaining polynomial is zero nothing is added. Otherwise its first term has exponent n+lP+r_k with nonzero coefficient. The surviving shifts have distinct first degrees (not divisible by P); they are independent of one another and of the baseline. The normal-form total-degree property then proves the asserted filtered jumps, not merely ranks. At P>n the only further nontrivial possibility is p=2,P=2n giving span{1,u^(2n)}; all later maps have rank one.

For a monomial h=1+c u^r, r in [1,n-1], r_k is infinity until k>v_p(r), then equals r. Hence the top nth-Frobenius rank is four in every twisted case, but its leading degrees are exactly {0,n,n+r,2n}. The n-1 possible r are pairwise different abstract algebra types, plus the homogeneous algebra (rank three). The full unmarked rank sequence alone separates (n-1)/(p-1) monomial classes, plus the homogeneous one: for each valuation v of r the first positive extra appears at k=v+1, and its size determines floor(r/p^(v+1)); the omitted nonzero digit has p-1 choices. In particular for p=2 even the *ranks without filtered positions* already distinguish all n monomial types. This extends the first bad-prime jump across the entire tower of p-power exponents.

## Exact count of possible filtered signatures in this slice

For arbitrary h, a signature is exactly the sequence (r_1,...,r_j); each r_k is recoverable as the first non-grid jump at level k. At stage v=0,...,j-1, either retain the previous record or introduce a new smaller index r with v_p(r)=v. Every such strictly descending record sequence is realizable: use h whose support consists exactly of its finite record updates, all coefficients 1. Thus the count is not just a lower bound on possible signatures; it is exact for these filtered observations.

A one-dimensional state DP counts them without enumerating 2^(n-1) supports. Use n as infinity, initially M[n]=1. At stage v leave every M[r] unchanged, and for each r with v_p(r)=v additionally add sum_(s>r)M[s] to the new M[r]. The suffix sums compute the whole stage simultaneously. The first values for j=1,...,6 are

    p=2: 2,5,16,69,430,4137
    p=3: 3,15,135,2511,107775,11311263
    p=5: 5,65,2565,368065,209770565,495524808065.

Different filtered signatures force nonisomorphic abstract local rings; equality of signatures does not imply isomorphism. Thus already the unit-only slice has exponentially many hidden wild comparison profiles at the SAME minimal Artin length. The recurrence is a p-adic record staircase: finer precision may reveal a smaller previously hidden exponent, but cannot lose a previously visible one.

## Exact replay

```js
function pivots(A,p){let piv=new Map();for(let v of A){v=v.slice();for(let j=0;j<v.length;j++)if(v[j]){if(piv.has(j)){let w=piv.get(j),x=v[j];for(let i=j;i<v.length;i++)v[i]=(v[i]-x*w[i]+p*p)%p}else{let x=1;while(x*v[j]%p!==1)x++;for(let i=j;i<v.length;i++)v[i]=v[i]*x%p;piv.set(j,v);break}}}return [...piv.keys()]}
function test(p,j,S,k){let n=p**j,P=p**k,B=[];for(let i=0;i<n;i++)for(let j=0;j<=(i===0?2*n:n);j++)B.push([i,j]);B.sort((a,b)=>a[0]+a[1]-b[0]-b[1]||a[0]-b[0]);let idx=new Map(B.map((a,i)=>[a.join(","),i]));let C=B.map(([i,j])=>{let w=i*P,z=j*P,a=Math.floor(w/n),b=w%n,v=Array(B.length).fill(0);if(a>2)return v;for(let r of (a===1?[0,...S]:[0])){let key=[b,z+a*n+r].join(",");if(idx.has(key))v[idx.get(key)]=1}return v});let got=pivots(C,p).map(i=>B[i][0]+B[i][1]).sort((a,b)=>a-b);let ex=B.filter(([i,j])=>i%P===0&&j%P===0).map(([i,j])=>i+j);let r=S.filter(x=>x%P!==0).sort((a,b)=>a-b)[0];if(r!==undefined)for(let a=n+r;a<=2*n;a+=P)ex.push(a);ex.sort((a,b)=>a-b);if(got.join()!=ex.join())throw {p,j,S,k,got,ex};return got.join(",")}
for(let [p,j] of [[2,1],[2,2],[2,3],[3,1],[3,2],[5,1]]){let n=p**j,M=new Set();for(let mask=0;mask<1<<(n-1);mask++){let S=[];for(let i=1;i<n;i++)if(mask>>(i-1)&1)S.push(i);let sig=[];for(let k=1;k<=j;k++)sig.push(test(p,j,S,k));M.add(sig.join(";"))}console.log({p,j,n,profiles:M.size})}
function profiles(p,j){let n=p**j,M=Array(n+1).fill(0n);M[n]=1n;for(let v=0;v<j;v++){let N=M.slice(),suffix=0n;for(let r=n-1;r>=1;r--){suffix+=M[r+1];if(r%p**v===0&&r%p**(v+1)!==0)N[r]+=suffix}M=N}return M.reduce((a,b)=>a+b,0n)}
```

The matrix test covers every support through n=9 in the listed cases and agrees with the formula: 2,5,16 for p=2, 3,15 for p=3, and 5 for p=5,j=1. It uses the actual multiplication basis and row-echelon leading positions, not the derived formula as its ground truth.

Archive echoes: [wild Frobenius cluster-tree Smith normalization](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) keeps the ramified matrix rather than a scalar root; [guarded geometric Ferrers intersection carries](https://github.com/eliottcassidy2000/math/blob/54039b08648f29cd42ec19f12b914baaaed0b003/research/eight-plane-determinant-ferrers-guarded-carry-intersections.md) retain a full mixed box and exact border; [marked exponent-character pullback](https://github.com/eliottcassidy2000/math/commit/58a738456e59b86f3e43060f03b2f09f91efcfc8) separates the number of lost digits from those moved into the actual next center. Here Frobenius records exactly which leading off-grid term becomes visible at each p-adic scale.
