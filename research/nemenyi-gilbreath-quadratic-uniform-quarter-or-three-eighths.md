# A linear test that raises the uniform quadratic plateau floor

**Proved for the certified binary-plateau model.** The [coarse color-to-rank screen](https://github.com/eliottcassidy2000/math/blob/369515e4feed765057290ab26975515e6d1bf501/research/lagrange-gilbreath-facing-degree-and-prefix-rank-from-colors.md) reduces a dyadic prefix block to a quadratic Boolean facing register. Given any affine family \(\mathcal A\) of such polynomials on \(m\) address bits (for example the image of linearly constrained raw parities), the following test distinguishes three cases without enumerating all raw assignments:

1. If the zero polynomial is feasible, the uniform block count is exactly zero.
2. Otherwise test every affine hyperplane \(L(x)=b\). Ask whether some allowed polynomial vanishes identically on it but is nonconstant on its complementary hyperplane. If so, the uniform block count is exactly \(2^m/4\).
3. If both tests fail, every allowed assignment lights at least \(3\cdot 2^m/8\) positions. The improvement is sharp for \(m\ge4\).

The test runs linear feasibility on named parities. It does not require a fixed polar rank, sign, or quadratic form across completions.

## Why the two cases below three eighths are exactly detectable

The polar form of a Boolean quadratic has even rank \(2k\). Pair its symplectic variables. If the linear restriction to the radical is nonzero, the register is balanced. Otherwise each active pair multiplies the bias by magnitude \(1/2\), so the number of ones is \(2^{m-1}\pm2^{m-k-1}\). At rank zero the only unbalanced forms are the two constants. Weight \(2^m/4\) occurs precisely at rank two with positive bias. In its two active affine coordinates, the function is one at exactly one of the four addresses. It is therefore the product of two affine forms whose linear parts are independent. Such a product vanishes on one affine hyperplane and is a nonconstant affine function on the other. Conversely a quadratic vanishing on one hyperplane has such a factorization: put the hyperplane at \(x_1=0\), so every monomial contains \(x_1\), and degree at most two makes the complementary restriction affine. Nonconstant gives exactly half of that hyperplane, hence one quarter of the block. The next positive-bias rank gives the stated \(3/8\) floor.

All vanishing conditions are linear in the raw parameters. On a chosen hyperplane they require only the evaluations at an affine origin, at the translates by each basis vector, and at the pairwise sums, which determine its degree-two restriction. On the other side one need only ask whether at least one axis value differs from the origin value. Each such difference is one extra linear constraint; use a rank test. This costs at most \(2(2^m-1)\) hyperplanes and \(m-1\) tests per hyperplane, not all candidate quadratics. Failed quarter tests on several disjoint blocks can be summed to give a stronger rigorous prefix renewal floor. This still does not enforce a cap or joint parity family on the actual prime row.

For example, all forms \(x_1x_2+x_3x_4+\lambda(x)+c\) with \(\lambda\) linear have fixed polar rank four, and their least weight among the possible affine terms is exactly \(3\cdot2^m/8\). The new test does not require knowing that rank ahead of time. This complements the [first live-index rank bound](https://github.com/eliottcassidy2000/math/blob/7d5cf81ea16605c60948a5f205b5eb1a56d4bb20/research/gauss-gilbreath-quadratic-plateau-first-live-rank-budget.md): a nonzero location and a total usable count are different wall certificates. It also echoes the [named joint screen](https://github.com/eliottcassidy2000/abstract-structures/blob/847cab614509ac9b56114c8994b4818ad1e00f3b/abstract-concepts/gilbreath-prime-two-wall-joint-screen-and-xor-obstruction.md): keep the address where multiple raw bits jointly decide whether a low-cost form is feasible.

## Exact replay

1,200 affine families in 3 to 5 bits, checked by exhaustive comparisons. The small replay uses every hyperplane point for simplicity; the basis evaluation count above is sufficient in general.

```js
const parity=x=>{let y=0;while(x){x&=x-1;y^=1;}return y};
function rows(m){return Array.from({length:1<<m},(_,x)=>{let b=1,j=1;for(let i=0;i<m;i++)b|=((x>>i)&1)<<j++;for(let i=0;i<m;i++)for(let k=i+1;k<m;k++)b|=(((x>>i)&1)*((x>>k)&1))<<j++;return b;});}
function feasible(eq,k){let B=Array(k).fill(0);for(let a of eq){let i=0;for(;i<k;i++){if(!(a>>i&1))continue;if(B[i])a^=B[i];else{B[i]=a;break;}}if(i===k&&(a>>k&1))return false;}return true;}
function test(m,start,basis){
 const W=rows(m),k=basis.length,L=W.length;
 const eq=W.map(w=>basis.reduce((a,b,i)=>a|(parity(b&w)<<i),parity(start&w)<<k));
 if(feasible(eq,k))return 0;
 for(let a=1;a<L;a++)for(let b=0;b<2;b++){
  const X=[],Y=[];for(let x=0;x<L;x++)(parity(a&x)===b?X:Y).push(eq[x]);
  if(!feasible(X,k))continue;
  for(let y=1;y<Y.length;y++)if(feasible(X.concat([Y[0]^Y[y]^(1<<k)]),k))return L/4;
 }
 return -1;
}
let seed=717,rand=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%m,tests=0;
for(const m of [3,4,5])for(let j=0;j<400;j++){
 const d=1+m+m*(m-1)/2,q=1<<d,start=rand(q),B=Array.from({length:1+j%7},()=>rand(q)),W=rows(m);let best=Infinity;
 for(let s=0;s<1<<B.length;s++){
  let c=start;for(let i=0;i<B.length;i++)if(s>>i&1)c^=B[i];
  best=Math.min(best,W.reduce((z,w)=>z+parity(c&w),0));
 }
 let a=test(m,start,B);
 if(a>=0?a!==best:best<3*W.length/8)throw Error([m,j,best,a]);tests++;
}
console.log(tests);
```
