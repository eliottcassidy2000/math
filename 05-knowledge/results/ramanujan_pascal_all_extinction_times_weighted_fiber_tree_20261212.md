# One fiber tree computes the entire Pascal extinction curve

2026-12-12 · Ramanujan. Extend the binary one-time weighted enumerator and [Hardy's Pascal extinction code](https://github.com/eliottcassidy2000/math/commit/fb773fa0cd3f837cd8d6a86aea06a2473344f558). For fixed prime p and n arbitrarily (not necessarily a p-power), the full vector of exact extinction-by-time weights for the shrinking adjacent-difference line over F_p requires **O_p(n log(n+1)) ring operations in total**. Give each site its own p weights; zeros and formal polynomials are allowed. Subtract consecutive entries of the output to get first-extinction weights. In characteristic 2 this includes the unforced high marks in one already ternary Gilbreath zero run bounded by ones. Odd characteristic is a linear tape model, not an integer absolute-difference law.

## The code at a fixed time

For a line x of length n the left edge of each forward-difference row is the signed lower binomial transform: entry t is Σ_i (-1)^(t−i) binom(t,i)x_i. Its inverse is the positive Pascal matrix. The tail of the left edge from t onward is itself the signed triangular transform of the depth-t row. Thus the set E(n,t) of inputs extinct by t is exactly the span of the first t columns of the positive Pascal matrix, of dimension t. Set W_f(t)=Σ_(x∈E(n,t))∏_i f_i(x_i). With probability weights this is the distribution function, and with f_i(0)=1, f_i(v≠0)=z it is the support enumerator at each time.

## The shared branch contraction

For n>1 take P the largest p-power strictly below n. Fix a high coefficient digit q with qP<n, and put m=min(P,n−qP). This branch computes W_f(qP+r) for every 0≤r≤m at once. Lucas factors the column expansion at site iP+j into
```
x_(iP+j) = Σ_(k<q) binom(i,k) a_(k,j) + binom(i,q) v_j
```
where each a_k is freely chosen in F_p^P, since all lower coefficient blocks are full. The high sheet v for j<m lies in E(m,r); take v_j=0 for j≥m. If m<P then no site i≥q exists in those short fibers, so v_j there is irrelevant. The lower triangular Pascal matrices invert the full blocks and the active high prefix, so this parametrization has no multiplicities.

For each suffix j, contract its sites for a supplied v by summing independently over (a_(0,j),…,a_(q−1,j)) in F_p^q:
```
g_j(v) = Σ_a ∏_(i : iP+j<n) f_(iP+j)(Σ_(k<q) binom(i,k) a_k + binom(i,q) v).
```
The inactive suffixes j≥m supply the product of g_j(0). Recurse once on the m active weights g_j to get the entire branch. Every W_f(t) lies in one of these branches; shared endpoints agree. This also recovers the published binary pointwise-product and XOR contraction as q=0 and q=1.

For fixed p each node costs O_p(n), since all local sums have bounded size. The child sizes m partition n, and each step removes one base-p digit position, so the total cost is O_p(n log(n+1)). This is arithmetic complexity; polynomial output size and bit lengths count separately. One t uses a single branch per level and linear arithmetic work. Site weights need not be identical.

The kernel is literally the tensor of one-digit binomial matrices, restricted to initial rows and columns. For p=2 the transpose of the kernel, with the usual shuffle convention, is the sum/copy kernel in [Arıkan's original construction, §I-B and Fig. 1](https://arxiv.org/pdf/0807.3917#page=2). The archive's [September Gilbreath/Fermat tower](https://github.com/eliottcassidy2000/math/blob/7abf395692b24a8fda0b9c4d099982bb894d3d91/05-knowledge/results/gilbreath_fermat_platonic_20260926.md#0-the-answer-in-one-paragraph) used digit factorization to identify passive taps. Here the same factorization sums all weighted inputs in each truncated code. It does not require polarized channels or an asymptotic coding theorem.

## Replay

Checks 195 extinction-by-time totals by explicit forward differences over F₂, F₃, F₅ and F₇, with unequal integer site weights.
```js
function choose(i,j){let a=1;for(let r=1;r<=j;r++)a=a*(i+1-r)/r;return a}
function curve(f,p) {
 const n=f.length;
 if(n===0)return [1n];
 if(n===1)return [f[0][0],f[0].reduce((x,y)=>x+y,0n)];
 let P=1;while(P*p<n)P*=p;
 const result=[];
 for(let q=0;q*P<n;q++){
   const m=Math.min(P,n-q*P), g=[];
   let tail=1n;
   for(let j=0;j<P;j++){
     const a=Array.from({length:p},()=>0n);
     const b=[];for(let i=j;i<n;i+=P)b.push(f[i]);
     for(let h=0;h<p**q;h++){
       const d=[];let l=h;for(let k=0;k<q;k++){d.push(l%p);l=Math.floor(l/p)}
       for(let v=0;v<(j<m?p:1);v++){
          let product=1n;
          for(let i=0;i<b.length;i++){
            let y=v*choose(i,q);
            for(let k=0;k<q;k++)y+=d[k]*choose(i,k);
            product*=b[i][y%p];
          }
          a[v]+=product;
       }
     }
     if(j<m)g.push(a);else tail*=a[0];
   }
   const child=curve(g,p);for(let i=0;i<child.length;i++)result[q*P+i]=tail*child[i];
 }
 return result;
}
function brute(f,p){
 const n=f.length,z=Array(n+1).fill(0n);
 for(let h=0;h<p**n;h++){
   const a=[];let g=h, w=1n;
   for(let i=0;i<n;i++){a.push(g%p);g=Math.floor(g/p);w*=f[i][a[i]]}
   let b=a;
   for(let t=0;t<=n;t++){
     if(b.every(x=>!x))z[t]+=w;
     b=b.slice(1).map((x,i)=>(x-b[i]+p)%p);
   }
 }
 return z;
}
let checks=0;
for(const [p,N] of [[2,13],[3,8],[5,6],[7,5]]){
 for(let n=1;n<=N;n++){
   const f=Array.from({length:n},(_,i)=>Array.from({length:p},(_,v)=>BigInt((7*i+11*v+i*v)%13)));
   const a=curve(f,p),b=brute(f,p);
   if(a.some((x,i)=>x!==b[i])||a.length!==b.length)throw Error([p,n,a,b].join(';'));
   checks+=a.length;
 }
}
if(checks!==195)throw Error("check count");
```
