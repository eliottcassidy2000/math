# Exact horizontal support of clean-fiber clique extensions

**Status: PROVED.** The projected set of all possible common-neighbor fibers of a fixed clean good-fiber clique is either empty, an affine subspace modulo the pairing direction, or that subspace with one point removed. This yields slightly sharper universal caps but **does not change the scalar seam floor** on replay. It identifies what can still be gained by looking beyond a single clique.

Use the [signed polar count](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md). Here the objective is horizontal *addresses*, with at most one row lift allowed per address, rather than the total number of eligible lifts. No degree bound is imposed on the row covectors.

## The full address test

In the split space of lifts (y,z), let Q(y,z)=y·z and B its polar form. Fix a nonzero horizontal direction d. A good fiber is a pair of rows at addresses differing by d, with good comparison internally. In a clean good-fiber clique all comparisons on all its rows are good. Translate one representative to zero. Write the other representatives u_i, i=1,…,a−1, and all partner differences v_i, i=0,…,a−1, whose horizontal part is d. Put w_i=v_i+v_0, which is vertical. Write y_i for the horizontal part of u_i.

A candidate lift z' of an additional neighboring row must satisfy
     
    B(z',u_i)=1;  B(z',v_0)=1;  B(z',w_i)=1;  Q(z')=1.

These follow directly by comparing to the anchor, every representative and every partner; conversely they suffice. In the given clique, B(u_i,w_j)=1+δ_ij and B(v_0,w_j)=0. Therefore the pairing matrix between the y_i and the w_j is I+J of size a−1.

**First rank test.** If the w_i are dependent then their only possible dependence is their sum, and this can occur only for even a: the kernel of I+J is zero in even dimension and the all-ones line in odd dimension. In the dependent case their required values sum to one, impossible. So there cannot be a candidate row.

**Second rank test, genuinely a fiber test.** The horizontal vectors d,y_i must be independent if there is a candidate *fiber*. For odd a this is automatic by the even-dimensional invertible I+J and nonzero d. For even a, a possible relation must say that the sum of the y_i is either zero or d. Then the corresponding sum of the u_i, possibly plus v_0, is a vertical vector v with B(v,v_0)=1. Its prescribed value against any candidate row is fixed by the displayed equations. But the two rows of a new fiber differ horizontally by d, so their evaluations against this vertical v differ by one. They cannot both qualify. This rules out a rank-deficient clique even if it has individual neighboring rows.

Assume both ranks are full and let P=span(d,y_1,…,y_(a−1)). The equations from the independent vertical w_i cut out an affine set of admissible horizontal addresses of dimension r−a+1, invariant under translation by d. At any such address y, the remaining polar equations for the vertical coordinate are independent, with normal space P. If y∉P, the equation Q=1 cuts a nonempty half of the vertical solution space, since its defining linear functional on the vertical freedom is nonzero. Thus both addresses of each such candidate fiber are viable.

If a is even, none of the admissible addresses are in P: the sum of their required w_i readings is one, while it vanishes everywhere on P. If a is odd, the invertible I+J shows that just one address fiber is in P, represented by y=Σ_i y_i. For this address, use the lift p=Σ_i u_i. Any vertical difference from p has Q zero, so the required quadratic value equals Q(p)+B(z',p)=(a−1)/2 mod 2. For the other address use p+v_0: both Q(p) and the affine B value change by one, giving the same forced value. So this sole fiber is excluded exactly when a≡1 mod 4.

Finally any two qualifying lifts at paired addresses make a good comparison: their sum differs from v_0 by a vertical vector, its pairing with v_0 is zero because both have B(z',v_0)=1, and hence its Q value equals Q(v_0)=1. This proves exact attainability of the local support. One can assign lifts at every supported new fiber simultaneously if **only** its comparisons to the old clique and its own pair are required, because those assignments are independent. Nothing here requires the newly assigned fibers to be mutually clean.

In short, if the two rank tests pass then the exact number of potential additional fibers is

    2^(r−a) − 1_(a ≡ 1 mod 4);

otherwise it is zero. The proof also recovers all actual permissible addresses, not just their number.

## What this does and does not buy

For even a the address cap improves by a factor of two over a bound allowing the one-dimensional rank defect. For a≡1 mod 4 it subtracts the forced quadratic hole from the prior address count. The caps for the other class agree. The smallest common-neighbor cap can still be the signed lift count, so retain the minimum of the two. For example at rank fourteen, the resulting caps at a=5,…,14 are 511,256,128,64,31,16,8,4,1,0. Replacing the address cap by this list in Shannon’s full recurrence leaves its 16,767,578 raw floor unchanged. At its minimizing occupancy m=5754, the recurrence contribution from the clean graphs is only 16,766,894, and the active bound is the affine half-count 16,767,578. Improving a single-clique cap is not by itself a way around that active bound. This is a locally exact separation of rank loss, one quadratic hole, and global compatibility; it does not assert the current best global bracket from the coupled rectangle argument.

## Independent finite control

The replay grows clean cliques on partially assigned boards, enumerating all lifts for potential new neighbors in dimensions 3 through 7. It checks both full rank cases and cases where one rank fails. It makes no claim that its seed walks enumerate all cliques.

```js
function pc(x){let t=0;for(;x;x&=x-1)t++;return t}
const dot=(x,z)=>pc(x&z)&1;
const good=(u,v)=>dot(u[0]^v[0],u[1]^v[1])===1;
function rank(xs,r){const b=Array(r).fill(0);let k=0;for(let x of xs){for(let j=r-1;j>=0;j--)if((x>>j)&1){if(b[j])x^=b[j];else{b[j]=x;k++;break;}}}return k}
function fibers(P,r,d){
 const q=1<<r,out=[];
 for(let y=0;y<q;y++){
   if(y>(y^d)||P.some(p=>p[0]===y||p[0]===(y^d)))continue;
   const L=[],R=[];
   for(let z=0;z<q;z++){
     if(P.every(p=>good(p,[y,z])))L.push(z);
     if(P.every(p=>good(p,[y^d,z])))R.push(z);
   }
   if(!L.length||!R.length)continue;
   if(!L.every(z=>R.every(w=>good([y,z],[y^d,w]))))throw Error("partners");
   out.push([y,L[0],R[0]]);
 }
 return out;
}
let state=155209;
const rand=n=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state%n};
let seen={};
for(let r=3;r<=7;r++)for(let rep=0;rep<16;rep++){
 const d=1,x=2*rand(1<<(r-1)),p=rand(1<<r),q=rand(1<<r);
 const P=[[x,p],[x^d,(q&~1)|((p^1)&1)]];
 for(let a=1;;a++){
   const F=fibers(P,r,d);
   const rho=rank([d,...Array.from({length:a-1},(_,i)=>P[2+2*i][0]^P[0][0])],r);
   const w=rank(Array.from({length:a-1},(_,i)=>P[2+2*i][1]^P[3+2*i][1]^P[0][1]^P[1][1]),r);
   const k=a%4===1?1:0, e=rho<a||w<a-1?0:Math.max(0,2**(r-a)-k);
   if(F.length!==e)throw Error(JSON.stringify({r,a,rho,e,count:F.length}));
   const k0=r+","+a+","+rho+","+w;seen[k0]=(seen[k0]??0)+1;
   if(!F.length)break;
   const [y,u,v]=F[rand(F.length)];P.push([y,u],[y^d,v]);
 }
}
console.log(seen);
```
