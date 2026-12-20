# One shared cubic variable reduces the full counter menu to a rank triangle

This extends [Hardy's two-cubic menus](https://github.com/eliottcassidy2000/math/blob/06516b01586e3bc838b40f443d08d55eb530ba56/research/hardy-gilbreath-two-cubic-plateau-exact-counter-menus.md). Let the certified dyadic facing register be F(x,y)=Q(x,y)+xP(y) over F₂, where x is one named shared variable, y has n coordinates, Q ranges through all quadratic polynomials, and P is a fixed quadratic homogeneous part with alternating rank 2s. Thus arbitrarily many cubic marks are allowed if all share x. Put W=2^n.

The **exact opposite-count menu** is obtained by summing one weight from each W-site slice. If their alternating ranks are 2r and 2t, use the weight menus
```
L(r)={W/2−W/2^(r+1), W/2+W/2^(r+1)} ∪ {W/2 if 2r<n}
```
and L(t). Use every r,t≤floor(n/2) with |r−t|≤s≤r+t. The sole exception is n=2, r=t=s=1. This menu is exact when the quadratic part is unrestricted, and a safe outer menu if there are additional linear screens. Two cubics sharing exactly one variable have s=2. On the minimal 32-cell plateau they give precisely 6,8,…,26; on 128 cells the menu is already noninterval. For s>0 the minimal lit fraction of the entire register is (1−2^(−s))/4. At s=2 this is 3/16, not the generic degree-three 1/8 floor.

## Why the rank triangle suffices

The slices have polar matrices A and A+B, where B is the polar matrix of P. Their linear terms and constants are independently selectable using the affine part in y of Q and the terms x times affine in y. The familiar two quadratic weights come from their polar rank; the balanced option occurs exactly when the radical is nontrivial and the affine part can be nonconstant on it after subtracting the origin value.

Necessity of the rank inequalities follows by rank subadditivity on the triple A,B,A+B. To prove sufficiency we may permute the three half-ranks and arrange r≤t≤s in this paragraph only: permutation is realized by taking another ordered generating pair of the same triple. Any prescribed B of the same rank is reached by a simultaneous congruence. Construct a direct sum on at most 2s variables, padding with zeros. Put u=r+t−s. For u=0 use the two disjoint families of symplectic pairs, supplying rank on exactly two of the three matrices at each pair. For u≥2, first make a common nonsingular block of half-rank u in all three. In paired coordinates, use off-diagonal blocks I, M, I+M, all invertible; take M to be block diagonal with companion matrices of irreducible binary polynomials of degrees 2 and 3, which suffice for every u≥2. Then the remaining ranks r−u,t−u are disjoint and sum to s−u. For u=1 and s>1, absorb one extra unequal pair into a four-dimensional block of ranks (1,2,2), up to permutation. For example use x₁x₃ and x₁x₂+x₃x₄, whose sum is still nonsingular. Add the remaining disjoint pairs. When all ranks are 1, dimension three works via x₁x₂ and x₁x₃, but dimension two has just one nonzero alternating form, explaining the exception.

To minimize the sum, choose the two lower weights. This maximizes 2^(−r)+2^(−t), and r=0,t=s wins: when both ranks are positive the sum is at most one. Taking Q=0 attains the minimum after choosing the permitted affine constants for the actual P.

Finite check: exhaustively enumerated all alternating matrices through n=6 and all half-ranks of B. No rank pairs outside the stated menu appeared and all allowed pairs occurred. The following small menu replay also illustrates how holes first appear. These are counter constraints after binary certification, not claims about which plateau occurs on the prime-2 wall.

```js
console.log((()=>{
function menu(n,s){let W=2**n,M=new Set();const wt=r=>[W/2-W/2**(r+1),W/2+W/2**(r+1),...(2*r<n?[W/2]:[])];for(let r=0;2*r<=n;r++)for(let t=0;2*t<=n;t++)if(Math.abs(r-t)<=s&&s<=r+t&&!(n===2&&r===1&&t===1&&s===1))for(const a of wt(r))for(const b of wt(t))M.add(a+b);return [...M].sort((a,b)=>a-b)}return [[4,2],[5,2],[6,2],[6,3],[8,4]].map(([n,s])=>[n,s,menu(n,s)]);
})());
```
