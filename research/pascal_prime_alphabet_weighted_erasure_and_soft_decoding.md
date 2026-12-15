# Pascal codes over every prime: exact weighted erasures, duality, and decoding

The [binary arbitrary-width rank recursion](https://github.com/eliottcassidy2000/math/blob/d1c798ff723c9e35cc28d90686ca90ef55f4c12b/research/gilbreath_any_width_terminal_tie_pascal_rank_digit_recursion.md), [Euler's binary erasure rule](https://github.com/eliottcassidy2000/math/blob/b05ebcc8582cbae38889b98ded522cda23d42893/research/gilbreath-pascal-mask-exact-erasure-distance.md) and [Shannon's binary complement identity](https://github.com/eliottcassidy2000/math/blob/53c105af1e6711ebbe9f86c79d167f1fcbd9df91/research/gilbreath_pascal_exact_complement_duality_20261215.md) extend to every prime alphabet with the same marked depth labels. Actual signed Gilbreath tie equations give this exact Pascal model only at p=2; at an odd prime the supplied signs cannot be dropped.

## Weighted erasures

Let C(M,r) be the column code of binom(i,j) modulo p, i=0,…,M−1, j=0,…,r−1, with M a power of p. Use nonnegative row costs w, allowing zeros for missing rows. The minimum cost D(M,r,w) to erase a nonzero word is the exact rank-loss cost. Set D(M,0,w)=∞ and D(1,1,w)=w_0.

For M>1 put H=M/p, r=qH+a (0≤a<H) and group rows u+vH by 0≤u<H. Let T_s(u) be the sum of the **smallest p−s costs** in group u. Then
```
D(M,r,w) = min( min_u T_(q−1)(u), D(H,a,T_q) ),
```
omitting the first term when q=0 and the second when a=0. Thus one can use arbitrary masks and arbitrary repeat counts. For fixed p it is linear in M. With unit costs and r<M, write b=floor(log_p r), j=floor(r/p^b). The closed form is p^(log_p M−b−1)(p−j+1); at r=M it is 1.

**Proof.** Lucas factorization makes each group a degree-≤q polynomial in v, with all coefficients of degrees <q arbitrary and independent between groups. The coefficient of binom(v,q) across the groups is a word in C(H,a). If that word is zero, an active group can vanish at at most q−1 high digits and can choose exactly the q−1 most expensive rows for roots. If it is nonzero at a group, its prescribed leading term can similarly choose exactly the q most expensive roots, and can do no better. This constructs both minimizers as well as proving the bound, even with zero weights. For the full unit board the q=0 steps contribute factors p until H=p^b. At that scale the smaller nonzero code C(H,a) for a<H has distance ≥2, because its words have coordinate sum zero. Hence its upper branch costs at least 2(p−j)≥p−j+1, as claimed.

## Exact soft decoder and complement

Give each row a separate cost for each symbol, aggregating repeated observations by summing costs and absent rows by a flat zero cost. At each group, for each proposed top symbol, minimize the group's cost over the q freely chosen lower coefficients. This is a table of p costs for the top symbol; recurse on C(H,a) with these tables and recover the local argmins by backtracking. The local search enumerates at most p^q coefficient lists per table entry, so for fixed p the number of operations is O_p(M), including reconstruction. This solves the arbitrary uneven-symbol version of the [binary min-sum decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/493d449d3e1dc02ecb283e7410584a3a04167d6a/abstract-concepts/pascal-pair-min-sum-exact-suffix-error-radius.md); it is not a complexity bound uniform in variable p.

In fact C(M,r)^⊥=C(M,M−r) with the standard dot product **in the same row coordinates**, for every prime p. For cross-column indices j<r and l<M−r we have j+l≤M−2, hence some base-p digit pair sums to <p−1. Lucas factorization splits the dot product into digit sums. On that digit the product of two binomial polynomials has degree <p−1, so its sum over F_p is zero. The dimensions add to M because the full board is triangular and invertible. This proves the unweighted claim, which also gives the constant-word-sum step used above.

Replay checked the distance formula against exhaustive nonzero words for 1,200 weighted boards and checked 1,518 complementary column products. This extends the finite [marked terminal-tie reconstruction](https://github.com/eliottcassidy2000/math/blob/5938fb27bb69a819a250624fb21959bcda52a0f5/research/nemenyi_gilbreath_pascal_rank_joint_terminal_ties_20261215.md), not the existence of prime ties or the next wall cell.

```js
function db(w,r,p){
 if(!r)return Infinity;
 if(w.length===1)return w[0];
 const H=w.length/p,q=Math.floor(r/H),a=r%H;
 const tab=Array.from({length:H},(_,u)=>Array.from({length:p},(_,v)=>w[u+H*v]).sort((x,y)=>x-y));
 const sum=(L,k)=>L.slice(0,k).reduce((a,b)=>a+b,0);
 let x=q?Math.min(...tab.map(L=>sum(L,p-q+1))):Infinity;
 return Math.min(x, a?db(tab.map(L=>sum(L,p-q)),a,p):Infinity);
}
function bin(n,j,p){let a=1;while(n||j){const x=n%p,y=j%p;if(y>x)return 0;let v=1;for(let i=1;i<=y;i++)v=v*(x-i+1)/i;a=a*v%p;n=Math.floor(n/p);j=Math.floor(j/p);}return a;}
let seed=11,ran=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m),checks=0,dual=0;
for(const p of [2,3,5,7]){
 const M=p*p;
 for(let a=0;a<M;a++)for(let b=0;b<M-1-a;b++){
   let s=0;for(let i=0;i<M;i++)s+=bin(i,a,p)*bin(i,b,p);
   if(s%p)throw Error("dual");dual++;
 }
 for(let k=0;k<300;k++){const r=Math.min(M,ran(5)+1);
   const w=Array.from({length:M},()=>ran(7)), V=w.map((_,i)=>Array.from({length:r},(_,j)=>bin(i,j,p)));
   let best=Infinity;for(let a=1;a<p**r;a++){let x=a,coef=[];for(let j=0;j<r;j++){coef.push(x%p);x=Math.floor(x/p);}
   let s=0;for(let i=0;i<M;i++)if(V[i].reduce((v,c,j)=>v+c*coef[j],0)%p)s+=w[i];best=Math.min(best,s);}
   if(best!==db(w,r,p))throw Error("distance");checks++;
 }
}
console.log({checks,dual});
```
