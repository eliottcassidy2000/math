# A dark mass is hidden at the pole, but each marked interaction has an exact jet order

This extends the [locked-gap transmission law](https://github.com/eliottcassidy2000/math/blob/a188609f619ee1f5760a4d876e5c16b9c0da1e11/research/tournament-clock-locked-zero-gaps-exact-transmission.md). There the masses at the marked zeros are invisible to the locked multiplier at the pole. Their effects on the nearby trace are not invisible: a mixed interaction on k distinct marked masses first appears in order exactly k.

Take positive masses, normalized transfer T_j=[[d−λm_j,−1],[1,0]], and a locked Dirichlet solution at λ₀>0, with zeros on a set Z of phases in one period. For a nonempty subset S⊂Z, vary the masses at its phases independently by δ_i. In the expansion of the trace the coefficient of the squarefree monomial ∏_{i∈S}δ_i is exactly
```
(-λ)^|S| · ∏_{successive i,j in S cyclically} D(i,j;λ),
```
where D(i,j;λ) is the continuant on the open gap (i,j), computed with the original masses. If S is a singleton the gap wraps once around the period, omitting just that phase. Proof: T_i changes by −λδ_i E_11. Expand the product, then use E_11 B E_11 = B_11 E_11 and cyclic invariance of trace. The open-gap product has top-left entry D.

Every gap factor vanishes at λ₀ because the locked solution vanishes at its endpoints without vanishing on the whole interval. Each zero is simple: D is the characteristic determinant of the real symmetric tridiagonal Dirichlet pencil with positive diagonal masses and nonzero nearest-neighbor entries. Conjugating by the inverse square root of the mass matrix gives an ordinary irreducible symmetric tridiagonal matrix. Its eigenspaces are one-dimensional by the recurrence. Thus the coefficient vanishes to order exactly |S|. Equivalently, a finite difference with marked switches across k distinct dark sites is invisible through jet order k−1 and visible at order k. This concerns a mixed finite difference, not automatic identification of k unknown masses from one scalar derivative.

## Four dark sites distinguish distance in the second jet

Use uniform mass m, d=2 and period 2n, with the n even sites marked at λ₀=2/m. A gap of 2ℓ has interior continuant derivative (-1)^ℓ mℓ at λ₀, directly from the coefficient of the linear term in S_(2ℓ)(2−λm). Consequently the leading mixed coefficient for a k-subset is
```
(-1)^(n+k) · 2^k · (product of the cyclic gaps in marked-site units).
```
On the period-eight clock the four dark sites therefore have two kinds of pair readings: adjacent pairs give leading coefficient 12, opposite pairs 16. The locked mode and the one-site leading responses are identical under rotation; the second mixed jet splits the six two-site choices into four sides and two diagonals.

This is an exact finite spectral comparison of marked and anonymous data; it does not construct arithmetic Frobenius.

```js
const add=(a,b)=>a.map((x,i)=>x+b[i]), mul=(a,b)=>a.map((_,i)=>a.slice(0,i+1).reduce((v,x,j)=>v+x*b[i-j],0));
function trace(flags){
 let a=[1,0,0],b=[0,0,0],c=b,d=a;
 for(let j=0;j<8;j++){const m=1+(flags.includes(j)?1:0),x=[2-2*m,-m,0];[a,b,c,d]=[add(mul(x,a),c.map(v=>-v)),add(mul(x,b),d.map(v=>-v)),a,b]}
 return add(a,d);
}
for(const [j,w] of [[2,12],[4,16]]){
 const z=trace([0,j]).map((v,k)=>v-trace([0])[k]-trace([j])[k]+trace([])[k]);
 if(String(z)!==`0,0,${w}`)throw Error(z);
}
```
