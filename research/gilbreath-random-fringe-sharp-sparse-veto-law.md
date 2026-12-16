# A random head with two or more unpinned holes almost never vetoes two slopes

The [named-zero slot table](https://github.com/eliottcassidy2000/math/blob/4a385dcf08445ddb5b97146a6c750240223604b9/research/weil-gilbreath-six-head-fringe-one-zero-named-slot.md) optimizes the head modular deficits. The [one-hole inverse construction](https://github.com/eliottcassidy2000/math/blob/179aff7602d7e320f5ad1de0765eb520ae17a6e5/research/gilbreath-constant-tail-arbitrary-fringe-multiplier-programmability.md) prescribes a veto set. Here we measure a different thing: the probability of any unit-slope veto when the nonzero head deficits are chosen uniformly and independently in one fringe field, with the zero positions fixed. This is a model of varying heads, not a prime-frequency model for the original fixed head.

Let h be the head length. The missing normalized tail indices are the suffix d,…,h−1. Pin a set Z of head positions to zero deficit. Let V={0,…,h−1} minus Z, and let U be the missing indices in V; write n=|V|, u=|U|. Choose each nonzero deficit a_j independently in F_p*. Unit slope k is vetoed just when every r in U has a donor j in V satisfying a_j=(r−j)k. A donor cannot fill two holes at the same slope and cannot fill its own. Positions pinned to zero have already taken care of their own missing indices.

For fixed h and p>h³, if u≥2, then
```
Pr(any veto) = A(n,u)/(p−1)^(u−1) + O_h(p^(−u)),
Pr(at least two vetoes) = O_h(p^(−u)),
A(n,u) = sum_{i=0}^u (−1)^i binom(u,i) (n−i)_{u−i}.
```
The falling factorial counts injections of the hole labels into donor positions. The alternating sum discards their forbidden fixed positions. Thus, conditional on having any veto, the veto is unique with probability 1−O_h(1/p) when A(n,u)>0. For two free holes A(n,2)=n²−3n+3. At u=0 all slopes veto. At u=1 the veto set is just the occupied boxes of n−1 independent uniform draws from the p−1 unit slopes. If n=u≥2, the first formula is exact without the error, and at most one veto occurs for **every** head, not just typically.

## Why the second moment is smaller

A witness consists of the slope and an injection of U into V without fixed positions. It specifies u independent deficits, so the expected number W of witnesses is A(n,u)/(p−1)^(u−1). The only potentially leading pair overlaps would be two different witnesses sharing *every* donor slot. Those overlaps are impossible:

1. At two distinct compatible slopes on the same donor set J, summing the hole values j+a_j/k gives sum_U r=sum_J j in F_p. It is also an equality of integers since both sums are less than h². The u largest positions of V are **exactly U**, so J=U.
2. For that J, the sum of squares condition is `2k sum_{j in U} j a_j + sum_{j in U} a_j² = 0`. Two distinct k force the second sum to vanish. At either witness it equals k² times the sum of squares of the nonzero integer displacements (r−j). The latter sum is positive and less than h³, so cannot vanish mod p. This contradicts the shared donor hypothesis.
3. At the same slope and same donor set, each donor has exactly one image, so two distinct assignments cannot agree. At the same slope with different donor sets, any compatible pair uses at least u+1 slots, and there are O_h(p) possible pairs.
4. At distinct slopes, sharing any donor fixes their ratio to one of O_h(1) possibilities. Compatible pairs with overlap therefore also contribute O_h(p·(p−1)^−(u+1)). Disjoint donor sets contribute O_h(p²·(p−1)^−2u). Both are O_h(p^−u) for u≥2.

Hence the expected number of witness pairs is O_h(p^−u), giving the result by the first two inclusion–exclusion terms. If V=U then all witnesses would share every donor slot and therefore are pairwise exclusive. The loss of correlation comes specifically from the order of the suffix: for a general set of holes, its index sum need not be extremal and the argument does not apply.

## Replay

The following check examines 6,178 witness assignments over two prime fields. Fix the donor slots, divide their deficit vector by its first coefficient, and check that no two assignments give the same normalized vector.
```js
let checked=0;
for(let h=2;h<=6;h++)for(const p of [223,227])for(let d=0;d<h;d++)for(let z=0;z<1<<h;z++){
 const N=Array.from({length:h},(_,i)=>i).filter(i=>!(z>>i&1));
 const U=N.filter(i=>i>=d);if(U.length<2)continue;
 const mod=x=>(x%p+p)%p,inv=x=>{for(let i=1;i<p;i++)if(mod(x*i)===1)return i;throw Error("zero");};
 const first=new Set();
 function gen(J,D) {
   if(J.length===U.length){
     const zip=J.map((j,i)=>[j,D[i]]).sort((a,b)=>a[0]-b[0]);
     const unit=inv(zip[0][1]);
     const key=zip.map(([j,v])=>j+":"+mod(v*unit)).join(",");
     if(first.has(key))throw Error("same donor set has a slope alias");
     first.add(key);++checked;return;
   }
   const r=U[J.length];
   for(const j of N)if(j!==r&&!J.includes(j))gen(J.concat(j),D.concat(r-j));
 }
 gen([],[]);
}
console.log(checked);
```
