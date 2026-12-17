# The Takagi lower-bound edge has an exact logarithmic list of safe offsets

For the [arbitrary-filter lower-bound edge](https://github.com/eliottcassidy2000/math/blob/615a572b292450c42979205c4d98326b4fdcecea/research/ramanujan-gilbreath-takagi-bad-gap-oracle-lower-bound.md), the marked gate alone has a fractal bad set of limiting measure 1/3. Testing **all** gates gives a simpler and much stronger result: the positive second-gap renewal preserves just **m(r+1)+3** of the (m+2)K positive first gaps, where K=2^r≥8 and there are m+1 consecutive K drivers (m≥1) before the descending dyadic tail. The safe labels are a union of O(r) arithmetic progressions and three exceptions. Thus residue-class queries do not inherit the arbitrary-predicate lower bound on this family.

Define a finite set T recursively:
```
T(1) = {0,1}; T(2) = {0,1,2}.
T(K) = {0,K} ∪ (K/4+T(K/4)) for K≥4.
```
Write x=jK+u with 1≤u≤K. For j<m the safe condition is y∈T(K), where y=u if m+1−j is even and y=K−u otherwise. For j=m just u=K/2,K work, and for j=m+1 just u=K works. Hence each ordinary block has |T(K)|−1=r+1 safe inputs.

## Tail induction

Let V_K(y) be y followed by the orbit under the drivers K/2,K/4,…,1; let D_K be the dyadic lattice-distance sum in the cited construction. The sum after the first coordinate of V_K is K−1−D_K(y). Then T(K) is exactly the set of integer y∈[0,K] for which V_K(y) has no hole, and every member also satisfies D_K(y)≤2y.

In the upper half y=K/2+z, the first gate passes only if D_(K/2)(z)=0, since D_K(y)=K/2−z+D_(K/2)(z). Thus only K/2 and K can pass in that half, and both do. In the lower first quarter the next value belongs to the upper half on the smaller scale, so only y=0,K/4 are possible; both pass. In the middle quarter put H=K/4 and y=H+u. The next two values are H−u and u, then the remaining tail is V_H(u). The gate at H+u requires D_H(u)≤H−u and the gate at H−u requires D_H(u)≤2u. Both are supplied by membership in T(H) and the induction hypothesis. Conversely the V_H tail must pass every gate. Finally D_K(H+u)=K/2+D_H(u)≤2(H+u), proving the supplementary inequality; it is immediate at the endpoints. The bases are literal folds.

## Restore the original half-gap

For j<m, after j subtractions the value u lies in the core, and the remaining K folds reflect it. The marked K gate passes automatically once y∈T(K): its test is D_K(y)≤2y. Each earlier K gate has a complementary pair summing to K in its tail starting two places later, except the last such prior gate, whose driver y is itself repeated two places later. Both pay for those gates.

For j=m, one earlier gate is just before core entry; that gate requires D_K(y)≤y, with one extra unit if it is the first gate. In T(K) this leaves only 0,K/2,K: at 0<y<K/2, D_K(y)−y=D_(K/2)(y)≥2 for K≥8, and no point in (K/2,K) is in T(K). Translating y=K−u with u≥1 leaves the two stated values. The still earlier K gates have a complementary pair covering their toll. In the final block y=u and the marked driver equals K+u; its gate needs D_K(u)=0, hence u=K. This is the old ceiling and it passes (all preceding folds take their subtraction branch).

## Wheel counts without enumerating labels

Group j<m by parity. For each allowed offset u, its safe labels in that parity are a finite progression with stride 2K. There are at most 2(r+1) such disjoint progressions plus the three singletons. To count bad gaps in any interval filtered by s named residue classes mod Q, count all admitted labels then subtract the safe ones: intersect each bounded progression with each residue class using a gcd and the resulting congruence on the progression index. In particular this uses O(sr log(2Q)) Euclidean arithmetic steps, not Ω(mK) black-box reads. This is a statement about the specified Takagi model, not an assertion about actual prime edges.

## Exhaustive small replay

```js
function T(K){
 if(K<=2)return Array.from({length:K+1},(_,i)=>i);
 return [0,...T(K/4).map(x=>x+K/4),K];
}
function safe(K,m,x){
 const j=Math.floor((x-1)/K),u=x-j*K;
 if(j<m)return T(K).includes(((m+1-j)&1)?K-u:u);
 if(j===m)return u===K/2||u===K;
 return u===K;
}
function direct(K,m,x){
 const a=Array(m+1).fill(K);for(let u=K/2;u>=1;u/=2)a.push(u);
 const v=[x];for(let u of a)v.push(Math.abs(v.at(-1)-u));
 let s=1;
 for(let i=v.length-1;i>=0;i--){if(v[i]>s+Number(i===0))return false;s+=v[i]}
 return true;
}
let seen=0;
for(let r=3;r<=10;r++)for(let m=1;m<=10;m++)for(let x=1;x<=(m+2)*2**r;x++){
 if(safe(2**r,m,x)!==direct(2**r,m,x))throw Error([r,m,x]);
 seen++;
}
console.log(seen);
if(seen!==153000)throw Error("check count");
```
