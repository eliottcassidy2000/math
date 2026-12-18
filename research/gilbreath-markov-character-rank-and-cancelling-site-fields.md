# Nonsymmetric Pascal cooling pays for the rank of active endpoint characters

[Euler's sparse-bond expansion](https://github.com/eliottcassidy2000/math/blob/2be4a518eb3151337bd5cd70c599d5b1ef0d7791/research/gilbreath-woven-seam-rank-sparse-markov-perturbations.md) pays once per nonsymmetric physical bond. An alternative pays for the **dimension of the active endpoint characters on the Pascal code**. This can remain bounded while there are arbitrarily many exceptional bonds. A second simplification combines and cancels the fields of consecutive positive bonds before measuring that rank.

## Endpoint expansion instead of bond-subset expansion

Let x_0,…,x_(L−1) be the bits of a cooling word in C_D, and write y_i=x_i XOR x_(i+1), χ_i=(-1)^(x_i). At bond i, set
```
a_i(y) = (B_i(0,y)+B_i(1,1 XOR y))/2,
b_i(y) = (B_i(0,y)-B_i(1,1 XOR y))/2.
```
The original weight is a_i(y)+χ_i b_i(y). Define r_i(y)=b_i(y)/a_i(y), with value zero when the denominator is zero (both original entries and b_i are then zero). Write r_i(y)=c_i+d_i(-1)^y, by taking the half-sum and half-difference of its two values. The physical factor is exactly
```
a_i(y_i) · (1+c_i χ_i+d_i χ_(i+1)).
```
Retain the initial weight separately. If C_D is parametrized by its D Pascal coefficients, denote by λ_i the linear functional on those coefficients at position i. Let V be the span of the λ_i with a nonzero coefficient of χ_i in at least one of the above factors, and let t=dim(V). Multiply the trinomials in the rational group algebra of V; multiplication just updates an array of 2^t indexed coefficients. Each resulting character can be represented by XOR of selected physical site labels chosen as a basis of V. Under x_i=x_0 XOR y_0 XOR … XOR y_(i−1), it becomes an initial sign times independent signs on the increments. Its weighted sum is one signed evaluation of the [linear independent-increment algorithm](https://github.com/eliottcassidy2000/math/blob/396a76a544d85e7aff256e0c92a7adf981a044c4/research/gilbreath-additive-markov-cooling-all-folds-linear.md), at depth D−1. The initial sum allows an arbitrary initial unary weight. Thus after polynomial binary registration the cost is O(L·2^t) rational arithmetic operations. With a fair start only complement-even characters contribute. This technique handles zero bonds and exact cancellation and can be combined by taking the minimum with the previous bond-count and woven bounds.

For example, in period P=qg, nonsymmetric bonds confined to physical starts congruent to 0 mod g can activate endpoint characters only on the two residue classes 0 and 1 mod g (for g≥2). Thus t≤2q, independent of how many periods of nonsymmetric bonds were observed. More generally the rank depends on the actual Pascal restrictions, not simply the count of distinct endpoints.

## Positive bonds can cancel their fields first

For every strictly positive bond there is also a factorization
```
B_i(x,z) = H_i(x XOR z) U_i^x V_i^z.
```
Indeed, put m_0=B_i(1,1)/B_i(0,0), m_1=B_i(1,0)/B_i(0,1), U_i=sqrt(m_0 m_1), V_i=sqrt(m_0/m_1), H_i(0)=B_i(0,0), H_i(1)=B_i(0,1)/V_i. At an interior site the effective field is U_i V_(i−1); combine these products before turning a field F^x into (1+F)/2 + ((1−F)/2)(−1)^x. Fields on distinct physical sites with the same residue modulo P can be combined too, since their bit values agree on the admissible code. A field of value 1 contributes no active direction. Square roots are interpreted in exact arithmetic for this positive-bond decomposition; the earlier trinomial method has rational arithmetic on rational data and needs no positivity.

In particular a chain of rational diagonal gauges B_i(x,z)=g_(i+1)(z) S_i(x XOR z)/g_i(x) can have every bond nonsymmetric yet all interior fields cancel. Only the two endpoint unary weights survive, so every fold again takes linear rational arithmetic time. It is the total field on the marked site (including the two named ends), not local nonsymmetry by itself, that controls the cost after this gauge change.

## Measure the active rank in linear time before building the bank

Reduce the active site set S modulo P. If it splits into S_0,S_1 by the half-period H=P/2 (subtract H from the second half), the exact projection rank satisfies
```
r(P,D,S) = r(H,D,S_0 union S_1)                         if D≤H,
         = |S_0 union S_1| + r(H,D−H,S_0 intersect S_1) if D>H.
```
At degree zero it is zero; at full degree it is |S|. In the first case a codeword is (u,u), so both halves read the same register. In the second it is (u,u XOR v), with free u. At every read position in the union there is one unconstrained read coming from u, whether that position appears in one half or both. Where it appears in both, the XOR also reads v; nowhere else is v constrained. This proves the recursion and can select physical representatives by taking one read in the union and the independent extra reads in the intersection. The dyadic widths decrease geometrically, so the rank can be priced in O(P) time on the active bit masks, before committing to an arithmetic strategy. A singleton read is not the same resource as two reads whose XOR reaches the next Pascal layer.

## Replay

The exact rational replay checks the endpoint polynomial against all cooling words of lengths 2 through 9, with asymmetric and zero bond entries. The signed independent code evaluation used for each monomial is separately verified in the cited increment note.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function F(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a,b);return [a/g,b/g];}
const add=([a,b],[c,d])=>F(a*d+b*c,b*d), mul=([a,b],[c,d])=>F(a*c,b*d);
const sub=(x,[a,b])=>add(x,[-a,b]), div=(x,[a,b])=>{if(!a)throw Error('zero');return mul(x,b<0n?[-b,-a]:a<0n?[-b,-a]:[b,a]);};
function bit(n){let s=0;for(;n;n&=n-1)s^=1;return s;}
for(let L=2;L<=9;L++)for(let D=1;D<L;D++){
 const B=Array.from({length:L-1},(_,i)=>[[(2*i+1)%5,i%4],[2+(i%2),(3*i+2)%7]]);
 const A=[F(2),F(3)], C=Array.from({length:L},(_,i)=>Array.from({length:D},(_,j)=>(i&j)===j?1<<j:0).reduce((x,y)=>x|y,0));
 const av=[], pol0=new Map([[0,F(1)]]);let pol=pol0;
 for(let i=0;i<B.length;i++){
  const a=[0,1].map(y=>F(B[i][0][y]+B[i][1][1^y],2)),
        t=[0,1].map(y=>a[y][0]?F(B[i][0][y]-B[i][1][1^y],B[i][0][y]+B[i][1][1^y]):F(0));
  av.push(a);
  const f=mul(add(t[0],t[1]),F(1,2)),g=mul(sub(t[0],t[1]),F(1,2)), U=new Map;
  for(const [u,v] of pol)for(const [j,w] of [[0,F(1)],[C[i],f],[C[i+1],g]]){
   const k=u^j;U.set(k,add(U.get(k)??F(0),mul(v,w)));
  }
  pol=U;
 }
 let ans=F(0),want=0n;
 for(let k=0;k<1<<D;k++){
  const x=C.map(c=>bit(c&k));
  want+=B.reduce((s,M,i)=>s*BigInt(M[x[i]][x[i+1]]),A[x[0]][0]);
  let w=av.reduce((s,a,i)=>mul(s,a[x[i]^x[i+1]]),A[x[0]]);
  let z=F(0);for(const [a,h] of pol)z=add(z,mul(F(bit(a&k)?-1:1),h));
  ans=add(ans,mul(w,z));
 }
 if(ans[0]!==want||ans[1]!==1n)throw Error([L,D,String(ans),String(want)]);
}
```

This is an algorithm for synthetic weighted height tapes and does not give a stochastic law or a proof for prime gaps.
