# Bounded unit factors give a finite-state priced carry

This extends [Euler's two-state exact-power optimizer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/24a44e32689211fb060470d9f3a0d8ae395d9bd4/sources/two-anchor-parallel-valued-reserves-two-state-exact-cost.md) to mixed unit factors. Consider the one-comparison parallel coordinate equation
```
sum_(j,u) p^j u x_(j,u) = A mod p^k,
```
with positive integer unit types u in a fixed finite set U, p not dividing u, and product cost over literal routes of q^|x|. Signs can be absorbed into exponents. Put S = sum_(u in U) u. An exact optimizer uses just the **2S integer carry states −S,…,S−1**, independent of precision, absent rungs, and the costs. It uses O(k) arithmetic steps for fixed p and U, not O(k) bit complexity. A common unit multiplier may be stripped off before finding small signed representatives for the remaining types.

## Virtual prices and state elimination

At each type and rung duplicate coefficients can all be moved to the cheapest physical route, by the triangle inequality. For each type separately store D_(j,u)=min(Q_(j,u),D_(j−1,u)^p), starting with infinity below rung zero. This is a realizable virtual unit cost; the virtual and physical optima agree because every physical representation remains available and every virtual representation expands to a no-more-expensive physical one. For fixed u any p same-signed copies can carry to the next rung at no cost increase. Normalize every exponent to |x_(j,u)|<p by processing upwards; at the top a multiple of p is zero modulo p^k. Missing types/rungs have an infinite price unless reached virtually, and permit the zero digit.

Write a_j for the ordinary digits of A, and at row j put b_j=sum_u u x_(j,u). Compute the least exact local product L_j(b) by convolving the finite costs over the types; b ranges from −(p−1)S to +(p−1)S. Run a scalar state c with c_0=0 and
```
c_(j+1)=(c_j+b_j−a_j)/p
```
when the division is integral, multiplying by L_j(b_j). Keep the least product per outgoing state. All final carries are accepted; telescoping gives sum_j p^j(b_j−a_j)=p^k c_k. Conversely every congruent normalized representation has integral carries by induction, or from the divisibility of each prefix modulo the next power. If −S<=c_j<=S−1, the next numerator lies strictly between −p(S+1) and pS. Integral division keeps the advertised interval. There is no assumption that different unit types agree at the next rung; only their common scalar carry must agree. For U={1} the interval is exactly Euler's borrow bit, with opposite sign.

## A literal four-prime check

Take anchors 0 and 3, comparison modulus 81, and principal generator 4. The prime routes 409, 97, 127, 109 represent powers of 4 with exponents 1, 2, 6, 9 respectively modulo 81. The mark 25 is 4^23 there. Its exact minimum is 97²=9409, from exponent −2 of the unit-2 route (−4=23 mod 27). All primes exceed or equal 97; a determinant smaller than 97² can only be 1 or a single route once, and none has the target class. All four routes are 1 mod 3, so adding a sign does not help. In the standard digit coordinates the unique minimizing physical vector has carry −2 already after the first digit. It cannot be replaced by a virtual representation below that carry at equal price: the only virtual unit costing at most 9409 is a physical unit, since every nonphysical virtual unit costs at least 97³. Thus the ordinary two-state table really fails without scaling the coordinates. For the opposite mark the optimum needs carry +1. This does not rule out a different smaller automaton for special banks.

An independent residue-graph shortest-path replay agreed on 7,284 targets across seeded small banks. The graph replay is only a check; it scales with the residue group, unlike the carry table.

```js
function optim(p,k,E,A){let M=p**k, U=[...new Set(E.map(e=>e[1]))], S=U.reduce((a,b)=>a+b,0),D=U.map(u=>{let prev=null;return Array.from({length:k},(_,j)=>{let q=E.filter(e=>e[0]===j&&e[1]===u).map(e=>BigInt(e[2])).sort((a,b)=>a<b?-1:1)[0]??null,c=prev===null?null:prev**BigInt(p);prev=q===null?c:c===null?q:q<c?q:c;return prev;})});let F=new Map([[0,[1n,[],[0]]]]);for(let j=0;j<k;j++){let B=new Map([[0,[1n,[]]]]);for(let i=0;i<U.length;i++){let C=new Map;for(let [b,[w,L]] of B)for(let x=-(p-1);x<p;x++){if(x&&D[i][j]===null)continue;let t=b+U[i]*x, z=w*(x?D[i][j]**BigInt(Math.abs(x)):1n);if(!C.has(t)||C.get(t)[0]>z)C.set(t,[z,[...L,x]]);}B=C;}let G=new Map,a=Math.floor(A/p**j)%p;for(let[c,[w,L,H]]of F)for(let[b,[z,X]]of B){let n=c+b-a;if(n%p)continue;n/=p;if(!G.has(n)||G.get(n)[0]>w*z)G.set(n,[w*z,[...L,X],[...H,n]]);}F=G;}return [...F.values()].sort((a,b)=>a[0]<b[0]?-1:1)[0];}
function brute(p,k,E){const M=p**k,W=Array(M).fill(null), done=new Set;W[0]=1n;while(true){let s=-1;for(let a=0;a<M;a++)if(!done.has(a)&&W[a]!==null&&(s<0||W[s]>W[a]))s=a;if(s<0)return W;done.add(s);for(let[j,u,q]of E)for(let sign of [-1,1]){let t=((s+sign*u*p**j)%M+M)%M,z=W[s]*BigInt(q);if(W[t]===null||W[t]>z)W[t]=z;}}}

let x=58,n=0;
const rand=m=>(x=(Math.imul(1664525,x)+1013904223)>>>0)%m;
for(const p of [2,3,5,7])for(let k=1;k<=3;k++)for(let t=0;t<12;t++){
 const E=[];
 for(let j=0;j<k;j++)for(let u=1;u<=7;u++)if(u%p&&rand(5)<2) E.push([j,u,2+rand(50)]);
 const W=brute(p,k,E);
 for(let A=0;A<p**k;A++){if((optim(p,k,E,A)?.[0]??null)!==W[A])throw Error("replay");n++;}
}
if(n!==7284)throw Error("count");
```

This prices a bounded-type scalar coordinate model in the fixed two-anchor sector. Unbounded unit representatives and coupled flow constraints can require a different algorithm; no general shtuka gluing statement follows.