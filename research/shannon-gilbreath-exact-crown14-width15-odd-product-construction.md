# Exact 14-label crown width 15, and an odd-product family

This closes the 15–18 bracket in [Littlewood's rank-saturation obstruction](https://github.com/eliottcassidy2000/math/blob/c23dc687e2e4ae1c4351adbce456d6948bd5de43/research/littlewood-gilbreath-exact-crown-rank-saturation-obstruction.md). The breakthrough is to build a saturated cover at **15** labels, then remove one label. All statements concern exact multiplicities, not merely erasure resilience.

## Explicit 15-port construction

In Z/15 take
```
A={0,3,5,8}
B={2,4,6,10,11,12,13}.
```
They are disjoint. The 28 ordered differences b−a comprise each nonzero residue twice and zero never. Use the 15 translates (A+t)×(B+t), t∈Z/15. Given labels i,j, the number of ports containing (i,j) is the multiplicity of j−i among those differences, so it is exactly 2 off the diagonal and 0 on it. Delete label 0 from every shore to get the desired 14-label cover with 15 ports. No port becomes empty. Littlewood's lower bound rules out 14. **The exact-two crown width at 14 is 15.**

This is a purely algebraic construction, not an optimization extrapolation. The complete graph restriction preserves every multiplicity of surviving pairs.

## General product theorem

Let G=C_(m1)×...×C_(md) where every m_i is odd and ≥3, and N=∏m_i. In the integral group ring, let x_i generate factor i, J be the sum of all group elements, and put
```
A = ∏(1+x_i)
S_i = 1−x_i^(-1)+x_i^(-2)−...+x_i^(-(m_i−1))
S = ∏ S_i
B = (J−S)/2.
```
Because the factors are independent, every coefficient of S equals +1 or −1. Hence B has binary coefficients. Also A is binary, and its support is disjoint from B: at the factor label 0 or +1, the corresponding S_i coefficient is +1 (m_i−1 is even). The finite odd geometric series gives (1+x_i^(-1)) S_i=2. Writing A^- for A under group inversion,
```
A^- B = (2^d J−2^d·1)/2 = 2^(d−1)(J−1).
```
Thus with all N translates of the two supports, each off-diagonal ordered pair belongs to exactly q=2^(d−1) distinct ports. The count matrix q(J−I) has full rational rank N, so **N ports is exactly optimal**. The labels are a direct-product grid; each row/column phase contributes its sign, and their parity decides the right shore. Unlike a complementary full port, all unassigned labels remain neutral.

In the exact-two case d=2 this applies to every odd composite N with two nontrivial odd factors (not necessarily coprime). At N=15 the two generators in Z/15 are 3 and 5; the formula gives exactly the explicit B above (check parity in negative coordinates). If n=N−1 and n−1 is prime, the lower bound by rank saturation applies and restriction gives exact n+1. In particular exact-two widths are n+1 at n=8,14,20,32,38,44,48,62, etc whenever n+1 is odd composite and n−1 prime. No claim for all remaining n.

## Replay

```js
function check(n,ports,q){
 const M=Array.from({length:n},()=>new Uint16Array(n));
 for(const [A,B] of ports){if(A.some(x=>B.includes(x)))throw Error("overlap");for(const i of A)for(const j of B)M[i][j]++;}
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(M[i][j]!== (i===j?0:q))throw Error("count");
}
const A=[0,3,5,8],B=[2,4,6,10,11,12,13];
let ports=Array.from({length:15},(_,t)=>[A.map(a=>(a+t)%15),B.map(b=>(b+t)%15)]);
check(15,ports,2);
check(14,ports.map(([a,b])=>[a.filter(i=>i!==0).map(i=>i-1),b.filter(i=>i!==0).map(i=>i-1)]),2);
function product(ms){
 const n=ms.reduce((a,b)=>a*b,1),d=ms.length,ids=Array.from({length:n},(_,i)=>i);
 const decode=i=>ms.map(m=>{let a=i%m;i=Math.floor(i/m);return a});
 const encode=x=>x.reduceRight((v,a,i)=>v*ms[i]+a,0);
 const L=ids.filter(i=>decode(i).every(x=>x<=1));
 const R=ids.filter(i=>decode(i).reduce((s,x,j)=>s+((ms[j]-x)%ms[j]),0)%2===1);
 const translate=(i,t)=>encode(decode(i).map((a,j)=>(a+decode(t)[j])%ms[j]));
 const P=ids.map(t=>[L.map(i=>translate(i,t)),R.map(i=>translate(i,t))]);
 check(n,P,2**(d-1));return {n,left:L.length,right:R.length,ports:P.length};
}
for(const m of [[3,3],[3,5],[5,5],[3,7],[3,3,3]])console.log(product(m));
```

## Archive transfers

* [Fano directed-difference and hemi-icosahedron](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-crown-five-six-robust-fano-and-hemi-icosahedron.md): its 7-label exact-two difference family is separate; the 15-label solution is product-factorized rather than two Fano blocks.
* [Prime-power divisor board and Ferrers slots](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-gilbreath-carry-tensor-full-generalized-support-hierarchy.md): a group ring product preserves local signs before reading global incidence. The odd-factor alternating series contributes a factor of two at each independent seam.
* [Recamán inverse-pair clock](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-recaman-normalizer-one-pair-cube-seam.md): a group translation is a compact readout of many symmetric ports, not an enumeration of independent choices. Here the exact multiplicities follow from the group ring transport identity.

This gives an exact optimum for the formal crown subproblem; it does not prove the infinite Gilbreath conjecture.