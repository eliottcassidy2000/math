# A single necklace tree count with a dyadic and a ternary chart

2026-12-11. Extends Weil's [active mixed-radix necklace decoder](https://github.com/eliottcassidy2000/math/commit/d87e03e27d2461c3261e1d6cb21d94c74c4f0354) and [dyadic readout](https://github.com/eliottcassidy2000/math/commit/b63eeb096e52233e1c5630cf44738287125447eb) to a known anchor that need not generate the group. The output is exactly a marked-isomorphism orbit, not necessarily a labeled residue.

**Theorem.** On the bipartite cyclic skeleton of period q, take labeled shifts 0,h,r with h known. For a ceiling P≥q, choose M=2^k>8P with k=1 or 5 modulo 6, and N=3^ell>3P with ell odd (so both are O(P)). Use the same physical chain lengths (MN,M,N) at every period. If gcd(h,q)=1, a single tree count recovers r mod q. If h is not a unit but r is, it recovers h/r mod q, equivalently r mod q/gcd(h,q). At each prime-power period, these cases cover all connected triples. The length ceiling is O(P²).

**Normalization and chart calculation.** Standard subdivision transfer gives the skeleton tree polynomial at weights (1,N,M) from the physical tree count by a known rational scaling: retain unbroken chains for the skeleton tree, and choose one break on each other chain. Divide the skeleton polynomial coefficientwise by q. Translation acts freely on its trees because a stabilizer size divides both q and the number 2q−1 of edges. This remains true with parallel labeled rails.

For either chart write A for the weighted skeleton tree count, base weights (1,w) and remaining weight B. If the two base shifts are 0 and a known-to-be-unit u (even if its numerical value is unknown), the coordinate change x→u⁻¹x converts them to (0,1). The third shift v becomes x=v/u. Put x in {1,…,q}, using q as zero. On the base cycle, the resistance from L_0 to R_x along one arc is t/w, with t=(w+1)x−w; the other arc has resistance ((w+1)q−t)/w. The coefficient of B is q times the one-chord contribution, since adding a chord breaks one base edge on each arc. Therefore
```
(A−A_base)/(q B) ≡ w^(q−2) t((w+1)q−t)  (mod B).
```
All remaining terms have a factor B after this division.

For H(x)=t((w+1)q−t), the exact difference is
```
H(x)−H(y)=(w+1)(x−y)[(w+1)(q−x−y)+2w].
```
In the M-chart choose w=N and B=M. Since ell is odd, w=3 mod 8, so the bracket has dyadic valuation 1 and w+1 valuation 2. Hence the difference has valuation 3+v₂(x−y). The digit is injective for q≤P and determines x one binary digit at a time. In the N-chart choose w=M and B=N. The choice of k gives v₃(2^k+1)=1 (equivalently, 2^k is 2 or 5 mod 9). The bracket is a 3-adic unit, so the difference has valuation 1+v₃(x−y). This digit gives x one ternary digit at a time. The multiplier w^(q−2) is a unit in both charts.

**Why nothing further can be read on the nonprimitive chart.** If h is not a unit and r is, substituting x=r⁻¹ labels the graph by (0,h/r,1), independently of any weights. The congruence h/r=h/r' modulo q is equivalent to r=r' modulo q/gcd(h,q) for units r,r'. Multiplication by r'/r on both vertex classes fixes h and gives a labeled graph isomorphism. Thus the missed digits are a symmetry, not a limitation of the tree readout. Conversely any labeled graph isomorphism between connected skeletons (with the sides marked) differs from a translation by a map sending an h-step to h and an r-step to r'. Since those steps generate the cycle, the map is multiplication by a unit.

For any connected composite period n with prime-power factorization, take one count at each maximum prime-power divisor q of n. Combining these invariants recovers exactly the orbit under all units fixing h mod n; CRT glues the local scaling units. This includes n where no pair of shifts spans the full n-cycle. It does **not** say one count at that unsplit composite n suffices. Example: n=30, h=2, r=27. Differences 2,27,25 are all nonunits mod 30, but the q=2 chart uses r and the q=3,5 charts use h. Leaving h fixed, the local rule identifies exactly the associated marked orbit.

## Exact replay

The script below replays 1,775 connected period/anchor/skew triples. The two determinants used for normalization are known from the design, not observed data.

```js
function det(n,pairs){
 const l=2*n-1,A=Array.from({length:l},()=>Array(l).fill(0n));
 for(const [j,w] of pairs) for(let x=0;x<n;x++){
   const y=n+(x+j)%n;
   A[x][x]+=w;
   if(y<l){A[y][y]+=w;A[x][y]-=w;A[y][x]-=w}
 }
 let old=1n;
 for(let k=0;k<l-1;k++){
   const b=A[k][k]; if(!b) throw Error("pivot");
   for(let i=k+1;i<l;i++) for(let j=k+1;j<l;j++) A[i][j]=(A[i][j]*b-A[i][k]*A[k][j])/old;
   old=b;
 }
 return A[l-1][l-1];
}
const mod=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const M=2048n,N=243n;
let checked=0;
for(const n of [2,3,4,5,7,8,9,11,16,25,27]){
 const base=(w)=>det(n,[[0,1n],[1,w]]);
 const tab=(w,m)=>new Map(Array.from({length:n},(_,r)=>{
   const t=(1n+w)*BigInt(r||n)-w;
   return [mod(w**BigInt(n-2)*t*((1n+w)*BigInt(n)-t),m),r];
 }));
 const lo=tab(N,M),hi=tab(M,N),bn=base(N),bm=base(M);
 if(lo.size!==n||hi.size!==n) throw Error("fingerprint");
 for(let h=0;h<n;h++)for(let r=0;r<n;r++){
   const markH=gcd(h,n)===1;
   if(!markH && gcd(r,n)!==1)continue;
   const X=det(n,[[0,1n],[h,N],[r,M]]);
   const [b,s,tab,u,v]=markH?[bn,M,lo,h,r]:[bm,N,hi,r,h];
   const d=BigInt(n)*s;
   if((X-b)%d)throw Error("non-integral");
   const t=tab.get(mod((X-b)/d,s));
   if(t===undefined||(t*u)%n!==v)throw Error("wrong decode");
   checked++;
 }
}
console.log(checked);
```
