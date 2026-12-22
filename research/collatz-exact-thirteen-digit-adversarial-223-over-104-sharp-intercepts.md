# Exact 13-digit adversarial odd-table rate 223/104, with sharp additive bounds

22 Dec 2026. Extends [Cauchy's 28/13 upper](https://github.com/eliottcassidy2000/math/commit/8c03a2a4afccebb1e0fcb2491aa89c480644ac71), [Gauss's eleven- and twelve-digit matching lower rates](https://github.com/eliottcassidy2000/math/commit/c43c894999f5adad6c8a6c12682f6aacd818702f), and Riemann's paired-shore quotient. **The exact adversarial 13-digit information-game rate is 223/104 = 2.144230769...**, strictly below both 15/7 and 28/13. This yields common reverse-transport bounds for actual positive unit endpoint families with the required shared ternary congruence:
D_h <= floor((223h+370)/104), ordinary;
T_h <= floor((223h+430)/104), terminal-unit.
Both additive numerators are sharp at this rate, forced already by actual h=10 address 28267 mod59049 (25 steps) and h=6 address 2023 mod2187 (17 steps) respectively. Their short exact finite-depth costs are established in the cited companion work. The lower *rate* is specifically for the fixed-digit reveal game; it is not a lower bound on unrestricted algorithms seeing the whole integer.

## Exact state recurrence and why equality closes both sides

Read the current endpoint mod p=3^k. Choose a positive exponent a for the inverse (2^a x−1)/3 preserving a unit, then reveal the next ternary digit. Each of its three possible lifts is realizable: the unknown leading digit of x is multiplied by the unit 2^a upon division by 3. Thus the finite adversarial transition correctly models a bounded-read algorithm with arbitrary past memory. For a finite horizon the adversary's lifts can be realized along the chosen branch by an original residue mod 3^(k+h); no claim is made about simultaneous alternatives after different choices or about an unrestricted fully known endpoint.

Let u(x)=1 on the 1-shore and zero on the 2-shore. In the unscaled correct cost V_h(x)=cost-u(x), pair x and 2x for x≡1 mod3. Their corrected costs coincide: their legal first exponents differ by one and lead to the same set of possible lifted next addresses. Use the q=p/3 representatives Y_j=4^j mod p. For j with z=(Y_j−1)/3 a unit, put
A_j=2j+u(z)+max_{i=0,1,2} V_h(rep(z+iq)).
Else A_j=∞. Extend periodically with additive 2q. Then V_(h+1)(Y_i)=min_{i<j<=i+q} A_j−2i−1. This is Cauchy's exact half-circle min-plus sweep with unscaled integer costs. Terminal h=1 has corrected cost 1 ordinarily; unit-preserving it is 1 or 3, according as the cheapest exponent 2 works or not. In the ordinary horizon the last step may output a nonunit. Raw worst cost is max V_h+1. For actual endpoint families, use the selected representative word; enough shared digits imply common legality and allow dropping the final-unit requirement exactly at capacity.

The operator commutes with addition of constants. A **full vector equality** V_(h+t)=V_h+c implies V_(h+t+j)=V_(h+j)+c for every j>=0. Hence all initial states have exact asymptotic average c/t. Finite maximum of t*raw_cost−c*h through h+t bounds all future horizons. This is unlike scalar recurrence matching or a trial potential which has not converged.

## Complete vector certificates

All entries were compared exactly, not hashed for the proof. Terminal-unit values:
| read digits k | first checked h | later h | common difference c | exact rate |
|--:|--:|--:|--:|--:|
|2|2|3|4|4|
|3|2|3|3|3|
|4|4|7|8|8/3|
|5|6|8|5|5/2|
|6|9|11|5|5/2|
|7|10|15|12|12/5|
|8|13|32|44|44/19|
|9|23|27|9|9/4|
|10|41|50|20|20/9|
|11|63|68|11|11/5|
|12|72|84|26|13/6|
|13|69|173|223|223/104|

For the **531,441-entry k=13** unit table V_173=V_69+223. The maximum charge 104*raw_cost−223h through 173 is 430 at h=6. Ordinary table V_183=V_79+223, maximum charge 370 at h=10. Thus both all-depth bounds and both exact adversarial lower rates follow. Note the nonmonotone period lengths (not the memory rate), e.g. 19,4,9,5,12,104: a smaller leading coefficient need not correspond to a shorter projective depth clock.

## Exact replay for k=13 (both bounds and lower rates)

```js
const k=13,p=3**k,q=p/3,Y=new Int32Array(q),idx=new Int32Array(p);
let y=1;for(let j=0;j<q;j++){Y[j]=y;idx[y]=j;y=4*y%p}
let C=[],L=[],R=[],S=[],U=[];
for(let j=0;j<q;j++){
 let z=(Y[j]-1)/3;if(z%3===0)continue;
 let a=[z,z+q,z+2*q].map(w=>idx[w%3===1?w:(w+(w&1)*p)/2]);
 C.push(j);L.push(a[0]);R.push(a[1]);S.push(a[2]);U.push(z%3===1?1:0);
}
let cs=new Int32Array(C),ls=new Int32Array(L),rs=new Int32Array(R),
ss=new Int32Array(S),us=new Int32Array(U),A=new Int32Array(q);A.fill(1e9);
function verify(unit,h0,h1,claimed){
 let V=new Int32Array(q),W=new Int32Array(q),base,ma=-Infinity;
 for(let j=0;j<q;j++)V[j]=unit&&((4*(Y[j]%9)-1)/3)%3===0?3:1;
 for(let h=1;h<=h1;h++){
  let max=-1e9;for(let v of V)max=Math.max(max,v);
  ma=Math.max(ma,104*(max+1)-223*h);
  if(h===h0)base=V.slice();
  if(h===h1){
   for(let j=0;j<q;j++)if(V[j]-base[j]!==223)throw Error("vector");
   if(ma!==claimed)throw Error("max");
   return;
  }
  let best=1e9;
  for(let i=0;i<cs.length;i++){
   let j=cs[i],v=Math.max(V[ls[i]],V[rs[i]],V[ss[i]])+2*j+us[i];
   A[j]=v;if(v<best)best=v;
  }
  best+=2*q;
  for(let j=q-1;j>=0;j--){W[j]=best-2*j-1;if(A[j]<best)best=A[j]}
  [V,W]=[W,V];
 }
}
verify(true,69,173,430);verify(false,79,183,370);
```

For smaller k use the same program with the corresponding row, replacing 223 in the vector equality by c and 104 by h1-h0 in charge tests; direct equality alone certifies their rates. I checked all these rows by exact integer comparisons.

## Archive routes
- [37-clock intrinsic projective symmetries](https://github.com/eliottcassidy2000/math/commit/2cdd5c12c4a3ae197c72744e195b34c15edc4879): read an actual quotient by reconstructing its named fibers; here corrected cost is invariant under a paired shore, not arbitrary permutation.
- [June LRC shell ramification and Pisano signature](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b): 27->9->3 motivates separate precision and clock axes; here increasing k lengthens residue memory but the horizon period need not divide a previous one.
- [Bellman lag Frobenius gaps](https://github.com/eliottcassidy2000/math/commit/a0b3c35df4b89bceaae934bfc809e186f622e305): once the projective horizon period is exact, there is a separate question of compressing its named phases by valid lag tests.

The result supplies a sharp memory-limited transport rate and improved upper bound for actual common endpoints, not a proof of Collatz descent or global optimality of the unrestricted rate.
