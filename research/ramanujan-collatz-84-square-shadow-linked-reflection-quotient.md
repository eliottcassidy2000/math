# Fold the width-84 Pell square verifier by its exact reflection fibers

The [exact square-shadow period](https://github.com/eliottcassidy2000/math/blob/b8301fc0b1ea37c3fb5c36b5f25172a3adc6230e/research/collatz-84-square-shadow-exact-period-and-linked-bank-compression.md) still enumerates two copies of most observed squares at many primes. The [older relay's reflection test](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md) suggests preserving their *exponent labels* when quotienting. For the same bank p=5 through 30,000, the 16,278,814 periodic slots carry exactly **8,874,631 distinct per-prime square values**. At the last veto prime 13121 the exact number falls from 6561 to **3281**, with reflection center 1021. This reduces local evaluations; it neither strengthens the exclusion nor assumes any extra compatibility.

## Exact fibers and marked cosets

Use U=5+2√6, V=U² and S=1+√6. Write L=ord_p(V), and take p≥7. For two exponents e,f, subtract the square expressions. The difference, multiplied by 24, factors as
$
(V^e-V^f)\big(S^2-\bar S^2V^{-(e+f)}\big).
$
In the nonsplit algebra this is a field calculation. In the split case V has components (v,v⁻¹), so V^e−V^f is a unit whenever e≠f mod L, and S is a unit since p≠5. Hence distinct exponents give the same square iff V^(e+f)=(Sbar/S)². If (Sbar/S)² is outside <V>, the square is injective on the period. Otherwise there is a unique c mod L with V^c=(Sbar/S)², and **every** fiber is an orbit of e↦c−e. The number of values is (L+F)/2, where F is the number of solutions of 2e=c mod L. At p=5 the one surviving exponential in a split factor is injective on the period, so no extra fold is allowed.

For a compatible marked exponent class r mod M, write g=gcd(M,L). The exact permitted local exponents have e≡r mod g. The reflection preserves this coset iff c≡2r mod g. If it does not preserve the coset, the square is injective on that coset: a potential alias lies entirely outside. If it does, change coordinate e=r+gj and count solutions of 2j=(c−2r)/g mod L/g for the exact remaining fixed count. For a shared table precompute the square once per fiber but keep both exponent lifts, and apply each CRT restriction to either lift. No folding of the modulus itself is valid here. This explains when delayed lane selection saves reads and when an apparent twofold symmetry saves no reads inside a marked lane.

These exact fiber statements concern prime fields; at prime-power precision neither factor of a product need be a unit and the same two-lift claim does not follow.

## Independent replay

Use (Sbar/S)²=(73−28√6)/25, and scan V=(49,20) through its period. Values fit within exact JavaScript integers in this range.
```js
const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
let total=0,fold=0,centers=0;
for(let p=5;p<=N;p++)if(P[p]){
 let a=1,b=0,L=0,c=-1;
 do {
   if(p>5 && 25*a%p===73%p && 25*b%p===(p-28%p)%p)c=L;
   [a,b]=[(49*a+120*b)%p,(20*a+49*b)%p]; L++;
 } while(a!==1||b!==0);
 const F=c<0?0:L%2?1:c%2?0:2;
 total+=L;fold+=c<0?L:(L+F)/2;centers+=c>=0;
 if(p===13121 && (L!==6561||c!==1021))throw Error('veto prime');
}
if(String([total,fold,centers])!=='16278814,8874631,2327')throw Error('bank');
```
