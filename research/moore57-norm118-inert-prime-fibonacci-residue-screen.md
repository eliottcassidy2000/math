# Inert-prime Fibonacci residues cut the conditional norm-118 lists to 659

For a potential norm-118 Moore-57 chart, retain the deficiency cycle lengths l₁,…,l_c. The [square determinant and rational 5-adic test](https://github.com/eliottcassidy2000/math/blob/9681531d8621adacbf061e5fd730244015df3842/research/moore57-norm118-complete-rational-five-adic-cycle-test.md) leave 7,328 lists. At each odd prime p≠3,5 at which 5 is a nonsquare, rational Gram compatibility additionally requires
```
Σ_i v_p(F_(2 l_i)) ≡ 0 (mod 2).
```
Primes below 10,000 leave **659** lists. The criterion handles every unramified odd inert prime, while the finite count only uses the indicated bound. This is not an exclusion of norm 118 or the graph.

As before, border the Gram with −1 to separate the direct sum of cycle forms 7I−A_cycle from the one entry −64/5, now a unit. Put z+z^−1=7; z=φ⁴ in Q(√5). On a cycle of length l,
```
det(7I−A_cycle) = z^l+z^−l−2 = 5 F_(2l)².
```
If p divides this determinant, then z^l≡1 in the unramified quadratic extension. Write h=z^l−1 and e=v_p(h)=v_p(F_(2l)). The internal path determinant p_(l−2)≡−1 (mod p), so the 2-anchor Schur complement from the 5-adic proof again applies. With δ=z−z^−1 a unit,
```
p_(l−1) = 2h/δ mod h²,
p_(l−2)+1 = 7h/δ mod h².
```
Therefore its sum and difference coefficients both have valuation e: the leading multipliers are −5 and 9, up to the same unit 2/(δ p_(l−2)). If e is odd, their two-dimensional residue form has determinant with squareclass **−5**, coming from the full determinant divided by the eliminated path determinant. It is anisotropic exactly when 5 is nonsquare. If e is even the two coefficients furnish no odd-valuation residue. If p does not divide the determinant, the entire cycle form is unimodular and furnishes none either.

By [Springer's residue theorem](https://www.math.uni-bielefeld.de/lag/man/379.html) the odd residue of a rational Gram square must be Witt-trivial. Over a finite field of odd characteristic the even-dimensional Witt subgroup has order two; a nontrivial binary residue therefore contributes one parity bit. This proves the stated condition (and, given square determinant, yields rational compatibility at these primes when the bit is zero). The ramified and dyadic places need separate tests.

## Finite replay

```js
const F=[0n,1n];
for(let i=2;i<=118;i++)F[i]=F[i-1]+F[i-2];
let V=Array(60).fill(0n), idx=0n;
function prime(p){for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true}
for(let p=7;p<10000;p++)if([2,3].includes(p%5)&&prime(p)){
 const q=BigInt(p), L=[];
 for(let l=3;l<=59;l++){
  let f=F[2*l],odd=0;
  while(f%q===0n){f/=q;odd^=1;}
  if(odd)L.push(l);
 }
 if(L.length){for(let l of L)V[l]|=1n<<idx;idx++;}
}
const n=[0,0,0];
function go(left,min,c,u,bits){
 if(!left){if(c%2){n[0]++;if(u===1||u===4){n[1]++;if(!bits)n[2]++;}}return;}
 for(let l=min;l<=left;l++){let a=l;while(a%5===0)a/=5;go(left-l,l,c+1,u*a%5,bits^V[l]);}
}
go(59,3,0,1,0n);
if(String(n)!=="14647,7328,659"||idx!==31n)throw Error("screen");
```
