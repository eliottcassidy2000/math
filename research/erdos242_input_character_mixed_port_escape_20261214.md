# The all-positive Erdős–Straus obstruction is one input character

The [finite-bank blind phase](https://github.com/eliottcassidy2000/math/commit/b681b88fcd74c58e1da0bbedf037f15234374fe9) still works for composite offsets. An adaptive bank does not have this obstruction: it can force a **known** Jacobi-negative factor shortly above p/4. This is weaker than finding a decomposition.

## Reciprocity along the whole denominator strip

Let n≡1 mod 4 be positive and odd, let m≡3 mod 4 be positive, and put x=(n+m)/4. Assume gcd(n,m)=1. For every divisor d of x the Jacobi/Kronecker symbols satisfy
```
(d/m) = (n/d).
```
For an odd prime l|x, reciprocity gives (l/m)=(-1/l)(m/l); substitute m≡−n mod l and the two signs cancel. If 2|x, then m≡−n mod 8 and (2/m)=(n/2) by the supplementary law. Multiplying proves the identity, without requiring prime m or odd factor exponents. For n=p prime the signs of *every factor on every row* are the splitting signs of those primes in the single real quadratic field Q(sqrt(p)).

If all factors are positive, the divisor ratio set is positive. Since p≡4x mod m, (p/m)=(x/m)=+1, so both −1 and −p test negative and neither exit can work. The converse is false: a mixed row can still fail.

For general odd n≡1 mod 4, **every coprime positive offset is Jacobi-neutral if and only if n is a square**. A square gives +1 directly. For a nonsquare, its Kronecker character is nonprincipal, so Dirichlet's theorem gives an odd prime l with (n/l)=−1. Choose a prime m≡−n mod 4l not dividing n, again by Dirichlet. Then l is a negative factor of x. For composite n this is a statement about the sign screen, not a complete factorization test for 4/n.

## An unconditional adaptive escape for prime inputs

For p≡1 mod 4 prime, let l be its least positive nonresidue. It is a prime, since otherwise a smaller factor would be a nonresidue. Set x=l ceil(p/(4l)) and m=4x−p. Then 0<m<4l and l|x. The bound l≤(p−1)/2 follows from −1 being a square, so x<p and gcd(p,m)=1. Every other offset in the class −p mod 4l carries the same marked negative factor. For 0<Y<p the number of these certified mixed offsets up to Y is exactly floor((p+Y)/(4l))−floor(p/(4l)). If only primes from a given probe set may witness the negative sign, minimize the first positive representative of −p modulo 4l over all negative probes l; cap the offsets below p to ensure coprimality.

[Burgess's theorem](https://doi.org/10.1112/S0025579300001157) gives l=O_ε(p^(1/(4sqrt(e))+ε)). Hence the first guaranteed **mixed** offset is O_ε(p^(1/(4sqrt(e))+ε)) when composite offsets are allowed. If the offset must itself be prime, [Xylouris's Linnik bound](https://doi.org/10.22405/2226-8383-2018-19-3-80-94) in the progression −p modulo 4l gives a prime offset O_ε(p^(5/(4sqrt(e))+ε)), still sublinear. These bounds concern mixed factor boxes, not successful exits.

For the finite-bank miss p=1748041, the least nonresidue is 19. Offset 35 gives a known negative factor 19 of x=437019; 263 is the first prime offset in the same forced-19 progression. For p=406561 the construction gives m=11 and a negative factor 17, but [both exits fail for that first denominator](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb). Escaping all-positive blindness is genuinely weaker than solving the row.

Compare the [ramified Frobenius register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md): a common input field controls many local reads. The [divisor symmetry/unit quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md) offers a second caution: passing to a single character discards the actual quotient positions needed at the next step.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function J(a,n){a=((a%n)+n)%n;let s=1;while(a){while(a%2===0){a/=2;if(n%8===3||n%8===5)s=-s;}[a,n]=[n,a];if(a%4===3&&n%4===3)s=-s;a%=n;}return n===1?s:0;}
function symbol(n,d){let s=1;while(d%2===0){if(n%8===3||n%8===5)s=-s;d/=2;}return s*J(n,d);}
function isP(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
let count=0;
for(let n=1;n<=2501;n+=4)for(let m=3;m<=301;m+=4)if(gcd(n,m)===1){
 let x=(n+m)/4;
 for(let d=1;d*d<=x;d++)if(x%d===0)for(let f of new Set([d,x/d])){
   if(J(f,m)!==symbol(n,f))throw Error([n,m,f]);count++;
 }
}
for(let [p,l,m,q] of [[26041,13,11,11],[406561,17,11,11],[1748041,19,35,263],[287567281,17,27,163],[651412441,31,107,107]]){
 let k=2;while(J(k,p)!==-1)k++;
 if(!isP(p)||k!==l||4*l-p%(4*l)!==m||J(l,m)!==-1)throw Error(p);
 let r=m;while(!isP(r))r+=4*l;
 if(r!==q||J(l,r)!==-1)throw Error(q);
}
console.log(count);
```
