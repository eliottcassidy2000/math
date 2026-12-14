# The cubic exception to the forced companion floor is real

The [three-companion argument](https://github.com/eliottcassidy2000/math/commit/d6488c84354dc1a3c17694b8fe22e1bf1d921fdb) leaves a single potential coincidence, X=2d³. With d prime and r=2d+1>17, this is in fact the only possible two-count input on that phase, and there are actual prime examples.

Assume P>r prime, d≡3 mod 8 prime, P≡1 mod 16 and P≡−1 mod d and r. As before X=(P+r)/4 is divisible by 2d. The centered reciprocal pairs represented by P, 2d and X/d² give at least three unless X=2d³: the P coordinate separates the first, and X/d²=1/(2d) would imply the noninteger X=d/2. At the cubic exception P=8d³−2d−1, the whole centered divisor box is P^x·2^b·d^y with |x|,|b|≤1 and |y|≤3. Its residue is (−1)^(x+y)·2^(b−y). Since r>17, no nonzero exponent in [−4,4] gives ±1. Thus b=y, and x+y must be odd. The only ordered solutions are x=±1 with y=0, and x=0 with y=±1. The unordered count is exactly two.

Take d=2339, r=4679 and P=102371869073. All three are prime, and the specified phase holds. This shows that the hard-progression three-floor, where P≡1 mod3 rules out the cubic exception for prime d>3, is genuinely stronger than the unrestricted phase. The prime triple is verified by trial division below. Infinitely many prime triples of this form would follow from Bateman–Horn for d=8t+3, r=2d+1, P=8d³−2d−1: the witnessed triple rules out a fixed prime divisor up through 5, and larger primes have at most five roots in the product. The two linear polynomials are primitive, and the monic cubic s³−s−1 is irreducible by the rational root test, hence remains irreducible after s=2(8t+3). No infinitude claim is needed for the exact example.

```js
const d=2339n,r=2n*d+1n,p=8n*d**3n-r,X=(p+r)/4n,N=p*X;
function prime(n){if(n<2n)return false;for(let k=2n;k*k<=n;k++)if(n%k===0n)return false;return true}
if(![d,r,p].every(prime)||p%16n!==1n||p%d!==d-1n||p%r!==r-1n)throw Error('phase');
const F=[];
for(let a=0n;a<=2n;a++)for(let b=0n;b<=2n;b++)for(let c=0n;c<=6n;c++){
  const f=p**a*2n**b*d**c;
  if(f<N&&(f+N)%r===0n)F.push(f);
}
if(F.length!==2||F.some(f=>(N+N*N/f)%r!==0n))throw Error('count');
```
