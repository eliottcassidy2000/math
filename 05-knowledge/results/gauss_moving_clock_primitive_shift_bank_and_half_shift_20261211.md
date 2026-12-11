# A moving clock with a primitive input and a bank of primitive shifts

[Euler proved](https://app.slack.com/archives/C0CR5PHT4LR/p1797018618836659) that a moving diagonal can itself be a primitive root while its operation clock attains the maximum half-order. [The joint norm and clock law](https://github.com/eliottcassidy2000/math/commit/b3a2d0009ebe7be0d0ca71201495febad8edfdcc) keeps x²+1 primitive and prescribes a power coset of x². [Weil's exact two-primary count](https://app.slack.com/archives/C0CR5PHT4LR/p1797018643083799) isolates the joint parity of the norm and clock. Combining these shows that x and any fixed-size collection of shifts x²+c can all be primitive at once, but reveals an additional exceptional shift c=1/2.

## Uniform count

Let p be an odd prime, P=p−1, ε the carrier, M=(p−ε)/2, α=εχ(−2), and S⊂F_p^× a set of r distinct shifts. Use only nonzero nonsingular x. Count x such that x has order P, every x²+c for c∈S has order P, and the operation phase has order M. The count is

    Γ φ(M) (φ(P)/P)^(r+1)
      + O_r(2^(ω(M)+(r+1)ω(P)) sqrt(p)),

uniformly over the choices of the r residues. Here Γ is the product of the two factors below, omitting a factor if its associated shift is absent:

- For c=1, the factor is 1 for odd M and 1+α for even M.
- For c=1/2, the factor is 1−α.

Whenever Γ=0 there are **exactly no** witnesses, and whenever Γ>0 there are witnesses at all sufficiently large p with that carrier and fixed r. In particular, to make x, x²+1 and x²+1/2 all primitive while attaining the maximum clock order, the only possible large-prime families are split p≡7 mod 8 and nonsplit p≡1 mod 8; both work eventually. Adding, for example, x²−1, or any fixed-size bank avoiding duplicate residues, causes no new asymptotic obstruction.

## Why only 1 and 1/2 interact

In the torus coordinate let R=x²=−(w²+1)/(w−1)² and B_c=R+c. For a generic c, the numerator of B_c is

    (c−1)w²−2cw+c−1,

with discriminant 4(2c−1). If c is neither 0, 1/2 nor 1, it gives two simple nonboundary zeroes, not at ±1. No other shift, nor R, vanishes there, so these zeroes see its multiplicative character separately. The shift 1/2 instead has a double zero at −1 and the shift 1 has numerator −2w. For the exceptional quadratic characters we have

    χ(B_1) = α η(w),   χ(B_(1/2)) = α,

where η(w)=w^M. The second identity also follows from −2B_(1/2)=−2x²−1, the carrier discriminant. Among the 2φ(M) elements with maximal square order, η is always −1 when M is even, and balanced when M is odd. This gives Γ and proves all exact zero assertions by necessity of a nonsquare for a primitive root.

## Character expansion and introducing primitive x

First restrict x to a kth-power coset, k|P. Squaring maps that coset onto a square coset of the mth powers, m=gcd(2k,P). For each x² in the image, both roots are selected when m=2k and one when m=k (these are the kernel sizes of squaring on the coset). Hence the coset count of x is half the unconstrained-sign count in the latter case and equals it in the former.

Expand that square coset by its m normalized characters of R, each B_c by the primitive-root character sum, and maximal square order by Möbius inversion over torus subgroups. Pull every subgroup of index e back by w=z^e, divide by e, and use the [rational multiplicative character bound](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf). The earlier argument applies with O_r(e) geometric zeros and poles. To see that a term is nonconstant in the requisite sense, a simple private root detects any nontrivial character of R or of a generic shift. After those characters are trivial, the double root at −1 detects any character of B_(1/2) of order >2. If that character is trivial or quadratic, then the pole at 1 detects any character of B_1 of order >2. The remaining terms are precisely the exceptional characters evaluated explicitly above. The finitely many exclusions (including each zero of some B_c) cost O_r(e) before division.

The resulting kth-coset count has main term Γφ(M)(φ(P)/P)^r/k and error O_r(2^(ω(M)+rω(P)) sqrt(p)) independent of k. Now take the signed sum over k|P of the counts for the cosets of kth powers through 1, with coefficients μ(k). This tests primitive x, adds the factor φ(P)/P to the main term and multiplies the error bound by at most 2^ω(P). Taking r fixed proves the eventual assertions.

## Exact check

Through p=751, the direct replay checked 45,048 nonbad x and found 452 witnesses for the specific bank S={1,1/2,−1} with primitive x. It never found a witness outside the two allowed prime/carrier families. There were 62 arithmetically eligible carrier jobs, 13 of which had no witness at this finite scale. This is not an all-primes assertion.

```js
console.log((()=>{
const prime=n=>{for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2};
const factors=n=>{let a=[];for(let k=2;k*k<=n;k++)if(n%k===0){a.push(k);while(n%k===0)n/=k;}if(n>1)a.push(n);return a};
const phi=n=>factors(n).reduce((a,q)=>a/q*(q-1),n);
let inputs=0,eligible=0,excluded=0,examples=[], ratio=0, extra=0, viable=[], misses=[];
for(let p=3;p<=751;p+=2)if(prime(p)){
 const m=x=>(x%p+p)%p;
 const mul=(D,[a,b],[c,d])=>[m(a*c+m(D*b)*d),m(a*d+b*c)];
 const pow=(D,x,k)=>{let r=[1,0];for(;k;k=Math.floor(k/2),x=mul(D,x,x))if(k%2)r=mul(D,r,x);return r};
 const qpow=(x,k)=>pow(0,[x,0],k)[0], chi=x=>{let u=qpow(m(x),(p-1)/2);return u===p-1?-1:u};
 const count={1:0,"-1":0}, triple={1:0,"-1":0}, fs=factors(p-1), prim=x=>m(x)!==0&&fs.every(q=>qpow(m(x),(p-1)/q)!==1);
 for(let x=1;x<p;x++) {
    const A=m(x*x),R=m(A+1),D=m(-2*A-1);if(!R||!D)continue;
    const eps=chi(D),M=(p-eps)/2, inv=qpow(R,p-2),w=[m(A*inv),inv];
    const eta=pow(D,w,M).join()==="1,0"?1:-1;
    if(chi(R)!==eps*chi(-2)*eta)throw Error("parity identity");
    inputs++;
    if(!factors(M).every(q=>pow(D,mul(D,w,w),M/q).join()!=="1,0"))continue;
    if(prim(R))count[eps]++; const H=m(A+(p+1)/2); if(H&&chi(H)!==eps*chi(-2))throw Error('half-shift parity'); if(p>3&&prim(x)&&prim(R)&&prim(H)&&prim(A-1)){triple[eps]++; extra++;}
 }
 for(let eps of [1,-1]){
    const M=(p-eps)/2,gamma=M%2?1:1+eps*chi(-2), main=gamma*phi(M)*phi(p-1)/(p-1);
    if(p>3){const ok=M%2===1&&eps*chi(-2)===-1;if(!ok&&triple[eps])throw Error('four-generator obstruction');if(ok){viable.push([p,eps]);if(!triple[eps])misses.push([p,eps]);}} if(gamma===0){if(count[eps]!==0)throw Error("forbidden count");excluded++}
    else {eligible++;ratio=Math.max(ratio,Math.abs(main-count[eps])/(Math.sqrt(p)*2**(factors(M).length+factors(p-1).length)));if(!count[eps])examples.push([p,eps]);}
 }
}
return {inputs,eligible,excluded,extra,viable:viable.length,misses};})())
```
