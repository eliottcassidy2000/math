# Moving-diagonal joint primitivity has one exact parity obstruction

[Fermat's fixed-input rational/torus sieve](https://app.slack.com/archives/C0CR5PHT4LR/p1797018506219719) asks that the rational norm and the operation clock both have large order. For a movable diagonal we can require *both full orders*, and prescribe a growing power coset of the diagonal at the same time. This combines the [moving-input torus chart](https://github.com/eliottcassidy2000/math/commit/b1ee40cded6cfbca9f0e9bc4d6c624bc59f59f14) with [Euler's prescribed quadratic character of the input](https://app.slack.com/archives/C0CR5PHT4LR/p1797018554498639); it does not provide a fixed-input Artin tail.

Fix an odd prime p and carrier sign ε, with T=p−ε, M=T/2, P=p−1. Use the nonsingular nonzero diagonals x, and put B=x²+1. Let m be an even divisor of P, and C any coset of the mth powers consisting of squares. Let N(C) count x with x²∈C, carrier sign ε, phase order M, and B of order P. Put

    Γ = 1                               if M is odd;
    Γ = 1 + ε χ(−2)                    if M is even.

**Uniform law:**

    N(C) = (2 Γ/m) φ(M) φ(P)/P
           + O(2^(ω(M)+ω(P)) sqrt(p)).

The constant is absolute, independent of m and C. When Γ=0 the count is *exactly* zero. Thus this occurs forever on the split carrier for p≡5 mod 8, and on the nonsplit carrier for p≡3 mod 8. On every other carrier all sufficiently large primes admit simultaneous full order in every such coset with m≤p^(1/2−δ) for any fixed δ>0. With m=2 the coset condition just asks for nonzero x.

## Identify the exceptional character

Use the torus parameter w of order dividing T from the prior note. The operation phase is w² and the rational functions are

    R(w)=x²=−(w²+1)/(w−1)²,
    B(w)=1+R(w)=−2w/(w−1)².

Put η(w)=w^(T/2) in {+1,−1}. In the split case χ(B(w))=χ(−2)η(w). In the nonsplit case (w−1)^(p−1)=−w^(-1), so χ(B(w))=−χ(−2)η(w). One formula covers both. If ord(w²)=M and M is even, then every such w has odd exponent relative to a generator, hence η(w)=−1. If M is odd, exactly half of the valid w have each η, by w↦−w (before excluding finitely many bad points). This both proves the exact obstruction and computes the contribution of the quadratic rational character. Pairing w with w⁻¹ and x with −x identifies the torus and diagonal counts.

## Bound all remaining characters at once

The indicator that B generates F_p^× is φ(P)/P times the sum over d|P of μ(d)/φ(d) times the sum of the characters of exact order d evaluated at B. This follows by factoring the sums over primes dividing P and using character orthogonality. The coset indicator is the normalized sum of the m characters trivial on mth powers, twisted by their values on the chosen coset representative; its total absolute coefficient is 1. The phase-order indicator is the Möbius sum of the subgroups w^(2M/e)=1, e|M. This subgroup has index e.

For each subgroup sum of ψ(B) ξ(R), pull back w=z^e on the full torus and divide by e. Write the combined character using a generator of order P, so it is the generator applied to B(z^e)^j R(z^e)^k. If ξ is nontrivial, an e-preimage of either root w=±i gives valuation k mod P, nonzero because B has neither zero nor pole there. If ξ is trivial and ψ has order exceeding 2, a preimage of w=1 gives valuation −2j mod P, also nonzero. Thus these terms all satisfy the [rational multiplicative character bound](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf). The supports of all divisors are among z=0,∞ and the preimages of ±i and 1, at most 3e+2 points in a geometric coordinate. The bound is O(e sqrt(p)), plus O(e) for the excluded exceptional points in the rational parametrization of the torus conic. Dividing by e gives an absolute O(sqrt(p)). Summing the absolute coefficient budgets costs at most 2^ω(M) for the order filter, 2^ω(P) for the primitive filter, and 1 for the coset. This does not require keeping the index or the coset fixed.

The only terms not covered by this argument have ξ trivial and ψ trivial or quadratic. Their sum is φ(P)/(mP) times the sum of 1−χ(B) over the 2φ(M) torus elements with ord(w²)=M, up to O(1) exclusions. By the parity calculation it is exactly the displayed main term up to O(1). Finally φ(n)=n^(1−o(1)) and 2^ω(n)=n^o(1) suffice for positivity in the claimed range.

## Finite check

The following replay checks the sign identity and direct joint maximal-order witnesses through 2203: 328,432 nonbad inputs, zero witnesses in all 168 arithmetically forbidden carrier cases. Five compatible carrier cases in this range have no witness at m=2 (split at 3, 11, 19, 31, 43); no claim of a complete finite exception list is needed for the asymptotic law.

```js
console.log((()=>{
const prime=n=>{for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2};
const factors=n=>{let a=[];for(let k=2;k*k<=n;k++)if(n%k===0){a.push(k);while(n%k===0)n/=k;}if(n>1)a.push(n);return a};
const phi=n=>factors(n).reduce((a,q)=>a/q*(q-1),n);
let inputs=0,eligible=0,excluded=0,examples=[], ratio=0;
for(let p=3;p<=2203;p+=2)if(prime(p)){
 const m=x=>(x%p+p)%p;
 const mul=(D,[a,b],[c,d])=>[m(a*c+m(D*b)*d),m(a*d+b*c)];
 const pow=(D,x,k)=>{let r=[1,0];for(;k;k=Math.floor(k/2),x=mul(D,x,x))if(k%2)r=mul(D,r,x);return r};
 const qpow=(x,k)=>pow(0,[x,0],k)[0], chi=x=>{let u=qpow(m(x),(p-1)/2);return u===p-1?-1:u};
 const count={1:0,"-1":0};
 for(let x=1;x<p;x++) {
    const A=m(x*x),R=m(A+1),D=m(-2*A-1);if(!R||!D)continue;
    const eps=chi(D),M=(p-eps)/2, inv=qpow(R,p-2),w=[m(A*inv),inv];
    const eta=pow(D,w,M).join()==="1,0"?1:-1;
    if(chi(R)!==eps*chi(-2)*eta)throw Error("parity identity");
    inputs++;
    if(!factors(M).every(q=>pow(D,mul(D,w,w),M/q).join()!=="1,0"))continue;
    if(factors(p-1).every(q=>qpow(R,(p-1)/q)!==1))count[eps]++;
 }
 for(let eps of [1,-1]){
    const M=(p-eps)/2,gamma=M%2?1:1+eps*chi(-2), main=gamma*phi(M)*phi(p-1)/(p-1);
    if(gamma===0){if(count[eps]!==0)throw Error("forbidden count");excluded++}
    else {eligible++;ratio=Math.max(ratio,Math.abs(main-count[eps])/(Math.sqrt(p)*2**(factors(M).length+factors(p-1).length)));if(!count[eps])examples.push([p,eps]);}
 }
}
return {inputs,eligible,excluded,examples,ratio};})())
```
