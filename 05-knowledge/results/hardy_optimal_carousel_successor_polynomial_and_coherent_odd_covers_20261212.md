# The optimal binary carousel decoder, coherent across odd covers

The [ternary power formula](https://github.com/eliottcassidy2000/math/blob/2399785c55281c4ff48bd718032a8afc771d5b54/05-knowledge/results/hardy_ternary_carousel_binary_power_recovers_moore_cycle_20261212.md) gave the directed Moore successor at 27 as T^12775. An ordinary polynomial needs degree only **25**, and no lower degree works. There is also a coherent version under the marked exponent reductions in [Littlewood's elliptic trace tower](https://github.com/eliottcassidy2000/math/commit/df65d1c0d2b0bf2175b2494a0de0829381cf0621).

## Optimal recovery at every odd size

For odd n=2h+1≥3, let P be the cyclic successor (P e_j=e_(j+1)) and T=P+⋯+P^h over F₂. Set c=h mod2 and define
     
    q_n(X)=(1+X)^n+X^n,
    f_n(X)=(X²+X q_n(X))/(1+X)².
     
The second expression is a polynomial. Then

    J=q_n(T),       P=f_n(T)+(1+c)q_n(T).
     
The least possible polynomial degree for recovering P is n−2 if n≡3 mod4, and n−1 if n≡1 mod4. This is an ordinary polynomial-degree statement, not a lower bound on the number of matrix multiplications. At n=27, f_n is the sum of powers with exponents
     
    1, 4, 6, 8, 9, 12, 14, 16, 17, 20, 22, 24, 25.

**Proof.** The shift eigenvalues are the distinct n-th roots λ. For λ≠1, put w=λ^((n+1)/2), so λ=w². The corresponding eigenvalue of T is t=w/(1+w), hence neither 0 nor 1, and the change of variable is injective on the nonconstant modes. These are exactly the n−1 roots of q_n. At the constant mode, T has eigenvalue c and q_n(c)=1. Therefore q_n(T)=J (the projection to constants since n is odd), and the minimal polynomial of T is (X+c)q_n(X). In particular F₂[T]=F₂[P], even when c=0 and T is singular.

On nonconstant modes the desired inverse label is λ=t²/(1+t)². To include the constant mode, expand about X=1+s: q_n(1+s)=1+s+c s² mod s³. Thus the numerator defining f_n is divisible by s² and f_n(1)=c. Also f_n(0)=0. Adding (1+c)q_n therefore gives the correct constant eigenvalue 1. The quotient f_n is monic of degree n−2 and q_n is monic of degree n−1, so the reconstructed polynomial has the indicated degrees. Uniqueness modulo the degree-n minimal polynomial proves optimality.

A coefficient form useful for a binary implementation is that for 1≤i≤n−2, the coefficient of X^i in f_n is binom(n−2,i−1)+[i even] modulo two. Indeed the quotient may be expanded at zero, and up to degree n−2 only X(1+X)^(n−2) and X²/(1+X²) contribute. There is no constant term.

**Negative control.** For Paley(27) the binary adjacency algebra is span(I,A,Aᵀ), since A²=Aᵀ and A³=I. Their supports are disjoint with row weights 1,13,13. Thus the only permutation matrix in the *entire polynomial algebra* is I, stronger than ruling out just powers. This does not preclude recovering affine lines by nonlinear signed-card counts.

## An all-ones correction makes the tower commute

For odd m,n let C e_j=e_(j mod n) on an mn-to-n cover. Then
     
    C P_(mn)=P_n C,
    C T_(mn)=(T_n+[((m−1)/2) mod2]J_n)C.
     
The second identity follows by splitting the first (mn−1)/2 shift powers into (m−1)/2 full blocks of length n and one remainder of length (n−1)/2. Since m is odd also C J_(mn)=J_n C. Consequently the corrected matrix
     
    B_n=T_n+c J_n
     
satisfies C B_(mn)=B_n C. It kills the constant mode and leaves all nonconstant modes untouched. The successor decoder is uniformly f_n(B_n)+q_n(B_n), since q_n(B_n)=J_n and the constant eigenvalue of B_n is zero. At every one-digit ternary reduction the raw T has the extra J downstairs; using B instead makes the diagrams commute exactly.

In [Parmenides's predecessor clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359) for odd target 41, the phase j has coordinate (82·4^j−1)/3. The difference between two coordinates has 3-adic valuation v₃(j−i), by factoring 4^(j−i)−1. So the exponent reductions in the elliptic and Pythagorean charts are also reductions of this inverse phase. In fact x↦4x+1 is a single cycle at an odd modulus exactly when the modulus is a power of three (including 1): the valuation formula proves it at 3^k and any other odd prime factor supplies a fixed point in that quotient. This is not the forward Collatz orbit of the integer 27, and the polynomial decoder does not identify arbitrary elliptic scalars or Frobenius.

## Replay

128 odd sizes 3–257, 300 odd covers, and 250 odd inverse-phase moduli are checked independently by the following code.

```js
function calc(n){
 const N=BigInt(n),mask=(1n<<N)-1n,J=mask,c=((n-1)/2)&1;
 const T=(1n<<BigInt((n+1)/2))-2n;
 const q=Array.from({length:n},(_,i)=>i).reduce((a,i)=>a|((i&n)===i?1n<<BigInt(i):0n),0n);
 const f=Array.from({length:n-2},(_,i)=>i+1).reduce((a,i)=>a|((+(((i-1)&(n-2))===i-1)^+(i%2===0))?1n<<BigInt(i):0n),0n);
 if(((f<<2n)^f)!==((q<<1n)^4n))throw Error('polynomial division');
 function mul(a,b){
  let z=0n;while(b){const x=b&-b,j=BigInt(x.toString(2).length-1);z^=(a<<j&mask)|(a>>(N-j));b^=x;}return z;
 }
 function evalAt(g,x){
  let v=0n;for(let i=n-1;i>=0;i--)v=mul(v,x)^(g>>BigInt(i)&1n);return v;
 }
 const x=f^(c?0n:q),y=f^q;
 if(evalAt(x,T)!==2n||evalAt(y,T^(c?J:0n))!==2n||evalAt(q,T)!==J)
  throw Error(JSON.stringify({n,c}));
 return Array.from({length:n},(_,i)=>i).filter(i=>Boolean(x>>BigInt(i)&1n));
}
const dec=calc(27);
let covers=0;
for(let n=3;n<=41;n+=2)for(let m=3;m<=31;m+=2){
 const h=((m*n)-1)/2, r=(n-1)/2;
 const a=Array(n).fill(0),b=Array(n).fill(0),corr=((m*n-1)/2)&1;
 for(let i=1;i<=h;i++)a[i%n]^=1;
 for(let i=1;i<=r;i++)b[i]=1;
 if(a.some((x,i)=>x^b[i]^(((m-1)/2)&1)))throw Error('raw cover');
 if(a.some((x,i)=>x^corr^b[i]^(r&1)))throw Error('coherent cover');
 covers++;
}
for(let n=3;n<=257;n+=2)calc(n);
let cycleChecks=0;
for(let n=3;n<=501;n+=2){
 let e=0,m=n;while(m%3===0)m/=3;
 const seen=new Set();while(!seen.has(e)){seen.add(e);e=(4*e+1)%n;}
 if((seen.size===n)!==(m===1))throw Error("odd phase cycle");
 cycleChecks++;
}

console.log({dec,covers,cycleChecks});
```
