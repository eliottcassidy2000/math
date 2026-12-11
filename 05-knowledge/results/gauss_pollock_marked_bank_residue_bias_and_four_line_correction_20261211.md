# Marked Pollock bank: residue bias, a Rademacher limit, and a four-line correction

This starts from [Euler's distinct-value census](https://app.slack.com/archives/C0CR5PHT4LR/p1796972003960209), [Hadamard's uniform Pell overlap bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796972032994089), and [Shannon's exact local image](https://github.com/eliottcassidy2000/math/commit/dd56344dc27edcfbb9dcf27a2c8778ec1bd62755). Exact local admissibility is quite different from the frequencies of the few globally represented values. Even modulo arbitrarily large primes, those values are not asymptotically equidistributed in total variation.

Use the completed-square notation
```
F(a,t)=A(a)t²+B(a)t+C(a)
A=8a⁴−5a²+2, B=−32a³+16a²+10a−8, C=32a²−32a+10,
v(a)=−1+6 H(a)²/A(a), H=2a²−2a+1.
```

## 1. Output progressions, not just parameter progressions

For the full integer bank set λ_a=(2−1_{a∈{−1,0}})/sqrt(A(a)). For a>=2,t>=1 take λ_a=1/sqrt(A(a)). For the fixed marked wheel a≡t≡2 mod L with a>=2,t>2 take λ_a=1/(L sqrt(A(a))) on its allowed a. Write λ=sum λ_a.

For the unrestricted or positive bank let m_a(M,r) be the fraction of residues t mod M with F(a,t)=r mod M. For the wheel, count the analogous fraction among t ≡2 mod L modulo lcm(L,M). Then the number of distinct values 1<=Q<=X with Q=r mod M is
```
sqrt(X) Σ_a λ_a m_a(M,r) + O_epsilon(X^(1/3+epsilon) + M X^(1/6)).
```
The error is uniform in the output modulus and residue (with L fixed); in particular O_epsilon(X^(1/3+epsilon)) if M<=X^(1/6). To see it, truncate |a| at K=floor(X^(1/6)). Each t residue contributes its interval length divided by the relevant period plus O(1), giving O(KM) total. In the two unrestricted lines with reflection, the t constraint is invariant under reflection because it is on Q. The t=0 spine is contained in a=0. The omitted tail is O(sqrt(X)/K), and all double counting across the retained lines is bounded by the uniform Pell overlap count, O_epsilon(K^(2+epsilon) log X), unchanged by the new output restriction. This proves the claim. In particular, for the full bank the coefficient is positive iff r is a polynomial value modulo M. CRT with the exact local image gives the resulting list. A positive coefficient gives infinitely many values in the class, not all the values in it.

## 2. Prime residue limit law

Take X to infinity first for each fixed prime p, and write μ_p(r) for the normalized limit fraction of distinct values in class r. For the wheel take p not dividing L. Write w_a=λ_a/λ. For p>=7, A=B=0 has no common root mod p: the first completed-square identity would force H=0, contradicting Res(A,H)=100. Therefore if A(a)=0 the polynomial is linear and has one root for every target. Otherwise its root count is
```
1+χ_p(A(a)) χ_p(r−v(a)).
```
Consequently p μ_p(r)−1 is exactly the weighted sum of these signed characters (the linear lines contribute zero).

As p tends to infinity, with r uniform mod p, this centered normalized density converges in distribution and in first absolute moment to Σ_a w_a ε_a, with independent fair signs ε_a. Indeed any finite list of distinct integer a has pairwise distinct rational v(a); outside finitely many primes its offsets stay distinct. Expanding the sign pattern and applying [Weil's bound](https://www.pnas.org/doi/10.1073/pnas.34.5.204) to each nonempty squarefree product gives the independent signs in the limit. The omitted tail is bounded uniformly pointwise by Σ_{a omitted}w_a, and every density deviation lies in [−1,1]. This proves, in particular,
```
||μ_p − uniform||_TV  →  (1/2) E |Σ_a w_a ε_a|  > 0.
```
This is a law of **output residue frequencies among the represented integers**, not a random model for their primality. The order of limits matters.

## 3. The actual wheel has a dominant line and an exact four-line correction

For any L>=2 the a=2 line outweighs the combined tail:
```
Σ_{j>=1} A(2+jL)^(-1/2)
 <= (1/sqrt(7)) Σ_{j>=1}(2+jL)^(-2)
 <= 1/(2 L sqrt(7)) <= 1/(4 sqrt(7)) < 1/sqrt(110).
```
Here A(a)>=7a⁴ for a>=3. A symmetric independent tail cannot switch the sign of a dominant term, so the limiting TV is exactly w_2/2.

There is a sharper finite-prime statement, not requiring a high-order character estimate. Apart from primes 2,3,5,11 and primes dividing L, put φ_a(r)=χ_p(A(a))χ_p(r−v(a)) for non-linear lines and zero for linear lines. Set S_p=Σ_a w_a φ_a. At every r≠v(2) its sign agrees with φ_2, by dominance. For distinct offsets E_r[χ(r-u)χ(r-v)]=−1/p (the quadratic conic has p−1 points); for equal offsets the correlation is 1−1/p. It follows exactly that
```
2 TV = w_2(1−1/p)
       − (1/p) Σ_{a≠2} w_a χ_p(A(2)A(a))
       + Σ_{a≠2, A(a)≠0, v(a)=v(2) mod p} w_a χ_p(A(2)A(a))
       + |S_p(v(2))|/p.
```
The apparently quartic coincidence condition splits completely:
```
110 H(a)² − 25 A(a) = 5(a−2)(4a−1)(3a−2)(4a−3).
```
Thus the entire extra correlation comes from the four rational classes 2,1/4,2/3,3/4 mod p. Any positive integer a>=2 other than 2 in these classes is of size at least a fixed positive multiple of p. Each of the four progression tails has total weight O_L(p^(-2)). Consequently the finite-p deviation from w_2/2 is O(1/p), and the displayed explicit first-order correction, omitting only the collision sum, has error O_L(p^(-2)). As L itself grows, w_2 tends to 1, so the limiting prime-residue bias of the wheel approaches maximal half-class bias, despite the full group's more permissive local table.

## Replay

1,401 exact integer factorizations and 214,685 direct prime-class root comparisons, followed by the finite-prime TV identity on eight truncated wheels.

```js
function run(){
const A=a=>8*a**4-5*a*a+2,B=a=>-32*a**3+16*a*a+10*a-8,C=a=>32*a*a-32*a+10,H=a=>2*a*a-2*a+1;
let fact=0,comparisons=0;
for(let a=-700;a<=700;a++){
 if(110*H(a)**2-25*A(a)!==5*(a-2)*(4*a-1)*(3*a-2)*(4*a-3))throw Error("factor");fact++;
}
let out=[];
for(const p of [7,13,17,41,67,127,257,1009]){
 const ch=Array(p).fill(-1);for(let t=0;t<p;t++)ch[t*t%p]=t?1:0;
 const m=x=>(x%p+p)%p;
 const inv=x=>{for(let y=1;y<p;y++)if(m(x*y)===1)return y;throw Error("inv")};
 const L=4, M=Array(p).fill(0);let sum=0,w0=1/Math.sqrt(A(2)),linear=0,collision=0;
 const r0=m(-1+6*25*inv(m(110)));
 for(let j=0;j<140;j++){
  const a=2+L*j,aa=m(A(a)),bb=m(B(a)),cc=m(C(a)),w=1/Math.sqrt(A(a));sum+=w;
  const rr=Array(p).fill(0);for(let t=0;t<p;t++)rr[m(aa*t*t+bb*t+cc)]++;
  if(!aa){if(!bb||rr.some(t=>t!==1))throw Error("linear");continue}
  const v=m(-1+6*m(H(a)**2)*inv(aa));
  for(let r=0;r<p;r++){const z=ch[aa]*ch[m(r-v)];if(rr[r]!==1+z)throw Error("root");M[r]+=w*z;comparisons++}
  if(j){linear+=w*ch[aa]*ch[m(110)];if(v===r0)collision+=w*ch[aa]*ch[m(110)]}
 }
 const Tv=M.reduce((s,x)=>s+Math.abs(x),0)/(2*p*sum);
 const formula=(w0*(1-1/p)-linear/p+collision+Math.abs(M[r0])/p)/(2*sum);
 if(Math.abs(Tv-formula)>1e-10)throw Error("TV");
 out.push([p,Tv]);
}
return {fact,comparisons,out};
}
console.log(run());
```
