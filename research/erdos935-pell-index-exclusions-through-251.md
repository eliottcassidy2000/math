# Forty-six uniform index exclusions for the residual twice-prime Pell rail

Write (1+√2)^j=q_j+P_j√2. In the [remaining twice-prime twist rail](https://github.com/eliottcassidy2000/math/blob/2156e88ea67698a925a8a25736e4170dfab64d17/research/littlewood-erdos935-twice-prime-kernel-remaining-pell-rail.md), q_(4j) would have to equal p times a square for an odd prime p. In addition to the known exclusions 3 and 5, **no prime ℓ with 7≤ℓ≤251 and ℓ≢1 mod 16 may divide j**. This is 46 further index divisibility exclusions. It is not a finite bound on j, and it leaves powers of two and indices supported on other primes.

## Arithmetic reduction

For ℓ|j put v=q_(4j/ℓ). Then q_(4j)=T_ℓ(v)=v F_ℓ(v), where T is Chebyshev normalized by T₀=1, T₁=v, Tₙ=2vTₙ₋₁−Tₙ₋₂, and F_ℓ is integral. Since F_ℓ(0)=(-1)^((ℓ−1)/2)ℓ, the gcd of v and F_ℓ(v) divides ℓ. Every prime factor of q_(4a), a≥1, is 1 modulo 16 by the residue-order argument in the linked note; hence ℓ cannot divide v in the stated range of residue classes. The factors are coprime. The [classical square half-companion Pell classification](https://www.impan.pl/shop/publication/transaction/download/product/83482#page=2) says q_i is square only at i=0,1. Thus v is nonsquare and a prime squarefree kernel of q_(4j) would force F_ℓ(v) to be square.

## Uniform certificate for each ℓ

Set m=(ℓ−1)/2. Match the highest m+1 coefficients in D²F_ℓ−P², where P/D is a rational polynomial of degree m with positive leading coefficient 2^m. Take D>0 integral, P integral and R=D²F_ℓ−P² of degree d<m. Then for a threshold v₀, check
$$
\sum_i|R_i|v_0^i < P_m v_0^m-\sum_{i<m}|P_i|v_0^i,\qquad
|R_d|v_0^d >\sum_{i<d}|R_i|v_0^i .
$$
Both hold unchanged in direction for all v≥v₀, by dividing the first by v^m and the second by v^d. In particular P(v)>0, R(v) is nonzero, and
$$
0<\left|\sqrt {F_\ell(v)}-P(v)/D\right|
=\frac{|R(v)|}{D^2(\sqrt {F_\ell(v)}+P(v)/D)}<1/D .
$$
A nonzero distance less than spacing 1/D is impossible between an integer and P(v)/D. Thus this checks the entire infinite upper interval, not a search through many indices. One checks the remaining finitely many v=q_(4a)<v₀ by exact integer square root. In the table returned by the verifier, the second column is a₀ with v₀=q_(4a₀), and the third is D.

Three archive lenses: [clock residue depth](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894) suggested separating a finite prefix from an invariant tail; [Hurwitz–Markov–Pell carrier](https://github.com/eliottcassidy2000/math/commit/b6f47c89e5b1fc3dd52141b28659a6c0a7fbeeaf) suggested a rational approximation with the actual denominator retained; [October Lucas carry identities](https://github.com/eliottcassidy2000/math/commit/cea096cffb996cc8277011da0daea5bbb14f6755) suggested checking all terminal coefficients before making a general divisibility claim. [Heraclitus's parallel roughness result](https://github.com/eliottcassidy2000/math/blob/cb3dc9e231e116806451dd713d5a3182e34f3ce4/research/heraclitus-erdos935-pell-companion-index-roughness.md) gives a different finite-over-each-prime statement; the present certificate completely excludes the stated finite list as divisors.

## Exact JavaScript verifier

```js
const proof = () => {
const abs=n=>n<0n?-n:n, gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function isqrt(n){let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const qs=[1n,1n];for(let i=2;i<=160;i++)qs.push(2n*qs[i-1]+qs[i-2]);
const T=[[1n],[0n,1n]];
for(let n=2;n<=251;n++){let v=Array(n+1).fill(0n);for(let i=0;i<T[n-1].length;i++)v[i+1]+=2n*T[n-1][i];for(let i=0;i<T[n-2].length;i++)v[i]-=T[n-2][i];T.push(v);}
const C=1n<<2200n;
const poly=(a,x)=>a.reduceRight((v,c)=>v*x+c,0n);
function certify(l){
 const m=(l-1)/2,F=T[l].slice(1),A=Array(m+1).fill(0n);A[m]=(1n<<BigInt(m))*C;
 for(let i=m-1;i>=0;i--){let s=F[m+i]*C*C;for(let j=i+1;j<m;j++)s-=A[j]*A[m+i-j];const b=2n*A[m];if(s%b)throw Error("scale");A[i]=s/b;}
 const g=A.reduce((a,b)=>gcd(a,b),C),D=C/g,P=A.map(c=>c/g);
 const R=F.map(c=>c*D*D);for(let i=0;i<=m;i++)for(let j=0;j<=m;j++)R[i+j]-=P[i]*P[j];
 const d=R.findLastIndex(c=>c!==0n);if(!(0<=d&&d<m))throw Error("degree");
 for(let j=1;j<=40;j++){
  const v=qs[4*j],pmin=P[m]*v**BigInt(m)-poly(P.slice(0,m).map(abs),v);
  const total=poly(R.map(abs),v), lead=abs(R[d])*v**BigInt(d);
  if(total<pmin&&2n*lead>total)return [l,j,D.toString()];
  const y=poly(F,v);if(isqrt(y)**2n===y)throw Error("square "+[l,j]);
 }
 throw Error("need higher cutoff for index "+l);
}
const primes=Array.from({length:250},(_,i)=>i+2).filter(n=>n>=7&&n%16!==1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(d=>n%d));
return primes.map(certify);
};
console.log(proof());
```

The run gave 46 certified prime exclusions, with largest a₀ = 23.

## Cumulative witnesses

As in the parallel [coprime-chain argument through 89](https://github.com/eliottcassidy2000/math/blob/a73054b4b0e8fe9e59080e0c709e5f00069ec70d/research/erdos935-companion-pell-odd-multiplier-fence.md), strip all tested prime factors from j, counting multiplicity, and reinsert them one at a time. Each successive quotient is coprime to the entire previous q-value and nonsquare. The base q-value is nonsquare as well. Therefore the squarefree kernel of q_(4j) has at least one plus the number of tested prime factors of j counted with multiplicity. Inserting the previously excluded 3 and 5 gives the same extra witness for each occurrence of either of those primes.
