# Rankwise A203069 seam clocks: one inherited prime, the radical, or the full divisor

**PROVED for Hardy's reflected-low-bit nested flag and the inherited-divisor certificate.** The marked matrices, the composite predicate, and the natural/clipped bandwidth are those in [the nested flag paper](https://github.com/eliottcassidy2000/math/blob/a45cdcf9ca21076a76ae2b9d9418200382384470/research/hardy_a203069_one_board_nested_seam_flags_20261213.md). There is no claim about actual greedy steps, least exponent for naked compositeness, or a new 64-row repair optimum.

Use M=2^b, X=4M, h>1, and rank 1≤r≤b+1. The low h bits are reflected and the r−1 lowest high bits are adjustable. Write B=2^(r+1). The smaller test integer is a=2w+1, where w=u+u'+1 for high coordinates in the same block of length 2^(r−1). The lifted odd sum is N=2^h w+1. The achievable smaller integers are exactly the odd 3≤a<X except a≡1 mod B: in each high-coordinate block of length L=2^(r−1), w runs from 2cL+1 through 2(c+1)L−1, omitting the multiple of 2L.

The following clocks are exact, not just bounds. In each row the successful exponents are exactly h≡1 modulo the stated LCM.

| What the certificate must retain, for every achievable a | Orders to include in the LCM |
| --- | --- |
| At least one prime common to a and N | ord_p(2) for odd primes p<X with p not congruent to 1 mod B |
| Every distinct prime dividing a | ord_p(2) for odd primes p<X with p not congruent to 1 mod B **or** 3p<X |
| The full divisor a | ord_(p^j)(2) for odd prime powers p^j<X with p^j not congruent to 1 mod B **or** 3p^j<X |

**Proof.** The exact Euclidean relation is gcd(a,N)=gcd(a,2^(h−1)−1). An achievable prime value a=p therefore forces its order already in the weakest test. Conversely, if all prime factors of an achievable a were 1 mod B, then a would be 1 mod B. Hence at least one prime factor has already been forced by a prime witness. For all factors or full valuations, a prime power d=p^j is visible in some achievable a iff d itself is achievable or 3d<X: an excluded d is 1 mod B, so multiply by 3, the smallest odd multiplier that leaves the forbidden class. If that product is too large, no larger allowed multiple works either. The second row follows with j=1 and the third with all j. Because h>1, any inherited nonunit divisor is proper in N.

At X=16, rank one needs clock 30 for one inherited prime, but 60 to preserve all factors of every smaller integer. At X=64, rank one needs only 4,622,310, one fifty-second of the maximal rank's one-prime clock, 240,360,120. At X=128, rank four gives an exact further factor three from the radical to full valuations (44,395,715,964,600 to 133,187,147,893,800). This last separation distinguishes retaining prime labels from retaining depths, as in the [September arithmetic seam audit](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/05-knowledge/results/arithmetic_seams_20260921_dynamics.md), where the period modulo 9 is not visible modulo its prime 3.

**Asymptotic scope.** The first two rows divide the shifted-prime LCM used by Hardy, so the [Luca–Pomerance two-form sieve, Lemma 3.1](https://math.dartmouth.edu/~carlp/rangeoflambda13.pdf#page=7), still supplies the previous uniform upper bound. The extra valuation factors in the full-divisor clock cost at most (O(\sqrt X)) in its log: lifting a prime's order to a modulus below X contributes at most (lfloorlog_p Xfloor-1) copies of p, and only p≤√X contribute. Thus the sum is bounded by (pi(\sqrt X)log X=O(\sqrt X)) by the elementary Chebyshev prime bound. No comparable lower bound for these clocks is assumed. In particular all three certificate choices preserve the established subsequence scale while potentially differing at exact finite boards.

**Next test.** Which primes outside the forced list can be replaced by divisors of the *lifted* integer that are not inherited? That is the gap between the certificate periods and the least naked composite width.

## First exact separation from bare compositeness

For M=4 and maximum rank three, the first h>1 making all opposite-parity sums composite is **9**, although the weakest inherited clock first permits **61**. The seven sums at h=9 have proper factors 3,5,29,3,13,7,3 respectively. At w=3,5,6 the sums are coprime to their smaller witness a, so this is not merely a hidden instance of the retained-divisor certificate. For h=2 through 8, a prime obstruction is respectively 5,17,17,97,193,257,257 (obtained by w=1,2,1,3,3,2,1). This is the first exponent in the marked flag with M=4, not the first possible rank-three seam over all masks. The first feasible exponents across increasing r on the five smaller scanned high-coordinate scales are:
- M=1: 3;
- M=2: 3,9;
- M=4: 9,9,9;
- M=8: 22 at all four ranks;
- M=16: 23,23,31,31,31.
At M=32 the scan through 34 settles ranks one and two at 34, with the other ranks still unclosed by this scan.

Independent exact trial-division replay for these finite optima:
```js
function f(n){for(let p=2n;p*p<=n;p+=(p===2n?1n:2n))if(n%p===0n)return p;return n;}
const all=[];
for(let b=0;b<=5;b++){
 const M=2**b,A=[];
 for(let h=2;h<=34;h++)A.push(Array.from({length:2*M-1},(_,i)=>{const n=(BigInt(i+1)<<BigInt(h))+1n;return f(n);}));
 let row=[];
 for(let r=1;r<=b+1;r++){
  const visible=Array.from({length:2*M-1},(_,i)=>i+1).filter(w=>w%(1<<r));
  const j=A.findIndex((vals,i)=>visible.every(w=>vals[w-1]!==((BigInt(w)<<BigInt(i+2))+1n)));
  row.push(j<0?'none through 34':j+2);
 }
 all.push(row);
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const w=Array.from({length:7},(_,i)=>{const x=BigInt(i+1),N=512n*x+1n;return [N,f(N),gcd(N,2n*x+1n)].map(String);});
const P=[];for(let h=2;h<9;h++)for(let i=1;i<=7;i++){
 const n=(BigInt(i)<<BigInt(h))+1n;
 if(f(n)===n){P.push([h,i,String(n)]);break;}
}
console.log({all,w,P});
```

## Exact replay

Directly enumerates 698,027 high-coordinate pairs and checks the reconstructed three clocks on 18,379 rank/base combinations, to X=2048.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
function factors(a){let A=[];for(let p=3;p<=a;p+=2)if(a%p===0){
 let q=1;while(a%p===0){a/=p;q*=p;} A.push([p,q]);}return A;}
function ord(a){let x=2%a,i=1;while(x!==1){x=2*x%a;i++;}return BigInt(i);}
let inner=0, bank=0, rows=[];
for(let b=0;b<=9;b++){
 const M=2**b,X=4*M,O=Array(X);
 for(let a=3;a<X;a+=2)O[a]=ord(a);
 let data=[];
 for(let r=1;r<=b+1;r++){
  const L=2**(r-1),B=4*L,W=new Set();
  for(let u=0;u<M;u++)for(let a=0;a<L;a++){W.add(2*(u+(u^a)+1)+1);inner++;}
  const allow=a=>a%B!==1;
  let D=1n,R=1n,F=1n,d=1n,f=1n,rr=1n;
  for(let a=3;a<X;a+=2){
   if(W.has(a)!==allow(a))throw Error('active set');
   const fa=factors(a);
   if(W.has(a)){
    if(!fa.some(([p])=>allow(p)))throw Error('no visible factor');
    if(fa[0][0]===a)d=lcm(d,O[a]);
    f=lcm(f,O[a]);
    for(const [p] of fa)rr=lcm(rr,O[p]);
   }
   if(fa.length===1&&fa[0][1]===a){
    if((allow(a)||3*a<X))F=lcm(F,O[a]);
    if(fa[0][0]===a){
     if(allow(a))D=lcm(D,O[a]);
     if(allow(a)||3*a<X)R=lcm(R,O[a]);
    }
   }
   bank++;
  }
  if(d!==D||f!==F||rr!==R)throw Error('period');
  data.push([D,R,F].map(String));
 }
 if(b<=5)rows.push({X,periods:data});
}
console.log({inner, bank, rows});
```
