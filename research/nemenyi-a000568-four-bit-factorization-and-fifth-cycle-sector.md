# Four factorization-readable bits of A000568 and the first new four-cycle correction

Let T(n) be the number of unlabeled tournaments and R(m)=T(2m)/2^m. For m≥7 the following formulas determine R(m) mod 16 from factorizations of m and m−1. The normalization and Burnside sum are for the tournament count [A000568](https://oeis.org/A000568).

Set L=φ(2m)/2, G=φ(2m/3)/2 when 3 divides m and 0 otherwise, and H=φ(2m−2)/2. For odd m write f=μ*χ₄, where χ₄ on odd inputs takes values +1 on 1 mod 4 and −1 on 3 mod 4. For even m let J=1 if m=2p^e with p≡3 or 5 mod 8 prime and e≥1, and 0 otherwise. Then

    m odd:  R(m) ≡ (m²+2)L − f(m) + 4G      (mod 16)
    m even: R(m) ≡ −(m²+1)L − 8J − 4G + 8H (mod 16).

Let C₂(m) be the exact normalized Burnside sector with two cycles (as a rational number of odd denominator). The displayed four-bit formulas, omitting 8H, read C₂ modulo 16. The first bit B(m)=R(m) mod 2 satisfies B(m)=L mod 2. Consequently

    (R(m)−C₂(m))/8 ≡ B(m−1) (mod 2).

For the endpoint m=7 one can also obtain B(6)=φ(12)/2 mod 2 directly from the odd-partition Burnside sum: the equal two-cycle term and all ≥4-cycle terms are even, and the unequal two-cycle odd terms correspond to the coprime pairs. Thus the corrected fourth bit is the previous index's first bit throughout the stated range. As XOR nearest-neighbor differencing commutes with shift, *every* parity row of the corrected fourth-bit tape is the corresponding first-bit row shifted one place (with the common domain truncated). This does not hold for the raw fourth bit, and is not a prime-gap statement.

For odd m the residue remaining after subtracting (m²+2)L+4G is −f(m), multiplicative up to the outer minus sign. At a prime power p^e its factor is χ₄(p)^e−χ₄(p)^(e−1). Thus a prime 1 mod 4 kills the correction; otherwise its exact valuation is the number of distinct prime factors, vanishing modulo 16 at four or more. For m=7,21,231,4389 the successive residues are 2,12,8,0.

## Burnside separation and a fifth-bit extension

A permutation with an even cycle cannot fix a tournament, since a power swaps two opposite vertices in that cycle. For all-odd cycle lengths a₁,…,aᵣ, the unordered-edge orbits within one cycle number (aᵢ−1)/2, and between two cycles they number gcd(aᵢ,aⱼ). There is no return that reverses one edge for an odd-order permutation. Writing kₐ for multiplicity, the normalized Burnside term is 2^(Σ gcd − r/2)/(∏aᵢ ∏kₐ!). Its valuation is Σ gcd−r/2−Σv₂(kₐ!). For r≥6 this is at least r(r−2)/2−(r−1)≥7.

For r=4 the base valuation from all six gcds being 1 is 4 before multiplicity cost. Distinct lengths contribute modulo 32 only if pairwise coprime, and then each contributes 16. Call the number of such unordered odd quadruples W(m). A repeated length >1 adds at least 2 per equal pair. A single pair at a length >1 therefore has valuation at least 5; two repeated pairs have valuation at least 5 for 2m≥14 (the only smaller penalty is the pair {1,1,3,3} at 2m=8). Three or four equal lengths >1 contribute nothing mod 32 because the three or six equal pairs outweigh the factorial cost. The survivors with a repeated 1 are exactly {1,1,a,b} with gcd(a,b)=1, allowing a=1<b. Their number is H by pairing units mod 2m−2. For a>1 their contribution is 8/(ab) ≡8(−1)^m mod 32. At a=1 the factorial has extra odd factor 3, changing the contribution by 16. Exactly one multiset uses that triple 1. Therefore, more precisely,

    R(m) − C₂(m) ≡ 8(−1)^m H + 16(1+W(m)) (mod 32).

In particular the four-cycle contribution modulo 16 is 8H. If m is odd ≥7 then 4 divides φ(2m−2), so H is even. At m=8 the two-cycle sector is 12 modulo 16 and R is 4. The next place already sees a different statistic: at the two odd indices m=9,11 the fourth-place sector bit is 0 at both, but the four-cycle residues mod 32 are respectively 16 and 0. This is a structural fifth-place formula, not a claim to read W from the factorization of m or m−1.

## Evaluation of the two-cycle sector modulo 16

Two equal lengths contribute with valuation m−2 and vanish. For a<b with a+b=2m, the contribution is 2^(gcd(a,b)−1)/(ab). Only gcd 1 or 3 survive mod 16. For gcd 3, write a=3a', b=3b'. The unit 1/(ab) has residue +1 mod 4 if m is odd and −1 if m is even. The unit pairs are counted by G. (For a read modulo 32, also keep gcd 5.)

For odd m and gcd 1 write a=m−2j, so 1/(ab)≡m²+4[j odd] mod 16. Odd j in the range 1≤j<m/2 coprime to m are counted by inclusion–exclusion as Σ_{d|m} μ(d) floor((m/d+1)/4). For odd u, floor((u+1)/4)=(u−χ₄(u))/4, giving (φ(m)−f(m))/4. Summing the L coprime pairs proves the odd formula.

For even m and gcd 1 write a=m−j with j odd, so 1/(ab)≡−m²−j² mod 16. The test j²≡9 mod 16 is precisely j≡3,5 mod 8. Its parity among the odd units j<m is J. When 8|m, pair j and m−j; the test is preserved and there are no fixed points. When m≡4 mod 8 this pairing exchanges the test, giving φ(2m)/4 hits, which is even in this range. If m=2u for odd u>1, use inclusion–exclusion over d|u. The unscaled odd r<2u/d contributes an even number of hits (each full eight-block has two, and the tail has zero or two). Multiplication by an odd d exchanges hits and misses exactly for residues 3,5 mod 8, and there are u/d odd r, an odd count. The resulting parity is the divisor sum of μ(d) times this mod-2 character. If u has two or more distinct primes, its squarefree divisors are a Boolean cube and the sum of the linear character vanishes. With one prime only its character bit remains. This proves the even formula.

## Independent replays

A direct enumeration of **1,613,037** odd partitions for 7≤m≤47 matched the normalized mod-16 formulas and confirmed the four-cycle read exactly. The second replay below checks the sectors needed modulo 32 on **85,826** partitions with two or four parts for 7≤m≤80. Both are integer modular checks; the code uses the fact that d⁸≡1 (mod 32) for odd d to invert the odd denominator. Sectors with r≥6 are excluded modulo 32 by the analytic bound above.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(x,n)=>((x%n)+n)%n;
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(i,n)===1).length;
const ch=n=>n%4===1?1:-1;
function f(n){let z=1; for(let p=3;p<=n;p+=2)if(n%p===0){let k=0;while(n%p===0){k++;n/=p}z*=ch(p)**k-ch(p)**(k-1)}return z}
const g=(a,b)=>gcd(a,b), out=[];
let D=0;
for(let m=7;m<=80;m++){
  const N=2*m,H=phi(N-2)/2,L=phi(N)/2,G=m%3?0:phi(N/3)/2;
  let J=0;for(let a=1;a<m;a+=2)if(g(a,m)===1&&[3,5].includes(a%8))J^=1;
  const F=m%2?(m*m+2)*L-f(m)+4*G:-(m*m+1)*L-8*J-4*G+8*H;
  const A=[], C=[0,0,0,0,0],counts=[0,0,0,0,0];let W=0;
  function enumerate(n,lo,r,s,odd,h,k){
    if(!r){if(n)return;D++;let v=s-A.length/2-h;
      if(v<5)C[A.length]=mod(C[A.length]+(1<<v)*(odd**7%32),32);
      if(A.length===4&&new Set(A).size===4&&A.every((u,i)=>A.slice(i+1).every(w=>g(u,w)===1)))W++;
      return;
    }
    for(let j=lo;r*j<=n;j+=2){const l=j===lo?k+1:1,e=l===4?2:l===2?1:0,w=A.reduce((v,x)=>v+g(x,j),0);
      A.push(j);enumerate(n-j,j,r-1,s+w,(odd*j*(l>>e))%32,h+e,l);A.pop();}
  }
  for(let r of [2,4])enumerate(N,1,r,0,1,0,0);
  let B=C[2]+C[4],T=mod(8*(-1)**m*H+16*(1+W),32);if(mod(B,16)!==mod(F,16)||T!==C[4])throw Error(JSON.stringify({m,C,W,F,T}));
  if(m%2===0){let u=m/2,p=2;while(u%p)p++;let v=u;while(v%p===0)v/=p;if(J!==+(v===1&&[3,5].includes(p%8)))throw Error("J"+m);}
  out.push([m,mod(B,32),C[2],C[4],W]);
}
console.log({D, first:out.slice(0,12), last:out.at(-1)});
```
