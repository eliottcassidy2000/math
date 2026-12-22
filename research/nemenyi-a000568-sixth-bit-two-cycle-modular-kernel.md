# Sixth normalized bit of A000568: an all-precision two-cycle factorization kernel

This extends [four factorization-readable bits and the fifth-place four-cycle correction](https://github.com/eliottcassidy2000/math/blob/d3d152496814c08d11de62c4ab3f826458571c70/research/nemenyi-a000568-four-bit-factorization-and-fifth-cycle-sector.md). In contrast to marked regular-action counts, this is about the actual unmarked tournament sequence T(n)=A000568(n). For m>=7 put R(m)=T(2m)/2^m.

## Arbitrary precision for the two-cycle sector

Let M=2^b, b>=2. For any positive integer h define
```
Q_M(h) = sum_{1<=a<h, a odd} (a(2h-a))^(-1) mod M.
```
Each summand has period M/2 in odd a, since shifting by M/2 changes its denominator by a multiple of M (for b>=2). Thus Q_M can be read by only M/4 residues and one quotient/remainder division, independent of h:
```
Q_M(h) = sum_{a=1,3,...,M/2-1}
   max(0,1+floor((h-1-a)/(M/2))) / (a(2h-a)) mod M.
```
All rational arithmetic below is in the odd-denominator local ring, reduced modulo M.

Let U_M(m) denote the unequal two-cycle sector of the normalized Burnside sum. Then exactly
```
U_M(m) =
 sum_{g odd, g|m, g<m, g-1<b} 2^(g-1)/g²
   * sum_{d odd, d|m/g} mu(d)/d² * Q_M(m/(gd)).
```
Proof: two unequal odd lengths a,2m-a contribute 2^(gcd(a,2m-a)-1)/(a(2m-a)). Their gcd is odd g dividing m, so only g-1<b can survive. Write a=g u with odd u<m/g and gcd(u,m/g)=1, then impose that last coprimality by Möbius inversion over odd squarefree divisors d. The substitution u=d v gives the stated period kernel. No odd partitions have to be enumerated to compute U_M; only factorizations and a fixed-size residue bank at each chosen precision. The equal two-cycle sector is 2^(m-2)/m² if m is odd and zero otherwise.

## Sixth-bit formula

As before let W(m) count **unordered distinct, pairwise coprime odd quadruples** summing to 2m. Put N=2m-6 and let V(m) count unordered coprime pairs of odd positive integers a,b with a+b=N and neither divisible by 3. This additional statistic is factorization-readable:
```
V(m) = phi(N)/2
       - sum_{d|N} mu(d) floor((N-1)/lcm(3,d)).
```
The subtraction counts the units divisible by 3; each bad unordered pair contains exactly one such unit if 3 does not divide N, and no bad pair if it does. Then for every m>=7,
```
R(m) = U_64(m) + 32*[m=7]
       + 8 U_8(m-1) - 16/[3(2m-3)]
       + 16(-1)^m W(m) + 32 V(m)     (mod 64).
```
Thus the sixth bit introduces *no new non-factorization statistic beyond W*, but does require W modulo four rather than just its parity. The lower four-bit closed formulas are in the preceding note (and the corrected fourth bit shadows the previous index's first bit, so their Gilbreath XOR rows shift exactly). No prime-gap leading-wall proof is implied.

Proof of the four-cycle term. For a multiset of four odd lengths, normalized valuation is sum of six pairwise gcds minus 2 minus the valuation of the multiplicity factorials. All distinct lengths have base valuation 4; if any gcd exceeds 1, its penalty is at least 2 so their term vanishes modulo 64. For pairwise coprime distinct lengths the product modulo 4 is (-1)^m, since the sum is 2m. Hence their total is 16(-1)^m W.

With one repeated length 1 and remaining distinct lengths a,b, the base is 8 times the unequal two-cycle term at m-1. This also spans the single triple-1 case (a=1,b=2m-3), but its multiplicity factorial is 3! rather than 2!, requiring the correction -16/[3(2m-3)]. Any repeated pair other than 1 incurs a penalty at least two; only repeated 3 can survive, at valuation 5, and all other gcds must be 1. Its two remaining distinct odd lengths are exactly the V pairs. Each contributes 32 mod 64. Two repeated pairs, a repeated triple >1, or four equal lengths vanish: with 2m>=14 the minimum gcd penalty in two repeated pairs already exceeds the permitted budget (the small pair {1,1,3,3} cannot occur). All r>=6 sectors vanish by the bound r(r-2)/2-(r-1)>=7 on the normalized valuation. Finally the equal two-cycle term is 32 modulo 64 at m=7, and vanishes for larger odd m. This proves the displayed identity.

## Checks and first six-bit values

Exact sector/modular kernel comparison on 165,444 odd partitions with two or four parts, m=7..95. The six-bit residues for m=7..12 are 11,4,27,60,57,44. The V read was also checked directly for m=7..200.

```js
const g=(a,b)=>b?g(b,a%b):a,mod=(a,m)=>(a%m+m)%m;
const inv=(a,m)=>{for(let i=1;i<m;i+=2)if(mod(a*i,m)===1)return i;throw Error("inv")};
function mobius(n,odd=true){let p=[];for(let q=odd?3:2;q<=n;q+=odd?2:1)if(n%q===0){p.push(q);while(n%q===0)n/=q}let D=[[1,1]];for(let q of p)D.push(...D.map(([d,s])=>[d*q,-s]));return D}
function kernel(h,M){let period=M/2,v=0;for(let a=1;a<period;a+=2){let cnt=Math.floor((h-1-a)/period)+1;if(cnt>0)v=mod(v+cnt*inv(mod(a*(2*h-a),M),M),M)}return v}
function C2(m,M){let s=0;for(let d=1;d<m&&2**(d-1)<M;d+=2){if(m%d)continue;let h=m/d;for(let [j,mu] of mobius(h)){let q=inv(mod(d*d*j*j,M),M);s=mod(s+2**(d-1)*mu*q*kernel(h/j,M),M)}}return s}
function Vformula(m){let n=2*m-6,D=mobius(n,false);return D.reduce((s,[d,mu])=>s+mu*n/d,0)/2-D.reduce((s,[d,mu])=>s+mu*Math.floor((n-1)/(3*d/g(3,d))),0)}
let partitions=0,pts=[];
for(let m=7;m<=95;m++){
 let A=[],C=[0,0,0,0,0],W=0,V=0;
 function rec(n,lo,r,s,odd,h,k){
  if(!r){if(n)return;partitions++;let v=s-A.length/2-h;if(v<6)C[A.length]=mod(C[A.length]+(1<<v)*inv(odd,64),64);
   if(A.length===4&&new Set(A).size===4&&A.every((u,i)=>A.slice(i+1).every(w=>g(u,w)===1)))W++;
   return
  }
  for(let j=lo;r*j<=n;j+=2){let l=j===lo?k+1:1,e=l===4?2:l===2?1:0,w=A.reduce((v,x)=>v+g(x,j),0);A.push(j);rec(n-j,j,r-1,s+w,(odd*j*(l>>e))%64,h+e,l);A.pop()}
 }
 for(let r of [2,4])rec(2*m,1,r,0,1,0,0);
 for(let a=1;a<m-3;a+=2){let b=2*m-6-a;if(g(a,b)===1&&a%3&&b%3)V++}
 const pred=mod(8*C2(m-1,8)-16*inv(mod(3*(2*m-3),64),64)+16*(-1)**m*W+32*Vformula(m),64);
 if(V!==Vformula(m)||C[2]!==mod(C2(m,64)+32*+(m===7),64)||C[4]!==pred)throw Error("sector");
 if(m<=12)pts.push(mod(C[2]+C[4],64))
}
if(partitions!==165444||pts.join()!=="11,4,27,60,57,44")throw Error("count");
```

## Three historical routes

- [March S257 prime polynomial and cycle-type decomposition](https://github.com/eliottcassidy2000/math/blob/3c3ca068c3f83d8feab08e987238479e6f664b8b/04-computation/prime_polynomial_s257.py) already gave the gcd orbit increment when adding a prime cycle. Here the gcd threshold becomes a strict dyadic valuation gate, leaving a fixed residue bank for the two-cycle term.
- [June three-mode Möbius/Legendre/Eisenstein decomposition](https://github.com/eliottcassidy2000/math/blob/db1203c203fd6544183b0e27a27eebcdf40cc7ec/07-reflections/three-modes-three-characters-mobius-legendre-eisenstein-and-the-lonely-runner-floor.md) separates the coprime density convolution from secondary characters. The period kernel likewise retains the coprime sieve and unit-denominator residue, but its exact modular evaluation does not assume any lonely-runner bound.
- [March S263 Burnside exponent factorization](https://github.com/eliottcassidy2000/math/blob/472c8c3500e22d270cdd5326232406c0987f4a78/07-reflections/burnside-exponent-factorization.md) separated the cut and cycle spaces before summing. Here valuation truncation similarly keeps the actual number of cycles until projection; a four-cycle contribution invisible below one bit survives at the next.

This is an exact unmarked enumeration identity, not a new formula for all A000568 bits or a proof of a prime conjecture.
