# Exact marked splitting densities in the octavic quartic rung

The [local-profile construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8642b990474879635703addfc2c65018882065b8/sources/octavic-quartic-rung-local-profile-realization-20261216.md) supplies all four unramified pairs at every prime at least 7. The following gives their exact frequencies among odd return parameters r, *including the lifts of singular residue classes*. It uses the two named quadratic radicands f_±=(r±1)²−8 on the empty-support rung β=(9−r²)/2. A label is + for split, − for unramified nonsplit, and R for ramified, applied separately to the two marked squareclasses. These densities are for parameter values r, not for isomorphism classes of fields or the existence of an absolute shtuka.

## The named signs are controlled by one elliptic trace and a root correction

The product is the quartic C: y²=r⁴−18r²+49. An explicit birational map is
```
u=(y+7)/r²,  v=r(u²−1),  x=(14u−14)/4,  z=14v/8.
```
In fact r²(u²−1)=14u−18, which gives z²=x(x−1)(x+7). The smooth projective models therefore have equal point counts at primes p≠2,7. Write a_p=p+1−#E(F_p) for E:z²=x(x−1)(x+7). The quartic has two rational points at infinity, so its affine character sum is −1−a_p (rather than the cubic's −a_p).

For odd p≠7 write z₀=1+χ_p(2), the number of roots of f_+ (or f_-), and
```
T = sum at roots r of f_+ of χ_p(f_-(r)).
```
Reflection gives the same T for f_-. For ε,η∈{+1,−1}, let N_(εη) count residues where both factors are nonzero and have those signs. Then
```
4 N_(εη) = p−2z₀ − εη(1+a_p) − (ε+η)(1+T).
```
Indeed the two one-factor character sums both equal −1, and the excluded roots contribute 2z₀+(ε+η)T to the product of the two sign indicators before division by four. When z₀=0, T=0. Otherwise choose s²=8 in F_p; the other radicand at the two roots has character χ(1−s) and χ(1+s), whose product is χ(−7). Thus the difference N_(++)−N_(−−)=−(1+T) is a boundary correction, while the split-versus-mixed contrast requires the elliptic trace.

## Lifting all nine local states

Put n_η=(z₀+ηT)/2, the number of roots of one factor where the other sign is η. In a simple root residue, conditional valuation has distribution (1−1/p)p^(1−k), k≥1; the first nonzero unit is uniform. Excluding p=7, the two root sets do not meet, so the Haar densities are
```
Pr(ε,η) = N_(εη)/p + (n_ε+n_η)/(2p(p+1)),
Pr(R,η) = Pr(η,R) = n_η/(p+1),
Pr(R,R) = 0.
```
In particular the ramified density is exactly 2z₀/(p+1). At 3 and 5 there are no root corrections and the simultaneous split sign has density zero.

At **7**, the full matrix, with rows and columns ordered (+,−,R), is
```
  [  2  17  15 ]
  [ 17  32   1 ]   /112.
  [ 15   1  12 ]
```
To verify it, unit residues contribute one mixed pair per orientation and two (−,−), each weighted by 1/7. In the two simple-root residues r≡±2 the other marked factor is a square unit. Each such residue yields an even-valuation lift with conditional probability 1/8, split equally by its unit sign; the rest are ramified on the one vanishing factor. In the double root class r=7t, write f_±=7(7t²±2t−1). Five t classes make both factors have odd valuation. The remaining two t classes are simple roots of precisely one parenthesis. In one of those, the outer factor 7 flips the parity test: the vanishing parenthesis has odd valuation with conditional probability 7/8, which yields an unramified factor whose two signs split equally. This contributes 1/112 to each of (+,R),(−,R),(R,+),(R,−), and the two exceptional classes together contribute 1/196 to (R,R), in addition to 5/49 from the generic t classes. In particular the fully split marked pair has density 1/56, and the density of at least one ramified mark is 11/28.

For any finite set of odd primes the parameter densities multiply, even after restricting r to odd integers. Approximate each condition by a finite union of congruence classes, excluding root neighborhoods of arbitrarily small measure, then use CRT on that approximation. This does not assert an independence law across primes for a fixed field.

### The full four-by-four squareclass table at 7

Resolving R into R+ and R− according to the unit sign after removing the 7-power gives the following matrix, in order (+,−,R+,R−) on both axes:
```
  [ 14 119 49 56 ]
  [119 224  0  7 ]   /784.
  [ 49   0 32 17 ]
  [ 56   7 17 18 ]
```
The support agrees with the [14-state squareclass table](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eb4f36c355b22d3cc7cbf240783e118bcc865043/sources/octavic-quartic-rung-marked-tame-squareclass-table-20261216.md). At either simple-root residue r≡±2, the ramified unit sign is fair. At r=7t the five ordinary t residues 0,1,2,5,6 give ramified sign pairs --, ++, −+, +−, ++ respectively. At either exceptional t residue the other factor is ramified with nonsquare unit (value 5 modulo 7 after dividing by 7), and the one vanishing factor contributes equally to the two unit signs at each valuation. Thus the rare two odd-valuation lifts each add 1/784 to their respective ramified paired states. Summing the ramified subcolumns and subrows gives the three-state matrix.

## Exact finite checks

The elliptic-trace formula was compared with direct sign enumeration at all 166 odd primes other than 7 below 1000:
```js
function check(p){const C=Array(p).fill(-1);C[0]=0;for(let i=1;i<p;i++)C[i*i%p]=1;const c=x=>C[((x%p)+p)%p];let trace=0,N=[0,0,0,0],z=0,T=0;
 for(let r=0;r<p;r++){
   trace-=c(r*(r-1)*(r+7));const u=c((r+1)**2-8),v=c((r-1)**2-8);
   if(!u){z++;T+=v;} if(u&&v)N[2*(u<0)+(v<0)]++;
 }
 const E=[1,-1];for(let i=0;i<4;i++){const a=E[i>>1],b=E[i&1];if(4*N[i]!==p-2*z-a*b*(1+trace)-(a+b)*(1+T))throw Error(JSON.stringify({p,N,z,T,trace}));}
 return [p,trace,z,T,N];
}
let A=[];for(let p=3;p<1000;p+=2)if(p!==7&&Array.from({length:(Math.sqrt(p)|0)-1},(_,i)=>i+2).every(d=>p%d))A.push(check(p));
console.log(A.length,A.slice(0,8));
```
A residue count modulo 7⁵ gives (in the same order) the unnormalized matrix ((300,2551,2251),(2551,4802,150),(2251,150,1801)); depths of valuation higher than the modulus precision are the small remaining error in this finite check. The exact matrix above comes from the geometric valuation distributions, not from rounding this finite census.
