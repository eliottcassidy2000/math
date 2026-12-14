# Hard-class mod-23 row: five active factors suffice if one is a nonsquare

Let p be prime, p≡1 mod 840, and put N=(p+23)/4. The **full fixed first-denominator row** asks whether 4/p = 1/N + 1/y + 1/z for positive integers y,z. Factor N with multiplicities and omit residues 1 modulo 23. Let k be the resulting number of active factor copies.

**Exact classification at this row.** A list of all squares fails. Otherwise the row fails if and only if its active multiset is one of
```
{2,3,5}, {2,3,14}, {2,3,5,14}      (mod 23).
```
In particular with a nonsquare, **five** active factors always suffice, and four do not. The exceptional multiset with four copies occurs for the actual hard-class prime **193201**. This says only that its particular mod-23 row fails, not that the prime has no decomposition.

This uses the [marked signed row formulation](https://github.com/eliottcassidy2000/math/commit/6284b3363e86c28df8ebc5855b882a4ea58146a1) and makes a different cut from [the one-short safe-prime classification](https://github.com/eliottcassidy2000/each-problem/blob/22c38af8593b55a832c9cb7a0226f0e6a28e4ae1/erdos-242/safe-prime-critical-divisor-budget.md): the hard progression forces two named factors, while the full row retains its two nondiametral targets. The [fixed-bank atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4bda6c3cd032a7df3cb660891c7409d8d28a196d) similarly distinguishes genuinely different tests rather than counting the same residue twice.

## Three targets, not just the antipode

For any safe-prime modulus m=2r+1 with p>m and N=(p+m)/4 integral, removal of 1/N gives m/(pN). The two-unit-fraction identity is equivalent to a positive divisor d of p²N² with d≡−pN mod m: take y=(pN+d)/m and z=(pN+p²N²/d)/m. With d=p^j d₀, j=0,1,2, the residues d₀/N run exactly through the quotient set D/D of divisor residues of N. Thus the row succeeds exactly when D/D hits at least one of {−1,−p,−p⁻¹}. The latter two are inverses, so symmetry of D/D makes one enough to test.

## Why the forced mod-23 blocks close at five

Because p≡1 mod 840, we have N≡6 mod 210. Mark one factor 2 and one factor 3. Take logs modulo 22 to base 5 (a primitive root modulo 23). The marked logs are 2 and 16. Their quotient set in log coordinates is
```
E = {0,2,4,6,8,14,16,18,20},
```
all even logs except 10 and 12. Each further copy with log a adds the symmetric set {0,±a} because D/D is the product of these sets over all factor copies.

- If all active copies are squares, p≡4N is also a square, so all three targets are nonsquares and the row fails.
- Any nonsquare copy except logs ±1 immediately hits 11 (the log of −1) together with E: the only missing even differences 11−a are 10 and 12. Thus the only possible surviving nonsquares are 5 and 14, whose logs are ±1.
- Any extra active square with log a≠0 fills E to the whole even subgroup when added symmetrically. For a missing even log x, the two candidates x−a and x+a cannot be the two missing logs: either x is 10 and one equals x (a=0) or x is 12 and one equals x. They cannot equal each other for nonzero a in the odd-order even subgroup. Consequently in the presence of a nonsquare the row succeeds. Three remaining nonsquare copies also succeed, since they add a ±3 option and 11−3=8 lies in E.

There remain exactly one or two nonsquare copies of logs ±1 and no other active factor. The log of 4 is 4, so log(p) is the signed sum of their logs, since 4+2+16=22. With one copy, D/D has even part E and misses the logs 10 and 12 of the side targets. With two opposite copies log(p)=0 and the side targets are the same antipode. With two equal copies log(p)=±2, and both side targets have logs 9 and 13, which are attained (8+1 and 14−1). This proves the exceptions.

Sharpness and a useful comparison: N=48306=2·3·83·97 at p=193201≡1 mod 840 has active residues 2,3,14,5. Trial division certifies primality of p. At p=273001≡1 mod 840, the row succeeds, e.g. N=68256=2⁵·3³·79 and the denominators are (68256,810812970,1024867594080). These are box statements, not claims about other rows for either prime.

## Full signed version of the general short arc

The [near-critical inverse theorem](https://github.com/eliottcassidy2000/math/commit/ece3a12acb3284c2cf3dd8c861188c2c54c76fcc) treats k=r−s, 1≤s≤floor(r/3). If at least one copy is a nonsquare but the antipode is missed, use its majority generator a. It gives at least M≥r−2s+1 unit absolute logs and total absolute log weight B≤r−1. The quotient set D/D is exactly the *whole* interval of logs [−B,B] modulo 2r, not just contained there. Indeed the M unit factors give [−M,M], and the total weight of the other factors is ≤2s−2≤2M+1. Each successive sum with {0,±w} therefore consists of touching or overlapping intervals and adds w to both radii. In this regime the **full** row fails exactly when
```
||log_a(p)||_(2r) < r−B.
```
Here the norm is least circular absolute value: translating by the antipode subtracts that distance from r. When the antipode was already present the row succeeds; the all-square case fails in this actual near-quarter row since p≡4N. In particular a two-short box with only unit logs can still fail the signed row only at p≡a or a⁻¹ (the log of p is odd). If it has the one permissible absolute log 2, it can fail only at p≡1. This classifies a fixed port and does not force any successful port for every input of Erdős #242.

## Standalone check of the exceptional small port

```js
const n=22,m=23,pow=[1];for(let i=1;i<n;i++)pow.push(pow.at(-1)*5%m);
const F=(1<<22)-1,R=(D,x)=>((D<<x)|(D>>>(22-x)))&F;
const rows=[];
for(let k=3;k<=5;k++){
 const a=[2,16],miss=[];let count=0,op=0;
 function go(j){
  if(a.length===k){
   if(a.every(x=>!(x&1)))return;count++;
   const p=(4+a.reduce((x,y)=>x+y,0))%22;
   let D=1;for(const x of a)D|=R(D,x);
   if(D&R(D,11))op++;
   else if(!(D&R(D,(p+11)%22)))miss.push(a.map(x=>pow[x]).join(","));
   return;
  }
  for(let x=j;x<n;x++){a.push(x);go(x);a.pop();}
 }
 go(1);rows.push([count,op,miss]);
}
if(JSON.stringify(rows)!=='[[11,9,["2,3,5","2,3,14"]],[176,173,["2,3,5,14"]],[1551,1551,[]]]')throw Error(JSON.stringify(rows));
for(const p of [193201,273001])for(let q=2;q*q<=p;q++)if(p%q===0)throw Error("not prime");
const p=273001n,x=68256n,y=810812970n,z=1024867594080n;
if(4n*x*y*z!==p*(x*y+x*z+y*z))throw Error("identity");
```
