# 8191 is the first odd clock distinguishing the 14-odd cooling lengths

On the [four 14-odd marked Pell rays](https://github.com/eliottcassidy2000/math/blob/3b5e8ce5117bd70b12c0ddb7b0116b704fb53f37/research/collatz-fourteen-odd-sharp-22-all-rays-square-triangle-veto.md), the two exact cooling lengths have identical residue images at **every odd modulus below 8191** on each ray. This remains true of a simultaneous bank of all those moduli and even if it keeps the entire fixed repair, including both named incoming parents. At **8191**, the seed alone separates the cooling lengths, even if the observer is not told which ray it came from.

This concerns the two cooling branches *within* a conjugate family; [modulus 11 separates the different families](https://github.com/eliottcassidy2000/math/blob/5ff140cacc2fe7f88287e5df25cc55dc75a289ef/research/collatz-fourteen-odd-marked-reflection-and-sharp-mod11-read.md). The analogous threshold on the [20-odd repair](https://github.com/eliottcassidy2000/math/blob/917fcd023cdfd66a9aa51b2730cc6a5878432e35/research/collatz-twenty-odd-cooling-branches-first-odd-modulus-65537.md) is 65537. This does not bound descent or joins outside the stated families.

## Why all smaller odd moduli are blind, even together

Write e for the fundamental norm-one unit in Q(√14545515), and U=e^9216. On the marked ray the parity of the stride index selects the cooling length: even chord root means two halvings; odd chord root means three. The two starters used below have even chord root and the stride toggles its parity.

For an odd prime p not dividing d, the norm-one group in the quadratic algebra mod p has order p−(d/p). When p divides d, the group over the dual-number algebra has order 2p. Raising to 9216=2^10·9 removes the entire 2-part unless the unramified group order is divisible by 2048. Below 8191, the only prime among the possible addresses p≡±1 mod 2048 is 6143, and U is exactly 1 mod 6143. Thus U has odd order at every smaller odd prime. Lifting from p to p^a can only multiply the order by a power of p, which is still odd. This also covers any extra denominator precision needed to recover the integral heights from the Pell coordinates.

On any finite bank of smaller odd moduli, the joint period is therefore odd. Both parity classes of the exponent visit every marked state in that joint cycle. The parents and the fixed reverse path are rational functions of the Pell coordinates with fixed denominators, so they have the same images on the two classes after lifting each relevant prime by a fixed number of digits. No independence between different observed sites or moduli is used.

## The separating prime

At p=8191 the stride is (64,2370) and has order 8. Squaring the root coordinates identifies indices two steps farther apart within a fixed parity, but does not identify opposite parities. The surviving seed residues are:
```
family       two halvings       three halvings
A            4415, 5022         220, 1026
B            3518, 5919         217, 1029
```
The four sets are disjoint. Ordinary conjugation with index reflection transfers these residue sets to the partner rays, preserving the actual named repairs. Thus the table also identifies the family if it was not specified in advance.

```js
const d=14545515n,A0=[791896980254742280n,207636708438013n],B0=[35188258203397709328963832848395602523686699331229697771306029480702125n,9226419965220791803087713465156386113174635615724369879361978877522n],eps=[62165475726673982425678603004517676584303453569340922954907810707231738264771792835691424318137626n,16299891375034046129279218739865228093746610952934497217399670221736698020004057828236992393485n];
const mod=(a,m)=>(a%m+m)%m, gcd=(x,y)=>y?gcd(y,x%y):x;
const lcm=(x,y)=>x*y/gcd(x,y);
const mul=(a,b,m)=>[mod(a[0]*b[0]+d*a[1]*b[1],m),mod(a[0]*b[1]+a[1]*b[0],m)];
function power(k,m){let a=[1n,0n],b=eps;for(;k;k>>=1){if(k&1)a=mul(a,b,m);b=mul(b,b,m);}return a;}
function inv(x,m){for(let i=1n;i<m;i++)if(x*i%m===1n)return i;throw Error("not unit");}
function part(x,m){let y=1n,g;while((g=gcd(x,m))>1n){x/=g;y*=g;}return y;}

function prime(n){for(let q=2;q*q<=n;q++)if(n%q===0)return false;return n>1;}
const candidates=[];
for(let i=3;i<8191;i+=2)if((i-1)%2048===0||(i+1)%2048===0)if(prime(i))candidates.push(i);
if(candidates.join()!=="6143"||power(9216,6143n).join()!=="1,0")throw Error("smaller odd group");
const p=8191n,S=power(9216,p);
if(!prime(8191)||S.join()!=="64,2370")throw Error("stride");
let w=[1n,0n];
for(let i=1;i<=8;i++){w=mul(w,S,p);if((w.join()==="1,0")!==(i===8))throw Error("stride order");}
for(const [B,k,tab] of [[A0,2684,["4415,5022","220,1026"]],
                        [B0,3057,["3518,5919","217,1029"]]]){
 const Q=4096n, start=mul(B,power(k,Q),Q), step=power(9216,Q);
 if(start[0]!==0n||mul(start,step,Q)[0]!==2048n)throw Error("cooling parity");
 let z=mul(B,power(k,p),p);
 const obs=[new Set(),new Set()];
 for(let i=0;i<8;i++){
    const c=z[0]*inv(2048n,p)%p,u=mod((4n*c*c+5n)*inv(4848505n,p),p);
    obs[i%2].add(Number(mod(16384n*u-1n,p)));
    z=mul(z,S,p);
 }
 if(JSON.stringify(obs.map(a=>[...a].sort((x,y)=>x-y).join()))!==JSON.stringify(tab))throw Error("residues");
}
```

Archive links: [Pell reflection constraints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md), [shared-root phase](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md), and [Berggren's dyadic fold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/berggren-tetrahedron-and-pentagonal-rule90-gluing.md). The Mersenne prime is a literal consequence of this unit-order filter, not a general Mersenne law for Collatz.
