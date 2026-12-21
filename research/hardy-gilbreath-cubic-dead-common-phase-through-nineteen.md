# The cubic-dead pair shares a wheel through 19

[Heraclitus](https://github.com/eliottcassidy2000/math/blob/0f1222618bf5801cc8766e15328ea5ca34de63a9/research/heraclitus-gilbreath-cubic-dead-pair-minimal-common-phase.md) realized the two cubic-dead charts at their minimum common drift 7 with matching prime-start residues through 13. The following pair extends this unconditionally through 19 (modulus 9,699,690, shared phase 6,513,959):

| Chart | Start | All prime offsets within the window | Literal third half-offset row |
|---|---:|---|---|
| A | 8,930,228,759 | 0,12,30,44,62,74 | 101 |
| B | 9,793,501,169 | 0,18,30,48,60,78 | 000 |

Trial division of every integer in each closed window certifies adjacency. The charts, scale, and slope are unchanged, so their three histograms and all cubic moments agree by the original trade identity. The identical phase is for the *start* through 19, not the residues of all labeled primes.

## Exact local separation law

Seek A at x and B at x+D with D>74, so the windows are disjoint. Let A_p and B_p be the start residues avoiding the respective chart offsets mod p. Then exactly |A_p ∩ (B_p−D)| first-start residues remain mod p. This is the circular cross-correlation of the two avoiding sets. For the only relevant primes (p≤11, since there are twelve required sites), the counts indexed by D mod p are:

    p=2:   1,0
    p=3:   1,0,1
    p=5:   1,1,2,0,2
    p=7:   1,0,0,1,0,2,0
    p=11:  5,3,2,4,4,2,3,5,3,1,3

Consequently **264 separation classes mod 2310** pass the entire local test. The exact conditions are that D is even, D mod 3 is not 1, D mod 5 is not 3, and D mod 7 is 0,3, or 5. Prime 11 restricts the start but never excludes an entire separation class. The smallest locally admissible disjoint separation in the stated order is **80**, with four starting phases mod 2310: 629,1259,1469,2099. This is a local minimum, not a witness at D=80. It sharpens the sufficient condition requiring D divisible by the wheel in Heraclitus’s fixed-separation construction.

For any of those admissible separations D>74, choose fresh guard primes larger than D+78, one for each omitted odd site in the two windows. Combining the corresponding composite residues with any surviving wheel phase preserves admissibility at every prime, since a guard cannot divide any difference from its omitted site to a retained one. **Conditional on Dickson**, the resulting twelve affine forms give infinitely many actual pairs at that exact D. No dilation is required. No statement about the leading Gilbreath wall follows.

## Replay

```js
const A=[0,12,30,44,62,74],B=[0,18,30,48,60,78],P=[2,3,5,7,11];
const r=(p,d)=>Array.from({length:p},(_,x)=>x).filter(
 x=>A.every(a=>(x+a)%p)&&B.every(b=>(x+d+b)%p));
for(const p of P) console.log(p,Array.from({length:p},(_,d)=>r(p,d).length));
const D=Array.from({length:2310},(_,i)=>i).filter(d=>P.every(p=>r(p,d%p).length));
if(D.length!==264 || [76,78].some(d=>D.includes(d)) || !D.includes(80)) throw Error("separations");
function prime(x){for(let j=2;j*j<=x;j++)if(x%j===0)return false;return x>=2}
for(const [n,V,word] of [[8930228759,A,'101'],[9793501169,B,'000']]){
 let a=Array.from({length:V.at(-1)+1},(_,i)=>i).filter(i=>prime(n+i));
 if(String(a)!==String(V)||n%9699690!==6513959)throw Error("prime certificate");
 a=a.map(x=>x/2);for(let k=0;k<3;k++)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a.join('')!==word)throw Error("row");
}
```
