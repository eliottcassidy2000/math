# A complete cap-six phase: the Z/3 survives, and five extra prime occurrences

Extend [the arithmetic labeled hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/55917a194321cb08abb9e8fc24709657fdcfa769/abstract-concepts/gilbreath-crown-two-gap-mod-three-hexagon.md) and [Neményi's actual accepted corner](https://github.com/eliottcassidy2000/math/blob/fd3f84ea3240c9d50fc948160839e109b9be0b93/research/nemenyi-gilbreath-cap-six-hexagon-actual-prime-corner.md). The original crown used nine alternatives. The full parity fiber in the **same fixed phase, span and cap** has twenty, and its full ten-gap accept set preserves the original 3-torsion.

## Full finite phase

For x=271 mod 2310, take the even offsets permitted by 3,5,7,11 in [0,78]:
```
0 6 10 12 18 22 28 36 40 42 46 52 60 66 76 78
```
Require both endpoints and cap the half-gaps at six. Impose odd entries in the nonempty fourth row. Exactly 16 ten-gap candidates remain: the concatenations of prefixes (3263,3245,3623,5423) with suffixes (453436,615436,633436,435436). Another four have eleven gaps, namely (3335|5135|3353|5153)4264351, and all four have fourth row 1111111. No other sizes survive. For the ten-gap candidates, 12 have row 111111. Any nonempty subset of the five omitted offsets added to any of the original nine candidates breaks fourth-row parity. These finite statements are reproduced by enumerating all interior offset subsets and testing parity of g_i+g_(i+4), since (1+X)^4=1+X^4 over F2. The eleven-gap parity candidates contain none of the original nine offset sets, and the sixteen ten-gap candidates cannot strictly contain one of them.

Give each accepted ten-gap tape the original literal label z=g_3−g_6 mod 3. The full table in the order above is
```
1 2 . 0
2 . 1 1
. 1 2 .
0 1 2 2
```
Dots fail the integer row test. This full board is no longer a partial Latin square, but the named integral lattice still makes sense.

In the incidence presentation a_i−b_j+c_z=0, set b_0=c_0=0, c_1=x, c_2=y. The old six relations eliminate their five old prefix and suffix unknowns by units and leave 3δ=0 with δ=y−x. Put ξ=x−δ, B=b_3+δ and A=a_3. The six new entries in row-major order then reduce to
```
B=−ξ, B=0, A=0, A=−ξ, A=−ξ, A−B+ξ=0.
```
These are independent of δ; every subset of new entries preserves the original Z/3 as a direct factor. All six together create no other torsion. Exactly one subset adds a second factor: take just the first, third and sixth equations to get 2ξ=0, giving Z/6 in total. To see uniqueness, after imposing the last equation one needs assignments to both A and B for an additional nonunit. Of their four value pairs only A=0, B=−ξ produces a nonunit coefficient, and any additional assignment supplies a unit.

## Exact prime scan

Across 110 million roots x=271+2310j, 0≤j<110,000,000 (ending at 254,099,997,961), these are **all the exact consecutive-prime occurrences** among the twenty tapes:
```
      2420506051  3623633436   111111   original accepted
     93181304641  5423453436   111111   extra
     93592581661  5423615436   111111   extra
     94315057261  51354264351  1111111  extra, eleven gaps
    118168431421  3263435436   111111   extra
    128844941881  3263435436   111111   extra, same tape
    224845326361  3245615436   131111   original rejected
```
The rejected corner was independently reported by [Riemann](https://github.com/eliottcassidy2000/math/blob/ebd8bd7b97ab96cd743eda6f2266d479c6dd346f/research/riemann-gilbreath-actual-rejected-crown-corner.md). Distinct actual accepted ten-gap boards in the scan give only four named edges and not the original six-edge alternating hexagon. At 27,608,732,191 and 176,180,951,371 a single extra prime makes all four prefixes compatible with the *pointwise* primality test for one suffix, but none with actual adjacency; both actual fourth rows are 0011111. This mirrors the [optimal-prime-carrier Rule 90 obstruction](https://github.com/eliottcassidy2000/math/blob/cb52855d3b4c46d4a3cf83edb9c21a4e8ae0ce77/research/littlewood-gilbreath-optimal-prime-carrier-rule90-obstruction.md).

Replay: all twenty target offset sets share (0,28,52,60,66,78). For each such offset u, and every prime p≤sqrt(x_max+78) coprime to 2310, strike the single index class j≡−(271+u)/2310 mod p (skipping equality with p itself). Run in four batches of 27,500,000 indices; the numbers surviving all six strikes are 1760,1135,967,941. Trial-divide the other ten permitted offsets at each surviving root and match the *complete* list of live offsets to the twenty sets. Even candidates and odd candidates outside the sixteen offsets are already ruled out. No primality or adjacency beyond the stated scan is asserted.

Exact sieve source (the returned hits also list supersets; only empty trailing arrays are consecutive):
```js
function sweep(start,N){
const B=271,M=2310,A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],C=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const W=[0,6,10,12,18,22,28,36,40,42,46,52,60,66,76,78],keys=["0,6,10,18,28,36,42,52,60,66,78","0,6,10,22,28,36,42,52,60,66,78","0,6,18,22,28,36,42,52,60,66,78","0,10,18,22,28,36,42,52,60,66,78","0,6,10,18,28,40,42,52,60,66,78","0,6,10,22,28,40,42,52,60,66,78","0,6,18,22,28,40,42,52,60,66,78","0,10,18,22,28,40,42,52,60,66,78","0,6,10,18,28,36,46,52,60,66,78","0,6,10,22,28,36,46,52,60,66,78","0,6,18,22,28,36,46,52,60,66,78","0,10,18,22,28,36,46,52,60,66,78","0,6,10,18,28,40,46,52,60,66,78","0,6,10,22,28,40,46,52,60,66,78","0,6,18,22,28,40,46,52,60,66,78","0,10,18,22,28,40,46,52,60,66,78","0,6,12,18,28,36,40,52,60,66,76,78","0,10,12,18,28,36,40,52,60,66,76,78","0,6,12,22,28,36,40,52,60,66,76,78","0,10,12,22,28,36,40,52,60,66,76,78"],common=[0,28,52,60,66,78];
const X=B+M*(start+N-1),cap=Math.floor(Math.sqrt(X+78)),mark=new Uint8Array(cap+1),mask=new Uint8Array(N),pr=[],hits=[],r=Array(20).fill(0),u=r.slice();
function inv(a,b){let r=a,s=b,x=1,z=0;while(s){let q=Math.floor(r/s);[r,s]=[s,r-q*s];[x,z]=[z,x-q*z]}return (x%b+b)%b}
for(let p=2;p<=cap;p++)if(!mark[p]){
 if(p*p<=cap)for(let z=p*p;z<=cap;z+=p)mark[z]=1;
 pr.push(p);if(M%p===0)continue;const z=inv(M,p),st=start%p;
 for(const w of common){let j=((p-(B+w)%p)*z)%p-st;if(j<0)j+=p;if((start+j)*M+B+w===p)j+=p;for(;j<N;j+=p)mask[j]=1;}
}
let survivors=0;
function prime(n){for(const p of pr){if(p*p>n)return true;if(n%p===0)return n===p;}return true}
for(let j=0;j<N;j++)if(!mask[j]){
 survivors++;const root=B+M*(start+j),live=W.filter(w=>common.includes(w)||prime(root+w)),key=live.join(',');
 for(let i=0;i<20;i++){const k=keys[i];if(k===key){r[i]++;u[i]++;hits.push([i,root,[]]);}else if(live.length>k.split(',').length&&k.split(',').every(w=>live.includes(+w))){u[i]++;hits.push([i,root,live.filter(w=>!k.split(',').includes(w+''))]);}}
}
return {start,N,X,survivors,r,u,hits};
}
for(let t=0;t<4;t++) console.log(sweep(27500000*t,27500000));
```
