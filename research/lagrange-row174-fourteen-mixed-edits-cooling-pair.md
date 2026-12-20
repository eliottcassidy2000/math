# A nearby pair cools: six fixed guards, but only two after the missing prime is known

**FINITE-EXACT for fourteen balanced edit groups.** Retain the [eight-prime final-prefix panel](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) Q={3,5,7,11,13,61,809,5897} at row 174. Add [Littlewood's two linked edits](https://github.com/eliottcassidy2000/math/blob/0ecf009aed6b7f972f6a0958b1302ee637799a24/research/littlewood-row174-one-erasure-twenty-test-lower.md) to the [twelve adjacent edits](https://github.com/eliottcassidy2000/math/blob/372f2adfaf19a0d027053507dc416ceb1ec372c3/research/nemenyi-row174-five-mixed-interval-guards-adjacent.md). Consider all legal superpositions of those fourteen specifically named edits. With one announced erasure, either of a prime test or an interval report, the optimum extra interval bank is **six fixed queries** or **two adaptive queries after the eight prime tests**. The latter bound is not a full-tape erasure certificate.

## Two linked supports and an unexpected cancellation

Besides the ten singly guarded adjacent cuts, the linked edits have cut-displacement supports
```
J+ : 5417989,5417990           shift +2 at each; sole Q guard 3
J- : 5417993,5417994,5417995   shift -2 at each; sole Q guard 3
```
All fourteen shifts are on mutually disjoint cut sets. Positions acquired by a moved cut are unchanged by edits on other cuts, so a surviving prime test rejects exactly when at least one selected edit is individually rejected by it. Physical half-gaps on a superposition still have to satisfy the original bands.

The adjacent edit at cut **5417992** moves it by +2 and also has sole guard 3. Combined with J+, the resulting change is
```
5417988:+2, 5417990:-2, 5417991:+2, 5417992:-2
```
on the raw half-gaps (zero-based). The bands are legal and the candidate primes survive Q minus 3. Each edit alone is bad. Together, however, **every affected row-174 cell is binary**. This is not cancellation of the integer input (four half-gaps changed), nor merely equal interval residues; the absolute-difference evolution itself cools.

## Six fixed guards and the sharp geometry

Erasing the sole guard of each of the twelve disjoint singly guarded supports forces some interval endpoint into that support. Twelve endpoints need at least six intervals. The following six attain it; numbers in the last column are actual half-gap subtotal residues modulo 3:
```
1319937  1319938  0
1319943  1319945  0
5417988  5417989  0
5417991  5417992  0
5417995  5850968  0
6957867  6957875  1
```
Every edge joins different sole guards, so if a prime is lost, an interval detects either of its moving ends individually; if an interval is lost all prime guards remain. For six intervals the endpoints must select one cut in each singly guarded support. Pairing successively along the sorted line attains the obligatory crossing of every odd gap, minimizing total span. Of the two movable labeled cuts, minimizing its own adjacent gap chooses 5417989 for J+ and 5417995 for J-. Thus the minimum total span is **432,986**. The gap after the ninth labeled cut separates an odd number of selected endpoints on either side; it forces an interval at least 5850968−5417995=**432,973** long. The same bank attains this sharp bottleneck.

The minimum bank count can also be read off from the cancellation. Of the three +2 supports guarded by 3, pairing the far cut 1319938 with either J+ or 5417992 is forbidden: the two edits are disjoint far apart, so both can occur and the alternative still has a hot cone. Pairing the two nearby +2 supports is allowed: this pair cools, and a fourth p=3 support has the opposite sign, so no other pair can hide a shift simultaneously. The two same-sign p=5 supports give the third forbidden pair; their combined tape has disjoint hot cones. All other pairings are valid, because shifts with different surviving guards cannot coexist, and opposite shifts are distinct modulo 3. Two forbidden edges share 1319938, and the third is disjoint from both. Thus the admissible matchings on the twelve supports number 11!!−3·9!!+2·7!!=7770. Each has 2·3 actual choices for the J+, J- endpoints, so there are **46,620** six-interval banks (with duplicates disallowed).

## Adaptive guards

Ask all eight prime tests first. If none is erased and all agree, no guard is needed. If 3 is erased, use [1319938,5417995) and [5417989,5417992), both reference residue zero. The first guard rejects any move at either endpoint (opposite signs). The second leaves only the option of moving both endpoints together. This is exactly the cooled superposition above, so it is safe to accept. If 5 is erased, the two sole-p=5 cuts are 1319937,5417991; pair each with the now-frozen cut 5417988, using the two intervals [1319937,5417988) and [5417988,5417991), both residue zero. For every other erased prime there is at most one live support, so one interval to a frozen cut is enough. The erasure is already spent before any adaptive interval is requested.

For the lower bound after losing 3, all four singly guarded supports belonging to 3 can be moved individually to produce a bad alternative that passes the remaining primes. Along the reference-answer path, one interval can touch at most two of those supports. Thus at least two adaptive intervals are needed. This lower bound even allows exact interval totals.

## Replay of the new nonlinear point and residues

This uses the bitset odd-prime sieve only to verify public fixture data, not as an extra read available to the coarse observer. The local paired edit changes no raw gaps outside the four displayed coordinates, and all row-174 intervals containing any of them lie in the replay collar. The checksum confirms absence of hot cells on all those starts.
```js
function test(){
const Q=[3,5,7,11,13,61,809,5897], n=6957876, limit=150000000,S=new Uint8Array((limit>>4)+1);
const marked=[1319937,1319938,1319943,1319945,5417988,5417989,5417991,5417992,5417995,5850968,6957867,6957875], PR=new Map(),want=new Set(marked);
const l=5417800,h=5418200;
for(let i=l;i<=h;i++)want.add(i);
let k=0;
for(let p=3;p<limit&&k<=n;p+=2){const a=p>>1;if(S[a>>3]&(1<<(a&7)))continue;
 if(want.has(k))PR.set(k,p);
 k++;
 if(p*p<limit)for(let q=p*p;q<limit;q+=2*p){let a=q>>1;S[a>>3]|=1<<(a&7);}
}
if(k!==n+1||PR.size!==want.size)throw Error(k);
const raw=Array.from({length:h-l},(_,i)=>(PR.get(l+i+1)-PR.get(l+i))/2);
const b=x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
const x=raw.slice();for(const [i,d] of [[5417988,2],[5417990,-2],[5417991,2],[5417992,-2]])x[i-l]+=d;
if(x.some((q,i)=>b(q)!==b(raw[i])))throw Error('bands');
for(const i of [5417989,5417990,5417992]){
 const p=PR.get(i)+4;
 if(Q.some(q=>q!==3&&p%q===0))throw Error('prime');
}
for(let j=0;j<174;j++)for(let i=0;i<x.length-j-1;i++)x[i]=Math.abs(x[i]-x[i+1]);
const hot=x.slice(0,x.length-174).flatMap((t,i)=>t>1?[[l+i,t]]:[]);
const mod=(i,j)=>(((PR.get(j)-PR.get(i))/2)%3);
return {hot,values:marked.map((v,i)=>i%2===0?[v,marked[i+1],mod(v,marked[i+1])]:null).filter(Boolean), adaptive:[[1319938,5417995],[5417989,5417991],[5417991,5417992],[1319937,5417988],[5417991,5417988]].map(([i,j])=>[Math.min(i,j),Math.max(i,j),mod(Math.min(i,j),Math.max(i,j))])};
}
const z=test();
if(z.hot.length||
 String(z.values.map(v=>v[2]))!=='0,0,0,0,0,1'||
 z.adaptive.some(v=>v[2]!==0))throw Error(JSON.stringify(z));
```
The rest of the full prefix is binary by the inherited [ordinary eight-prime certificate](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md), since it is unaffected by these four changed raw gaps. Arbitrary compatible tapes and all other linked edits are outside this fourteen-support model.
