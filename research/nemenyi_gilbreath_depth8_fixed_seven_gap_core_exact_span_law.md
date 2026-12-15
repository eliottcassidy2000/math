# Two moving edges give an exact depth-eight span law

The [actual depth-eight exception](https://github.com/eliottcassidy2000/math/blob/e12eedeae2ab3de7009c810d024b726268f3e9a1/research/ramanujan_gilbreath_depth8_first_consecutive_prime_six.md) has half-gap word (9,1,2,3,1,3,2,1,3). Freeze only the middle seven half-gaps (1,2,3,1,3,2,1), and let the two end half-gaps be x and y, positive multiples of three. This preserves the ordered 2212211211 chart. In this whole two-parameter family the normalized depth-eight apex is **|x−y|**, and there is an exact closed formula for the least admissible half-span at every prescribed multiple-of-three height.

## Why the middle cancels

The common interior is a palindrome. Its exposed-edge heights before the final encounter are (1,1,0,1,0,0,0), read inward from either end. An incoming x≥3 pays precisely three units to reach the last step (the absolute values can all be evaluated by subtraction); the other end similarly reaches y−3. Their meeting gives |x−y|. This cancellation uses the whole fixed middle, not just its parity.

The eight interior prime offsets measured from the first interior point are
`0,2,6,12,14,20,24,26`. The other two offsets are −2x and 26+2y. For the interior alone the allowed translations are 2 mod 3, 2 mod 5, and 3 or 6 mod 7. Oddness fixes the mod-two translation. With x,y multiples of three there is no additional mod-three constraint. Mod five excludes x≡1 and y≡1. Mod seven, the translation 3 is forbidden if x≡5 or y≡3, and the translation 6 is forbidden if x≡3 or y≡5. Thus the pair is admissible precisely when
```
x,y are both different from 1 mod 5,
and (x,y) is neither (3,3) nor (5,5) mod 7.
```
No larger prime can cover every translation of ten offsets.

## Exact minimum

Given target apex 3m with m≥0, write the smaller end as 3a and the larger as 3(a+m). The admissible minimum half-span is
```
S(m) = 13 + 3m + 6 A(m)
A(m) = 1  if 7 does not divide m and m != 1 mod 5
       3  if 7 does not divide m and m == 1 mod 5
       3  if 7 divides m and m != 4 mod 5
       5  if 7 divides m and m == 4 mod 5.
```
Indeed mod five forbids a=2 and a+m=2, with both equalities interpreted mod 5; mod seven imposes nothing when 7 does not divide m, and otherwise excludes a=1 or 4 mod 7. The displayed least positive a follows by testing 1 through 5. For example, normalized heights 0,3,6,9,12 have minimum half-spans 31,34,25,28,31 within this fixed interior. The full chart admits zero at half-span 28 by **changing the interior**, so this is not a replacement for the all-word census. On the subfamily x=3, the possible nonzero six-divisible apices are exactly 6k with k≥1, k not congruent to 3 mod 5, and 7 not dividing k. A larger endpoint does not remove those congruence vetoes.

## Actual primes versus admissible placements

The example of height 6 at half-span 25 is realized by actual consecutive primes. For every other height and every allowed minimizing pair, **Dickson's prime-tuple conjecture would give infinitely many consecutive realizations**: first choose the admissible translation modulo 210, then force each unmarked even offset to be composite using a different auxiliary prime greater than the full span (and greater than 10). No such auxiliary prime also divides a designated label. The ten resulting affine forms on the constrained progression are admissible: primes in the progression modulus are avoided by construction and any other prime exceeds ten. This is conditional, and says nothing about a first-column height at the prime 2.

## Finite replay of the wheel algebra

```js
const mid=[1,2,3,1,3,2,1], o=[0,2,6,12,14,20,24,26];
const F=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const apex=(x,y)=>{let a=[x,...mid,y];while(a.length>1)a=F(a);return a[0];};
function admissible(x,y){
 const z=[...o,-2*x,26+2*y];
 return [2,3,5,7].every(p=>Array.from({length:p},(_,i)=>i).some(i=>z.every(t=>(t+i)%p!==0)));
}
const rule=(x,y)=>x%5!==1&&y%5!==1&&!(x%7===y%7&&[3,5].includes(x%7));
function A(m){return m%7===0?(m%5===4?5:3):(m%5===1?3:1);}
for(let a=1;a<=35;a++)for(let b=1;b<=35;b++){
 const x=3*a,y=3*b;
 if(apex(x,y)!==Math.abs(x-y)||admissible(x,y)!==rule(x,y))throw Error(a+","+b);
}
for(let m=0;m<35;m++)if([1,2,3,4,5].find(a=>admissible(3*a,3*(a+m)))!==A(m))throw Error("minimum "+m);
```

## First consecutive realization of the half-span 25 exception

An independent CRT scan certifies that **20,638,938,539 is the first start** of the depth-eight six-versus-zero exception on actual consecutive primes, allowing both reflected orientations at half-span 25. In the whole chart, the only two nonzero six-divisible possibilities at that span are the endpoint pair (3,9) and its reverse, as in the 220-case census. In the forward orientation all ten designated values can be prime without being consecutive. Through right endpoint 100,000,000,000 the only such forward starts and their additional interior primes are:

| Start | Extra interior prime(s) |
| ---: | --- |
| 11 | 13, 47, 53, 59 |
| 6,554,742,401 | 6,554,742,443 |
| 15,629,843,051 | 15,629,843,093 |
| 33,081,664,151 | 33,081,664,153 |

The reflected scan stops at its first hit, 20,638,938,539, which has no extra interior prime. Both orientations have 13,650 start classes modulo 223,092,870 after excluding multiples of all primes through 23. We test smaller starts separately since a marked value could itself be a wheel prime there. The wheel and the modular tests below are used only to reject with a compositeness witness; the search does **not** assume these bases prove primality up to 10^11. Every reported hit, and every claimed extra prime in a near miss, is independently trial-divided.

```js
function local(t){
 const r=[3,1,2,3,1,3,2,1,3], out=[];
 function go(q,left,G){
  if(q<8){for(let j=0;j<=left;j++)go(q+1,left-j,G.concat(r[q]+3*j));return;}
  const g=G.concat(r[q]+3*left),o=[0];for(const x of g)o.push(o.at(-1)+2*x);
  const res=l=>Array.from({length:l},(_,j)=>j).filter(x=>o.every(y=>(x+y)%l!==0));
  const a=res(5),b=res(7);if(!a.length||!b.length)return;
  const rows=[g];for(let x=g;x.length>1;){x=x.slice(1).map((v,j)=>Math.abs(v-x[j]));rows.push(x);}
  out.push({g,o,a,b,h:rows.at(-1)[0],rows});
 }
 go(0,t,[]);return out;
}
function wheel(o,ps){
 let M=1,R=[0];for(const p of ps){const allowed=Array.from({length:p},(_,i)=>o.every(x=>(x+i)%p));let T=[];for(const x of R)for(let k=0;k<p;k++){let y=x+k*M;if(allowed[y%p])T.push(y);}R=T;M*=p;}
 return [M,R.sort((a,b)=>a-b)];
}
function pp(){let P=[];for(let x=2;x<=5000;x++)if(P.every(p=>p*p>x||x%p))P.push(x);return P;}
function test(x,P){if(x<2)return false;for(let i=0;i<P.length;i++){const p=P[i];if(p*p>x)return true;if(x%p===0)return x===p;} const n=BigInt(x);let z=n-1n,s=0;while(!(z&1n)){z>>=1n;s++;}function pow(b,e){let t=1n;for(;e;e>>=1n,b=b*b%n)if(e&1n)t=t*b%n;return t;}for(const a of [2n,7n,61n]){let v=pow(a%n,z);if(v===1n||v===n-1n)continue;let good=false;for(let j=1;j<s;j++){v=v*v%n;if(v===n-1n){good=true;break;}}if(!good)return false;}return true;}
function scan(limit=2147483647){
 const P=pp(),res=[];
 for(const {o} of local(2).filter(x=>x.h===6)){
  const [M,R]=wheel(o,[2,3,5,7,11,13,17,19,23]),holes=Array.from({length:25},(_,i)=>2*i+2).filter(x=>!o.includes(x)&&x<50);
  let hits=[],n=0;outer:for(let z=0;z<=limit;z+=M){for(const r of R){let x=z+r;if(x<24||x+50>limit||x%3!==2)continue;n++;if(!o.every(t=>test(x+t,P)))continue;let extra=holes.filter(t=>test(x+t,P));hits.push([x,extra]);if(!extra.length){break outer;}}}
  res.push({o,M,m:R.length,n,hits});
 }
 return res;
}
function exact(n){
 if(n<2||n%2===0)return n===2;
 for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;
 return true;
}
const rr=scan(100000000000);
const expected=[[[6554742401,[42]],[15629843051,[42]],[33081664151,[2]]],[[20638938539,[]]]];
const early=[];
for(const [i,{o,m,n,hits}] of rr.entries()){
 if(m!==13650||n!==[6118531,1262787][i]||JSON.stringify(hits)!==JSON.stringify(expected[i]))throw Error("scan");
 for(const [x,h] of hits){
  if(!o.every(y=>exact(x+y)))throw Error("not prime at a marked offset");
  const z=Array.from({length:51},(_,j)=>j).filter(y=>!o.includes(y)&&exact(x+y));
  if(z.join()!==h.join())throw Error("interior check");
 }
 for(let x=2;x<24;x++)if(x%3===2&&o.every(y=>exact(x+y))){
  const z=Array.from({length:51},(_,j)=>j).filter(y=>!o.includes(y)&&exact(x+y));
  early.push([i,x,z]);
 }
}
if(JSON.stringify(early)!=="[[0,11,[2,36,42,48]]]")throw Error("small starts");
```
