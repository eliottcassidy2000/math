# Period-three unit transport pays an inverse-residue prime tax

[Euler's alternating-end certificate](https://github.com/eliottcassidy2000/math/blob/afc0ce0ec7d4ab32d8e51aef023eb987ea542252/research/euler-gilbreath-one-ended-alternating-unit-transport.md) imposes an odd primorial on its period. For [the period-three unit-transport certificate](https://github.com/eliottcassidy2000/math/blob/d2d9375b5220144c61826652ec437f3a698dc5e8/research/gilbreath-unit-transport-period-three-and-prime-atlas.md), there is a further exact restriction on the period's **inverse** at intermediate primes.

Take a half-gap word of length 3k+1, equal to k copies of (a,b,c) followed by a, with a,b,c positive integers and c=b+1. Put S=a+b+c. Its depth-3k apex is 1. The prime-candidate offsets in half coordinates are three progressions:
* jS and a+jS, each for 0≤j≤k;
* a+b+jS, for 0≤j<k.

At any odd prime p≤k+1, admissibility forces p|S. For odd p>k+1 with p not dividing S, put η=p−k−1. **There exist residues for a,b,c with the prescribed S and c−b=1 avoiding a residue at p iff**

    least absolute residue of S^(-1) mod p ≤ 2η−1.

Given S, this is an exact *local existence* test, not sufficient for a fixed choice of b across all primes. In the tightest case p=k+2 prime, it says S≡0,1,−1 mod p. The ±1 gate is absent from the simpler primorial bound.

## Three named holes give the inverse law

Scale the progressions by S^(-1). Write A=a/S and B=b/S. A common omitted residue has the three descriptions −i, A−j, A+B−ℓ, with 1≤i,j≤η and 1≤ℓ≤η+1. Hence A=j−i, B=ℓ−j, and (c−b)/S=1+i+j−2ℓ. Its possible integer representatives range from 1−2η to 2η−1. For η=1 only −1,+1 occur, which are exactly the nonzero residues permitted by the bound. For η≥2 the intervals for consecutive ℓ overlap and fill the whole stated range. Conversely any allowed triple reconstructs a,b,c modulo p, proving sufficiency at this prime. For p|S the offsets collapse to at most three classes. At p≥5 this is automatically legal; at p=3 with S=0, covering all three classes would require a=b=c≠0 mod 3, incompatible with c−b=1.

The contrast with Euler's two-track end splice is exact. For p>k, scale by S=a+b and put η=p−k. Its two k-term tracks have common hole −i=A−j, with i,j∈[1,η]. The marked predecessor x=b±1 fills that hole only if j−1 equals ±S^(-1). One can always choose j=1, since S is a unit. It is the *third long track*, not a single endpoint correction, that forces the inverse condition.

## Sample exact costs

For k=9, the odd primorial is 105 but every multiplier below 9 fails at an intermediate prime, so the least admissible period sum is **945**, attained by (858,43,44). For k=17 the primorial 255,255 must be multiplied by at least **17**: among positive multiples below 17 each fails an inverse test. The first surviving sum is 4,339,335. The most balanced admissible choice at that sum is

    (a,b,c) = (1,446,280, 1,446,527, 1,446,528).

This also minimizes the maximum half-gap over **all** admissible sums for k=17, because the next possible multiple already exceeds three times its maximum. To choose the balanced triple, inspect b on either side of (S−2)/3 in order of max(S−2b−1,b+1), testing fixed-b residues at all odd primes up to 3k+2. Larger primes cannot be exhausted. This proves a real-prime necessary minimum for a window above the tested primes, but does not claim the admissible word is realized by consecutive primes.

The three-hole system is a concrete 2-to-3 transfer: period-three tree transport keeps just one discrepancy, the wheel sees three distinct progression phases, and the allowed offset becomes an inverse window rather than a mere shared congruence. The arithmetic restriction controls where this local certificate could occur, not the anchored Gilbreath wall.

## Exact replay

4,972 local fields and sums checked against enumeration. The finite multiplier assertions and representative witnesses are included below.

```js
console.log((()=>{const P=[];for(let p=2;p<=200;p++)if(P.every(q=>p%q))P.push(p);
function inverseAllowed(k,p,S){const a=Number(S%BigInt(p));if(!a)return true;if(p<=k+1)return false;let b=1;while(a*b%p!==1)b++;return Math.min(b,p-b)<=2*(p-k-1)-1;}
function residueAllowed(k,p,s,b){const a=((s-2*b-1)%p+p)%p;const O=new Uint8Array(p);let x=0,n=1;O[0]=1;for(let i=0;i<3*k+1;i++){x=(x+[a,b,b+1][i%3])%p;if(!O[x]){O[x]=1;n++;}}return n<p;}
let checked=0;for(let k=2;k<=22;k++)for(let p of P.filter(p=>p>2&&p<=3*k+2))for(let s=0;s<p;s++){let z=false;for(let b=0;b<p&&!z;b++)z=residueAllowed(k,p,s,b);if(z!==inverseAllowed(k,p,BigInt(s)))throw Error([k,p,s]);checked++;}
function best(k,qn){let S=BigInt(qn);for(const p of P)if(p>2&&p<=k+1)S*=BigInt(p);
const bmax=(S-2n)/2n;
const list=P.filter(p=>p>2&&p<=3*k+2).map(p=>[BigInt(p),Uint8Array.from({length:p},(_,b)=>residueAllowed(k,p,Number(S%BigInt(p)),b))]);
function okay(b){return 0n<b&&b<=bmax&&list.every(([p,M])=>M[Number(b%p)]);}
const z=(S-2n)/3n;let lo=z,hi=z+1n;
for(let t=0;t<1000000;t++){
 const h1=S-2n*lo-1n,h2=hi+1n, b=h1<=h2?lo--:hi++;
 if(okay(b)){let a=S-2n*b-1n,H=a>b+1n?a:b+1n;return [k,...[S,a,b,b+1n,H].map(String),S+(S/BigInt(qn))>3n*H];}
}
return null;
}
return {checked,examples:[[2,4],[3,5],[4,2],[5,6],[9,9],[11,6],[17,17],[21,6],[26,5],[28,5],[30,2],[33,19]].map(([k,q])=>best(k,q))};})());
console.log((()=>{const pList=[];for(let t=2;t<=150;t++)if(pList.every(p=>t%p))pList.push(t);
function run(k){const n=3*k+1;let M=1n;for(const p of pList)if(p>2&&p<=k+1)M*=BigInt(p);
function filters(S){return pList.filter(p=>p>k+1&&p<=n+1).every(p=>{let z=Number(S%BigInt(p));if(!z||4*(p-k-1)-2>=p-1)return true;let i=1;while(i*z%p!==1)i++;return Math.min(i,p-i)<=2*(p-k-1)-1;});}
function solve(S){let masks=pList.filter(p=>p>2&&p<=n+1).map(p=>{let s=Number(S%BigInt(p)),M=new Uint8Array(p);for(let b=0;b<p;b++){let a=((s-2*b-1)%p+p)%p,seen=new Uint8Array(p),x=0,V=1;seen[0]=1;for(let i=0;i<n;i++){x=(x+[a,b,b+1][i%3])%p;if(!seen[x]){seen[x]=1;V++;}}M[b]=+(V<p);}return [p,M]});let bmax=(S-2n)/2n,lim=Number(bmax<100000n?bmax:100000n);for(let b=1;b<=lim;b++)if(masks.every(([p,m])=>m[b%p]))return {b,a:String(S-2n*BigInt(b)-1n)};return null;}
let rejects=[], unknown=[],answer=null;for(let q=1;q<=100;q++){let S=M*BigInt(q);if(!filters(S)){rejects.push(q);continue}let a=solve(S);if(a){answer=[q,String(S),a.b,a.a];break;}if(S>200002n)unknown.push(q);}
return [k,String(M),answer,rejects,unknown];}
return Array.from({length:33},(_,i)=>run(i+2));})());
```
