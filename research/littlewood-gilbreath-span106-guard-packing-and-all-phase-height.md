# All starting phases for the six span-106 first-drop tapes

I checked every starting phase of the [six shortest admissible physical tapes](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md) with final prime at most **10^11**, without preblocking any unspecified positions. No tape is consecutive in this range. The simultaneously prime marked sites occur at 3 distinct starting primes, and every occurrence has at least 5 additional primes. This is a height bound for the marked interior first-drop problem, not for the prime-2 wall.

The [certified consecutive realization](https://github.com/eliottcassidy2000/math/blob/15c4218032f321b151275cad5f56ed1b783d4004/research/gilbreath-actual-consecutive-span-106-optimum.md) at start 392,956,928,868,403,897 lies far above this cutoff. I separately replayed its recursive primality and composite-gap certificates. This removes any potential ambiguity between *shortest span* (now sharp) and *earliest start* (not determined here). The earlier [least-preblocked-phase scan](https://github.com/eliottcassidy2000/math/blob/d8049ff7f91b52d9124a0a12ce21170e70b99146/research/littlewood-gilbreath-span106-preblocked-phases-no-prime-tuple-1e18.md) answers a different question.

| Tape | Starts >997 after wheel through 17 | Survive through 997 | Prime tuple starts (extra primes) |
|---:|---:|---:|:---|
| 1 | 35,258,860 | 1,036 | 7 (15); 67 (10); 7,477 (6) |
| 2 | 15,670,605 | 179 | 7 (14); 7,477 (5) |
| 3 | 15,670,605 | 159 | 7 (14) |
| 4 | 6,855,891 | 26 | 7 (13) |
| 5 | 26,444,146 | 762 | 7 (15); 67 (10) |
| 6 | 15,670,605 | 190 | 7 (14) |

The wheel is an exact candidate filter for starts above 997: for each wanted offset h and each sieve prime p, the start may not be −h mod p, since the marked prime is larger than p. Starts up to 997 are tested separately to preserve equality exceptions. In a progression r+Mj of the first wheel, each bigger p removes exactly one class of j per forbidden residue, because p and M are coprime. For each exact prime tuple all intermediate odd positions are tested anew, including sites in the bridge; the unlisted even integers are composite. Reference small-start check: for starts 3, 5, 7, 11, 13 no six-consecutive-prime window has a positive first drop at depth 2 or later, as checked in the linked optimum certificate. Thus small-prime exceptions that could fail admissibility cannot undercut the bound.

## The known realization needs exactly ten odd guard primes

At the certified start N = 392,956,928,868,403,897, a *guard prime* is a proper prime divisor used to mark one or more unlisted sites. There are 41 unlisted even offsets (odd values). To prove the minimum number of odd guard primes, keep just the offsets
`2, 6, 10, 18, 30, 34, 36, 42, 70, 84`.
Their ten values are pairwise coprime. The reason is structural: a common divisor would divide the offset difference, so it can be checked by a small GCD regardless of N. No single divisor can certify two of these, even with unrestricted prime sizes. The cover `3,5,7,11,13,17,19,23,31,37` meets this bound. Adding offset 15 gives an eleventh pairwise-coprime value, so counting even composites too costs exactly eleven guards, with 2 furnishing the upper bound.

Within the wheel through 37, nine primes are singly forced (offsets `2,18,10,36,42,6,30,34,70` force `3,5,7,11,13,19,23,31,37` in order). They cover every odd value except the one at offset 84, for which either 17 or 29 works. Those are exactly the two minimum covers in that wheel. Prime 37 is not mandatory in unrestricted covers: 53 or 61 can replace it at offset 70 at equal guard count. Thus smallest useful cutoff and minimum guard count are distinct optimization problems.

```js
const N=392956928868403897n,T=[0,4,12,22,40,46,54,60,64,72,90,100,106];
const Q=[3,5,7,11,13,19,23,31,37];
const G=[2,6,10,18,30,34,36,42,70,84,15];
const gcd=(x,y)=>y?gcd(y,x%y):x;
const div=(h,p)=>(N+BigInt(h))%BigInt(p)===0n;
for(let j=0;j<G.length;j++)for(let i=0;i<j;i++)if(gcd(N+BigInt(G[i]),N+BigInt(G[j]))!==1n)throw Error("packing");
const P=[3,5,7,11,13,17,19,23,29,31,37];
const holes=Array.from({length:54},(_,i)=>2*i).filter(h=>!T.includes(h));
const forced=[2,18,10,36,42,6,30,34,70];
if(forced.some((h,i)=>!holes.includes(h)||String(P.filter(p=>div(h,p)))!==String(Q[i])))throw Error("forced");
if(String(holes.filter(h=>!Q.some(p=>div(h,p))))!=="84")throw Error("last hole");
if(String(P.filter(p=>div(84,p)))!=="17,29")throw Error("two covers");
for(const p of [37,53,61])if(holes.some(h=>![...Q.slice(0,-1),p,17].some(q=>div(h,q))))throw Error("replacement");
```

## Standalone replay
```js
const V=[[0,4,12,30,40,46,60,64,72,82,100,106],[0,4,12,30,40,46,52,60,64,72,82,100,106],[0,4,12,30,40,46,54,60,64,72,82,100,106],[0,4,12,30,40,46,52,54,60,64,72,82,100,106],[0,4,12,22,40,46,60,64,72,90,100,106],[0,4,12,22,40,46,54,60,64,72,90,100,106]];
const go=(V,X)=>{
const D=Math.floor(Math.sqrt(X)),s=new Uint8Array(D+1),P=[];
for(let p=2;p<=D;p++)if(!s[p]){P.push(p);for(let j=p*p;j<=D;j+=p)s[j]=1;}
const prime=n=>{for(let p of P){if(p*p>n)return true;if(n%p===0)return n===p;}return true;};
return V.map(v=>{const [M,R]=[2,3,5,7,11,13,17].reduce(([m,r],p)=>[m*p,r.flatMap(a=>Array.from({length:p},(_,i)=>a+i*m).filter(n=>v.every(h=>(n+h)%p)))],[1,[0]]);
let examined=0,passed=0, tuples=[], winners=[];
function finish(x){const extra=[];for(let h=2;h<v.at(-1);h+=2)if(!v.includes(h)&&prime(x+h))extra.push(h);tuples.push([x,extra.length]);if(extra.length===0)winners.push(x);}
for(let n=3;n<=997;n+=2)if(n+v.at(-1)<=X&&v.every(h=>prime(n+h)))finish(n);
const Q=P.filter(p=>p>17&&p<=997).map(p=>{let b=1;while((M*b)%p!==1)b++;return [p,b,[...new Set(v.map(h=>(p-h%p)%p))]];});
for(let r of R){if(r<=997)r+=M;const L=Math.floor((X-v.at(-1)-r)/M)+1;if(L<=0)continue;examined+=L;const b=new Uint8Array(L);
for(const [p,k,Z]of Q){for(const z of Z)for(let t=(z-r%p+p)*k%p;t<L;t+=p)b[t]=1;}
for(let t=0;t<L;t++)if(!b[t]){passed++;const x=r+M*t;if(v.every(h=>prime(x+h)))finish(x);}}
return {examined,passed,tuples:tuples.sort((a,b)=>a[0]-b[0]),winners};});};
const r=go(V,1e11);
const output=r.map(x=>[x.examined,x.passed,x.tuples,x.winners]);
if(JSON.stringify(output)!=="[[35258860,1036,[[7,15],[67,10],[7477,6]],[]],[15670605,179,[[7,14],[7477,5]],[]],[15670605,159,[[7,14]],[]],[6855891,26,[[7,13]],[]],[26444146,762,[[7,15],[67,10]],[]],[15670605,190,[[7,14]],[]]]")throw Error("census mismatch");
```
