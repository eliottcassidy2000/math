# Omitting 37 from a cover of 78,557 requires at least 26 primes

Start from the [signed-exponent certificates](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d), the [36-address Selfridge CRT bank](https://github.com/eliottcassidy2000/math/commit/30fbd7d1a59a99c29a047ff63df071bff0a5231f), and the [single signed gate and Rule 90 register](https://github.com/eliottcassidy2000/math/commit/8ff508290892345905ffeb05cd445071994541ee). The first question here is about **one fixed multiplier** and any finite prime bank, not changing k to fit a newly constructed cover.

**Result.** Every finite prime cover of 78557·2^n+1 with at most 25 distinct primes contains 37. Any cover omitting 37 also has period at least **16,392,121,874,387,857,260**, and contains a prime at least **33,109,276,591**. None of these is a statement that 78,557 is the smallest Sierpiński number.

For a finite cover let P be the lcm of the doubling orders of its odd primes. Each integer signed exponent e represents positive exponents e+tP for sufficiently large t. Its covering prime must divide the integer C_e=78557·2^e+1 for e≥0 or C_e=78557+2^(−e) for e<0. The latter follows by multiplication by the invertible 2^(−e). Discard all factors 2 and 37 from each C_e, obtaining B_e. If the cover omits 37 it must choose a prime from every B_e. Thus a list of pairwise coprime B_e forces as many **distinct** primes, without needing to factor those integers. The certificate below supplies 26 such signed addresses and checks all 325 gcds. This is a witness set, not a claim of optimality.

The five completely factored guards below give the period bound by taking the minimum possible lcm of one order from each row. The +63 row alone proves the minimum size of the largest prime. Every pair is (prime, doubling order).
```
27: (167, 83), (42209, 10552), (40427, 40426)
-9: (2137, 1068)
-45: (941, 940), (1010551517, 1010551516)
63: (33109276591, 16554638295), (591457033571, 591457033570)
-81: (64171, 7130), (1018331358414093067, 1018331358414093066)
```
Taking that minimum is a necessary screen, not a covering construction. It does not show that the bound is attained or even that a 37-free cover exists. The proof uses the **prime identity** seen at each address. An automaton that merely keeps the union of covered cells or an XOR image cannot see this distinct-prime lower bound.

## Exact certificate (Node)

Primality in the five small rows uses full p−1 certificates. A witness with the checked modular conditions has exact order p−1 among the units mod p, so p must be prime. There is no probable-prime test or external factorization in the verifier.

```js
const K=78557n;
const S=[-369,-345,-333,-321,-297,-261,-225,-197,-189,-153,-117,-81,-45,-9,27,63,116,135,171,185,207,243,279,299,315,351];
const R=[[27,[["167","83"],["42209","10552"],["40427","40426"]]],[-9,[["2137","1068"]]],[-45,[["941","940"],["1010551517","1010551516"]]],[63,[["33109276591","16554638295"],["591457033571","591457033570"]]],[-81,[["64171","7130"],["1018331358414093067","1018331358414093066"]]]];
const C={"3":["2",["2"]],"5":["2",["2","2"]],"7":["3",["2","3"]],"11":["2",["2","5"]],"13":["2",["2","2","3"]],"17":["3",["2","2","2","2"]],"23":["5",["2","11"]],"29":["2",["2","2","7"]],"31":["3",["2","3","5"]],"37":["2",["2","2","3","3"]],"41":["6",["2","2","2","5"]],"47":["5",["2","23"]],"59":["2",["2","29"]],"83":["2",["2","41"]],"89":["3",["2","2","2","11"]],"97":["5",["2","2","2","2","2","3"]],"149":["2",["2","2","37"]],"167":["5",["2","83"]],"193":["5",["2","2","2","2","2","2","3"]],"257":["3",["2","2","2","2","2","2","2","2"]],"659":["2",["2","7","47"]],"739":["3",["2","3","3","41"]],"941":["2",["2","2","5","47"]],"1093":["5",["2","2","3","7","13"]],"1319":["13",["2","659"]],"1741":["2",["2","2","3","5","29"]],"1747":["2",["2","3","3","97"]],"2137":["10",["2","2","2","3","89"]],"4217":["3",["2","2","2","17","31"]],"4373":["2",["2","2","1093"]],"21617":["3",["2","2","2","2","7","193"]],"40427":["2",["2","17","29","41"]],"42209":["3",["2","2","2","2","2","1319"]],"64171":["7",["2","3","3","5","23","31"]],"13993471":["3",["2","3","3","5","89","1747"]],"15742801":["11",["2","2","2","2","3","3","5","5","4373"]],"1010551517":["2",["2","2","13","29","31","21617"]],"33109276591":["3",["2","3","3","5","13","149","739","257"]],"591457033571":["2",["2","5","13","17","17","15742801"]],"13926470260853":["2",["2","2","59","4217","13993471"]],"1018331358414093067":["2",["2","3","7","1741","13926470260853"]]};
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
function pow(a,n,m){let r=1n;for(;n;n>>=1n){if(n&1n)r=r*a%m;a=a*a%m;}return r;}
function strip(n){let x=n>=0?K*(1n<<BigInt(n))+1n:K+(1n<<BigInt(-n));
 for(const p of [2n,37n])while(x%p===0n)x/=p;return x;}
const seen=new Set([2n]);
function prime(p){if(seen.has(p))return;const [w,list]=C[p],a=BigInt(w),F=list.map(BigInt);
 for(const f of F)prime(f);
 if(F.reduce((x,y)=>x*y,1n)!==p-1n||pow(a,p-1n,p)!==1n||
    F.some(f=>gcd(pow(a,(p-1n)/f,p)-1n,p)!==1n))throw Error('prime '+p);
 seen.add(p);
}
if(S.length!==26||new Set(S).size!==26)throw Error('size');
const V=S.map(strip);
for(let i=0;i<V.length;i++)if(V[i]<=1n||V.slice(0,i).some(x=>gcd(x,V[i])!==1n))throw Error('gcd');
let W=[1n];for(const [n,L] of R){let z=1n;
 for(const [p0,o0] of L){const p=BigInt(p0),o=BigInt(o0);prime(p);z*=p;
 let d=p-1n;for(const s of C[p][1]){const f=BigInt(s);if(d%f===0n&&pow(2n,d/f,p)===1n)d/=f;}
 if(d!==o)throw Error('order '+p);}
 if(z!==strip(n))throw Error('factor list');
 W=W.flatMap(x=>L.map(([,os])=>{const y=BigInt(os);return x/gcd(x,y)*y;}));
}
const least=W.reduce((a,b)=>a<b?a:b);
if(least!==16392121874387857260n)throw Error('period');
console.log(S.length, String(least));
```
