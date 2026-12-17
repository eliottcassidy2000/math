# The distance-r guard wheel has an exact affine cutoff for every r≥3

For the four thirteen-mark shapes in the 6/12 sector, retain the full prime wheel, and require every skipped even site to have at least r distinct odd guards. A template's report is its vector of prime residues. Two differently labeled reports must differ at least r times: a site marked on one side and skipped on the other must receive r guards, and each guard forces a differing coordinate. For ordinary and doubly guarded layouts, the first cutoffs attaining this lower bound are [53](https://github.com/eliottcassidy2000/math/blob/d8a8fbd7718e2f17439dc1b857325e34f8a4e86a/research/gilbreath-thirteen-site-guard-wheel-distance-six-two-one.md) and [149](https://github.com/eliottcassidy2000/math/blob/af1b13146016d70a931bfdeeb71dbe9de84f2c6f/research/gilbreath-thirteen-site-robust-guards-distance-two-cutoff-149.md). The remaining sequence has an exact affine index:

**For every integer r≥3, the first cutoff where distance r occurs is the (36r−54)-th prime ≥53.** For three guards this is the 54th such prime, **347**. The pair realizing the lower distance is always the two middle shapes. The result concerns phase words, not actual prime starts.

## Finite core and affine bound

If two words differ at exactly r places, *every* differing prime must simultaneously guard every offset that is skipped in its own template but marked in the other. For every pair except the middle two, the gcd of differences among those exclusive offsets, taken within both exclusive sets, is 6. Therefore the only possible differing primes would be 2 or 3, and neither can hit a skipped offset divisible by 6 while avoiding the marks. The middle pair exchanges just 36 and 60.

These templates necessarily differ at 7, where each hits the other's missing mark. Let J be the other differing primes below 53. There are only 11 possible primes in J: test residues −36 and −60 modulo each prime, requiring that they be distinct and admissible to their own template. All remaining primes below 53 are shared. On the 35 common skipped sites let c_i be the smaller of the two numbers of hits arising at 7 and J, and let M_p be the largest legal shared mask at prime p. The uncapped early contribution on the common sites is at most Σc_i + ΣM_p. Capping each site at r can only lower this number. Every shared prime ≥53 can supply exactly one additional hit at any designated common site. A differing prime ≥53 instead pays for the two exchanged marks and cannot hit a common hole. Thus the number of primes ≥53 required is at least

    36r − [1+|J| + Σc_i + Σ_(shared p<53) M_p].

The finite maximum of the bracket is **54**. Its eight maximizing sets J are exactly the subsets of {13,19,47}; this upper bound does not depend on r.

## Why there is no further loss from saturation

Take J={13}. Use the shared residue vector below, in prime order for primes <53 other than 7 and 13:

    primes   2  3  5 11 17 19 23 29 31 37 41 43 47
    residues 1  1  2  7  7  1 21  1 11 17 31 41  1

Every shared mask reaches its maximum. The credit at each common site, including the smaller count from the two differing primes, is **at most 3**. So when r≥3 no count saturates prematurely. The core pays 52 of the required 35r common hits. Reserve r−2 large primes for the exchanged marks and use 35r−52 other large primes to finish the common holes, one prime per missing hit. This works with the first 36r−54 large primes. At any higher cutoff use shared neutral residues to extend the pair unchanged.

The finite search here optimizes a different quantity from [least modulus for a single erasure-safe phase](https://github.com/eliottcassidy2000/math/blob/f393b8de9dcdb0c871d675a6fe20b84f8d0adb8b/research/heraclitus_gilbreath_thirteen_site_one_guard_erasure_sharp_crt_modulus.md). We are synchronizing two different templates and charging the report disagreements. The finite core controls an additive constant; after it, the same coefficient 36 applies to every additional guard level.

## Exact replay

```js


const T1=[0,6,12,24,30,42,54,60,66,72,84,90,96],T2=[0,6,12,24,30,36,42,54,66,72,84,90,96],P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47],H=[2,4,8,10,14,16,18,20,22,26,28,32,34,38,40,44,46,48,50,52,56,58,62,64,68,70,74,76,78,80,82,86,88,92,94];
const U=[...new Set(T1.concat(T2))];
const mod=(x,p)=>(x%p+p)%p;
const good=(T,p,r)=>T.every(x=>(x+r)%p);
const mask=(p,r)=>H.reduce((a,x,i)=>(r+x)%p===0?a|(1n<<BigInt(i)):a,0n);
const pop=b=>{let n=0;for(;b;b&=b-1n)n++;return n};
const dsmall=P.filter(p=>p!==7&&mod(-36,p)!==mod(-60,p)&&good(T1,p,mod(-36,p))&&good(T2,p,mod(-60,p)));
function opts(p,rules=U){
 const A=new Map;for(let r=0;r<p;r++)if(good(rules,p,r))A.set(mask(p,r),r);
 const B=[...A].sort((a,b)=>pop(b[0])-pop(a[0]));
 return B.filter(([x],i)=>!B.slice(0,i).some(([y])=>(x&y)===x));
}


const G=new Map(P.filter(p=>p!==7).map(p=>[p,opts(p)]));
function gain(J){
 const v=H.map(x=>Math.min(+(mod(x+6,7)===0)+J.filter(p=>(x-36)%p===0).length,+(mod(x+3,7)===0)+J.filter(p=>(x-60)%p===0).length));
 const shares=[...G].filter(([p])=>!J.includes(p)),b=v.reduce((a,b)=>a+b,1+J.length)+shares.reduce((s,[p,A])=>s+pop(A[0][0]),0);
 return {J,v,shares,b};
}
const A=Array.from({length:1<<dsmall.length},(_,m)=>gain(dsmall.filter((_,j)=>(m>>j)&1)));
let best=Math.max(...A.map(x=>x.b)),wit=null;
for(let r=1;r<=15&&!wit;r++){
 for(const {J,v,shares,b} of A)if(b===best&&J.length+1<=r&&Math.max(...v)<=r){
  const z=v.slice(),w=[];
  function go(i){
   if(i===shares.length)return true;
   const [p,L]=shares[i],m=pop(L[0][0]);
   for(const [x,a] of L)if(pop(x)===m){
    const hit=H.map((_,j)=>j).filter(j=>x>>BigInt(j)&1n);
    if(hit.some(j=>z[j]>=r))continue;
    hit.forEach(j=>z[j]++);w.push([p,a]);
    if(go(i+1))return true;
    w.pop();hit.forEach(j=>z[j]--);
   }
   return false;
  }
  if(go(0)){wit={r,J,w,z};break;}
 }
}

if(best!==54||wit.r!==3||wit.J.join()!=="13")throw Error("affine certificate");
const big=[];for(let p=53;big.length<235;p++)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q))big.push(p);
if(big[53]!==347)throw Error("third-guard cutoff");
for(let r=3;r<=8;r++){
 const A=new Map(wit.w),B=new Map(wit.w);
 A.set(7,6);B.set(7,3);
 for(const p of [13,...big.slice(0,r-2)]){A.set(p,mod(-36,p));B.set(p,mod(-60,p));}
 let i=r-2;
 for(const [j,x] of H.entries())for(let k=0;k<r-wit.z[j];k++){
  const p=big[i++],a=mod(-x,p);A.set(p,a);B.set(p,a);
 }
 if(i!==36*r-54||[...A].filter(([p,a])=>B.get(p)!==a).length!==r)throw Error("tail");
 for(const [T,C] of [[T1,A],[T2,B]]){
  if(T.some(x=>[...C].some(([p,a])=>(x+a)%p===0)))throw Error("mark");
  if(H.concat(T===T1?[36]:[60]).some(x=>[...C].filter(([p,a])=>(x+a)%p===0).length<r))throw Error("guard");
 }
}

```
