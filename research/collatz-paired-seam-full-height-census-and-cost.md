# Exact height census for the simultaneous 19/41/641 Pell seams

Combine [Euler's four-class logarithmic census](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/research/collatz-sharp32-pell-join-exact-logarithmic-count.md) with [the 19/41/641 prime-power reads](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/research/collatz-sharp-square-pell-survivor-seams-19-41-641.md). The latter gave independent lifts on a constructed Pell subprogression. Here the independence holds over **all actual seeds of the fixed sharp pair**, with exact logarithmic leading coefficients and a matching-order height cost.

For precisions (a,b,c) at 19,41,641, omit any prime with precision zero. Let D be the product of the corresponding factors
`
     3·19^(a−1),       7·41^(b−1),       107·641^(c−1).
`
There are exactly D attainable B-residue tuples, the full rectangle of the allowed prime-power sets. For each **individual** tuple and fixed k≥7, the number of positive starting integers n≤X in that tuple for these tapes is
`
       4 log X / [T_k D log(5+2√6)] + O(1),
       T_k = 7377660249 · 2^(3k−2).
`
The O(1) is absolute, independent of k and of the precision vector. Summing over rungs gives the leading coefficient from Euler's unmarked census divided by D, with an absolute O(log log X) error for X≥3. For example the fraction for second-landed seam modulo 19^a and first-landed seam modulo 641^c is exactly 1/(321·19^(a−1)·641^(c−1)) in the logarithmic leading term of the **actual integer** count. Here 41 is left unprescribed. This is stronger than a fraction taken only inside one Pell exponent progression.

## Both signed branches give the same rectangle

The exponent e in the signed norm −5 parameter from Euler is exactly the exponent in the norm-30 parameter (X,Y)=(6v,u), since multiplication by 5+2√6 commutes with this identification. On each rung there are four classes modulo T_k. Their exponents reduce modulo 6 to 1,1,4,4. For each p=19,41,641, the order o of the unit is 18,42,642 respectively and gcd(T_k,o)=6. Thus at either parity the relevant phase orbit is exactly one of the two lists e≡1 or 4 mod 6, taken modulo o.

The replay checks that **the two lists give the same B-residue set at each prime**, with no repeats within either list and no zero X or Y. These are 3,7,107 states respectively. At higher precision, U^o is a unit first-order step in the Y coordinate, with X² changing by a unit derivative, and T_k has no p factor. Hence each class independently lifts bijectively over all B digits, through its phase period s p^(level−1) with s=o/6. These three periods are pairwise coprime, including at arbitrary levels, so a chosen tuple cuts each of the four **original** exponent classes down to exactly one class modulo T_kD. In particular the conclusion is a classification of the full marked family, not an equidistribution assumption.

Euler's signed exponent parametrization counts roots without double-counting a seed. The height condition n≤X corresponds to an exponent interval of length log X/log U+O(1), where U=5+2√6. Deleting a fixed finite prefix to ensure legitimate first meetings only costs O(1). Four progressions at modulus T_kD give the uniform count. To sum over k, the unmarked high-rung tail bound also bounds any marked subfamily; cut at 2^(3K)≥log X to bound that whole tail by O(1), and sum the earlier absolute errors. No uniform relative error is claimed when the main term is small.

## How much height does it take to realize every tuple?

On a fixed rung let H_k(D) be the largest, over the D allowed tuples, of the least positive seed in that tuple (with the two exact first meetings). There are absolute constants such that
`
    (D/4−O(1)) T_k log U ≤ log H_k(D) ≤ 2 D T_k log U + O(1).
`
The lower bound follows because before all tuples have appeared there must be at least D distinct unmarked seeds, and the unmarked count is 4 log X/(T_k log U)+O(1). For the upper bound each tuple has an allowed exponent above the fixed validity floor within a segment of length T_kD; then log n≤2|e|log U+O(1). For D sufficiently large, this gives exact order T_kD for the worst logarithmic height. Independent residue steering therefore does not mean a cheap marked integral representative.

## Finite branch check

```js
const output=console.log;
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(x,m)=>{if(!x)throw Error(m);};
const q=1614721n;
for(let j=2n;j*j<=q;j++)assert(q%j!==0n,"factor prime");
assert(E%q===0n&&q*q>prime&&pow(2n,E,prime)===1n&&gcd(pow(2n,E/q,prime)-1n,prime)===1n,"prime certificate");
assert(E%9n!==0n&&E%3n===0n&&pw(E,prime).join()==="1,0"&&pw(E/3n,prime).join()!=="1,0","order divisible by 3");
const starts=[4920977179n,5666050279n,12298637428n,13043710528n];
const target=9n*60586259651158916n,states=new Set;
for(const j of starts){const [x,y]=mul(seed,pw(j,prime),prime);assert(j%3n===1n&&mod(x*x-target,prime)===0n,"marked odd phase");states.add([x,y].join());}
assert(states.size===4,"four roots");
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p);}
const w="00100011011011011111111111001011",v="00001011111111101111111100001011";
function five(B,p){
 const n=mod(B-5n,p),y=mod(3n*B*inv(2n,p)-7n,p),z=mod(9n*B*inv(4n,p)-10n,p);
 function rival(x,W){for(const b of W)x=mod(b==="0"?2n*x:(2n*x-1n)*inv(3n,p),p);return x;}
 return [n,y,z,rival(y,w),rival(z,v)];
}

const checks=[];
for(const [p,o,s] of [[19n,18n,3],[41n,42n,7],[641n,642n,107]]){
 const rows=[];for(const phase of [1n,4n]){const S=new Set,eq=[[],[]];for(let e=phase;e<o;e+=6n){const [x,y]=mul(seed,pw(e,p),p);assert(x&&y,"unramified");const B=label(x,p),v=five(B,p);S.add(String(B));if(v[1]===v[3])eq[0].push(String(B));if(v[2]===v[4])eq[1].push(String(B));}
 assert(S.size===s&&eq[0].join()===(p===641n?"385":"")&&eq[1].join()===(p===19n?"9":""),"complete census");rows.push([...S].sort().join());}
 assert(rows[0]===rows[1],"branch-independent seed profile");
 assert(gcd(o,E)===6n&&E%p!==0n&&pw(o,p*p)[1]%p===0n&&pw(o,p*p)[1]!==0n,"period and lifting");
 checks.push([String(p),s]);
}
output(checks);
```

These results count this one tape pair, not all length-32 paths or any global Collatz descent family.
