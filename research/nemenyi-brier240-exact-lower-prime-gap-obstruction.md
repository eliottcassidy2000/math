# Exactly which gaps block a prime lower obstinate member?

Keep the fixed ordering of the [independently shifted 7/13 construction](https://github.com/eliottcassidy2000/math/blob/8e8ac19076a7263e4f64940adb678860660d2e18/research/hadamard-brier240-obstinate-pairs-every-even-gap.md): put the plus bank on N and the minus bank on N+h. The four minus profiles are those in the [Cartesian sign split](https://github.com/eliottcassidy2000/math/blob/fc047ab0b00f49585f051733a9bafff1066fa4d7/research/fermat-brier240-sign-split-seven-thirteen.md). Classify whether compatible shifts can make the lower member N prime infinitely often, by making its CRT class reduced. No claim about simultaneous primality of N and N+h is made.

For even h divisible by 3 a prime lower member is possible. For each nonzero residue of h mod 3, modulo **2,062,087,741,470** (twice the product of the minus-bank primes), exactly **72** gap classes obstruct at least one minus profile: **24** obstruct all four, and **48** obstruct exactly two. Each individual minus profile is obstructed in 48 classes for each nonzero residue mod 3. Thus in this construction there are exactly **48 even gap classes** forcing a composite lower member for all templates; outside them a compatible shift yields infinitely many prime lower members. The choice among the six plus profiles does not affect the criterion.

## Why an obstruction is a cover

Write a minus-bank condition as N+h ≡ 2^(r_p+t) mod p. If h is nonzero mod 3, the only possible nonzero residues are N≡h and N+h≡−h mod 3. Thus t=τ+2s where τ=1 for h≡1 and τ=0 for h≡2. At a nonshared prime p, N is forced divisible by p only for shifts satisfying h≡2^(r_p+t) mod p. On the permitted shift parity, this is either absent or one residue class in s modulo half the doubling order. The six half-orders are 2,4,12,8,24,24.

The dyadic classes 2,4,8 leave at least one row modulo 8 in the 24-slot board. If they leave r≥2 rows, those contain 3r cells. The period-12 class hits at most one per row, and the two period-24 classes contribute at most two more, so they cannot fill the deficit. Thus the dyadic classes must leave exactly one row, uniquely fixing their phases once that row is named. The period-12 class fills one of its three cells and the two period-24 classes fill the other two in either order. This yields exactly 8·3·2=48 full covers, each using all six classes.

If h is zero mod 3, both shift parities are available, whereas a particular nonshared prime can activate on at most one parity. Since all six must be active for a cover, both parities cannot be blocked. For h nonzero mod 3, transfer the 48 covers back to gap residues h≡2^(r_p+τ+2s_p) mod p and compare the four exact sets. A nonblocked shift leaves N coprime to every prime of the glued modulus: the plus bank already makes N a unit at its own primes, and any compatible minus shift can be joined to an origin of the plus bank through mod 3. Dirichlet then applies. The exclusion of the prime-equality exceptions for the two obstinacy certificates is inherited from the shifted-pair construction.

## Replay

Obtain L from the [sign-split replay](https://github.com/eliottcassidy2000/math/blob/fc047ab0b00f49585f051733a9bafff1066fa4d7/research/fermat-brier240-sign-split-seven-thirteen.md), then append:
```js
const profiles=[...L.keys()].map(s=>JSON.parse(s).filter(([p])=>p!==3));
const pr=profiles[0].map(([p])=>p),D=profiles[0].map(([,d])=>d),F=(1<<24)-1;
const M=D.map(d=>Array.from({length:d/2},(_,r)=>{let x=0;for(let e=r;e<24;e+=d/2)x|=1<<e;return x;}));
let covers=[];const phase=[];
function go(i,x){if(i===D.length){if(x===F)covers.push(phase.slice());return;}
 for(let z=0;z<D[i]/2;z++){phase[i]=z;go(i+1,x|M[i][z]);}}
go(0,0);
const power=(n,p)=>{let x=1;while(n--)x=2*x%p;return x;};
const summaries=[];
for(let g=1;g<=2;g++){
 const parity=g===1?1:0;
 const sets=profiles.map(R=>new Set(covers.map(c=>c.map((x,i)=>power(mod(2*x+R[i][2]+parity,D[i]),pr[i])).join())));
 const common=[...sets[0]].filter(x=>sets.every(s=>s.has(x))), union=new Set(sets.flatMap(s=>[...s]));
 const mm=[...union].map(x=>sets.filter(s=>s.has(x)).length).reduce((a,n)=>(a[n]=(a[n]??0)+1,a),{});
 summaries.push({g,each:sets.map(x=>x.size),common:common.length,union:union.size,multiplicity:mm,sample:common[0]});
}
if(covers.length!==48||summaries.some(x=>x.common!==24||x.union!==72||
 x.each.some(n=>n!==48)||x.multiplicity[2]!==48||x.multiplicity[4]!==24))throw Error(summaries);
```
