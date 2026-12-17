# A trillion-height sieve for attaining the 11- and 14-site residue-zero ceilings

The [complete wheel frontier](https://github.com/eliottcassidy2000/math/blob/cb19473b24f5df56a16f32e79fe8642762ecf268/research/fermat-gilbreath-zero-residue-all-twelve-gap-budgets.md) leaves two maximal shapes at budget three (11 sites each) and two at budget four (14 sites each). The budget counts full gaps of 12; the other full gaps are at most 10. The adjacent absolute half-gap differences must be zero modulo 3. At budget two the 9-site ceiling is [now attained](https://github.com/eliottcassidy2000/math/blob/65e089c017ec70ce817af520167bdfbc62639f89/research/gilbreath-two-twelve-gaps-residue-zero-nine-consecutive-prime-witness.md).

**Result.** Through starting prime 10^12, none of the 11-site budget-three templates occurs consecutively. There are exactly three starts with all 11 named sites prime, and each has an extra prime in its span:
```
start          orientation   first extra prime offset
1147541371     1             28
10183088771    0             50
262476239741   0             2
```
Neither 14-site budget-four template has even one all-prime marked placement through that cutoff. Thus at budget three the actual maximum through 10^12 is ten, using the [earlier ten-site witness](https://github.com/eliottcassidy2000/math/blob/4522f749d0d3cb554290c2f9ec57d4d2eb1f765c/research/gilbreath-residue-zero-three-four-twelve-gaps-actual-ten-primes.md). At budget four this excludes 14, not 11, 12, or 13, and no all-height bound is improved.

## Named guard residues

On the wheel through 19 the two 11-site shapes each have 576 allowed start phases. The numbers of phases leaving 4,5,6,7,8 intermediate even offsets unguarded are 77,241,192,58,8. Each 14-site shape has 80 allowed phases, and the corresponding counts for 7,8,9 unguarded offsets are 44,28,8. These counts are per orientation. Every unguarded even offset has the same residue modulo 6: among the two off-lattice even classes, one is already killed by 3. Two such offsets differ by a multiple of 6 of magnitude at most 102. A new guard prime p≥23 could kill two only if their difference were divisible by 6p, impossible here. So the minimum additional distinct guard primes after this wheel are exactly four and seven respectively, before considering minimization of their largest size. With sufficiently large primes, assigning them separately preserves every endpoint. This is distinct from the [sharp largest-guard cutoffs](https://github.com/eliottcassidy2000/math/blob/ce698e4ecfb66055f4f4397e369b9680b0e44487/research/gilbreath-residue-zero-prime-run-sharp-crt-composite-guards.md). It is the same marked-prefix logic as the [guarded slope tree](https://github.com/eliottcassidy2000/absolute-shtuka/blob/dcf8ff0c85590cbc32da9cdf1e34434699a1c9dc/sources/project11-multiple-homogeneous-guards-exact-ferrers-loss.md), but here surviving prefix classes govern the omitted sites, not interpolation loss.

## Reproducible sieve

Enumerate the 19-primorial CRT classes and reject named endpoints divisible by any prime through 257. One base-2 strong test only rejects composites; every surviving tuple is then checked by trial division up to square root. No probabilistic primality assertion is used. For small starting primes up to 19 use the inherited frontier's direct prefix check. The four shapes below are in the order of the computations.
```js
const B=1e12, O=[[0,6,18,30,36,42,48,60,66,72,78],[0,6,12,18,30,36,42,48,60,72,78],[0,6,12,24,30,42,54,60,66,72,84,90,96,102],[0,6,12,18,30,36,42,48,60,72,78,90,96,102]];
const flag=new Uint8Array(Math.ceil(Math.sqrt(B+110))+1),ps=[];
for(let j=2;j<flag.length;j++)if(!flag[j]){ps.push(j);for(let k=j*j;k<flag.length;k+=j)flag[k]=1;}
const prime=n=>{for(const p of ps){if(p*p>n)return n>1;if(n%p===0)return n===p;}throw Error(n);};
function pow(a,b,m){let z=1n;for(;b;b>>=1n,a=a*a%m)if(b&1n)z=z*a%m;return z}
function possible(n){const m=BigInt(n);let t=m-1n,r=0;while(!(t&1n)){t>>=1n;r++}let v=pow(2n,t,m);
 if(v===1n||v===m-1n)return true;
 for(let k=1;k<r;k++){v=v*v%m;if(v===m-1n)return true;}return false;}
const S=O.map(L=>{
 let m=1,R=[0];
 for(const p of [2,3,5,7,11,13,17,19]){const W=[];for(const r of R)for(let j=0;j<p;j++){
  const x=r+j*m;if(L.every(o=>(x+o)%p))W.push(x);
 }R=W;m*=p;}
 const F=ps.filter(p=>p>=23&&p<=257).map(p=>[p,Uint8Array.from({length:p},(_,r)=>+L.every(o=>(r+o)%p))]);
 const I=Array.from({length:(L.at(-1)-2)/2},(_,i)=>2*i+2).filter(x=>!L.includes(x));
 return {L,m,R,F,I};
});
const hits=[];
for(let z=0;z<=B;z+=S[0].m)for(let i=0;i<S.length;i++){
 const {L,R,F,I}=S[i];
 for(const r of R){
  const n=z+r;if(n<=19||n>B)continue;
  let j=0;for(;j<F.length;j++){const [p,v]=F[j];if(!v[n%p])break;}
  if(j===F.length&&L.every(o=>possible(n+o))&&L.every(o=>prime(n+o)))
   hits.push([n,i,I.find(o=>prime(n+o))??null]);
 }
}
if(JSON.stringify(hits)!=="[[1147541371,1,28],[10183088771,0,50],[262476239741,0,2]]")throw Error(hits);
```
