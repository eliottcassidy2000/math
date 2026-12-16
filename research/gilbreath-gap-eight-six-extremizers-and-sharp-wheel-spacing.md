# Six gap-eight extremizers and the sharp wheel spacing of a pair

The [41-vertex cap-eight result](https://github.com/eliottcassidy2000/math/blob/41cf0c504ab4b1ff00440b6c4c28ba1ec94cfff9/research/gilbreath-gap-eight-finite-admissible-run-certificate.md) has exactly six admissible extremal patterns, all of diameter 188. Their first-prime addresses modulo 23# = 223092870 are
    133257821, 203708201, 74549171, 148543511, 19384481, 89834861.
Each address is forced: for every prime through 23, its pattern leaves exactly one possible start modulo that prime. In particular such an actual run cannot start below 19,384,481; this is only a necessary condition, not primality of the translates.

The sharp wheel-admissible spacing of two 41-runs is **1,784,742,960**. It follows unconditionally that two actual such starts cannot be closer. To attain the wheel bound use the same first pattern for both starts with separation eight times 23#. The union passes all prime wheels; under Dickson the two far-disjoint runs then occur as actual consecutive runs at that spacing, using composite guards inside each rail separately. This does not force all intermediate primes between rails to be absent.

## Replay

Enumerate the six templates with the exact search in the cap-eight result, replacing the running optimum by a fixed target 41, changing strict pruning to retain ties, and recording the normalized offset set for every path of length 41. That is, retain every component with R.length≥41, call dfs at 0≤i≤R.length−41, prune only if z.length+R.length−1−i<41, and record when z.length===41. One may omit prime 43 in this equal-length search since it cannot inspect a filled wheel in 41 sites. The replay visits 2,455 nodes with these conventions. In the resulting order the patterns are:
    0,2,6,8,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,182,186,188
    0,2,6,8,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188
    0,2,6,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188
    0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,182,186,188
    0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,180,182,186,188
    0,2,6,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,180,182,186,188

For each list find the one missing-start residue at each p≤23 and combine by CRT. For pair spacing use the code below after assigning the above lists to T and the respective addresses to X:
~~~js
const X=[133257821,203708201,74549171,148543511,19384481,89834861], M=223092870;
const primes=Array.from({length:81},(_,i)=>i+2).filter(p=>{
 for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;
});
for(let i=0;i<T.length;i++)for(const p of primes.filter(p=>p<=23)){
 const R=Array.from({length:p},(_,j)=>j).filter(a=>T[i].every(x=>(a+x)%p));
 if(R.length!==1||R[0]!==X[i]%p)throw Error('CRT ledger');
}
let answer=Infinity;
for(let k=0;k<=8;k++)for(let i=0;i<T.length;i++)for(let j=0;j<T.length;j++){
 const d=(X[j]-X[i]+M)%M+k*M;
 if(!d||d>=answer)continue;
 const S=[...T[i],...T[j].map(t=>d+t)];
 if(primes.every(p=>new Set(S.map(x=>x%p)).size<p))answer=d;
}
if(answer!==1784742960)throw Error(answer);
~~~
Primes above 82 cannot be filled by a union of at most 82 offsets. In the lower bound for *actual* pairs, the union might contain a prime equal to a tested divisor only if the start is tiny. The single-run CRT bound already precludes that: any full such run containing a prime ≤43 would lie in the initial cluster of length 30, and all later full runs obey the address tests and hence have both starts above 82. Therefore the union sieve is an unconditional exclusion, not a heuristic about independence of starts.
