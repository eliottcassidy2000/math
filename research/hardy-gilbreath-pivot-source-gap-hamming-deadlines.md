# Exact pre-pivot Hamming deadlines for Gilbreath's 1985 carry

Take the cap-36 five-row measured panel, a true gap prefix of length 29 through 44, and the trusted upper endpoint constraint at 1985. Only consider complete bad tapes in the two surviving branches of the [source-gap marginal census](https://github.com/eliottcassidy2000/math/blob/2344b52e06c7f5bbca36b021a371a3910cd6b829/research/gilbreath-1985-carry-all-premiddle-gap-marginals.md). Count errors on exact source half-gap reports; there is no reread, the 1985 upper constraint is trusted and separate, and the deadline is an address, not the physical time needed to obtain that constraint.

| Required Hamming distance | Earliest possible cut even with all reads | Smallest number of reads at that cut | Attaining bank |
|---:|---:|---:|---|
| 1 | 45 | 1 | 45 |
| 2 | 46 | 2 | 45,46 |
| 3 | 1791 | 4 | 45,46,1115,1791 |
| 4 | 1830 | 5 | previous bank + 1830 |
| 5 | 1878 | 6 | previous bank + 1878 |
| 6 | 1985 | 7 | previous bank + 1985 |
| 7 | impossible by 1985 | | |

Thus one wrong source-gap report can be handled with exactly four reads by cut 1791. This bank is unique at that deadline. If only three reads are allowed, cut 1830 is earliest, with {45,46,1830}.

The forward/backward cost-bitset DP in the cited source identifies the complete viable histories. In a second pass split each bitset by the number of mismatched selected reports so far. Each transition shifts by its cost increment, keeps the intersection with the viable backward bits, and increments the mismatch counter exactly when a selected half-gap differs. The smallest nonempty register gives the exact distance (with every address selected for deadline lower bounds). For all prefixes 29–44 the all-read deadlines agree by nesting the two endpoint runs, and the sparse upper witnesses hold uniformly by the widest prefix run. To need only d reads for distance d, each individual read must be forced wrong; the marginal census rules that out at the deadlines in rows 3–6. Before 1791 exactly two sites are forced wrong, and through 1791 the only incompatible pair among all other sites is {1115,1791}, for both extreme prefix lengths. Any 4-bank omitting a forced site would need at least three nonforced sites and every pair of them would have to be incompatible (two matches allow at most two mismatches). That proves uniqueness. This does not address banks without the pivot constraint, corrupted pivot reports, or the infinite conjecture.

## Replay

Use the JS from the cited source up to (but not including) `function projection`, replacing its `j=Number(process.argv[2]||29)` by `j=29` or `j=44`. Append one of these functions and print its output. In both prefix runs, deadlines are [45,46,1791,1830,1878,1985] and the only incompatible nonforced pair is [1115,1791]. With prefix 29, the listed banks have distances 3,4,5,6 as claimed. All functions take the already constructed reference and emit data in scope.

~~~js
function deadlines() {

const QMAX=M;
let B=new Map([[W,target]]), back=[];
for(let i=M;i>j;i--){
 if(i<=QMAX)back[i]=B;
 const A=new Map();
 for(const [a,f] of piv[i-1])emit(a,i,(b,u,k)=>{
 const v=f&((B.get(b)??0n)>>k);
 if(v)A.set(a,(A.get(a)??0n)|v);
 });
 B=A;
}
back[j]=B;

let P=new Map([[init,[1n]]]), fail=[];
const emax=10;
for(let i=j+1;i<=M;i++){
 let Q=new Map();
 for(const [a,vs] of P)emit(a,i,(b,u,k)=>{
  const z=back[i].get(b)??0n, error=+(u!==actual[i-1]); if(!z)return;
  let out=Q.get(b)??[];
  for(let e=0;e+error<=emax;e++)if(vs[e]){
   const x=(vs[e]<<k)&z;if(x)out[e+error]=(out[e+error]??0n)|x;
  }
  if(out.some(v=>v))Q.set(b,out);
 });
 let exists=0;
 for(const vs of Q.values())for(let e=0;e<=emax;e++)if(vs[e])exists|=1<<e;
 for(let e=0;e<=emax;e++)if(!(exists&((1<<(e+1))-1)))fail[e]??=i;
 P=Q;
}
return fail;

}
function bankDistance(reads) {

const QMAX=M;
let B=new Map([[W,target]]), back=[];
for(let i=M;i>j;i--){
 if(i<=QMAX)back[i]=B;
 const A=new Map();
 for(const [a,f] of piv[i-1])emit(a,i,(b,u,k)=>{
 const v=f&((B.get(b)??0n)>>k);
 if(v)A.set(a,(A.get(a)??0n)|v);
 });
 B=A;
}
back[j]=B;

const take=new Set(reads); const mark=reads.at(-1);
let P=new Map([[init,[1n]]]), fail=[];
const emax=10;
for(let i=j+1;i<=mark;i++){
 let Q=new Map();
 for(const [a,vs] of P)emit(a,i,(b,u,k)=>{
  const z=back[i].get(b)??0n, error=+(take.has(i)&&u!==actual[i-1]); if(!z)return;
  let out=Q.get(b)??[];
  for(let e=0;e+error<=emax;e++)if(vs[e]){
   const x=(vs[e]<<k)&z;if(x)out[e+error]=(out[e+error]??0n)|x;
  }
  if(out.some(v=>v))Q.set(b,out);
 });
 let exists=0;
 for(const vs of Q.values())for(let e=0;e<=emax;e++)if(vs[e])exists|=1<<e;
 for(let e=0;e<=emax;e++)if(!(exists&((1<<(e+1))-1)))fail[e]??=i;
 P=Q;
}
return fail.filter(x=>x).length;

}
function incompatiblePairs() {

const QMAX=1791;
let B=new Map([[W,target]]), back=[];
for(let i=M;i>j;i--){
 if(i<=QMAX)back[i]=B;
 const A=new Map();
 for(const [a,f] of piv[i-1])emit(a,i,(b,u,k)=>{
 const v=f&((B.get(b)??0n)>>k);
 if(v)A.set(a,(A.get(a)??0n)|v);
 });
 B=A;
}
back[j]=B;
let results=[];
for(let i=j+1;i<QMAX;i++){
 if(i===45||i===46)continue;
 let F=new Map();
 const step=(P,n,strict)=>{
  let Q=new Map();
  for(const [a,c] of P)emit(a,n,(b,u,k)=>{
   if(strict&&u!==actual[n-1])return;
   const x=(c<<k)&(back[n].get(b)??0n);
   if(x)Q.set(b,(Q.get(b)??0n)|x);
  });
  return Q;
 };
 F=step(back[i-1],i,true);
 if(!F.size)throw Error("extra forced "+i);
 for(let h=i+1;h<=QMAX;h++){
   if(h!==45&&h!==46&&!step(F,h,true).size)results.push([i,h]);
   F=step(F,h,false);
   if(!F.size)throw Error("unextendible "+i+" "+h);
 }
}
return {n:results.length,first:results.sort((a,b)=>a[1]-b[1]||a[0]-b[0]).slice(0,30)};

}
console.log(deadlines(), incompatiblePairs());
console.log([1791,1830,1878,1985].map((_,i)=>bankDistance([45,46,1115,1791,1830,1878,1985].slice(0,4+i))));
~~~
