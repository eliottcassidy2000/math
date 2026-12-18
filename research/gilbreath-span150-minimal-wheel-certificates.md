# Eight primes are necessary and sufficient for the strict span-150 interloper cap

Start with [the two span-150 half-offset boards and their four wheel pool limits](https://github.com/eliottcassidy2000/math/blob/bb05ae9f41258265d7a04e962690b0495d4a12b8/research/gilbreath-span150-interloper-maximum-48-and-coherent-pools.md). A and B separately allow at most 48 interlopers; a common pool allows at most 44, for separate translations or for a single common translation. These are statements about admissible pools and not about the existence of strict consecutive-prime examples.

**Exact certificate:** in all four models, the unique inclusion-minimal set of odd primes proving the respective cap is
```
3,5,7,11,13,17,19,23.
```
That is, these eight suffice without the rest of the wheels, and omitting any one fails to prove the cap even with all other primes present. In particular a whole-prime check cannot be deleted to provide erasure tolerance.

## Proof by deleting residue classes, rather than summing their capacities

The three lead primes 3,5,7 leave respectively 62,62,58,58 individual candidate sites. In this case testing singles at higher primes leaves the same sets. For each larger prime, and for each board being tested at that prime, every admissible choice leaves one of its presently unoccupied residues unused. Once that residue is fixed, remove all candidate sites in it. Conversely making those removals suffices for that prime and board. Thus the maximum pool is the original candidate count minus the minimum union size of the chosen deletion masks.

For targets of 48 and 44, a single counterexample can be truncated to size 49 or 45. After the required marks are included, such a witness uses at most 57 sites in any of the four models, so primes above 73 cause no additional restriction. Of the larger primes through 73, only 11,13,17,19,23,29,31,37 have a board constraint without a free (empty) deletion mask. The replay checks their subsets and finds that only the five-prime core is inclusion-minimal at deletion threshold 14. For perspective, skipping only one of the five core primes lowers the minimum deletion number as follows:
```
skipped       11  13  17  19  23
A              9  11  12  13  13
B             10  11  12  13  13
joint models  10  11  12  13  13
```
For each of the three lead primes, the replay instead constructs an oversized witness from scratch when that prime is skipped, then verifies it against every remaining wheel. For A it gets pools of sizes 68,58,55, and for B 71,60,55, in skipped-prime order 3,5,7. For the separate-translation and common-translation models the corresponding sizes are respectively (64,55,48) and (65,54,50). Truncation, if necessary, handles all higher primes. Those sizes are witnesses, not claimed optima once the skipped prime is removed.

## An explicitly different budget: count each board–prime check once

Condition on the lead-prime filtering having taken place on *both* boards. Suppose A and B can translate separately and the extra sites must be the same. The optimum for enforcing the common cap of 44 is **eight board–prime checks beyond the lead**. A check at p for A does not count as a check at p for B. There are exactly six smallest certificates:
```
11A 13A 13B 17X 19A 19B 23A 23B
11A 13A 13B 17X 19A 19B 23A 29A
11A 13B     17X 19A 19B 23A 23B 37B
```
Each line has two choices X=A or B. Five individual checks (11A,13B,19A,19B,23A) are indispensable even with all other available board–prime checks. This is stronger than indispensability of a prime as a whole. The proof enumerates only banks meeting the five mandatory primes, eliminating 32 banks of size five, 240 of size six and 800 of size seven. Of 1,560 size-eight banks tested, six succeed. In the shared-translation model the local constraint instead looks at the union of the boards; neither independent board count can replace that test.

## Archive transfers

- [March Petersen/metagraph edge census](https://github.com/eliottcassidy2000/math/blob/a676d2c3bfe0b4ceefc5fb960255125deeecf5aaa/05-knowledge/results/petersen_metagraph_s287.out) compares a count with the named overlap of edges. The same number of prime checks is not the same certificate; here the identities of those checks are determined by the omitted-wheel witnesses.
- [June finite forbidden-H correction](https://github.com/eliottcassidy2000/math/blob/b0d111aeb943133f39867cc11211403a2f17dfdf/00-navigation/SESSION-LOG.md) cautions against extrapolating a finite forbidden list to a global residue ideal. The eight primes are specific to these boards and this target.
- [October native tournament branch-width audit](https://github.com/eliottcassidy2000/math/blob/2489ccd2d9c0ea31028e92a455717bb2991e8790/05-knowledge/results/session43_observers_phase_guards_20261023/audit-branch-width/REVIEW.md) keeps the current boundary residue rather than only branch sizes. In the certificate recursion the corresponding state is the union of the deletion masks, not the sum of their individual sizes.
- The [divisor-core atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/divisor-bank-null-address-core.md) motivated testing core necessity separately from sparse-tail simplification; its Haar argument is not used. [Composite CRT guard progressions](https://github.com/eliottcassidy2000/abstract-structures/blob/2683a1419a6c98647e04b305ac50d052b971aaee/abstract-concepts/gilbreath-strict-span150-crt-composite-guard-budget.md) ask an optimization in the opposite direction: choose origins guaranteeing no interlopers, not certify the maximum over all origins. Neither test gives an unconditional prime run.

## Exact replay

```js
const A=[0,5,8,26,114,125,149,150], B=[0,5,6,29,110,128,149,150], ps=[];
for(let p=3;p<=73;p+=2)if(!ps.some(d=>p%d===0))ps.push(p);
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n;};
const wheel=(a,p)=>{
 const S=new Set(a.map(x=>x%p));
 return Array.from({length:p},(_,i)=>i).filter(x=>!S.has(x));
};
function certify(sets) {
 const T=Array.from({length:149},(_,i)=>i+1)
  .filter(x=>sets.every(a=>!a.includes(x)&&ps.every(p=>wheel([...a,x],p).length)));
 const G=ps.map(p=>[p,sets.map(a=>wheel(a,p).map(r=>T.reduce((b,x,i)=>x%p===r?b|(1n<<BigInt(i)):b,0n))).filter(L=>L.every(Boolean))]).filter(x=>x[1].length);
 const cnt=1<<G.length, d=new Array(cnt), all=cnt-1;
 function yes(mask,cap){
  const L=G.flatMap((x,i)=>mask>>i&1?x[1]:[]).toSorted((a,b)=>a.length-b.length);
  const seen=L.map(()=>new Set());
  function rec(i,u){
   if(i===L.length)return true;
   if(seen[i].has(u))return false;seen[i].add(u);
   if(L.slice(i+1).some(B=>B.every(v=>pop(v|u)>cap)))return false;
   for(const x of L[i])if(pop(x|u)<=cap&&rec(i+1,x|u))return true;
   return false;
  }
  return rec(0,0n);
 }
 for(let i=0;i<cnt;i++)d[i]=yes(i,13);
 if(d[all])throw Error("full not enough");
 const minimal=d.flatMap((v,i)=>!v&&G.every((_,z)=>!(i>>z&1)||d[i^(1<<z)])?[G.filter((_,z)=>i>>z&1).map(g=>g[0])]:[]);
 const margin=G.map(([p],i)=> {let b=14;if(!yes(all^(1<<i),b-1))return [p,b];while(b&&yes(all^(1<<i),b-1))b--;return [p,b]});
 return {size:T.length,minimal,margin,checks:cnt};
}

const W=[3,5,7,11,13,17,19,23], lead=W.slice(0,3), core=W.slice(3);
const T=Array.from({length:149},(_,i)=>i+1).filter(x=>[A,B].every(a=>!a.includes(x)&&lead.every(p=>wheel([...a,x],p).length)));
function fails(L,cap){
 if(L.some(G=>G.includes(0n)))L=L.filter(G=>!G.includes(0n));
 L=L.slice().sort((a,b)=>a.length-b.length);
 const seen=L.map(()=>new Set());
 function rec(i,m){
  if(i===L.length)return true;
  if(seen[i].has(m))return false;seen[i].add(m);
  if(L.slice(i+1).some(G=>G.every(v=>pop(v|m)>cap)))return false;
  return L[i].some(v=>pop(v|m)<=cap&&rec(i+1,v|m));
 }
 return rec(0,0n);
}
const G=core.map(p=>[A,B].map(S=>wheel(S,p).map(r=>T.reduce((m,x,i)=>x%p===r?m|1n<<BigInt(i):m,0n))));
const E=ps.filter(p=>p>7).flatMap(p=>[A,B].map((S,i)=>({p,i,L:wheel(S,p).map(r=>T.reduce((m,x,z)=>x%p===r?m|1n<<BigInt(z):m,0n))}))).filter(e=>e.L.every(Boolean));
const small=[],per=[];
for(let n=5;!small.length&&n<=E.length;n++){
 let tested=0;
 for(let mask=0;mask<(1<<E.length);mask++){
  if(pop(BigInt(mask))!==n)continue;
  const chosen=E.filter((_,i)=>mask>>i&1);
  if(core.some(p=>!chosen.some(x=>x.p===p)))continue;
  tested++;
  if(!fails(chosen.map(x=>x.L),13))small.push(chosen.map(x=>x.p+(x.i?"B":"A")).join(","));
 }
 per.push([n,tested,small.length]);
}
const essential=E.filter(e=>fails(E.filter(x=>x!==e).map(x=>x.L),13)).map(e=>e.p+(e.i?"B":"A"));
const C=[...new Set([...A,...B])];const witnesses= [[A],[B],[A,B],[C]].map(sets=>[3,5,7].map(skip=>{
 const T=Array.from({length:149},(_,i)=>i+1).filter(x=>sets.every(a=>!a.includes(x)&&[3,5,7].every(p=>p===skip||wheel([...a,x],p).length)));
 
 const groups=ps.filter(p=>p!==skip).flatMap(p=>sets.map(a=>wheel(a,p).map(r=>T.reduce((b,x,i)=>x%p===r?b|(1n<<BigInt(i)):b,0n)))).filter(L=>L.every(Boolean)).sort((a,b)=>a.length-b.length);
 let best=1e5,bm=0n; let z=470;
 function rnd(){z=(Math.imul(1664525,z)+1013904223)>>>0;return z;}
 for(let rep=0;rep<90;rep++){
  let Q=groups.map((G,i)=>[G,i<4?i:rnd()]).sort((a,b)=>a[1]-b[1]).map(y=>y[0]),m=0n;
  for(const G of Q){let h=1e6,K=0n;for(const v of G){let w=pop(m|v);if(w<h||w===h&&rnd()%3===0){h=w;K=v;}}m|=K;}
  if(pop(m)<best){best=pop(m);bm=m;}
  if(T.length-best>(sets.length>1||sets[0].length>8?44:48))break;
 }
 const S=T.filter((_,i)=>!((bm>>BigInt(i))&1n));return [skip,S.length,S];
}));
const boards=[[A],[B],[A,B],[[...new Set([...A,...B])]]];
const p0=[3,5,7,11,13,17,19,23];
if(boards.some(sets=>Array.from({length:149},(_,i)=>i+1).some(x=>
 sets.every(a=>!a.includes(x)&&p0.slice(0,3).every(p=>wheel([...a,x],p).length))!==
 sets.every(a=>!a.includes(x)&&ps.every(p=>wheel([...a,x],p).length))
)))throw Error("lead filter");
const out=boards.map(certify);
if(out.some(x=>String(x.minimal)!=="11,13,17,19,23"))throw Error("core");
if(String(per)!=="5,32,0,6,240,0,7,800,0,8,1560,6"||String(essential)!=="11A,13B,19A,19B,23A")throw Error("pair checks");
for(let z=0;z<boards.length;z++)for(const [skip,n,S] of witnesses[z]){
 const limit=z<2?48:44;
 if(n<=limit||boards[z].some(a=>ps.some(p=>p!==skip&&!wheel([...a,...S.slice(0,limit+1)],p).length)))throw Error("lead necessity");
}
console.log(JSON.stringify({out,small,per,essential,witnessSizes:witnesses.map(L=>L.map(x=>x[1]))}));
```
