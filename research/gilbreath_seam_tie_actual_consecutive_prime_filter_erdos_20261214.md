# The seam-tie ledger on actual consecutive primes

**PROVED identity and upper bound; finite actual-prime witnesses.** Transfer the [eight-head seam model](https://github.com/eliottcassidy2000/math/commit/c85d16a837603a8e210c74a2073ae1221d465860) to actual primes by marking a candidate head only if it begins **three consecutive primes with physical gaps 12,12**. This implements the [Atlas distinction between an available mark and one actually used](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-availability-graceful-use-tiling-fibers.md). The inherited wheel cannot read interior primes. Consecutivity deletes every eight- and nine-offset correction in the exact Boolean expansion, although it does not delete eight- and nine-prime corrections if one expands the consecutive events again as plain tuples.

## Blocks and exact identity

Work separately in one phase modulo 3. In half-coordinates x=(p+105)/2, the legal mod-105 head blocks are based at x=31 or 101 mod 105, respectively. The eight candidate local offsets are A=(0,15,21,30,36,45,51,66). These are all candidates above prime 7, since a head and its two successors occupy x,x+6,x+12 mod 105. The 39-unit break between complete blocks rules out either a blocking distance <15 or an untouched seam of length 15 crossing a block boundary. Count the contact spread W as maximum minus minimum untouched seams among selections of maximum size. Distances and labels here describe *selected motif heads*, not a new proof about the prime-3 edge.

A mask S specifies required heads. Put F(S)=⋃_{a∈S}{a,a+6,a+12} and let E_S be the indicator that all of these heads are genuine consecutive triples. If F(S) includes a point strictly between two prescribed successive primes of any head, then E_S is identically zero. The exact identity in each block is
```text
W = E_7 + E_22 + E_26 + E_88 + E_104 + E_224
    − 2 (E_23 + E_90 + E_232).
```
Subscripts are binary masks written in decimal. All six positive terms require seven distinct primes. Each negative term requires ten. In particular the two negative eight-offset terms and two positive nine-offset terms from the wheel are **structurally impossible** as consecutive motifs, not just rare. The replay calculates the local spread for every possible mask, takes its Boolean Möbius transform, and removes exactly the terms with a forced interior prime. Summing local spreads is exact because blocks do not interact. Cropped boundary blocks may likewise be treated as restricted masks.

By the [fixed-tuple Selberg upper bound, Green–Tao (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5), the total spread for complete blocks through physical coordinate X is O(X/(log X)^7), since it is bounded by the six seven-point requirements in each phase. **Conditionally on quantitative Hardy–Littlewood** for these fixed seven-linear-form systems in the corresponding block progressions, the order is sharp: every positive seven-point pattern is locally admissible (the small anchor primes are already screened, and larger primes exceed seven); requiring all unwanted interior positions composite changes its count by O(X/(log X)^8), using the same upper bound on the finitely many augmented tuples. The three ten-point terms are O(X/(log X)^10). No claim of an unconditional asymptotic is made.

## Actual witnesses

For complete blocks through 20,000,000, replay gives (minimum seams, maximum seams, spread, maximum selected heads) of (9,10,1,4808) in the 31 phase and (14,19,5,4791) in the 101 phase. In the 101 phase the block at physical base 827,707 has mask 88: the competing optimum selections have zero and one untouched seam. Its required primes are 827767, 827779, 827791, 827803, 827809, 827821, 827833. The two 12-gaps of each head are checked against the whole prime list, not only against a wheel. Counts use the fixed complete-block convention in the replay.

```js
const A=[0,15,21,30,36,45,51,66], all=[];
const sub=M=>A.filter((_,i)=>M>>i&1);
const union=M=>[...new Set(sub(M).flatMap(a=>[a,a+6,a+12]))].sort((x,y)=>x-y);
for(let M=0;M<256;M++){
 let best=-1,lo=0,hi=0;
 for(let S=M;;S=(S-1)&M){
  const t=sub(S),d=t.slice(1).map((x,i)=>x-t[i]);
  if(d.every(g=>g>=15)){
   const n=d.filter(g=>g===15).length;
   if(t.length>best){ best=t.length;lo=hi=n; }
   else if(t.length===best){lo=Math.min(lo,n);hi=Math.max(hi,n);}
  }
  if(!S)break;
 }
 all.push([lo,hi,hi-lo,best]);
}
const c=all.map(a=>a[2]);for(let i=0;i<8;i++)for(let M=0;M<256;M++)if(M>>i&1)c[M]-=c[M^(1<<i)];
const viable=M=>{const F=union(M);return sub(M).every(a=>F[F.indexOf(a)+1]===a+6&&F[F.indexOf(a)+2]===a+12);};
const support=c.map((v,m)=>[m,v,union(m).length]).filter(([m,v])=>v&&viable(m));
if(JSON.stringify(support)!=='[[7,1,7],[22,1,7],[23,-2,10],[26,1,7],[88,1,7],[90,-2,10],[104,1,7],[224,1,7],[232,-2,10]]')throw Error('support');
const N=20000000,comp=new Uint8Array(N+1),head=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++)if(!comp[p])for(let j=p*p;j<=N;j+=p)comp[j]=1;
let prev=-100,prev2=-100;
for(let p=11;p<=N;p+=2)if(!comp[p]){
 if(p-prev===12&&prev-prev2===12)head[prev2]=1;prev2=prev;prev=p;
}
for(const phase of [31,101]){
 const count=[0,0,0,0];let first;
 for(let x=phase+105;2*x-105+156<=N;x+=105){
  const p=2*x-105;let M=0;for(let j=0;j<8;j++)if(head[p+2*A[j]])M|=1<<j;
  if(all[M][2]&&!first)first=[p,M,union(M).map(a=>p+2*a)];
  for(let j=0;j<4;j++)count[j]+=all[M][j];
 }
 console.log(phase,count,first);
}

```
