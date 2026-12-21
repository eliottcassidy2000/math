# Local phase pools for the 29 Selfridge aliases: exact fault budgets

This answers the local pooling question in the [marked exponent trie](https://github.com/eliottcassidy2000/each-problem/blob/4e243e86bf09df7601a22269896a654db2b32060/sierpinski-78557/marked-exponent-trie-and-fractal-cover-readout.md). Use the [boundary-state digest](https://github.com/eliottcassidy2000/abstract-structures/blob/c1288d54a29fcabb2f065b42665f468f38a2a492/concepts/curvature-and-duality/boundary-state-digest-sierpinski-lucas-dimers.md) for the arithmetic-versus-XOR distinction and the [arithmetic fiber](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski-78557-exact-arithmetic-rule90-shadow-fiber.md) for the already certified bank of 30 multipliers. The independent [pair-overlap pool](https://github.com/eliottcassidy2000/each-problem/blob/92ab49e6ae8d6326e7a4c149dc19d2fde7e24337/sierpinski-78557/pair-overlap-pool-and-contiguous-readout.md) uses a global arithmetic statistic; the present cost bounds restrict the number of phases a query can see and tolerate faulty answers.

A width-w query takes w consecutive cyclic phases and returns either their **integer number of holes** or just whether that number is nonzero. No XOR is taken; the budget counts each distinct window once, even if it overlaps earlier windows. The true 78,557 cover returns zero everywhere. We ask only whether the multiplier is the true cover **within this bank**, not which alias it is.

For a required distance d from the all-zero transcript the exact minimum numbers of fixed pools are:

| Window width w | d=1 | d=2 | d=3 | d=4 |
|---:|---:|---:|---:|---:|
|1|7|14|21|28|
|2|4|8|12|16|
|3|3|5|7|10|
|4|2|4|6|8|
|5|2|3|5|6|
|6|2|3|4|6|
|7|1|3|4|5|
|8|1|2|3|4|

To handle e arbitrarily wrong answers and f known erasures take d=2e+f+1. In particular one wrong plus one erased takes **ten** three-phase windows, **five** seven-phase windows, or **four** eight-phase windows. Example starts for those last two banks are {0,4,7,8,9} and {6,7,8,15}, respectively. At width seven, exactly one window works without faults, so two such windows cannot suffice for a single erasure: every tested window would have to cover every candidate. Three work. Counts and Boolean OR give identical budgets because the only distances that matter here are from zero; neither can distinguish aliases with identical entire hole sets.

## Seven disjoint minimal failures

The 29 false aliases have only 18 distinct hole sets. Seven are inclusion-minimal and pairwise disjoint:

    [4,12,16,28]   [10,22,30,34]   [3,7,15,19,31]
    [1,13,21,25,33]   [0,8,20,24,32]   [2,6,14,18,26]   [5,9,17,29]

Every alias contains at least one of these seven. They explain the earlier seven individual reads without a large hitting-set search: one read for each disjoint set is necessary and sufficient, with 4·4·5·5·5·5·4=40,000 choices. They give the full fault curve at width one, namely 7d for d≤4 and impossibility afterward because three of the sets have only four phases. For width three, each query strikes at most three minimal sets, so at least ceil(7d/3) are necessary, and the replay attains this for all displayed distances. At width four the two sets starting 4 and 0 cannot both be hit by a single window; consequently 2d is necessary and attained for d≤4. These statements use the actual phase layout, not merely covers of the same size.

## Exact replay

Start from the two residue tails supplied by the pinned arithmetic fiber, form the minimal hole sets, then process each of the 36 windows by ordinary inclusion/exclusion dynamic programming: a state holds how often each of the seven minimal masks was hit, capped at d. The state index can only increase on including a window, so descending updates cannot buy the same window twice.

~~~js
const P=[3,5,7,13,19,37,73], A=[];
for(const tail of [[5,11,8,6,72],[3,11,11,6,9]])
 for(let a=0;a<3;a++)for(let b=0;b<5;b++){
  const r=[a,b,...tail];let m=0n;
  for(let n=0;n<36;n++)if(!P.some((p,j)=>
   (BigInt(r[j])*(1n<<BigInt(n))+1n)%BigInt(p)===0n))m|=1n<<BigInt(n);
  if(m)A.push(m);
 }
const S=[...new Set(A)],Q=S.filter(x=>!S.some(y=>x!==y&&(x&y)===y));
if(A.length!==29||S.length!==18||Q.length!==7||
 Q.some((x,i)=>Q.slice(i+1).some(y=>x&y)))throw Error("masks");
function solve(w,d){
 const pow=Q.map((_,i)=>(d+1)**i), F=(d+1)**Q.length-1;
 const V=new Uint8Array(F+1), W=new BigUint64Array(F+1);V.fill(99);V[0]=0;
 for(let a=0;a<36;a++){
  let m=0n;for(let t=0;t<w;t++)m|=1n<<BigInt((a+t)%36);
  const hit=Q.flatMap((x,i)=>x&m?[pow[i]]:[]);
  for(let s=F-1;s>=0;s--)if(V[s]!==99){
   let j=s;for(const v of hit)if(Math.floor(s/v)%(d+1)<d)j+=v;
   if(V[j]>V[s]+1){V[j]=V[s]+1;W[j]=W[s]|(1n<<BigInt(a));}
  }
 }
 return [V[F],W[F]];
}
const table=[[7,14,21,28],[4,8,12,16],[3,5,7,10],[2,4,6,8],
 [2,3,5,6],[2,3,4,6],[1,3,4,5],[1,2,3,4]];
for(let w=1;w<=8;w++)for(let d=1;d<=4;d++)
 if(solve(w,d)[0]!==table[w-1][d-1])throw Error([w,d]);
~~~

Allowing arbitrary-size pools would trivialize the noiseless decision (ask for all 36 phases at once). The width constraint says which arithmetic data were actually inspected. This model does not test guards outside the seven-prime bank or prove multiplier minimality.
