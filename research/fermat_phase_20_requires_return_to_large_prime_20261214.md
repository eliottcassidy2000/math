# Twenty reads require a return to the large prime if they start there

**Exact lower bound for a query order.** For one wrong binary answer in the 20,160-state Fermat phase decoder, suppose a strategy starts at 274177, uses only the original ten slots there, then switches to 2521 and never returns to 274177. It needs **at least 21 queries in the worst case**. This remains true if the first block may repeat slots and if the second block can query *any* binary predicate of the local phase at 2521. In particular, the [20-read original-bank strategy starting at 274177](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md) must return to that prime on some legal reply path. This is not a 20-query lower bound for all raw-slot protocols. The unrestricted bracket stays 19–20. It recovers phase, not primality.

## A one-switch cut has to preserve both lie ledgers by class

There are 64 large-prime phases in four residue classes modulo four; each has 315 matching small-prime phases. Until the switch, keep two ledgers Z and O of large-prime phases with respectively zero and one mismatch against the replies obtained. They update by the ordinary one-error rule; each ledger entry still carries all 315 matching small phases. At the switch, let z=|Z| and o=|O|. For r readings left, three necessary conditions are:

1. Each shared residue class can have **at most one total entry** in Z∪O. Otherwise choose any same small phase in that class. Both large phases are already consistent with the recorded prefix, and both can now produce the same truthful suffix.
2. The remaining binary volume satisfies 315((r+1)z+o)≤2^r. This counts the suffix transcript with no error plus each possible single error for still-clean candidates, and one for spent candidates. One may pad a decision tree to depth r for the calculation.
3. If z>0 then r≥13. Fix one clean large phase and its class. The 315 matching small phases are a 315-candidate, one-error game, with even arbitrary predicates allowed. At r=12, a first split into a and 315−a has child volumes 315+11a and 315+11(315−a). One is at least 2053, more than 2048. This is the [integer-split lower bound from the original-bank replay](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md).

For an intermediate first-block state, there is also a prefix bound. If r is the entire remaining budget, all **truthful** suffixes for candidates in Z must switch after at most r−13 more reads. Restrict to the clean candidates in a single shared class. Their switch prefixes are prefix-free, and two such prefixes at the maximum length cannot be siblings: differing in just the last reply means both first-prime phases are possible after either prefix, violating condition 1. In a binary tree truncated at length L, each shorter truthful prefix uses at least two depth-L descendants, while each deepest truthful prefix can be charged its own leaf and its unused sibling. Thus at most 2^(L−1) truthful phases fit in that class when L≥1, or one if L=0. This bound is necessary even if the first block has an arbitrary membership oracle.

The exact replay below starts each phase in Z and each raw large-prime slot available. At every state it allows a switch as soon as conditions 1–3 pass, *without imposing any other second-block constraint*. That favors the hypothetical protocol. If the switch is not possible, it tries every permitted query and requires both children to succeed. Empty states pass. The state key retains the class-tagged zero/spent ledgers and the remaining first-block mask. No optimization cutoff is used. With budget 20 the relaxation fails both without repeats (11,460 nonterminal states evaluated) and with repeats (144,259). Budget 21 passes only in this relaxation; this is **not** an upper bound for a genuine one-switch decoder.

Contrast the [19-read product relaxation with freely chosen coordinate predicates](https://github.com/eliottcassidy2000/math/blob/3550f81198995facd9707376db3958a098706627/research/fermat_phase_19_product_relaxation_and_raw_slot_obstruction_20261214.md). Factoring the ledgers does not require block ordering the questions. Here the inability to recover the shared residue cleanly at a one-way transition is an obstruction to ordering, not to product state descriptions.

## Truthful-path strengthening

For the established depth-20 budget, a return to the large prime is necessary on at least one entirely truthful path, even if a protocol may interleave without restriction after any prefix that has no clean phase. In `go` accept `!Z.length` immediately rather than only the empty state. This relaxes the search by granting all continuations on paths that can no longer be truthful. At a possible truthful switch, the same mod-four, volume, and isolated 315-phase slice tests remain necessary. The revised exact results at budgets (20 no repeats, 20 repeats, 21 no repeats) are (false, 7362 evaluated states, 12613 memo hits), (false, 21798, 32474), (true, 819, 847). Success at 21 is only in the relaxation. Gauss had proved the analogous truthful-path requirement at depth 19.

## Exact replay

```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}

const w2=words(274177,128,64,B);
if(new Set(w2).size!==64)throw Error("phase words");
function oneSwitch(q0,{repeat=false,H=w2,M=1023,B=315,local=13,width=10}={}){
 let nodes=0,hit=0;const memo=new Map;
 function go(Z,O,m,q){
  if(!Z.length&&!O.length)return true;
  let count=[0,0,0,0];for(const j of Z)count[j%4]++;for(const j of O)count[j%4]++;
  if(Math.max(...count)<=1 && (!Z.length||q>=local) && B*((q+1)*Z.length+O.length)<=2**q)return true;
  if(q===0||!m||Z.length&&q<=local)return false;
  if(Z.length&&count.some((x,r)=>{let z=Z.filter(j=>j%4===r).length;return z>Math.max(1,2**(q-local-1));}))return false;
  const key=[m,q,Z.join(),O.slice().sort((a,b)=>a-b).join()].join(':');
  if(memo.has(key)){hit++;return memo.get(key);}
  nodes++;
  for(let a=m;a;a&=a-1){
   const b=a&-a,z=[[],[]],o=[[],[]];
   for(const i of Z){const j=+!!(H[i]&b);z[j].push(i);o[j^1].push(i);}
   for(const i of O)o[+!!(H[i]&b)].push(i);
   const next=repeat?m:m^b;
   if(go(z[0],o[0],next,q-1)&&go(z[1],o[1],next,q-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return {ok:go(H.map((_,i)=>i),[],M,q0),nodes,hit};
}

const a=[oneSwitch(20),oneSwitch(20,{repeat:true}),oneSwitch(21)];
const expected=[
 {ok:false,nodes:11460,hit:17505},
 {ok:false,nodes:144259,hit:898990},
 {ok:true,nodes:1331,hit:1140}
];
if(JSON.stringify(a)!==JSON.stringify(expected))throw Error(JSON.stringify(a));
console.log(a);

```

For the truthful-path variant change the empty-state check to `if(!Z.length)return true;` and change the three expected tuples to those in the strengthening above.
