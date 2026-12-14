# A depth-19 raw-slot decoder cannot finish the large-prime bank first

**Restricted lower bound.** On the original [31-slot Fermat phase bank](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md), any 19-read one-error decoder must ask a small-prime question before the large-prime phase is determined **on at least one truthful transcript**. It must later return to the large prime on that transcript (possibly on a continuation whose replies are truthful). This excludes the large-then-small two-block architecture, even with repeated reads. It does not exclude small-then-large or fully interleaved depth 19. The global raw-slot bracket remains 19–20.

We also obtain exact isolated costs: within a fixed mod-four class, the 315 small-prime labels need **13** local reads and the 16 large-prime labels need **8**, with one wrong reply. And all 31 slots are essential if the bank is used as a fixed batch without replacements: there is a distance-three pair containing each slot in its disagreement set.

## Two different local tests

The CRT strip has four classes. For class c, the small-prime index has 315 possible values and the large-prime index has 16; every pair within that class is legal. Thus all large-prime queries may be simulated for free as truthful if its index is fixed and we use the small-prime-only subproblem. Twelve reads on 315 candidates have total one-error sphere volume 4095, but after the first question the two volumes are 315+11z and 315+11(315−z). One exceeds 2048 for every integer split z. This lower bound holds with repetitions and with arbitrary questions. The replay finds depth-13 trees on all four isolated small-prime classes using the actual bank, without repetitions.

For the large prime, count one-error decision trees separately on each of its four 16-label classes. The recursion records the two bitsets Z and O (unused and spent lie budget). It tries every raw slot at every node, allowing repeats. All four classes reject depth seven and accept depth eight.

The **prefix** test is weaker than decoding. It only asks that after the truthful large-prime prefix, each label still consistent with no lies be the sole remaining label *in its own class*. It imposes no requirement on classes with only spent-lie candidates. A state consists of a mask of slots read at least once, a mask of slots read at least twice, and the recorded truthful bits. Candidates with one disagreement are counted as spent, with multiplicity for a repeated answer. Once a slot has been read twice on a truthful prefix, reading it again cannot eliminate any remaining candidate. The recursion considers only extensions of truthful transcripts; a repeated query has just one such answer. The result is **six impossible, seven possible** in this relaxed prefix game. In particular it is not a worst-case seven-read decoder of the large prime.

## Why one switch fails at nineteen

A truthful branch of a 19-read decoder cannot spend its first seven reads entirely on the large prime. Fix its true large label and hold all large-prime answers truthful in the rest of the game; the 315 small labels of its class are still possible with a lie available, and at most twelve reads remain. Thus a first switch to the small prime must occur by six queries on every truthful branch. If every such switch already separated the true large label from all same-class candidates with at most one mismatch, those switches would solve the relaxed six-query prefix game, which is impossible. At an ambiguous switch, both large labels in that class induce exactly the same allowed small labels, and their later small-prime answers can be identical with no further lies. There must therefore be another large-prime question along the true continuation before decoding. This obstruction uses the actual raw bank, unlike the [arbitrary one-coordinate subset relaxation](https://github.com/eliottcassidy2000/math/blob/3550f81198995facd9707376db3958a098706627/research/fermat_phase_19_product_relaxation_and_raw_slot_obstruction_20261214.md).

Archive draws: [the path-homology seesaw attempt](https://github.com/eliottcassidy2000/math/blob/3ab225f2b051f55b41ed389088c20fb6ae5b6cd7/01-canon/theorems/THM-290-beta1-beta3-seesaw-proof.md) for distinguishing a local link goal from a global one, [live ruler residual formalization](https://github.com/eliottcassidy2000/math/blob/5f57b1b4d53c91bb31218213e41ab905c0d61146/04-computation/lean/TournamentH7/TournamentH7/LRCResidualFromLedger.lean) for preserving the unresolved branch as an explicit obligation, and [metagraph validation controls](https://github.com/eliottcassidy2000/math/blob/bb039f8234f497efcf9a352bacf0580216f84b8a/05-knowledge/results/metagraph_growth_20261020/VALIDATION.md) for keeping constructive witnesses separate from negative finite replay.

## Exact replay

The phase-word generator and no-repeat search are from the original twenty-read proof; the isolated repeated-slot solver and prefix test are added here. Pair witnesses use zero-based order of the CRT list W.

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

function tree(W0,ALL,target, maxNodes=2000000, seed=0){
 const bad=new Set, good=new Map;
 let nodes=0,memo=0,pruned=0,limits=0;
 function key(Z,O,mask,r){return r+":"+mask+":"+Z.join()+":"+O.slice().sort((a,b)=>a-b).join();}
 function go(Z,O,mask,r){
  if(++nodes>maxNodes){limits++;return -2;}
  const n=Z.length+O.length;
  if(n<=1)return 31;
  if(!r||!mask||(r+1)*Z.length+O.length>2**r){pruned++;return -1;}
  if(n<=12){
   const all=[...Z,...O];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
    if(pop((all[i]^all[j])&mask)<1+(i<Z.length)+(j<Z.length)){pruned++;return -1;}
  }
  const tag=n<80?key(Z,O,mask,r):null;
  if(tag&&bad.has(tag)){memo++;return -1;}
  if(tag&&good.has(tag)){memo++;return good.get(tag);}
  const qs=[];
  for(let m=mask;m;m&=m-1){
   const c=31-Math.clz32(m&-m),b=1<<c;let z=0,o=0;
   for(const x of Z)z+=+(!!(x&b));for(const x of O)o+=+(!!(x&b));
   const l=r*(Z.length-z)+z+(O.length-o),h=r*z+(Z.length-z)+o;
   if(Math.max(l,h)>2**(r-1)||!l||!h)continue;
   // The first component is the exact reply bound. Second tries a few deterministic tie orders.
   qs.push([c,Math.max(l,h),seed===1?Math.abs(2*z-Z.length):seed===2?Math.abs(2*o-O.length):c,+(h>l)]);
  }
  qs.sort((a,b)=>a[1]-b[1]||a[2]-b[2]||a[0]-b[0]);
  for(const [c,,,rev] of qs){
   const b=1<<c,a=[[],[]],o=[[],[]];
   for(const x of Z){const i=+(!!(x&b));a[i].push(x);o[i^1].push(x);}
   for(const x of O)o[+(!!(x&b))].push(x);
   const k=go(a[rev],o[rev],mask^b,r-1);
   if(k===-2)return -2;if(k<0)continue;
   const j=go(a[rev^1],o[rev^1],mask^b,r-1);
   if(j===-2)return -2;if(j<0)continue;
   if(tag)good.set(tag,c);return c;
  }
  if(tag)bad.add(tag);return -1;
 }
 const root=go(W0,[],ALL,target);
 return {root,nodes,memo,pruned,bad:bad.size,good:good.size,limits};
}

function prefixRepeat(words,d){
 const n=10,ALL=(1<<n)-1, M=new Map;let state=0;
 function go(seen,twice,yes,left){
  const tag=seen*2**20+twice*2**10+yes;
  if(M.has(tag))return M.get(tag);state++;
  let Z=Array(4).fill(0),O=Array(4).fill(0);
  for(let i=0;i<words.length;i++){
   const t=words[i]^yes,k=pop(t&seen)+pop(t&twice);
   if(k===0)Z[i%4]++;else if(k===1)O[i%4]++;
  }
  if(Z.every((z,i)=>z===0||z+O[i]===1)){M.set(tag,true);return true;}
  if(left)for(let m=ALL^twice;m;m&=m-1){let b=m&-m;
   if(seen&b){if(go(seen,twice|b,yes,left-1)){M.set(tag,true);return true;}}
   else if(go(seen|b,twice,yes,left-1)&&go(seen|b,twice,yes|b,left-1)){M.set(tag,true);return true;}
  }
  M.set(tag,false);return false;
 }
 return [go(0,0,0,d),state];
}

function localB(words,r){
 const n=16,ALL=(1<<n)-1,K=10,B=Array.from({length:K},(_,i)=>words.reduce((x,w,j)=>x|((w>>i&1)<<j),0));
 let nodes=0,M=new Map();
 function go(Z,O,r){
  nodes++;
  const z=pop(Z),o=pop(O);if(z+o<=1)return true;
  if(!r||(r+1)*z+o>2**r)return false;
  const key=r*2**32+Z*2**16+O;if(M.has(key))return M.get(key);
  for(const m of B){const n=ALL^m;if(go(Z&m,(O&m)|(Z&n),r-1)&&go(Z&n,(O&n)|(Z&m),r-1)){M.set(key,true);return true;}}
  M.set(key,false);return false;
 }
 return [go(ALL,0,r),nodes];
}

const Aroots=[],Broots=[];
for(let c=0;c<4;c++){
 const wu=w1.filter((_,i)=>i%4===c),wv=w2.filter((_,i)=>i%4===c);
 const a=tree(wu,(1<<A.length)-1,13,50000);
 if(a.root<0||a.limits)throw Error("A factor "+c);
 Aroots.push(a.root);
 const bs=[localB(wv,7),localB(wv,8)];
 if(bs[0][0]||!bs[1][0])throw Error("B factor "+c);
 Broots.push(bs);
}
const pre=[prefixRepeat(w2,6),prefixRepeat(w2,7)];
if(JSON.stringify(pre)!=="[[false,29464],[true,5529]]")throw Error("prefix");
const wordPairs=[[416,8928],[144,16976],[624,8176],[1152,6848],[626,1004],[480,15776],[800,12448],[624,8176],[1040,20112],[416,8928],[672,11808],[1120,9696],[800,12448],[480,15776],[480,15776],[193,17457],[144,16976],[912,10960],[193,17457],[1024,15232],[144,16976],[1,13],[1,3],[0,1],[1,5],[11,13],[0,1],[0,1],[1,3],[2,13],[1,3]];
for(let c=0;c<31;c++){
 const [i,j]=wordPairs[c],delta=W[i]^W[j];
 if(pop(delta)!==3||!(delta>>c&1))throw Error("puncture "+c);
}
console.log({Aroots,Broots,pre,fixedSlotsEssential:wordPairs.length});

```
