# The q=13 composite guard has exact largest prime 89

For the 16 marked offsets (0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304), [Heraclitus's shared guard](https://github.com/eliottcassidy2000/math/blob/9804c666bd7da7c908ff66085b1105b0a1b68720/research/heraclitus-gilbreath-q13-compact-composite-guard-bank.md) used primes through 113, and [Gauss's smaller guard](https://github.com/eliottcassidy2000/math/blob/b40bbbf8858225a7424115f208a8987edcb61d7e/research/gauss-gilbreath-q13-small-explicit-consecutive-template-guard.md) used primes through 109. In the named model of at most one protected residue class per prime, **the smallest possible largest guard prime is 89**. At this cap, every prime through 89 is necessary, so exactly 24 congruences are required at the optimal cap. No claim about minimum cardinality if larger primes are allowed.

A guard (p,r) removes offsets congruent to r mod p, requiring the start to be −r mod p. One solution, listing all 24 pairs, is
```
2:1 3:2 5:2 7:6 11:10 13:9 17:2 19:10 23:16 29:7 31:26 37:4 41:24 43:30 47:15 53:31 59:7 61:46 67:32 71:21 73:2 79:40 83:31 89:18
```
The combined CRT class is start ≡ 17032954325921387893192824325317433 mod 23768741896345550770650537601358310. The representative is already larger than every guard prime, so every nonnegative lift makes every unmarked position strictly composite. The marked forms remain an admissible family: every guard prime misses them by construction, and at other primes a unit slope transports the original admissible residue profile. Infinitely many prime realizations still require Dickson. This is not an observed consecutive-prime run.

## Exact exclusion

Each of 2,3,5,7 has just one useful allowed residue. It can be imposed without narrowing the options at any other prime; in the deletion audit an omitted one is simply not imposed. After all four, 53 offsets remain. For p≤43 enumerate its allowed residue on these holes in index order, memoizing only the set still uncovered and the next prime. An empty choice can be replaced by any allowed class without making a cover worse. For the remaining primes, branch on an uncovered offset with the fewest feasible guards. A guard class must cover it eventually, so branching over those classes is exhaustive without considering permutations of irrelevant guards. A prime is removed after its choice. At either stage a sum of maximum marginal cover sizes gives an upper bound, and in the final branch the candidate class must still meet that capacity after its own prime is removed. These are upper bounds only, not assumptions of independent coverage.

The exact p≤83 run visits 5,694 head nodes and never reaches a feasible tail. At 89 the displayed witness is independently checked against every offset, not accepted on the search score. Delete each of the 24 primes in turn and rerun at cap 89; every deletion fails. The 2,3,5,7 deletions leave 124,88,71,66 holes respectively. This is a concrete instance of [the marked prime-wheel rule](https://github.com/eliottcassidy2000/abstract-structures/blob/9535d53bd0b834601f40ba174f50beb79537859b/abstract-concepts/gilbreath-four-phase-multi-blocker-admissibility.md): each modulus can pay only from one named class, not from the union of all of its locally permitted classes.

## Runnable replay
```js
function proof(preDrop=0,cap=89,drop=0){

const marks=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
const Pr=[...Array(114).keys()].filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(t=>p%t));
const small=[2,3,5,7].filter(p=>p!==preDrop),holes=[...Array(305).keys()].filter(x=>!marks.includes(x)&&small.every(p=>marks.some(y=>y%p===x%p)));
const C=Pr.slice(4).map(p=>{const a=[];for(let r=0;r<p;r++)if(!marks.some(x=>x%p===r)){const H=holes.flatMap((x,i)=>x%p===r?[i]:[]);if(H.length)a.push({p,r,H,mask:H.reduce((m,j)=>m|1n<<BigInt(j),0n)});}return a});
const bc=(m)=>{let c=0;for(;m;m&=m-1n)c++;return c};


const ALL=(1n<<BigInt(holes.length))-1n;
function exact(cap,drop=0){
 const S=C.filter(a=>a[0].p<=43&&a[0].p!==drop).map(a=>a.slice().sort((x,y)=>y.H.length-x.H.length));
 const B=C.filter(a=>a[0].p>43&&a[0].p<=cap&&a[0].p!==drop);
 const bs=B.map(a=>a.filter(x=>x.H.length>=2));
 let leftSeen=0,rightSeen=0,win=null,sl=null,rl=null;
 const BB=new Map(),L=new Set(),R=new Set();
 function md(c,U){let best=0;for(let j=0;j<c.length;j++)best=Math.max(best,bc(c[j].mask&U));return best;}
 function tail(F,U,D){rightSeen++;
   if(!U){rl=D;return true;}
   const ky=F+':'+U.toString(36);if(R.has(ky))return false;
   let c=0,sz=bc(U),ss=[];
   for(let i=0;i<B.length;i++)if(F>>i&1){const m=md(B[i],U);c+=m;ss.push([i,m]);}
   if(c<sz){R.add(ky);return false;}
   let best=null;
   for(let t=U;t;t&=t-1n){
    const x=t&-t,a=[];
    for(const [i,m] of ss)for(const z of B[i])if((z.mask&x)&&c-m+bc(z.mask&U)>=sz)a.push([i,z]);
    if(!a.length){R.add(ky);return false;}
    if(!best||a.length<best.length)best=a;
   }
   best.sort((x,y)=>bc(y[1].mask&U)-bc(x[1].mask&U));
   for(const [i,z] of best)if(tail(F^(1<<i),U&~z.mask,D.concat([[z.p,z.r]])))return true;
   R.add(ky);return false;
 }
 function head(i,U,D){leftSeen++;
  const key=i+':'+U.toString(36);if(L.has(key))return false;
  const n=bc(U);
  let maxTail=B.reduce((k,a)=>k+Math.max(...a.map(z=>z.H.length)),0);let v=maxTail;for(let j=i;j<S.length;j++)v+=md(S[j],U);
  if(v<n){L.add(key);return false;}
  let t=0;for(let j=0;j<B.length;j++)t+=md(B[j],U);
  if(v-maxTail+t<n){L.add(key);return false;}
  if(i===S.length){if(tail((1<<B.length)-1,U,[])){sl=D;return true;}L.add(key);return false;}
  const seenMasks=new Set();
  for(const z of S[i].slice().sort((a,b)=>bc(b.mask&U)-bc(a.mask&U))){const m=z.mask&U;if(seenMasks.has(m))continue;seenMasks.add(m);if(head(i+1,U^m,D.concat([[z.p,z.r]])))return true;}
  L.add(key);return false;
 }
 head(0,ALL,[]);
 return {cap,leftSeen,rightSeen,win:sl&&sl.concat(rl)};
}
return exact(cap,drop);
}
const G=[[2,1],[3,2],[5,2],[7,6],[11,10],[13,9],[17,2],[19,10],[23,16],[29,7],[31,26],[37,4],[41,24],[43,30],[47,15],[53,31],[59,7],[61,46],[67,32],[71,21],[73,2],[79,40],[83,31],[89,18]];
const P=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
for(let x=0;x<=304;x++)if(P.includes(x)===G.some(([p,r])=>x%p===r))throw Error("bad guard");
for(const p of [2,3,5,7])if([...Array(p).keys()].filter(r=>P.every(x=>x%p!==r)).length!==1)throw Error("small prime");
const low=proof(0,83);if(low.win||low.leftSeen!==5694||low.rightSeen)throw Error("lower bound");
if(!proof().win)throw Error("missing witness");
for(const [p] of G)if(proof(p<=7?p:0,89,p>7?p:0).win)throw Error("deletable prime "+p);
let n=0n,Q=1n;
for(const [p,r] of G){const k=BigInt(p);while(n%k!==BigInt((p-r)%p))n+=Q;Q*=k}
if(n!==17032954325921387893192824325317433n||Q!==23768741896345550770650537601358310n)throw Error("CRT");
```
