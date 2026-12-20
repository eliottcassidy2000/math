# One silent wrong prime or gap report requires nine adaptive attempts

**FINITE-EXACT.** Keep the ten baseline wheel tests trusted and use the first 2,097,152 half-gaps with the standard coarse bands and parities. The added instruments are prime tests through 1409 or named raw half-gap reports (no interval sums). For centered certification, the strategy must accept the true tape even with one wrong answer and reject every tape with a wrong row 161 even with one wrong answer. Other correct-row tapes need not be accepted. The sharp adaptive budget is **nine attempts without rereads**. The lower bound even allows rereads. Compare [eleven fixed reports](https://github.com/eliottcassidy2000/math/blob/880af7c4231007b812f9ceb36cd60bc522d5c890/research/lagrange-gilbreath-two-million-silent-error-exact-budget.md), or [five adaptive interval bits](https://github.com/eliottcassidy2000/math/blob/896215629426a8245faacbcda856f52a9290a76f/research/erdos-gilbreath-row161-five-adaptive-noisy-intervals.md) if that different instrument is available.

Use [the six exact minimal clauses](https://github.com/eliottcassidy2000/math/blob/fd38b83f55fca6126142ea6edaa78c42750908a8/research/nemenyi-gilbreath-two-million-mixed-prime-gap-frontier.md). A transcript that matches the reference at two instruments in every clause cannot come from a bad tape with only one lie.

## Strategy

Negative labels mean added prime tests, positive labels mean named gaps. With no discrepancies ask the seven instruments
`[-11,-151,1094423,-61,1319944,1319942,1319932]`.
They double-hit every clause. If any of the last six reports is the first mismatch, replace that instrument by respectively
`[1094424,1094424,1319945,1319945,1319943,1319935]`
and finish the list. If 11 reports a mismatch, instead ask
`[-151,1094423,-61,1319944,1319942,1319943,-17,1319932]`.
Each replacement branch restores a double hit on all six clauses if the other answers match. A second mismatch rejects immediately. There are never more than nine attempts, and no repeat along a branch.

## Lower bound: benign 11-only switches prevent an eight-attempt strategy

Four minimal bad tapes (clauses 1, 2, 3 and 5) have disjoint disagreement supports after removing the test at 11. If 11 is never queried on the all-reference transcript, an eight-attempt strategy must ask twice in each of these four supports, or a bad tape can mimic that transcript with at most one lie. Flip the final reference answer to the corresponding witness answer. The true tape with one lie still produces this new transcript, but so does the corresponding bad tape with its one lie on the earlier report from its support. The transcript cannot decide.

If the honest transcript does query 11, instead make its first answer a mismatch, keeping all other answers on the true tape honest. Consider each of the four bad tapes separately. If its true answer at 11 is a match, add an unseen *11-only switch*: an equal-span adjacent pair edit in an early gap block, preserving all baseline tests and rejecting only 11 among primes through 1409. It does not change the bad row-161 cell since that cell's entire ancestor cone is much later. At most seven other raw attempts could touch early pairs and there are at least eight pairwise disjoint such switches. Thus one is invisible to every raw attempt on the branch, and all queries at 11 now have the witness answer. To prevent each bad witness from mimicking the transcript, the other queries must hit that witness's non-11 support twice. These four supports are disjoint, so at least eight reports in addition to the first test at 11 are required.

## Arithmetic and branch replay

The early switch moves only the intermediate candidate prime by (2d). The later witness remains untouched. The script checks the swaps, the prime factors within the cap, the support disjointness, and every strategy branch. Take the first eight returned switches.

```js

function shims(){
const e=150000,N=4000000,U=new Uint8Array(N),P=[];
for(let p=2;p<N;p++)if(!U[p]){P.push(p);for(let j=p*p;j<N;j+=p)U[j]=1;}
const qs=P.filter(p=>p<=1409), ans=[];
let valid=(a,b)=>a===b||a>=3&&b>=3&&a%2===b%2&&Math.floor((a-3)/4)===Math.floor((b-3)/4);
for(let i=100;i<e&&ans.length<17;i++){
 let a=(P[i+2]-P[i+1])/2,b=(P[i+3]-P[i+2])/2;
 for(let d of [-2,2]){
  if(!valid(a,a+d)||!valid(b,b-d))continue;
  let q=P[i+2]+2*d;
  const f=qs.filter(p=>q%p===0);
  if(f.length===1&&f[0]===11){
   ans.push([i,d,P[i+2],q]);
   i+=2;break;
  }
 }
}
return ans;
}
const z=shims();
if(z.length<8||z.at(-1)[0]+1>=1094274||
   z.some(([i],k)=>k&&i<=z[k-1][0]+1))throw Error("switches");
const C=[[1094423,1094424,-151],[1319944,1319945,-61],[1319942,1319943,-11],[1319942,1319945,-11,-23,-61],[1319932,1319935,-11,-17,-53,-521],[1319942,1319946,-11,-23,-31,-53,-61,-409]];
let J=[0,1,2,4].flatMap(i=>C[i].filter(x=>x!==-11));
if(J.length!==new Set(J).size)throw Error("supports");
const H=[-11,-151,1094423,-61,1319944,1319942,1319932];
const B=[-151,1094423,-61,1319944,1319942,1319943,-17,1319932];
const P=[null,1094424,1094424,1319945,1319945,1319943,1319935];
function chk(S){if(S.length!==new Set(S).size||!C.every(c=>c.filter(x=>S.includes(x)).length>=2))throw Error("branch");}
chk(H);chk(B);
for(let i=1;i<H.length;i++)chk(H.filter((_,j)=>j!==i).concat(P[i]));
```

This pinpoints why retaining only the minimal disagreement supports is not obviously enough for a noisy *adaptive* lower bound. Supersets that add a single shared test response can become relevant after that response is corrupted. The ordinary and fixed-distance models discard such supersets safely; the adaptive argument needs actual wheel-compatible realizers.
