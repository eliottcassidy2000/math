# The complete global read/robustness curve for five-row upper thresholds

For the [finite five-row panel](https://github.com/eliottcassidy2000/math/blob/560fd20b2cbc148504224d8aed13b68c3a2d0ff2/research/gilbreath-five-row-threshold-absolute-ceiling.md), permit all 8192 physical upper-threshold addresses, each read once. The least bank size for separation distance d is

    0                    d=0
    d                    1≤d≤1069
    1071                 d=1070
    2d−1070              1071≤d≤1112
    impossible           d>1112.

In particular, this is not simply the deletion curve with all of the previous compulsory block held in place. In the final segment every extra unit of robustness costs two new read slots. It applies to distance d=2t+e+1 against t wrong bits and e flagged erasures with the baseline rows exact. The table imposes no deadline other than the panel end.

## Two adversarial tapes give the tradeoff

Put C=[45,1114], E=[3,44], and let L be all addresses ≥1115. The bad tape matching the first two gaps and the entire late suffix disagrees exactly on C∪E. A different bad tape matching the first 44 gaps can disagree only on C∪L. Hence a bank achieving d must have at least d selected positions in each of those overlapping sets, giving size ≥2d−|C|=2d−1070. Banks reaching equality must use every one of the 1,070 shared addresses, none outside the union, and for d=1070+r must use exactly r from each of E and L.

For d≤1069 take any d individually successful cuts; every minimum bank in this range must consist only of such cuts. For d=1070, there are only 1069 individually successful cuts, so d reads are impossible; adding the paired reads 44 and 204 to the successful set achieves d with 1071 reads. For d=1070+r with 1≤r≤42, a construction is all of C, the r strongest early addresses (ending at 44), and any r addresses in [1115,1156]. The sharper classification below verifies their distance.

## Every optimum for distance 1071 through 1112

Take all of C, a set T of r addresses from E, and a set S of r late addresses. Use the [eligible address list and fiber profiles](https://github.com/eliottcassidy2000/math/blob/83f9c9a5bc3ba03dcfccd835d8ee681c230407d1/research/gilbreath-all-minimum-threshold-banks-partition-matroid.md). Partition S into the far tail at ≥1791, the four holes {1253,1671,1677,1683}, and the remaining 672 safe addresses. The bank is optimal exactly when every address of S is eligible and

    max(number of selected tail addresses, 1 if any hole selected, else 0)
    ≤ number of selected early addresses ≥29.

Eligibility is compulsory: for any ineligible selected coordinate a bad tape matching the first 44 can agree there and obtain at most 1070+r−1 disagreements. For the displayed inequality, a bad tape with J between 3 and 28 (J is true-prefix length truncated at 44) fails all of C and all selected early addresses ≥29. Its only possible late agreements are on the tail or at one hole, never both. Conversely, a tape matching the first 28 and passing every eligible tail address exists, as does one passing any given individual hole. Each of those tapes passes all selected early addresses ≤28. They witness necessity if the displayed inequality fails. If J≥29, a bad tape fails all of C and all eligible extras. If J≤2 it fails all r selected early addresses; it either fails all of C or passes 204 and fails every eligible extra. The latter case contributes at least 1069+2r≥1070+r. These cases prove sufficiency and necessity.

At r=42, all early addresses are forced and exactly 16 are ≥29, recovering the previous partition-matroid ceiling result. For any r, an explicit count of optimal banks is
`Σ_a binom(16,a) binom(26,r−a) B(r,a)`,
where `B(r,0)=binom(672,r)` and for a≥1
`B(r,a)=Σ_{k=0}^{a} binom(990,k) binom(676,r−k)`.
Out-of-range binomial coefficients are zero.

## The one-deletion boundary: exactly 47,219,269 banks

If distance 1070 is attained with 1071 reads, the two witnesses force at least 1069 from C. There are two cases:

- Use all of C and one supplement. A supplement must disagree with every bad tape that passes cut 204. Every cut in E works, neither 1 nor 2 works, and the exact late supplement set is [1115,3161]∪[3163,3338]∪[3340,3383], which has 2267 addresses.
- Omit one arbitrary address from C, then take one from E and one eligible late cut. These two must separate jointly: an early read ≥29 pairs with any of the 1666 eligible late ones, and a read ≤28 pairs exactly with the 672 safe ones. For the latter claim, if a bad tape passes 204, both additions disagree and compensate even if 204 was not the omitted coordinate. Otherwise the shared remaining block supplies 1069 disagreements and the pair must supply one. The J=28 hole and tail witnesses exclude all disallowed pairs.

Thus the count is `42+2267+1070*(16*1666+26*672)=47219269`. The new supplement set is not the old eligible list: the first conditions on agreeing at 204, the second on a full matching prefix through 44.

### Replay of the only new conditional scan

Use the existing positive-gap and five-color automaton. Initialize with all bad cut-91 shallow states and enforce agreement at cut 204. The two prefix tests initialize with their indicated prefixes instead. Running-sum dominance and backward full-suffix filtering give the exact minima.

~~~js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function early(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),pref[j]]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const cost=c+u;if(!Q.has(r)||Q.get(r)>cost)Q.set(r,cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





function marks(seed,gates=new Set()) {
 let P=new Map(seed), snap=[];
 function cache(n){snap[n]=[Float64Array.from(P.keys()),Int32Array.from(P.values())];}
 cache(cut);
 for(let n=cut+1;n<=N;n++){const Q=new Map();for(const [a,c] of P)arcs(a,n,(b,u)=>{const v=c+u;if((!gates.has(n)||v<=pref[n])&&v<(Q.get(b)??Infinity))Q.set(b,v);});P=Q;cache(n);}
 const m=[];let back=new Set(P.keys());
 for(let n=N;n>=cut;n--){const [A,V]=snap[n];let best=Infinity;for(let i=0;i<A.length;i++)if(back.has(A[i]))best=Math.min(best,V[i]);m[n]=2*(best-pref[n]);if(n===cut)break;const Q=new Set();for(const a of snap[n-1][0])arcs(a,n,b=>{if(back.has(b))Q.add(a);});back=Q;}
 return m;
}
function intervals(I){const o=[];for(const x of I){const p=o.at(-1);if(p&&x===p[1]+1)p[1]=x;else o.push([x,x]);}return o;}

const a=marks(early(0).P,new Set([204]));
const x=Array.from({length:N-1114},(_,i)=>1115+i).filter(n=>a[n]>0);
const small=[1,2].map(j=>marks(early(j).P,new Set([204]))[204]);
if(JSON.stringify(intervals(x))!=="[[1115,3161],[3163,3338],[3340,3383]]"||
   x.length!==2267||small.join()!=="0,0")throw Error("conditional supplementary census");
console.log(JSON.stringify({ranges:intervals(x),prefixMargins:small,count:42+x.length+1070*(16*1666+26*672)}));
~~~

Archive lenses: [marked scale calibration](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c430f6eb6aa0a5f48ad1662c213a9e8049c51e67/sources/project04-coherent-tower-finite-precision-scale-calibration.md) suggests changing the conditioning mark before testing a residual family; [tournament path rows](https://github.com/eliottcassidy2000/math/commit/6d65d97821f7ddb5db7af8a7a290b295cbd0e5bd) separate local profiles hidden by global counts; [the 8–9 square-sum clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) suggests distinguishing calendars with coincident aggregate counts but different named endpoint lifts. This is finite observed data, not a proof of the infinite Gilbreath conjecture.
