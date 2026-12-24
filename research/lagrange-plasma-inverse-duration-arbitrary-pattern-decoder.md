# Exact decoder for all finite offset patterns in the sharp-duration clock

Neither the [cube recursion](https://github.com/eliottcassidy2000/each-problem/commit/8bd4b4206d18170d97403c74ac7cebf08535e486) nor [unbounded minimal obstructions](https://github.com/eliottcassidy2000/math/commit/0e3c90afc91ba58a24bee3f7dd0d999c1d27780b) decides arbitrary translation patterns. An exact decision and density algorithm nevertheless exists. It follows **one** continuing mixed branch, not an exponential lane-assignment search.

Normalize exponents by the base's sign multiplier. Use lane C_j=a_j mod L_j, L_j=3^(2j+8), centered valuation v_j=2j+2, center a_*. Write S_J=union of lanes depth≥J. If the actual, unnormalized pattern's offsets disagree mod the sign multiplier, reject. Otherwise translate offsets to a common residue, divide, and multiply the returned normalized shift density by 1/c.

## Free call

Given a nonempty set of offsets X and lower depth J, solve t+X⊂S_J. A singleton gives exactly a translated tail of lanes (density 9/(8L_J)). Otherwise compute the minimum ternary valuation v of any difference, using differences from just one offset.

1. Emit all same-lane solutions: for j≥J with 2j+8≤v, emit t≡a_j−x_0 mod L_j. These disjoint contributions give a finite geometric sum in density.
2. If a mixed solution exists, its minimum depth j must satisfy v=2j+2. There is only one such j. Modulo 3^(v+1) there must be exactly two offset residues. Their difference and the leading trit of a_j−a_* identify the shallow residue uniquely. All its points must hit C_j. If their differences are not divisible by L_j, reject the mixed branch. Otherwise their common residue fixes t mod L_j. Pass the other offsets to the locked call.

The minimum-valuation claim follows because every cross from the shallowest lane to a deeper lane has valuation v_j, and all pairs inside the shallow lane or entirely deeper have strictly higher valuation.

## Locked call

Given t≡t_0 mod L_j and offsets known to require depths >j, evaluate their target residues mod L_j. There are exactly three possibilities: lane j+1, lane j+2, or the entire tail ≥j+3 (center residue mod L_j). Anything else rejects. The two named lanes, if present, give exact higher-precision congruences, not branches. Check these and retain the congruence of largest modulus. Remove the assigned points and repeat. If no offset was assigned and the tail is nonempty, recurse freely on that tail with minimum depth j+3: every solution of the free call automatically satisfies the older congruence, because every remaining target must be at the center residue mod L_j. If no offsets remain, emit the locked congruence.

Each active round either finishes, peels at least one offset, or transfers to a free call that finishes or peels. Thus there are O(|X|) rounds and O(|X|²) offset scans; the geometric same-lane emissions can be stored as ranges. Besides the lane values one needs only integer valuations and nested-modulus congruence tests. Outputs are disjoint since different terminal descriptions differ in at least one hit depth. The Haar mass is exactly the sum; natural shift densities agree by the shrinking one-residue envelope of any deep tail.

On the previous four-point obstruction, all shifts fail. Deleting in order the entries of (0,6435,−33566202,−79329177) yields exactly one cylinder in each case: residues 3973 mod 3^8, 115844863 mod 3^18, 82272226 mod 3^18, and 36509251 mod 3^16. So the proper patches can have very different masses despite all being feasible.

## Replay

JavaScript BigInt for base 7 (the decoder only needs a(j) and the corresponding center residue). Compares 1,031 three-lane patterns with cyclic enumeration and checks the full four-point obstruction and all four deletions. A finite cap is solely for the replay, not for the algorithm.
```js
const mod=(x,m)=>(x%m+m)%m,L=j=>3n**BigInt(8+2*j);
function v3(x){let k=0;while(x%3n===0n){x/=3n;k++;}return k;}
function pow(a,n,m){let r=1n;while(n){if(n&1n)r=r*a%m;n>>=1n;a=a*a%m;}return r;}
const aCache=new Map(),sCache=new Map();
function root(h,valid){let e=0n,m=1n;for(let i=2;i<=h+1;i++){const n=3n*m*3n;let t;for(let k=0n;k<3n;k++)if(valid(e+k*m,n)){if(t!==undefined)throw Error("not unique");t=e+k*m;}if(t===undefined)throw Error("no");e=t;m*=3n;}return e;}
function a(k){if(!aCache.has(k))aCache.set(k,root(2*k+8,(e,m)=>mod(pow(2n,BigInt(5*k+3),m)*(736n*pow(7n,e,m)-67n)+13n*3n**BigInt(2*k+3),m)===0n));return aCache.get(k);}
function s(k){if(!sCache.has(k))sCache.set(k,root(2*k+8,(e,m)=>mod(736n*pow(7n,e,m)-67n,m)===0n));return sCache.get(k);}
function solve(offsets,cap=Infinity){
  const X=[...new Set(offsets.map(BigInt))];
  if(!X.length)throw Error("empty pattern");
  const hits=[]; let tail=null;
  function emit(t,j){hits.push([mod(t,L(j)),j]);}
  function free(X,J){
    if(J>cap)return;
    if(X.length===1){
      if(cap===Infinity)tail=[X[0],J];
      else for(let j=J;j<=cap;j++)emit(a(j)-X[0],j);
      return;
    }
    let v=Math.min(...X.slice(1).map(x=>v3(x-X[0])));
    for(let j=J;j<=Math.min(cap,Math.floor((v-8)/2));j++)emit(a(j)-X[0],j);
    if(v<2||v%2)return;
    const j=(v-2)/2;if(j<J||j>cap)return;
    const p=3n**BigInt(v+1),ls=[];
    for(const x of X){const r=mod(x,p);if(!ls.includes(r))ls.push(r);if(ls.length===3)return;}
    if(ls.length!==2)throw Error("bad split");
    const q=mod(a(j)-s(j),p), shallow=mod(ls[0]-ls[1],p)===q?ls[0]:ls[1];
    const top=X.filter(x=>mod(x,p)===shallow),Y=X.filter(x=>mod(x,p)!==shallow);
    const t=a(j)-top[0];if(top.some(x=>mod(t+x-a(j),L(j))))return;
    locked(Y,j,t);
  }
  function locked(X,j,t){
    if(!X.length){emit(t,j);return;}
    const m=L(j),Y=[];let b=j,u=t;
    for(const x of X){
      const r=mod(t+x,m);
      if(r===s(j)){Y.push(x);continue;}
      const k=r===mod(a(j+1),m)?j+1:r===mod(a(j+2),m)?j+2:null;
      if(k===null||k>cap)return;
      const w=a(k)-x,J=Math.min(k,b);
      if(mod(w-u,L(J)))return;
      if(k>b){b=k;u=w;}
    }
    if(b===j)free(Y,j+3);else locked(Y,b,u);
  }
  free(X,0);return {hits,tail};
}
const verify=(m,cap,offsets,phases)=>{
  const {hits}=solve(offsets,cap);
  let count=0n;
  for (const t of phases) if(offsets.every(x=>phases.has(mod(t+BigInt(x-offsets[0]),m)))) count++;
  let out=hits.reduce((s,[t,j])=>s+m/L(j),0n);
  if(count!==out)throw Error(JSON.stringify(offsets)+" "+count+"/"+out);
};
const cap=2,m=L(cap),phases=new Set();
for(let j=0;j<=cap;j++)for(let t=a(j);t<m;t+=L(j))phases.add(t);
const ex=[0,6435,-33566202,-79329177];const tested=[ex,...ex.map((_,i)=>ex.filter((_,j)=>j!==i)),[0,14535,486846],[0,-14535,-486846]];
for(const o of tested)verify(m,cap,o,phases);
const full=solve(ex);if(full.hits.length||full.tail)throw Error("full");
for(let i=0;i<ex.length;i++){const d=solve(ex.filter((_,j)=>i!==j));if(!d.hits.length&&!d.tail)throw Error("deletion");}
let seed=17;const rand=n=>{ seed=(Math.imul(1664525,seed)+1013904223)>>>0; return seed%n; };const set=[...phases].map(Number);
for(let q=0;q<1024;q++){
  const len=2+rand(6), pattern=[0];
  for(let j=1;j<len;j++)pattern.push(rand(3)?set[rand(set.length)]-set[rand(set.length)]:rand(Number(m)));
  verify(m,cap,pattern,phases);
}
console.log({partialControls:1031,obstruction:"empty",allDeletions:true});
```

Archive reads: [S28's slot-pairing observer](https://github.com/eliottcassidy2000/math/commit/10f8bd797e6d0563567f4b952144a842c557c861) is a contrast, where a full observer still merges objects; [S29's arc-usage audit](https://github.com/eliottcassidy2000/math/commit/6d9b8a067d1356b203f15bc997d57140bce94d1c) cautions against upgrading a finite fit into a theorem; [S30's combined observer lattice](https://github.com/eliottcassidy2000/math/commit/6596bf18f0b6c6995cff2697d6bdf9d57773ba79) motivates retaining the strongest residue rather than separate coarse ones. Peer comparison: [the common-clock hole nerve](https://github.com/eliottcassidy2000/each-problem/commit/573305ec071485cea721f0ae05bd7a61c855f77a) intersects named holes, while our three-port rule assigns exact lanes or reduces the unresolved tail.

Plasma resumed [polynomial samples L1032–1091](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1032-L1091), checking margin budgets for a shared bin/residue experiment. Random [inverse duration L824–867](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L824-L867) shows retained last-gap slots refining a near-equality bound. The decoder concerns the sharp-duration congruence mark only.
