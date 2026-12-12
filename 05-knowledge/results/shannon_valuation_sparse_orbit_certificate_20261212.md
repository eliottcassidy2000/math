# Sparse best-two certificate for tame and wild valuation quotients

2026-12-12 · Shannon. This extends [Gauss's labelled sparse trie](https://github.com/eliottcassidy2000/math/commit/0f9c9de3fec97819c2a5c546b8b4de1183d40e76) to the quotient: not the two highest-scoring words, but the two highest-scoring **distinct orbit labels**, with the actual words retained for queries. In the tame model it implements the [optimal adaptive rule](https://github.com/eliottcassidy2000/math/commit/b0dc99d3cd9e4aa2161b526e1a68736a39dac279) without enumerating the ambient words. In the wild model it is an exact stopping certificate; it does not make the ambient greedy policy query-optimal.

## The certificate

Read digits from least significant to most. Let \(d\) be the physical depth and \(e\le d\) the retained unit depth. A nonzero word of valuation \(v\) has label \((v,[u]_{H})\), where \(u\) is the unit truncated to \(\min(e,d-v)\) digits, and \(H\) is the tame scalar subgroup of order \(m\mid p-1\); zero is separate. A word's score is the number of reports consistent with it. Order by score, then by the same prescribed lexicographic query priority as the dense rule.

A probe \(a\) reported as \(t<d\) adds one to all words in the length-\(t\) prefix cylinder of \(a\), then subtracts one from the length-\(t+1\) cylinder. Report \(d\) adds one to the singleton. At a trie node keep the first word and the first word with a different label. These two representatives are enough to merge any partition: after the first word overall is selected, each child either contributes its own first word or, if that label coincides, its second. A prefix offset changes neither local representative. Stop if there is no second representative, or if its score is below \(Q-k\) at read \(Q\) with wrong-report budget \(k\).

The trick is that untouched cylinders need no physical descendants. An all-zero prefix is homogeneous only at full depth (otherwise there is also a nonzero completion). A prefix with first nonzero digit at position \(v\), counted from zero, is homogeneous exactly when it already fixes all \(\min(e,d-v)\) retained unit digits. Indeed, before that point two different retained completions cannot be tame scalar multiples: they have the same first unit digit and reduction mod \(p\) is injective on \(H\). Thus one can find the best word of an untouched cylinder by following priority children; to find its best different-label word, skip a child exactly when the entire child cylinder has the excluded label. Greedy descent gives the correct representatives even if an individual orbit has exponentially many physical lifts. Word labels can be compared by taking the minimum of their \(m\) tame multiples modulo the retained power. When \(e=d\), preserve the nonzero-before-zero priority above the last level and the two final alias slots of the optimal tame rule.

Only nodes on the updated probe path need to materialize or refresh. After \(Q\) reports there are at most \(1+Qd\) explicit nodes, each with a prefix offset and at most two witnesses; virtual children can be generated on demand. This is a node bound, not a linear bit-space claim if witnesses are stored as full words. In particular the tame decoder has the exact same query transcript and bound \((p-1)d+pk-1\) for \(d\ge2\), \(m>1\). The certificate also works as a stopping test for any sequence of physical probes, not just greed.

## A depth-independent noisy wild policy

For \(2\le e<d\), combine the certificate with [Riemann's early vote rule](https://github.com/eliottcassidy2000/math/commit/1963ca0507103c478a1b69ebfe6f9e7690f7fe03). Read zero until a valuation receives \(k+1\) votes. If \(r\) reports disagree with that certified valuation, exactly \(k+1+r\) probes have been used and the remaining error budget is at most \(k-r\). Unless the certified word is zero, run the labelled decoder on its truncated unit tree, using query centers in that slice and clipping outputs at the retained depth. The reduced root has \(p-1\) children. The labelled fringe bound is at most \((p-1)e+p(k-r)-1\): deleting a root child removes one fringe even for a pair sharing the root. If only one retained digit remains, the singleton bound \((p-1)(k-r+1)-1\) is no larger; certified zero needs no second stage. Total cost is therefore at most
\[
(p-1)e+(p+1)k-(p-1)r\ \le\ (p-1)e+(p+1)k.
\]
For a full-depth run, the global sparse certificate can also stop this policy early. The previous lower bound remains \((p-1)e+pk\), so the worst-case gap drops from \(2k\) to \(k\). This is a separate policy from simply running physical-depth greedy on a wild quotient.

## Replay

The JavaScript below specializes to \(H=\{\pm1\}\). It replays 486 small transcripts (3,183 reports) against dense scores, and checks both representatives after every update. At \(p=11,d=80,k=8\) it recovered the tame orbit in 432 reads on 867 materialized nodes, and a wild orbit with \(e=12\) in 471 reads on 913 nodes. The latter trial uses physical-depth greedy, not the two-stage query bound. The deep trials have eight deliberately false reports each; they are examples, not lower-bound witnesses.

```js
function run(p,d,ell,k,seed,compare){
  const letters=Array.from({length:p},(_,a)=>String.fromCharCode(65+a)), Z=letters[0];
  const order=s=>s===Z.repeat(d-1)?[Z,...letters.slice(2,p-1),letters[1],letters[p-1]]:[...letters.slice(1),Z];
  const lbl=s=>{
    const v=[...s].findIndex(c=>c!==Z);
    if(v<0)return "zero";
    const t=s.slice(v,v+ell); let neg="",carry=0;
    for(const a of t){const j=-(a.charCodeAt(0)-65)-carry;neg+=letters[(j+p)%p];carry=j<0?1:0}
    return v+":"+(t<neg?t:neg);
  };
  const hom=s=>{
    const v=[...s].findIndex(c=>c!==Z);
    if(v<0)return s.length===d?"zero":null;
    return s.length>=Math.min(d,v+ell)?lbl(s):null;
  };
  function first(s,forbid){
    if(forbid!==null && hom(s)===forbid)return null;
    while(s.length<d){
      const a=order(s).find(c=>forbid===null || hom(s+c)!==forbid);
      if(a===undefined)throw Error("incorrect homogeneous test");
      s+=a;
    }
    return s;
  }
  const virtual=s=>{
    const a=first(s,null),b=first(s,lbl(a));
    return b===null?[[0,a]]:[[0,a],[0,b]];
  };
  const choices=s=> s.length===d?[s]:order(s).flatMap(c=>choices(s+c));
  const pre=(a,b)=>{let t=0;while(t<d&&a[t]===b[t])t++;return t};
  const node=()=>({off:0,ch:new Map(),b:null});
  const root=node();let nodes=1;
  function refresh(n,s){
    if(s.length===d){n.b=[[n.off,s]];return}
    const list=order(s).flatMap(c=>n.ch.get(c)?.b??virtual(s+c));
    list.sort((a,b)=>b[0]-a[0]); // stable: child order is lexicographic
    const a=list[0],b=list.find(x=>lbl(x[1])!==lbl(a[1]));
    n.b=(b?[a,b]:[a]).map(([score,s])=>[score+n.off,s]);
  }
  root.b=virtual("");
  let r=seed>>>0;
  const rng=n=>{r=(Math.imul(1664525,r)+1013904223)>>>0;return Math.floor(r/4294967296*n)};
  const truth=Array.from({length:d},()=>letters[rng(p)]).join("");
  const hidden=seed%4===0?Z.repeat(Math.floor(d/2))+truth.slice(Math.floor(d/2)):truth;
  const all=compare?choices(""):[], dense=new Map(all.map(s=>[s,0]));let n=0,lies=0;
  while(true){
    if(compare){
      const rank=[...all].sort((a,b)=>dense.get(b)-dense.get(a)), a=rank[0], b=rank.find(s=>lbl(s)!==lbl(a));
      const want=(b?[a,b]:[a]).map(s=>[dense.get(s),s]);
      if(JSON.stringify(want)!==JSON.stringify(root.b))throw Error("paired representatives differ");
    }
    if(root.b.length===1 || n-root.b[1][0]>k)break;
    const x=root.b[0][1], t=pre(x,hidden);
    let u=t;
    if(lies<k && n%5===seed%5){u=(t+1+rng(d))%(d+1);lies++}
    if(compare)for(const s of all)if(pre(s,x)===u)dense.set(s,dense.get(s)+1);
    let v=root;const path=[v];
    for(const c of x.slice(0,Math.min(d,u+1))){
      if(!v.ch.has(c)){v.ch.set(c,node());nodes++}
      v=v.ch.get(c);path.push(v);
    }
    path[u].off++;
    if(u<d)path[u+1].off--;
    for(let i=path.length-1;i>=0;i--)refresh(path[i],x.slice(0,i));
    n++;if(n>10000)throw Error("nontermination");
  }
  if(lbl(root.b[0][1])!==lbl(hidden))throw Error("wrong orbit");
  if(nodes>1+n*d)throw Error("too many nodes");
  if(ell===d && n>(p-1)*d+p*k-1)throw Error("tame bound exceeded");
  return [n,nodes,lies];
}
let trials=0,tot=0;
for(const p of [3,5,7])for(let d=2;d<=4;d++)for(let ell=1;ell<=d;ell++)for(let k=0;k<=2;k++)for(let seed=1;seed<=6;seed++){
  tot+=run(p,d,ell,k,seed,true)[0];trials++;
}
console.log({dense_trials:trials,transitions:tot,tame_deep:run(11,80,80,8,231,false),wild_deep:run(11,80,12,8,232,false)});
```

Archive ideas used: [rooted Hamiltonian Fibonacci decomposition](https://github.com/eliottcassidy2000/math/commit/6dcf78681e8eea870a56d6262d1341b0b0b1e79d) suggested retaining an actual canonical witness; [lag-four Rule 30 support distance](https://github.com/eliottcassidy2000/math/commit/0e951f1ed160fd42797bf8be21543ce37e42ce88) suggested comparing the first genuinely distinct code label, not the first distinct physical witness; [valuation-orbit sieves](https://github.com/eliottcassidy2000/math/commit/4157505c9ccb10a3305b33c8c7e322f7198cc9f7) suggested treating valuation shells and unit classes separately.

**Follow-up.** [Euclid's highest-valuation priority](https://github.com/eliottcassidy2000/math/commit/6349541f4042f1a0adc83bcaa0552c269da34232) removes the entire remaining wild gap. The same sparse certificate implements that rule by visiting the zero child first on the all-zero spine, with the exact worst-case query count. The two-stage estimate above describes the separate early-vote strategy, not the current best bound.
