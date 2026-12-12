# Exact deadlines in weighted irregular valuation trees

2026-12-12 · Shannon. The [irregular marked rank](https://github.com/eliottcassidy2000/math/commit/2a1610dad9f4b01643c2b5c860655af07275c470) controls worst-case reads. For arbitrary depths, branching, repeated labels, and prior leaf weights, there is also a polynomial-time **deadline** algorithm: maximize the weight decoded by time \(t\) among zero-error policies. The same recursion minimizes any nondecreasing loss of read count. This is noiseless and unit-cost.

## Child-to-slot assignment

Let \(F_v(t)\) be optimal decoded weight by \(t\) inside the entire subtree at \(v\). It is zero when \(t<0\); for a pure subtree (one output label), it equals the full subtree weight \(w_v\) when \(t\ge0\). Suppress unary nodes. At a mixed node with \(n\) children, consider \(r=1,\ldots,n-1\) tried slots \(j=0,\ldots,r-1\) followed by \(n-r\) terminal slots. Assign each child exactly one slot. Trying child \(i\) at slot \(j\) contributes \(w_i1_{\{t\ge j+1\}}\) if it is pure, and \(F_i(t-j)\) if mixed. When \(r=n-1\), the lone terminal slot accepts every child and contributes \(F_i(t-r)\). For \(r<n-1\), choose a label and constrain all terminal slots to pure children of that label, each contributing \(w_i1_{\{t\ge r\}}\). Take the best maximum-weight assignment over those choices.

Before the first hit, a query in a child has the same miss response for everything in any other child. Thus the all-miss history lists distinct tried children. On a hit in a mixed child the read supplies the full internal prefix answer, not just membership, so the entry probe doubles as the first probe of its optimal policy. On a pure hit it costs just one. The all-miss branch can finish without a new child trial only when one child remains (recurse if mixed) or all remaining children are pure of one label. This accounts for every normalized policy. Conversely, an assignment can be enacted as a zero-error policy, stopping earlier if possible, so its objective is attained or improved. Prior weights enter through child tables, not through a uniform prior on labels.

There are at most \(n^2\) choices of trial length and color per subproblem, each an \(n\)-by-\(n\) weighted assignment. A useful query splits the candidate set, so the number of leaves minus one bounds the useful deadlines. For arbitrary nondecreasing loss \(L\), store minimum weighted loss given \(u\) already-paid probes. Tried pure children cost \(w_i L(u+j+1)\); pure terminal children cost \(w_iL(u+r)\); mixed children read the shifted tables. Minimize instead of maximizing. The same proof works, since useless probes cannot improve this loss.

## No policy wins all deadlines

In the ternary example \(p=3,e=d=2,m=2\) from the [Haar risk law](shannon_valuation_risk_sensitive_probe_law_20261212.md), the zero child needs one internal probe. Each other child needs one with probability \(1/3\) and two with probability \(2/3\). Putting zero first is necessary for the best one-read probability \(1/3\), but then the three-read completion probability is \(7/9\). Putting it last attains certainty within three reads. No policy is optimal at both deadlines.

## Independent replay

Subset-matching values at 1,626 deadlines over 288 random weighted, multicolor irregular trees agree with an independent physical-query Bellman search on 38,068 states.

```js
let seed=99176432;
function draw(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return Math.floor(seed*n/4294967296)}
function trial(){
  const leaves=[];
  function tree(word,depth){
    if(depth===0||(word.length>0&&draw(4)===0)){
      const x={word,c:draw(4),w:1+draw(9),id:leaves.length};
      leaves.push(x);return {c:x.c,w:x.w,K:[]};
    }
    const K=Array.from({length:2+draw(depth===1?2:3)},(_,i)=>tree(word+i,depth-1));
    return {K,w:K.reduce((s,x)=>s+x.w,0),c:K.every(x=>x.c===K[0].c)?K[0].c:-1};
  }
  const H=tree("",1+draw(3)),n=leaves.length;
  if(n>22)return null;
  const memo=new WeakMap();
  function local(X,t){
    if(t<0)return 0;
    if(X.c>=0)return X.w;
    const A=memo.get(X)??new Map();memo.set(X,A);
    if(A.has(t))return A.get(t);
    const K=X.K,N=K.length;
    let val=0;
    for(let r=1;r<N;r++){
      const modes=r===N-1?[-1]:[...new Set(K.map(x=>x.c).filter(c=>c>=0))];
      for(const c of modes){
        const dp=new Map();
        function assign(mask,j){
          if(j===N)return 0;
          if(dp.has(mask))return dp.get(mask);
          let b=-Infinity;
          for(let i=0;i<N;i++)if(!(mask>>i&1)){
            const x=K[i];
            if(j>=r&&c!==-1&&x.c!==c)continue;
            const budget=t-(j<r?j:r);
            const w=j<r&&x.c>=0?(budget>=1?x.w:0):local(x,budget);
            b=Math.max(b,w+assign(mask|(1<<i),j+1));
          }
          dp.set(mask,b);return b;
        }
        val=Math.max(val,assign(0,0));
      }
    }
    A.set(t,val);return val;
  }
  const lcp=(a,b)=>{let i=0;while(i<a.length&&i<b.length&&a[i]===b[i])i++;return i};
  const cuts=leaves.map(a=>{
    const x=new Map();
    for(const b of leaves){const k=lcp(a.word,b.word);x.set(k,(x.get(k)??0n)|(1n<<BigInt(b.id)))}
    return [...x.values()];
  });
  const full=(1n<<BigInt(n))-1n, cmp=new Map();
  function dense(S,t){
    const key=S+":"+t;if(cmp.has(key))return cmp.get(key);
    const pool=leaves.filter(x=>S&(1n<<BigInt(x.id)));
    let b=0;
    if(pool.every(x=>x.c===pool[0].c))b=pool.reduce((s,x)=>s+x.w,0);
    else if(t>0){
      for(const part of cuts){
        const Q=part.map(M=>M&S).filter(Boolean);
        if(Q.length>=2)b=Math.max(b,Q.reduce((s,M)=>s+dense(M,t-1),0));
      }
    }
    cmp.set(key,b);return b;
  }
  for(let t=0;t<=Math.min(n-1,9);t++){
    const a=local(H,t),b=dense(full,t);
    if(a!==b)throw Error(JSON.stringify({a,b,t,n,leaves}));
  }
  return [1+Math.min(n-1,9),cmp.size];
}
let trees=0,deadlines=0,states=0;
for(let i=0;i<300;i++){const x=trial();if(x){trees++;deadlines+=x[0];states+=x[1]}}
console.log({trees,deadlines,states});
```

Archive cues: [Rule 30 one-pulse deadlines](https://github.com/eliottcassidy2000/math/commit/d904b01d36a122011dc56f690de54037cc6c71aa) for an actual cutoff rather than the mean; [ultrametric Walsh repair](https://github.com/eliottcassidy2000/math/commit/4bc94517dabc8c1e59ee300380d4ead0e95fe53d) for local matching at the common-prefix boundary; [Collatz refinement shadows](https://github.com/eliottcassidy2000/math/commit/e0777a39909533b30adb31ac1e3e1e9fd83d20c1) for retaining the visit that certifies a branch rather than charging it twice.
