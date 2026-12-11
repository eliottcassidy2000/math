# A finite carry graph decides approximate rational Nim tilts

The [exact parity law](./nim_losing_rational_tilt_lacunary_selection_20261211.md) rules out exact losing triples at slopes such as 5/3. Approximation changes the answer in a sign-sensitive way. **At 5/3, residual +2/3 admits unboundedly many choices of how to split the XOR heap; residual −2/3 allows infinitely many triples but forces the XOR heap to be a single power of two.** The distinction is a labelled cycle test in a finite halving graph.

## Arithmetic and exact graph test

For reduced p/q>1 put g=gcd(2q,p−q), A=(p−q)/g, B=2q/g. For a losing Nim position with c=a AND b and z=a XOR b, prescribe integer r=q(a+b)−pz. Unless g divides r there are no solutions. Otherwise we need Bc−Az=r/g, with c AND z=0. Start at state u=r/g and read simultaneous bits of c and z from low to high. The only allowed labels are blank, c, z, contributing respectively d=0,B,−A. A step is allowed exactly when u−d is even, and moves to

    u' = (u−d)/2.

Stop at zero. The states always satisfy |u|≤M=max(A,B,|r/g|), so the graph has at most 2M+1 vertices. Unwinding the transitions proves the exact equivalence with the mask equation. Reading additional blank bits at zero changes nothing.

Restrict to paths from the start to zero (intersect forward reachability with backwards reachability from zero). The following tests are exact on that subgraph:

* A path to zero gives masks. For a particular finite mask pair, positivity and distinctness of the three heaps can be checked by the split formula, rather than mistaking the zero masks for a triple.
* Infinitely many **distinct mask pairs** exist iff a directed cycle uses a nonblank label. Repeating it yields new masks. Conversely, without such a cycle the only cycling possible is the blank loop at zero; deleting repetitions gives bounded canonical length. Infinitely many masks force both c and z to grow, because their ratio is fixed up to an additive constant. Whenever both are positive, assigning all z to one heap already gives distinct positive heaps.
* Unboundedly many set bits of z are possible iff a directed cycle uses a z label. One direction pumps the cycle; in the other direction each z-labelled edge between strongly connected components is used at most once, and every internal z edge would already lie on a cycle.

Thus an arbitrary residual gives a finite decision problem, not a search with a digit cutoff. A graph traversal and strongly connected components give all these classifications in linear time in the state interval after forming the graph. The replay uses reachability instead for a more compact independent check.

## Thick and thin sides of the same rational slope

At p/q=5/3 one has A=1,B=3,g=2. From u=+1 the z edge is a self-loop. The c edge then leads to −1, and from −1 a z edge reaches zero. For u=−1 the only choices are that final z edge or a c edge to −2 followed by the forced blank edge back to −1. Therefore every accepted mask with negative residual has exactly one z bit. In contrast, for every odd q≥3 at slope (q+2)/q, the positive residual r=2 has the explicit thick family

    c=2^k, z=q·2^k−1, k≥1.

The bit k of z is zero because q is odd, and its k lower bits are all ones. Hence the masks are disjoint and the number of heap splits grows exponentially with k. The normalized error is +2/q, inside the tolerance interval. Every such slope fails the exact parity law, but can be selected approximately.

For this thick case the [lacunary B_h argument](./nim_losing_rational_tilt_lacunary_selection_20261211.md) goes through verbatim in geometry: the residual fixes the affine plane, unbounded z bitcount gives arbitrarily many split values, and any strip independent of the split excludes only a bounded interval of z. For the short-affine relation bookkeeping, remove a proportional restriction t(q,q,−p) at cost p+2q times |t| while changing the right-hand constant by |tr|≤q|t|. Thus the budget remains valid, and p+2q>h prevents two nonzero block restrictions. The same argument applies to any bank of rational tilts with an accepted z-labelled cycle and |r|≤q, with r≠0 at slope 2, together with the exact families from the preceding note. Thin residuals do not give this split-based proof; it does not say whether a different avoidance construction can use them.

The exact census checks all 503 parity-obstructed reduced fractions 1<p/q with p≤100. All 478 nonintegral ones have a thick residual within tolerance. The 25 integral ones have no nonzero allowed residual and fail exactly. Extending the nonintegral census to all p,q is a remaining question, not assumed in the proof. The automaton is a bounded affine Collatz-like graph on a signed carry, with labels distinguishing genuine branches from zero loops; it neither assumes nor asserts anything about Collatz termination.

## Exact replay

```js
const out=(function(){

const gcd=(a,b)=>b?gcd(b,a%b):a;
function classify(A,B,starts){
 const M=Math.max(A,B,...starts.map(Math.abs)), labels=[0,B,-A];
 const out=r=>labels.flatMap((d,i)=>(r-d)%2?[]:[{r:(r-d)/2,i}]);
 const rev=r=>labels.flatMap((d,i)=>Math.abs(2*r+d)<=M?[{r:2*r+d,i}]:[]);
 function reach(initial,edges){let Q=[...initial],S=new Set(Q);for(let i=0;i<Q.length;i++)
 for(const e of edges(Q[i]))if(!S.has(e.r)){S.add(e.r);Q.push(e.r);}return S;}
 const ending=reach([0],rev), all=[],rich=[];
 for(const u of ending)for(const e of out(u))if(e.i!==0&&ending.has(e.r)&&reach([e.r],out).has(u)){
   all.push(u);if(e.i===2)rich.push(u);
 }
 const any=reach(all,rev), many=reach(rich,rev);
 return Object.fromEntries(starts.map(s=>[s,!ending.has(s)?'none':many.has(s)?'rich':any.has(s)?'thin':'finite']));
}
let hist={},examples={};
for(let p=2;p<=100;p++)for(let q=1;q<p;q++)if(gcd(p,q)===1){
 const g=gcd(2*q,p-q),A=(p-q)/g,B=2*q/g,k=Math.floor(q/g);
 if((A+B)&1)continue;
 const table=classify(A,B,Array.from({length:2*k+1},(_,i)=>i-k));
 const status=['rich','thin','finite','none'].find(x=>Object.values(table).includes(x) && (x!=="finite"||Object.entries(table).some(([s,v])=>+s!==0&&v==="finite")));
 const key=status??"zero-only";if((key==='zero-only')!==(q===1))throw Error('cutoff census');hist[key]=(hist[key]??0)+1;examples[key]??={p,q,table};
}
for(let q=3;q<=99;q+=2){
 const t=classify(1,q,[1]);if(t[1]!=="rich")throw Error("geometric family");
 for(let k=1n;k<=16n;k++){
   const c=1n<<k,z=BigInt(q)*c-1n;
   if((c&z)!==0n||BigInt(q)*c-z!==1n)throw Error("explicit witness");
 }
}
let checks=0;
for(let A=1;A<=7;A++)for(let B=1;B<=7;B++)for(let n=1;n<=5;n++){
 const direct=new Set(), digits=new Set([0]);let dp=digits;
 for(let i=0;i<n;i++)dp=new Set([...dp].flatMap(r=>[2*r,2*r+B,2*r-A]));
 for(let c=0;c<1<<n;c++)for(let z=0;z<1<<n;z++)if(!(c&z))direct.add(B*c-A*z);
 if(dp.size!==direct.size||[...dp].some(x=>!direct.has(x)))throw Error("digit DP");
 checks+=dp.size;
}
return {hist,examples,checks,fiveThirds:classify(1,3,[-1,0,1])};
})();
if(out.hist.rich!==478||out.hist["zero-only"]!==25||out.checks!==11449||
   out.fiveThirds[1]!=="rich"||out.fiveThirds[-1]!=="thin")throw Error("unexpected classification");
console.log(out);
```
