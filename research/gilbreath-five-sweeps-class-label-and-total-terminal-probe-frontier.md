# The price of forgetting the core label in five frozen terminal audits

There are 67 marked start/core rows in the five pinned survivor lists audited here. Count every base-2 test made until a compositeness witness, giving each marked row unit weight. A deadline D means every tested wanted offset is at most D. With no row label to use, the cheapest terminal audit takes **91 tests across the 67 rows** at deadline 212, or 90 at deadline 510. Keeping both the core type and the originating sweep brings the minimum to **83 tests by offset 66**, and 75 with no deadline. The result prices total work rather than distinct installed addresses, which are the target of the [fixed-bank proof](https://github.com/eliottcassidy2000/math/blob/407f3573a22e8d49aa0bb62ecd512bfd438ca6ab/research/ramanujan-gilbreath-four-sweeps-sharp-common-probe-faults.md).

| Label available before testing | Exact frontier (last offset, total tests) |
|---|---|
| None | (212,91), (510,90) |
| Core type | (66,92), (74,87), (180,82), (512,81) |
| Originating sweep | (212,86), (510,85) |
| Both | (66,83), (180,76), (636,75) |

For example, without a label the unrestricted bank is ordered 212,6,510, rejecting 48,15,4 rows, respectively. With a label, a wanted site that is absent from a different core can be used without corrupting the test. The lead at offset 66 is only available once core type is known. One exact deadline-66 strategy with both labels is given by the replay's policy output; no claim is made that arbitrary trial-factor searches have the same costs.

## Proof

After a pass, the possible hidden rows are a subset S of the labelled cohort. A test at q rejects exactly S∩C_q where C_q is its base-2 witness mask. Any other candidates continue on the only nonrejecting branch. Thus the exact minimal total is
`D(∅)=0; D(S)=|S|+min_q D(S∖C_q)`,
where q is required in every row of the initial cohort, at most the deadline, and rejects at least one current row. Known labels partition the data into cohorts; optimize each independently and add the counts. Branching on prior nonrejecting results cannot improve this recurrence. The wanted offsets, not every integer below the deadline, are the only points at which its optimum can change.

The frozen input is the [original three-run lists](undefined), the [four-row third-free-tail run through 10^15](https://github.com/eliottcassidy2000/math/blob/54f615b8f85df609a264e20b4581115081b25344/research/ramanujan-gilbreath-early-composite-probes-three-free-tails.md), and the [39-row extension through 10^16](https://github.com/eliottcassidy2000/math/blob/43d8f1f24ca8b7565401fca48fba008cb27f0405/research/gilbreath-five-three-free-tail-cores-through-1e16.md). The rows are counted with their class and originating run even if a start appears again. This is not a fresh sieve, an error-tolerant result, a reduction in the original small-prime tests, or the first failure in an absolute-difference triangle.

## Exact replay

Let runs be the list of five [wanted arrays per class, survivor starts per class] pairs from the pinned sources above (three runs in the first source). The following constructs the base-2 masks, computes exact optima, and checks every frontier breakpoint. To extract strategies as well as costs, call summarize with the chosen endpoint.

```js
function pow(a,d,n){let z=1n;for(;d;d>>=1n){if(d&1n)z=z*a%n;a=a*a%n}return z}
function base2(n){let d=n-1n;while((d&1n)===0n)d>>=1n;let z=pow(2n,d,n);if(z===1n)return true;
 for(;d<n-1n;d*=2n){if(z===n-1n)return true;z=z*z%n;}return false;}
const R=runs.flatMap(([O,V],k)=>V.flatMap((a,i)=>a.map(s=>({k,i,s:BigInt(s),O:O[i],B:O[i].filter(x=>!base2(BigInt(s)+BigInt(x)))}))));
const groups=[r=>0,r=>r.i,r=>r.k,r=>r.i*10+r.k];
function solve(L,D){
 const P=L[0].O.filter(x=>x<=D&&L.every(r=>r.O.includes(x))), F=(1n<<BigInt(L.length))-1n;
 const C=P.map(p=>L.reduce((b,r,i)=>b|(r.B.includes(p)?1n<<BigInt(i):0n),0n));
 const M=new Map();
 function dp(v){
  if(!v)return [0,[]];if(M.has(v))return M.get(v);
  let ans=[Infinity,[]],n=v.toString(2).replaceAll("0","").length;
  for(let i=0;i<P.length;i++)if(v&C[i]){const a=dp(v&~C[i]);
   if(a[0]+n<ans[0])ans=[a[0]+n,[P[i],...a[1]]];
  }M.set(v,ans);return ans;
 }
 return dp(F);
}
function examine(g,D){return [...new Set(R.map(g))].map(key=>[key,...solve(R.filter(r=>g(r)===key),D)]);}
function summarize(D){return groups.map(g=>{const A=examine(g,D);return [A.reduce((s,a)=>s+a[1],0),A]});}
const ds=[...new Set(R.flatMap(r=>r.O))].sort((a,b)=>a-b),out=[],last=[];
for(const D of ds){
 const a=summarize(D).map(x=>x[0]);
 for(let i=0;i<a.length;i++)if(a[i]!==Infinity&&a[i]!==last[i])out.push([i,D,a[i]]);
 last.splice(0,last.length,...a);
}
if(JSON.stringify(out)!=="[[1,66,92],[3,66,83],[1,74,87],[1,180,82],[3,180,76],[0,212,91],[2,212,86],[0,510,90],[2,510,85],[1,512,81],[3,636,75]]")throw Error("frontier");
```
