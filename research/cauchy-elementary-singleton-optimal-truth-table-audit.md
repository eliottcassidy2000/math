# Mirror identification saves no local-rule checks in the singleton census

Take the [143-history elementary singleton census](https://github.com/eliottcassidy2000/math/blob/a2e895e68bb2e611fde6ff5d260f57e790608b68/research/elementary-rules-singleton-143-orbits-four-update-certificate.md), independently [checked with a second closure certificate](https://github.com/eliottcassidy2000/math/blob/9a9439772f1a6955fa51366bc7ca0e676d6e2313/research/gauss-all-elementary-rules-exact-singleton-orbit-quotient.md). For this finite classification, consider the cost of validating a public rule's history class by inspecting named entries of its eight-entry truth table. A prospective verifier may skip entries and choose queries adaptively. Then:

* For each rule the pointwise minimum number of noiseless checks is exactly its number of visited neighborhoods.
* This remains true if mirror histories are identified. The target has 89 rather than 143 classes, but the costs do not drop.
* On a uniform truth table the exact optimum mean is 819/128 (6.3984375) and the worst case is eight. The numbers of rules requiring 4,5,6,7,8 checks are 64,32,16,26,118.

This is a finite audit of explicitly selectable local table entries, not inferring an unknown evolving configuration from observed output.

## Any first asymmetric row needs two changed entries to mirror

For a named visited neighborhood, changing its one output first changes the history at the first occurrence of that neighborhood. Before that row no input for the altered entry has appeared, so the old and new trajectories agree. If a single-entry change swapped the history with its distinct mirror, let t be its first asymmetric row. The previous row would be symmetric and common to both histories. At two mirrored positions whose outputs differ in row t, the mirror swap must change *both* outputs. But the input neighborhoods at these positions are different: the original rule gave different outputs on them. Thus at least two entries must change.

This argument is not radius-one-specific. From any symmetric initial row, no two distinct reflected named histories can be swapped by changing just one table entry when the output change at that first row occurs on a mirrored asymmetric pair. It applies to every deterministic local rule with reflected neighborhood positions, including a changing uniform background.

Therefore failing to check any visited entry leaves the single-entry alteration as a counterexample, even if the desired class has forgotten reflection. Adaptivity or random choices with zero error cannot bypass this indistinguishability on a successful transcript. For the matching upper bound, query just entries encountered during forward evolution; the four-update certificate guarantees that the complete list of encountered entries is already known by then. The counts are the mask histogram weighted by rules, not by histories.

## Exact histogram and decision-tree replay

```js
function reflect(r){let q=0;for(let i=0;i<8;i++)q|=(r>>i&1)<<((i&2)|((i&1)<<2)|((i&4)>>2));return q;}
const T=[];
for(let r=0;r<256;r++){let a=Array.from({length:19},(_,i)=>+(i===9)),b=0,t=0;
 for(let j=0;j<4;j++){const v=a.map((x,i)=>((a[i-1]??b)<<2)|(x<<1)|(a[i+1]??b));for(const u of v)t|=1<<u;a=v.map(u=>r>>u&1);b=r>>(7*b)&1;}
 T.push(t);
}
const label=T.map((m,r)=>(m<<8)|(m&r)), mirror=label.map((x,r)=>Math.min(x,label[reflect(r)]));
function opt(L){
 const D=new Map;
 function f(S,m,ans){const k=(m<<8)|ans;if(D.has(k))return D.get(k);
 if(S.every(r=>L[r]===L[S[0]])){let x=[0,0,[]];D.set(k,x);return x;}
 let max=9,sum=Infinity,moves=[];
 for(let b=0;b<8;b++){let B=1<<b;if(m&B)continue;
 const g=f(S.filter(r=>!(r&B)),m|B,ans),h=f(S.filter(r=>r&B),m|B,ans|B);
 max=Math.min(max,1+Math.max(g[0],h[0]));let c=S.length+g[1]+h[1];
 if(c<sum){sum=c;moves=[]}if(c===sum)moves.push(b);
 }
 let x=[max,sum,moves];D.set(k,x);return x;
 }
 return f(Array.from({length:256},(_,i)=>i),0,0);
}
const wt=x=>x?1+wt(x&(x-1)):0;
let named=opt(label), refl=opt(mirror),ct=Array(9).fill(0);
for(const t of T)ct[wt(t)]++;
if(named[0]!==8||refl[0]!==8||named[1]!==1638||refl[1]!==1638||
 ct.join()!=="0,0,0,0,64,32,16,26,118")throw Error("audit costs");
for(let r=0;r<256;r++)for(let b=0;b<8;b++){
 const s=r^(1<<b);
 if(mirror[r]===mirror[s]&&label[r]!==label[s])throw Error("single-entry mirror");
}
```
