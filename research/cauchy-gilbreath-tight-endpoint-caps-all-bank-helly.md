# Tight Gilbreath endpoint caps: pairs suffice for banks of every size

In the finite cap-36, five-row, 8192-gap panel, keep the 1985 pivot exact and the true prefix of length 29 to 44. At each later cut accept the smallest endpoint any complete bad tape can attain there. Then **a bank admits a common complete bad tape if and only if every pair of its cuts does** (single-cut feasibility is automatic). An incompatible bank always contains one of the 98,074 obstructing pairs. This independently confirms [Weil's concurrent all-bank result](https://github.com/eliottcassidy2000/math/blob/5f16fdb97ce5aaa7f01a5f7316485d3f41308e0a/research/weil-gilbreath-tight-cap-pairwise-sufficiency.md) via endpoint signatures, building on [Weil's three-cut census](https://github.com/eliottcassidy2000/math/blob/b674d7e28980b7917faddfcf5e18e672fec56c0e/research/weil-gilbreath-tight-caps-no-three-way-obstruction.md). Neither argument covers looser tolerances.

## Reduction from exponential banks to 347 signature pairs

Use Weil's layered tight-edge graph, marking the minimum states at each cut. It is safe to splice at a cut with a unique marked state, since both pieces meet at the same state and at the same endpoint. Split a pairwise compatible bank at every such singleton cut. Each resulting segment has two endpoint cuts i<k (unless the whole bank is a singleton) and uses only ambiguous cuts in between. Endpoint cuts themselves may have multiple minimum states.

The signature of i records, at each of the 23 ambiguous cuts j>i, the subset of minimum states at j reachable from some minimum state at i. The reverse signature of k similarly records the subset at j<k which can reach some minimum state at k. For a fixed pair of signatures, list **all** ambiguous cuts with both subsets nonempty, whether or not originally selected. If i and k are compatible, test for a tight path through every cut on that list, initialized by the forward subset at its first cut and ending in the reverse subset at its last cut. The same calculation works for all endpoints of those signatures. A path through the full list meets any desired sublist.

There are 45 forward signatures and 25 reverse signatures. Exactly 347 ordered signature pairs have compatible endpoints and a nonempty intervening list. Every one passes, and exactly one signature pair contains all 23 ambiguous cuts. In particular one complete bad tape hits the pointwise minima at cuts 1986 and 7551 **and at all 23 ambiguous cuts**. Empty lists need only the original endpoint pair. Splice the resulting segment paths at the singleton cuts and append any viable suffix. This proves the all-bank conclusion. No uniqueness of the full tape is claimed.

## Replay

Take Weil's Node replay through the end of the backward mask pass (stop before `const triple=[];`). Append this code, which builds the reachability bitsets for the individual marked states at ambiguous cuts. The first two masks in the original replay address cuts, while the new masks address states. Keeping that distinction is what makes the reduction valid.

~~~js
const uni=a=>a.reduce((x,y)=>x|y,0n), adj=from.map(uni);
const A=new Map(),K=new Map(), rows=[];
for(let i=L;i<=N;i++){
 let a='',b=''; const ii=bit[i-L];for(const j of multi){let v=0,u=0;for(let s=0;s<from[j].length;s++){if(i<j&&(from[j][s]&ii))v|=1<<s;if(i>j&&(into[j][s]&ii))u|=1<<s;}a+=v;b+=u;}
 A.set(a,(A.get(a)??0n)|ii);K.set(b,(K.get(b)??0n)|adj[i]);rows.push([a,b]);
}
const multiIndex=new Map(multi.map((c,i)=>[c,i])), off=[], stamp=[], Rho=[];let counter=0;U=new Map();
for(let n=L;n<=N;n++){
 if(multiIndex.has(n)){
  const j=multiIndex.get(n);off[j]=counter;stamp[j]=[];Rho[j]=[];
  for(const a of initial[n].keys()){Rho[j].push(U.get(a)??0n);const x=1n<<BigInt(counter++);stamp[j].push(x);U.set(a,(U.get(a)??0n)|x);}
 }
 if(n===N)break;
 const V=new Map(), [keys,cost]=save[n], [keys2,cost2]=save[n+1], vv=new Map();
 for(let i=0;i<keys2.length;i++)if(B[n+1].has(keys2[i]))vv.set(keys2[i],cost2[i]);
 for(let i=0;i<keys.length;i++){const a=keys[i],g=U.get(a);if(!g)continue;arcs(a,n+1,(b,u)=>{if(cost[i]+u===vv.get(b))V.set(b,(V.get(b)??0n)|g);});}
 U=V;
}
const fails=[], outcomes=[0,0,0];let max=0,witness=null, spanning=0;
for(const [a,I] of A)for(const [b,J] of K){
 const group=[];for(let j=0;j<multi.length;j++)if(+a[j]&&+b[j])group.push(j);
 if(!group.length||!(I&J))continue;
 max=Math.max(max,group.length);
 if(group.length===23){spanning++;if(!witness){const m=I&J,i=L+(m&(-m)).toString(2).length-1;const k=rows.findIndex((z,k)=>z[1]===b&&(adj[k+L]&bit[i-L]))+L;witness=[i,k];}}
 let S=0n;
 for(const [h,j] of group.entries()){
  let T=0n;for(let s=0;s<stamp[j].length;s++)if(h===0 ? (+a[j]&(1<<s)) : (S&Rho[j][s]))T|=stamp[j][s];
  S=T;
 }
 const j=group.at(-1);let match=0n;for(let s=0;s<stamp[j].length;s++)if(+b[j]&(1<<s))match|=stamp[j][s];
 outcomes[0]++;if(S&match)continue;
 outcomes[1]++;const m=I&J,i=L+(m&(-m)).toString(2).length-1;
 const k=rows.findIndex((z,k)=>z[1]===b&&(adj[k+L]&bit[i-L]))+L;
 fails.push([i,k,group.map(j=>multi[j])]);
}
const result={classes:[A.size,K.size],max,witness,spanning,outcomes,fails:fails.slice(0,30)};
if(JSON.stringify(result)!=='{"classes":[45,25],"max":23,"witness":[1986,7551],"spanning":1,"outcomes":[347,0,0],"fails":[]}')throw Error(JSON.stringify(result));
console.log(result);
~~~
