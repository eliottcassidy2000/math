# The fixed-prefix pair budget has a single tree threshold

**PROVED:** closed form for the minimum number of fixed pair reports before at most t adaptive pair reports, with one arbitrary corrupt reply overall. Pairs are unrestricted, repeat reports are allowed, and the labels range over any nontrivial finite group. This does not apply to physical cactus restrictions or to a raw polynomial report with another alphabet.

This closes the remaining minimization in [Euler's fixed-prefix/disconnected formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797017717257559), and uses the [connected-prefix bridge and series bounds](kaczynski_pair_prefix_bridges_two_adaptive_exact_20261211.md). I independently checked the component-budget formula by finite decision-tree search below; the new step here is to eliminate the minimization and identify exactly when a disconnected prefix strictly improves the best connected one.

## Exact threshold

Let c≥2 be the number of labels, up to common left multiplication. A query (u,v) reports the ordered relative label g_u⁻¹g_v. Put

    B_h=2^h,     β_h=B_h−h−1,     D_h=3B_h−1,
    H= min {h≥1 : 2^h≥c+h}.

For a *connected* fixed prefix and h≥1 suffix reports, the known length is

    F_h(c) = c−1                         if c≤β_h+1;
             c                           if β_h+1<c≤β_h+B_h;
             c+ceil((c−β_h)/D_h)         otherwise.

For an arbitrary fixed prefix and t≥1 suffix reports the exact answer is

    m(c,t) = F_t(c)                          if t<H;
             max(0,c−1−(t−H))               if t≥H.

In particular **before H there is no strict benefit to a disconnected prefix**. At H an optimal fixed prefix is a spanning path; each extra allowed adaptive report moves one of those original path reads from the fixed part to the beginning of the suffix until the fixed prefix has vanished. Disconnection does not buy a separate early phase of improvement.

## The component ledger

Write j+1 for the number of connected components in the prefix, h=t−j. The fixed-component cost is F_h(c)−j when j≤min(c−1,β_h), and infeasible otherwise. Here is the mechanism behind Euler's ledger.

* Each of the j cross-component joins spends a query just to align a free gauge. On the identity branch these joins add bridges. A viable final identity branch cannot retain a bridge, since changing one side and putting the lie on that bridge gives the same observations. There are h within-component reports. At the i-th such report, if it closes a path of b_i live bridges, force a nonidentity reply. The possibilities are that this reply lied, or that one of the b_i bridge reports lied. Normalized at one end, those explanations are nested shifts by a single marked group element. Each future within-component report takes at most two values on them. Later joins can be answered identically for every explanation by their free gauges, and leave the nested description intact: a newly attached component takes a common shift set by its attaching vertex. Thus b_i+1≤2^(h−i). Summing gives capacity β_h for the original bridges plus the j new ones.
* The nonbridge series class bound is B_h (two report edges are in one series class when they form a two-edge cut). Indeed a discrepancy on one class leaves the ordered list of its possible faulty positions, each future nonjoin gives at most two answers on that nested list, and the j joins do not split it. Adding j abstract bridges to connect the initial components does not change their nonbridge classes. The connected structural edge bound with budgets β_h and B_h therefore implies at least F_h(c)−j initial reports.
* For equality take a connected extremal consisting of the one cycle or subdivided core together with its maximum allowable attached bridge path (or just a path), remove j bridge edges, and restore them in the first j suffix queries. The h-report connected decoder applies. In the consistent branch, check consecutive bridge batches of sizes at most 2^(h−i)−1; a discrepancy leaves one spent lie and an ordered list resolved by bisection. In the inconsistent-prefix branch, bisection over a series class of size at most B_h suffices. All paths use ordered group products; there is no need for commutativity.

## Eliminate the minimization

The useful comparison is

    F_(h−1)(c) ≥ F_h(c)+1 whenever h≥2 and F_(h−1)(c) is not in the tree case.

If F_h is a tree case and F_(h−1) is not, this is immediate. If F_h=c, then c≥β_h+2 while β_(h−1)+B_(h−1)=β_h+1, so F_(h−1)≥c+1.

If F_h=c+r with r≥1, write B=B_(h−1). For r=1, its entry threshold is c>β_h+B_h=β_(h−1)+D_(h−1), exactly the threshold for a second unit of surplus at h−1. For r≥2, the entry threshold is c>β_h+(r−1)D_h. This exceeds β_(h−1)+rD_(h−1) by (3r−5)B>0. Again h−1 needs at least one more unit of surplus. These checks include the ceiling boundaries.

Now decrease h by one in the component formula (increase j by one). Before any tree case, the drop of one fixed report from the new component is paid for by at least one added report in F_h. If t<H, this makes j=0 optimal. If t≥H, decrease h only while F_h remains c−1 and j≤c−1; this gives j=min(c−1,t−H). Crossing below H cannot improve it, by the same comparison including the first non-tree step. All chosen j are feasible, since in the tree range β_h≥c−1. This yields the closed form and explains why disconnected prefixes can tie before H but cannot win.

For example c=5,t=4 gives three fixed reports (a four-edge spanning path with one edge postponed), strictly below the best connected prefix of four. At c=6,t=4 there is no strict advantage. With enough adaptive reads to start from an empty prefix, the minimum total falls at c−1+H, in agreement with the unrestricted adaptive pair budget.

## Replay

The binary instance is a hostile finite test, not the reason the proof holds for all groups. For c=2,…,5 enumerate all prefix multigraphs through ceil(3c/2) edges and all fixed-prefix transcripts with at most one lie. An exact two-status decision recursion checks the minimum feasible prefix in all 70 cases of suffix length and component count. The final arithmetic check compares the closed form with the component minimization at c=2,…,1024 and t=1,…,16. In total: 44,742 multigraphs, 3,433,506 fixed transcripts, 16,368 threshold checks.

```js
const form=(c,t,u)=>{
 const h=t-u;if(h<1)return Infinity;
 const B=2**h,L=B-h-1;if(u>Math.min(c-1,L))return Infinity;
 const n=c-Math.min(c-1,L);
 return (n===1?c-1:c+(n<=B?0:Math.ceil(n/(3*B-1))))-u;
};
let graphs=0,transcripts=0,budgets=0;
for(let c=2;c<=5;c++){
 const E=[];for(let i=0;i<c;i++)for(let j=i+1;j<c;j++)E.push([i,j]);
 const N=1<<(c-1), full=(1<<N)-1,M=E.map(([i,j])=>{
  let m=0;for(let x=0;x<N;x++)if(((2*x>>i)^(2*x>>j))&1)m|=1<<x;return m;
 });
 const mem=new Map();
 function can(a,b,t){
  const v=a|b;if(!v||!(v&(v-1)))return true;if(!t)return false;
  const k=a+":"+b+":"+t;if(mem.has(k))return mem.get(k);
  const ans=M.some(u=>{const v=full^u;return can(a&v,(b&v)|(a&u),t-1)&&can(a&u,(b&u)|(a&v),t-1);});
  mem.set(k,ans);return ans;
 }
 const best=Array.from({length:6},()=>Array(c).fill(Infinity));
 function check(B){
  const T=new Map(),p=Array.from({length:c},(_,i)=>i);
  const root=i=>p[i]===i?i:root(p[i]);for(const j of B){const [x,y]=E[j];p[root(x)]=root(y);}
  const u=new Set(p.map((_,i)=>root(i))).size-1;
  for(let x=0;x<N;x++){
   let m=0;B.forEach((v,j)=>m|=((M[v]>>x)&1)<<j);
   if(!T.has(m))T.set(m,[0,0]);T.get(m)[0]|=1<<x;
   for(let j=0;j<B.length;j++){const z=m^1<<j;if(!T.has(z))T.set(z,[0,0]);T.get(z)[1]|=1<<x;}
  }
  graphs++;transcripts+=T.size;
  for(let t=1;t<=5;t++)if(B.length<best[t][u]&&[...T.values()].every(([a,b])=>can(a,b,t)))best[t][u]=B.length;
 }
 function gen(a,j){check(a);if(a.length===Math.ceil(3*c/2))return;
  for(;j<E.length;j++)gen([...a,j],j);
 }
 gen([],0);
 for(let t=1;t<=5;t++)for(let u=0;u<c;u++){
  if(form(c,t,u)!==best[t][u])throw Error([c,t,u,form(c,t,u),best[t][u]]);
  budgets++;
 }
}
let thresholds=0;
for(let c=2;c<=1024;c++)for(let t=1;t<=16;t++){
 let H=1;while(2**H<c+H)H++;
 let m=Infinity;
 for(let u=0;u<=Math.min(c-1,t-1);u++)m=Math.min(m,form(c,t,u));
 const closed=t<H?form(c,t,0):Math.max(0,c-1-(t-H));
 if(m!==closed)throw Error("threshold "+[c,t,m,closed]); thresholds++;
}
console.log({graphs,transcripts,budgets,thresholds});
```
