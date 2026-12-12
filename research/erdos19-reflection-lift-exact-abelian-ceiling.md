# A cyclic reflection lift can attain the abelian-girth ceiling

The recent [triple-girth voltage lemma](https://github.com/eliottcassidy2000/math/commit/82cbba7857355729633a1439b2285814eff64ea3) and [deterministic 5G/4 footprint](https://github.com/eliottcassidy2000/math/commit/7dc5a74ae1d8b81074d924421c85e424285f4cae) use a universal threshold. For some bases we can do strictly better in one step. Below, a 192-site cubic reflection chart of girth 6 has a connected single-prime cyclic lift of girth exactly 22, which is optimal among additive voltage lifts of that base. The prime is supplied constructively by a greedy bound, not minimized.

## Net flow versus the rail checksum

Use the [bank-dependent CRT lift](https://github.com/eliottcassidy2000/math/commit/8e74bfd994802b2516abb1ca99156a4123bf7a0d). For a closed return W, at each hub v let n(v,e) be the net number of times the return exits along e rather than entering along e. These integers sum to zero over the edges incident at v. The coefficient of the independent hub variable is the sum of n(v,e) times the distinct centered rail indices at v (with the fixed convention for signs of the potential). The constant term is itself an additive edge voltage, so is zero on edge-neutral returns.

If all variable coefficients vanish over the integers, the support of the net flow has minimum degree at least three, unless the flow is zero. Degree one is impossible by conservation. At degree two the local counts are k and -k, whose checksum is k times the difference of two distinct rails. At every support vertex the sum of absolute counts is at least four, by integrality and conservation. Summing at both endpoints and comparing with the total walk length shows that the return has length at least twice the number of support vertices.

A bipartite graph of girth g and minimum degree at least 3 has at least 2(2^(g/2)-1) vertices: grow depth-(g/2-1) nonbacktracking trees outward from both endpoints of an edge, avoiding that edge. Any collision would give a cycle shorter than g. Thus in a bipartite base of girth g any non-edge-neutral walk with zero rail checksums has length at least B=4(2^(g/2)-1). In a connected cubic base, nonempty support of minimum degree three must instead be the whole graph, giving the stronger option B=2|V|.

Write A for the abelian girth, i.e. the minimum length of an edge-neutral cyclically nonbacktracking closed walk. Every cyclically nonbacktracking closed walk of length below T=min(A,B) therefore has at least one nonzero variable coefficient. A fresh prime p>(d-1)T ensures that any such nonzero integer coefficient is nonzero modulo p, since the maximum absolute rail is at most d-1. The usual last-variable greedy rule chooses each hub field value so as not to kill any form whose last nonzero variable is being assigned. There are at most C_d(d-1)^(T-floor((g-1)/2)) forms through a hub: root there, choose the prefix, and the final floor((g-1)/2) edges are uniquely determined by the endpoints. Take p also above this bound, and coprime to the modulus. If T>g, the nonzero voltage of a shortest base cycle guarantees connectedness. All reflection partitions and fixed centers are inherited without spare labels.

If A<=B, the new girth is exactly A: an edge-neutral return of length A closes in every additive voltage lift, and a cyclically nonbacktracking closed walk contains a simple cycle no longer than itself. This proves a chart-dependent optimum, not a sharper universal asymptotic footprint. The lower bound A>=3g follows from [Friedman–Izsak–Silberman](https://arxiv.org/abs/1511.03678), while the net-flow support argument is what transfers the potentially larger A to the restricted reflection coefficients.

## A cubic 6-to-22 seed

Use M=64 and, at centered rails s,u in {-1,0,1}, set f_s(i)=i+18s and g_u(j)=j+19u. Thus the red-to-blue offsets are {18,19,-38}={18,19,26} modulo 64. These are Euler's three clock offsets. The base is connected (difference 1), and the six distinct nonzero ordered differences exclude four-cycles. For instance R0,B18,R63,B25,R7,B26,R0 is a 6-cycle.

The [abelian-girth subgraph lemma](https://arxiv.org/pdf/1511.03678), Lemma 2.6, reduces A to the least weighted theta, figure-eight, or barbell. Figure-eights and barbells cost at least 24. A theta with at most 11 edges has each arm of length at most five because the other two form a cycle of length at least six. A common translation moves one endpoint to R0 or B0. The finite replay below checks all shorter thetas and yields a theta of lengths 1,5,5, e.g. the three paths encoded as [0,82], [0,83,57,75,56,82], [0,90,7,89,63,82] (R_i=i, B_j=64+j). Thus A=22, whereas the cubic checksum lower bound is 256. For this seed the local prefix bound gives fewer than 1,572,864 conditions per hub even before quotienting by rotation/reversal (sum the geometric bound d(d−1)^(ell−r−1) over 6<=ell<=21 with d=3 and r=2). A fresh prime above that number (and below twice it by Bertrand) and the greedy rule give the asserted chart. No search over potential assignments is required.

## Reproducible theta certificate

```js
const m=64,n=2*m,marks=[18,19,26],adj=Array.from({length:n},()=>[]);
for(let i=0;i<m;i++)for(const s of marks){const j=m+(i+s)%m;adj[i].push(j);adj[j].push(i);}
let best=13,witness=null,tests=0;
for(const root of [0,m]){
 const groups=Array.from({length:n},()=>[]);
 const trace=[root];
 const dive=()=>{const x=trace.at(-1);if(trace.length>1)groups[x].push(trace.slice());
 if(trace.length===6)return;
 for(const v of adj[x])if(!trace.includes(v)){trace.push(v);dive();trace.pop();}
 };dive();
 const dis=(a,b)=>!a.slice(1,-1).some(x=>b.slice(1,-1).includes(x))&&!(a.length===2&&b.length===2);
 for(const lists of groups)for(let i=0;i<lists.length;i++)for(let j=i+1;j<lists.length;j++){
   const a=lists[i],b=lists[j];if(a.length+b.length-2+1>=best||!dis(a,b))continue;
   for(let k=j+1;k<lists.length;k++){const c=lists[k],sum=a.length+b.length+c.length-3;if(sum>=best)continue;
     tests++;if(dis(a,c)&&dis(b,c)){best=sum;witness=[a,b,c];}
   }
 }
}
if(best!==11)throw Error('wrong theta minimum');
return {best,witness,tests};
```

Archive cues: [synchronized Fermat doubling](https://github.com/eliottcassidy2000/math/commit/1c30ce8fb435363836295b3fd1a3651fc34eef83) suggested isolating the invariant that survives the change in labels; [Petersen quotient and path rigidity](https://github.com/eliottcassidy2000/math/commit/30209429363068889b5a98516a6e7628503e9734) suggested separating quotient returns from actual cycles; [metagraph matching readers](https://github.com/eliottcassidy2000/math/commit/90da2559bd96fe83e295d18a0846655896682184) suggested using the first surviving local read rather than requiring every visited vertex to detect the obstruction.

This is a construction in the cyclic endpoint-sum model from the [Erdős #19 discussion](https://conjectures.io/problems/erdos19-erdos-19), not a proof of the general coloring conjecture.
