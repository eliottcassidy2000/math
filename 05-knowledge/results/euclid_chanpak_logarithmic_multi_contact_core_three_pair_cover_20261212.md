# Three marked pairs compress a multi-contact Chan–Pak core to logarithmic size

This concerns the existing apex interface with at least two contacts, ordinary count H, exposed response R_+, and positive gap d=R_+−H. It does **not** bound the scalar Chan–Pak spectrum, one-contact witnesses, or unrestricted tournament constructions.

**Theorem.** For 2≤D≤X, the number of distinct H≤X realized by this interface with 0<d≤D is at most

    2^((44+o(1)) log₂ D · log₂ log₂ D) · O(log(2X))

as D grows. Uniformly, the exponential factor can be written 2^O(log(2D) log log(4D)). In particular set

    D = floor(2^(log₂ X / (64 log₂ log₂ X))).

The count is at most X^(11/16+o(1)). Consequently almost every positive odd H needs a gap larger than this threshold in the multi-contact interface.

This strengthens the archived [fixed-gap normal form](https://github.com/eliottcassidy2000/math/blob/5db4d143eced180b2f619f9e71f59fadeb030448/05-knowledge/results/chanpak_f1_physical_carry_20261114/FIXED_GAP_RAYS.md) and its [sparse-arc count](https://github.com/eliottcassidy2000/math/blob/5db4d143eced180b2f619f9e71f59fadeb030448/05-knowledge/results/chanpak_f1_physical_carry_20261114/SPARSE_GAP_ENCODING.md). There are three savings: pure singleton contacts can be grouped in one strong component; repeated mixed contacts allow independently routing intervening vertices; and just three marked pairs cover the entire core.

## One pair costs exponentially in its core length

Fix a pair of contacts u,w. Put W equal to the puncture minus the two marks, and use its ordered strong components. Peel the maximal leading union of components beating both marks and trailing union losing to both, as in the fixed-gap theorem. Let C_uw be the retained interval with the two marks included. Write e=E_uw for the pair's defect contribution. The [marked contraction identity](https://github.com/eliottcassidy2000/math/blob/5db4d143eced180b2f619f9e71f59fadeb030448/05-knowledge/results/chanpak_f1_physical_carry_20261114/CONTACT_PAIR_DEFECT.md) writes e=A+O+J, with A and O the counts of the AND and OR contractions, and J the mixed placement count.

Let θ=3/log₂5 and γ=3θ/2. By [Busch's strong-tournament lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3), a strong component of size s≥3 contributes at least 5^((s−1)/3) Hamilton paths. Counts multiply over the ordered components. Therefore the total size of nonsingleton components is at most γ log₂ H(W), since s≤3(s−1)/2. Inserting a new vertex into a Hamilton path is always possible, preserving the old order: use an available endpoint or a change of orientation along the path. This gives H(W)≤min(A,O)≤e and bounds the nonsingleton portion of C_uw by γ log₂e.

Now consider a surviving singleton z beating both marks. There is a vertex a in an earlier component not beating both, or this singleton would still lie in the peeled prefix. The AND merged mark q gives q→a→z→q. Thus **all** these singletons belong to the same strong component as q, bounding their number by θ log₂A. The dual argument in OR groups all surviving singletons losing to both into one strong component containing its mark, costing at most θ log₂O.

Finally, consider one mixed type, for example singletons beating u and losing to w. If there are k≥2 such surviving singletons, take the first x and last y in the component order. Each vertex strictly between them can go independently to the left path ending at y→u or to the right path starting w→x. Within each fragment of each component choose a Hamilton path; the component order concatenates these fragments, with y and x as the required endpoints. All earlier vertices go left and later vertices go right. This gives at least 2^(k−2) different complementary placements counted in J. It uses the whole interval between the two endpoints, not just the number of pairs of endpoints. Each of the two mixed types therefore costs at most 2+log₂e vertices.

With the two marks included,

    |C_uw| ≤ 6 + κ log₂ e,     κ = γ+2θ+2.

The logarithm cannot be improved in order: take the transitive puncture order u, k mixed singletons, w, then a nonempty transitive suffix. The apex contacts only u,w. The retained core has k+2 vertices, A=O=1, and J=Σ_{t=1}^{k−1}(k−t)2^(t−1)=2^k−k−1, so d=e=2^k−k+1. This is sharpness of core **size**, not of the scalar count bound.

## Three intervals cover the full normalized core

Each C_uw is an interval in the same full puncture SCC order. The union over all marked pairs is the normalized core C and its complement the universal ordinal prefix and suffix, as in the fixed-gap proof. Pick one pair interval with the leftmost endpoint and one with the rightmost endpoint. If they overlap, two suffice. If they are disjoint, choose one contact from each; its pair interval meets both, so three suffice. Every pair contribution satisfies e≤d. Hence

    |C| ≤ 18 + 3κ log₂d.

The normalized left and right retained wings G and B keep only nonsingleton components, with m=H(G), q=H(B) and mq≤d by the gap formula (take q=1 for an empty right block). Busch again gives total size at most γ log₂d. Thus the finite template **including all contacts** has at most 18+22 log₂D vertices. Only a free transitive tail remains unbounded.

## Count the numerical readouts, not the tournaments

Write M=floor(18+22 log₂D). In the suffix-free case the normal form gives an isolated number H=m(h_C+P_C)−d. Otherwise it gives a dyadic ray

    H=a+b·2^s,   a=m q h_C−d,   b=m f_B P_C>0,

where h_C is the core Hamilton count, P_C is the marked starting response, and f_B is the unrestricted complementary path count. For a block of t vertices, h≤t!, and a count of ordered complementary paths is at most (t+1)t!: choose a full permutation and a split position. Thus |a|≤D(M!+1) and b≤D(M+1)^2 M!, using |B|!·|C|!≤M!. The isolated numbers satisfy the same order of bound. Since a≥−D and b≥1, each ray yields at most 1+log₂(X+D) targets through X.

There are at most O(D²(M+1)^2(M!)²) integer ray pairs. Its base-two logarithm is at most 44 log₂D·log₂log₂D+O(log D) by the bound on M. Substituting the stated D gives the exponent 11/16. This is a scalar overcount, not a new sufficiency test: actual attainable pairs still require the physical core and exact defect equations.

The [skew six-type seam comparison](https://github.com/eliottcassidy2000/math/blob/d9cb46a74e5178c80afdc65316ac2769fcfead5d/05-knowledge/results/kaczynski_erdos151_skew_full_seam_sampling_gap_exact_20261212.md) prompted revisiting which multi-contact costs can be charged together. Here the independent choices really are independent: they are vertex allocations between two fixed ordered endpoints. The three-interval argument then avoids summing overlapping contact cores.

## Finite checks of the proof ingredients

The replay computes literal complementary pairs by subset path counts. It checks the pure SCC grouping, exponential mixed routing, pair bound and three-cover for every labeled tournament through order five and for seeded samples through order nine. The all-order proof is the argument above, not extrapolation from this replay.

```js

const v=n=>Array.from({length:n},(_,i)=>i), S=V=>V.map((_,i)=>1<<i).reduce((a,b)=>a+b,0);
function paths(T){
 const n=T.length,N=1<<n,F=Array.from({length:N},()=>new Int32Array(n));let H=new Int32Array(N);H[0]=1;
 for(let i=0;i<n;i++)F[1<<i][i]=1;
 for(let a=1;a<N;a++)for(let i=0;i<n;i++)if(F[a][i]){
  H[a]+=F[a][i];
  for(let j=0;j<n;j++)if(!(a>>j&1)&&T[i][j])F[a+(1<<j)][j]+=F[a][i];
 }
 return {F,H};
}
function scc(T,W){
 const R=W.map(x=>W.map(y=>x===y||T[x][y]));
 for(let k=0;k<W.length;k++)for(let i=0;i<W.length;i++)for(let j=0;j<W.length;j++)R[i][j]||=R[i][k]&&R[k][j];
 const rem=new Set(v(W.length)), P=[];
 while(rem.size){const a=rem.values().next().value;const Q=[...rem].filter(i=>R[a][i]&&R[i][a]);for(const i of Q)rem.delete(i);P.push(Q.map(j=>W[j]));}
 return P.sort(([a],[b])=>T[a][b]?-1:1);
}
const cnt=[0,0,0], ck=(x,n)=>{if(!x)throw Error(n);};
function inspect(T){
 const n=T.length,V=v(n), {F}=paths(T), G=paths(T.map((_,i)=>T.map(r=>r[i]))).F, C=scc(T,V), I=V.map(x=>C.findIndex(L=>L.includes(x))), E=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
  let e=0;const W=V.filter(x=>x!==a&&x!==b), full=(1<<n)-1;
  for(let A=full^(1<<a)^(1<<b);;A=(A-1)&(full^(1<<a)^(1<<b))){
   const B=(full^(1<<a)^(1<<b))^A;
   e+=F[A|1<<a][a]*G[B|1<<b][b]+F[A|1<<b][b]*G[B|1<<a][a];
   if(!A)break;
  }
  const P=scc(T,W), h=W.length, mask=(j,op)=>op?(T[W[j]][a]||T[W[j]][b]):(T[W[j]][a]&&T[W[j]][b]), Q=(op)=>v(h+1).map(i=>v(h+1).map(j=>i===j?0:j===h?+mask(i,op):i===h?+!mask(j,op):T[W[i]][W[j]]));
  const A=Q(0),B=Q(1), aa=paths(A).H[(1<<(h+1))-1],bb=paths(B).H[(1<<(h+1))-1],J=e-aa-bb;
  let l=0,r=P.length;
  while(l<r&&P[l].every(x=>T[x][a]&&T[x][b]))l++;
  while(r>l&&P[r-1].every(x=>T[a][x]&&T[b][x]))r--;
  const D=P.slice(l,r), D1=D.filter(L=>L.length===1).flat(), pure0=D1.filter(x=>T[x][a]&&T[x][b]), pure1=D1.filter(x=>T[a][x]&&T[b][x]);
  const ai=scc(A,v(h+1)).find(L=>L.includes(h)),bi=scc(B,v(h+1)).find(L=>L.includes(h));
  ck(pure0.every(x=>ai.includes(W.indexOf(x)))&&pure1.every(x=>bi.includes(W.indexOf(x))),"pure SCC");
  let lower=0;
  for(const u of [a,b]){
   const M=D1.filter(x=>T[x][u]&&!T[x][u===a?b:a]);
   if(M.length>=2){
    const p=P.findIndex(L=>L.includes(M[0])),q=P.findIndex(L=>L.includes(M.at(-1)));
    lower+=2**P.slice(p+1,q).flat().length;
   }
  }
  ck(J>=lower,"mixed exponential");
  const U=[a,b,...D.flat()], p=Math.min(...U.map(x=>I[x])),q=Math.max(...U.map(x=>I[x]));
  ck(C.slice(p,q+1).flat().length===U.length,"interval");
  ck(U.length<=6+(2+10.5/Math.log2(5))*Math.log2(e)+1e-10,"pair bound");
  E.push({a,b,p,q,e});cnt[0]++;
 }
 for(let A=1;A<1<<n;A++){
  const M=E.filter(({a,b})=>(A>>a&1)&&(A>>b&1));if(!M.length)continue;cnt[1]++;
  const L=M.reduce((x,y)=>x.p<y.p?x:y), R=M.reduce((x,y)=>x.q>y.q?x:y);
  let U=[L,R];if(L.q<R.p){const m=M.find(({a,b})=>a===L.a&&b===R.a||b===L.a&&a===R.a);if(!m)throw Error("bridge");U.push(m);}
  for(let i=L.p;i<=R.q;i++)ck(U.some(({p,q})=>p<=i&&i<=q),"three-cover");
 }
 cnt[2]++;
}
const make=(n,k)=>{const T=v(n).map(()=>v(n).fill(0));let c=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){T[i][j]=Number(k>>BigInt(c++)&1n);T[j][i]=1-T[i][j];}return T;};
for(let n=2;n<=5;n++)for(let i=0n;i<1n<<BigInt(n*(n-1)/2);i++)inspect(make(n,i));
let seed=37n;for(let n=6;n<=9;n++)for(let j=0;j<80;j++){seed=(6364136223846793005n*seed+1n)%(1n<<64n);inspect(make(n,seed));}
console.log(cnt);

```
