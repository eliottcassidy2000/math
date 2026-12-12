# Darby's full graph falls strictly below the isolated shift-cone capacity

2026-12-12. Any random triangle-free subgraph of Darby’s actual Γ₁ that uniformly retains edges has coverage **strictly bounded below the isolated-cone optimum 28/43**. More precisely, some finite Darby subgraph already has capacity strictly smaller than 28/43. This is a nonquantitative strict gap. It does not decide Erdős #592, prove the absence of a finite palette, or show an exact global capacity.

The two ingredients beyond a cone are (i) a nested family of actual cones with their shared stars at **every** pivot, so Ramsey thinning cannot discard the role change, and (ii) an anchored-row inequality. A fixed distinguished row of the second cone is allowed to use an arbitrary rule and correlate with its bulk. It still cannot realize the row imposed by the first cone.

**Dependencies.** [Euclid’s ordinal schedules](https://github.com/eliottcassidy2000/math/commit/79cf82f3a0a3286914ecde7bdc85496041e44c84), the [postponed-terminal splice](https://github.com/eliottcassidy2000/math/commit/0d777d8bf53a49b4bdc3f72f114f970543a0ac7b), the [unrestricted isolated-cone capacity and Ramsey–Kallenberg reduction](https://github.com/eliottcassidy2000/math/commit/aebac381ddb2426a5e0f85eda8bea6442a33062f), and [Euclid’s extremal kernel rigidity](https://github.com/eliottcassidy2000/math/commit/eab04023028814a0685fb775024771af67db9217). This proof uses the latter for an arbitrary conditional tag kernel, not merely oriented or finite kernels.

## 1. A repeatable ordinal host

For each finite n, use an outer shift cone at A, with forward neighbors B_ij for i<j≤n. In A-gap j, regard **all** incoming B_ij as simultaneous copies of an apex of a new shift cone whose ordered labels are 0 and all k>j. Its spokes at pairs (0,k) are the very same outer vertices B_jk. Other inner vertices, indexed by (k,l) with j<k<l, are new and wholly inside A-gap j. For every incoming B_ij we require its complete second cone on this common base. The claim only needs all these edges; additional edges would strengthen the obstruction.

Here is the extension of the postponed-terminal splice. In each A-gap j replace the old seven batches by the nested Euclid schedule. When that schedule emits an apex mark, emit one copy for each incoming B_ij consecutively. Name its vertices (0,k) by the outer name B_jk, omit each such vertex’s last nested box, and omit every nested apex’s final box. The B_jk last boxes are supplied in their later A-gaps; their top selectors left unused complete blocks. The B_ij apex terminal runs are supplied by their two original far A-gaps. For k>j the far A-gaps of B_jk precede those of B_ij, so the delayed fourth run is still exactly one run from the perspective of each copied apex. All new vertices finish locally. Clone labels are distinct and can be assigned successively by the same countdown controller. Relative to each copy of the apex the other copies' labels disappear on projection. An outgoing vertex in an earlier A-gap later becomes an incoming apex in its second A-gap, with the unused blocks allocated at its first selector. No recurrence or circular ordering of numeric labels is required.

For internal base edges of a nested cone, the postponed vertices have first nested coordinate 0 and hence only outgoing old shift links. Their neighbors end before their third boxed run, so the new terminal labels do not split any link’s runs. For the outer graph all four A-gaps are unchanged and the required pivot links B_ij→B_jk are now certified by the inserted cones. Keep the original seven batches at gaps with fewer than two outgoing vertices or no incoming vertex. This establishes the repeated host. The bundled replay checks the required projections for n=3,…,14; the symbolic padding argument gives **all** n. Inserted vertices may be shared by several cones with the same pivot, but the proof does not require their inter-cone nonedges.

## 2. Thin both layers while retaining the role change

Suppose finite hosts of unbounded n admit laws with every edge retained with probability at least 28/43−o(1). Regard the outer edge indicators and all the inner edge indicators as an enriched finite array of named bits indexed by the outer labels, with finitely many types of bounded arity. The special inner index 0 is a constant in the type, not one of the labels being thinned. A restriction to an ordered subset keeps *the same template*: the inner parts belonging to a retained (i,j) restrict to 0 and the retained indices k>j. In particular each shared edge still has its two roles.

Quantize the induced probability of each finite array pattern and apply finite Ramsey to all sizes up to a fixed r. Choosing n sufficiently large and then diagonalizing as r increases gives an infinite law invariant under increasing subsequences of the outer index set, as in the isolated-cone proof. Triangle constraints and all marginal inequalities are closed finite-cylinder conditions, so they survive. Shared bits are *identities of coordinates*, hence survive too. This uses only arbitrarily large finite hosts and asserts no infinite shift cone inside a single actual Darby forward link.

The outer cone must now have the canonical extremal law: conditional on q=3,4 (weights 27/43,16/43), its missing spokes are strictly increasing i.i.d. uniform tags. Every allowed outer link is kept almost surely: the supporting inequality is tight, forcing equality of the allowed and actual link probabilities. Fix two outer indices i<j (e.g. the first two). For k>j let R_k be the **missing** edge B_ij—B_jk. It is a link in the outer cone and the spoke (0,k) in the cone at B_ij.

From the outer law, the empirical mean of R_k converges almost surely to a latent l. Conditional on a,b, the tags at i,j, l=0 when a<b; otherwise l is the proportion of tags ≤b. Thus the law of l is
```
l:             0   1/4   1/3   1/2   2/3   3/4   1
mass × 43:    15     4     9     3     6     2     4
```
In particular E l=15/43.

## 3. An anchored-row obstruction, even allowing arbitrary correlations

In the cone at B_ij let X_kl be the missing spoke at the pair (k,l) with j<k<l. Restrict to the bulk excluding 0. The sequence R and the bulk array X are jointly invariant under increasing relabelings of the indices greater than j. Apply the same Kallenberg representation to a pair payload (X_kl,R_k,R_l). For precision, the first-position unary mark is almost surely a function of the global seed and the vertex seed alone: in two payloads with the same first position and distinct later positions it is the identical mark, but conditional on the two shared seeds the representations use independent remaining seeds. Two conditionally independent identical bits are deterministic given the conditioning. The resulting conditional row probabilities can therefore be arbitrary functions of the bulk vertex seeds, but cannot carry a dependence on a second fresh vertex.

By bulk optimality and kernel rigidity, for almost every global seed the bulk tags are uniform among q=3 or 4 ordered parts, with missing X_kl iff tag(k)<tag(l). The anchor rule R_k need not be a canonical tag rule. Let h on the bulk tag space be its conditional acceptance function for a missing spoke, allowing any dependence on a vertex seed and taking values in [0,1]. The empirical mean of R_k conditional on that global seed is ∫h=l. It is the **same** empirical mean as above, by almost sure convergence on the joint law. Conditional on a vertex tag of rank a=1,…,q, its bulk outgoing omission rate is (q−a)/q. Consequently the smallest possible conditional Pr(R_k X_kl=1) at given l is obtained by allocating h to the cheapest tags first: at most 1/q of mass at cost 0, then 1/q at cost 1/q, and so forth. Let its piecewise-linear cost be d_q(l). We do not assume anything about the coupling of q with the outer mean l.

Here are the two costs, in common units of 1/144 at the only l values that can occur:
```
l:             0  1/4  1/3  1/2  2/3  3/4   1
144 d_3(l):   0    0    0    8   16   24   48
144 d_4(l):   0    0    3    9   21   27   54
```
Taking even the cheaper of the two rows at every l gives E d_q(l) ≥ 360/(43·144) = **5/86**. Meanwhile both E R_k and E X_kl equal 15/43. Therefore the inner link from (0,k) to (k,l) can be retained with probability at most
```
Pr(R_k or X_kl) ≤ 30/43 − 5/86 = 55/86 < 28/43 .
```
It is a genuine edge of the nested cone. This contradicts its required coverage in the limit.

Thus capacities of these finite hosts cannot approach 28/43 along unbounded sizes. If every finite Darby subgraph had capacity at least 28/43, the constructed hosts in particular would give the contradictory limit. Hence a finite actual-host strict obstruction exists. **The 1/86 in the last line is a deficit after imposing limiting exact bulk optimality; it is not a proved numerical gap for the unrestricted graph.** Turning it into a uniform explicit gap would require quantitative thinning and stability, or an independent finite certificate.

## Proof receipt

The local cap and rigidity are pinned inputs. New proof moves: the repeatable marked overlap at all pivots and the anchored inequality, not an assumption that all layers share the same tags. The independent replay checks 9,112 required directed projections and the finite slack table. It is not a proof-assistant formalization of the Ramsey representation.

```js
function build(s){
const rows=new Map, all=[];
function emit(k,m){if(!rows.has(k))rows.set(k,[]);rows.get(k).push([all.length,m]);all.push([k,m,gRef]);}
const id=(i,j)=>i+":"+j;
let gRef;for(let g=0;g<=4*s+2;g++){gRef=g;
 emit("A",g===0||g===4*s+2?"B":g===s+1?"T":"u");
 if(g<=s&&g>0){
  const I=Array.from({length:g-1},(_,i)=>id(i+1,g)),O=Array.from({length:s-g},(_,i)=>id(g,g+i+1));
  for(const b of I)emit(b,"B");
  for(const mark of ["u","T","u"]){
   for(const c of O)emit(c,"B");
   for(const b of I)emit(b,mark);
  }
 }
 for(let i=1;i<=s;i++)for(let j=i+1;j<=s;j++)if(g===4*s-2*j||g===4*s-2*j+1)emit(id(i,j),"B");
}
return {rows,all};
}
function gamma(a,b){
 let i=0,j=0,L=[];
 while(i<a.length||j<b.length){
  const k=i<a.length&&(j===b.length||a[i][0]<b[j][0])?0:1, mark=k===0?a[i++][1]:b[j++][1];
  if(!L.length||L.at(-1)[0]!==k)L.push([k,""]);
  L.at(-1)[1]+=mark;
 }
 if(L.length!==9||L[0][0]!==0)return false;
 const [[,a0],[,b0],[,a1],[,b1],[,a2],[,b2],[,a3],[,b3],[,a4]]=L;
 return [a0,a4,b0,b1,b2,b3].every(w=>w.includes("B"))&&
      [a1,a3].every(w=>/^u+$/.test(w))&&a2.includes("T")&&!a2.includes("B");
}


function host(n){
 let serial=0;const rows=new Map,outer=build(n),parts=[];
 function emit(v,m){if(!rows.has(v))rows.set(v,[]);rows.get(v).push([serial++,m]);}
 const done=new Set;
 for(const [v,m,t] of outer.all){
  if(v==="A"||t<2||t>n-2){emit(v,m);continue;}
  if(done.has(t))continue;done.add(t);
  const r=n-t+1,nest=build(r),roots=Array.from({length:t-1},(_,i)=>(i+1)+":"+t);
  const vv=v=>{
   const [a,b]=v.split(":").map(Number);
   return a===1?t+":"+(t+b-1):"N"+t+"_"+v;
  };
  const inner=[...nest.rows.keys()].filter(k=>k!=="A");
  const drop=new Set(inner.filter(v=>v.startsWith("1:")).map(v=>nest.all.findLastIndex(x=>x[0]===v)));
  for(const [i,[v,m]] of nest.all.slice(0,-1).entries())if(!drop.has(i)){
    if(v==="A")for(const root of roots)emit(root,m); else emit(vv(v),m);
  }
  parts.push({roots,inner,vv});
 }
 const orig=[...outer.rows.keys()].filter(x=>x!=="A");
 parts.push({roots:["A"],inner:orig,vv:z=>z});
 let count=0;
 for(const {roots,inner,vv} of parts){
  for(const root of roots)for(const a of inner){
   if(!gamma(rows.get(root),rows.get(vv(a))))throw Error([n,root,a]);
   count++;
  }
  for(const a of inner)for(const b of inner)if(a.split(":")[1]===b.split(":")[0]){
   if(!gamma(rows.get(vv(a)),rows.get(vv(b))))throw Error([n,a,b]);
   count++;
  }
 }
 return count;
}
let checked=0;for(let n=3;n<=14;n++)checked+=host(n);
const mass=[[0,15],[3,4],[4,9],[6,3],[8,6],[9,2],[12,4]];
let mean=0,lo=0;
for(const [l,w] of mass){
 const deficit=q=>{
  let t=l,s=0;
  for(let j=0;j<q;j++){let a=Math.min(t,12/q);t-=a;s+=a*j*(12/q);}
  return s;
 };
 mean+=w*l;lo+=w*Math.min(deficit(3),deficit(4));
}
if(mean!==12*15||lo!==360||2*mean*12-lo!==55*72)throw Error("anchored deficit");
console.log({checked,mean,lo});
```
