# The mod-three run needs all named signs, or only a spanning tree of pair checks

This answers the [question about the number of sign bits](https://app.slack.com/archives/C0CR5PHT4LR/p1797337603005659) on the [three-lane mod-three chart](https://github.com/eliottcassidy2000/math/blob/1bc8c035d79ba228647a82e07a1e7b657b23d039/research/gilbreath_mod3_depth_two_three_lane_inverse_sign_language.md). Supply the ordered prime residues modulo three for a packet of m+2 odd labels. The m strict signed first differences are hidden. A run is certified if all m absolute first differences agree modulo three. A named test reads one sign; a paired test reads equality of two signs, not the whole pair histogram.

- If all raw triples are monochromatic, the residue word already certifies the run; if some but not all are monochromatic it already rejects.
- Otherwise the **clean worst-case** minimum is **m named sign reads** or **m−1 paired sign reads**, for m≥2, when admissible odd tapes are allowed. Both lower bounds have actual consecutive-prime witnesses for each m=2…7; the named-sign bound has them through m=10.
- With e wrong replies and s marked erasures, put D=2e+s+1. The exact **fixed** budget in the named-sign menu is mD. In the paired menu it is m−1 for D=1 and **ceil(mD/2)** for D≥2 (parallel address repeats allowed). For D≥2 the lower bounds also have actual-prime witnesses for m=2…10.

These statements price a finite observer on one residue word. They are not a statistical law or a Gilbreath proof.

## Removing the known phase

Write η_i for the nonzero residue of signed d_i in {+1,−1}, known from the supplied triple. The absolute residue is η_i multiplied by the hidden sign σ_i. Let y_i∈{0,1} encode this adjusted sign. Certification is equality of all the y_i, with **both constants allowed**. A paired sign equality reveals y_i XOR y_j after a known correction.

For a fixed active residue word, every strict σ is possible in the synthetic model. Choose the raw half-gap residues from the word. Each strict comparison is an orientation of one edge in a path on the half-gaps. A topological ordering gives integer ranks compatible with those inequalities; using three times the rank plus its residue preserves them and can make every gap positive. Scale all differences by a number congruent to 1 mod 3 and divisible by every other prime at most m+2, and choose a CRT translation into the prescribed initial residue and a unit at the other primes. This produces an admissible odd tape with the same signs. It does not claim that such a tape can always be placed on actual consecutive primes.

## Exact query budgets

A named fixed bank with multiplicities t_i distinguishes an all-constant assignment from its one-position flip only on the copies of sign i. All positions therefore need t_i≥D; these suffice for every good/bad pair. In a clean adaptive decision tree, follow a good answer path: an unqueried sign can still be flipped, so m are needed.

A paired bank is a multigraph on the m signs. Relative to either constant, any nonconstant assignment changes exactly the reports in the cut of its ones. Thus distance D is equivalent to edge connectivity at least D. A tree attains the clean minimum and a clean adaptive answer path still needs to connect all vertices. For D≥2, each vertex requires degree at least D, giving ceil(mD/2). At m=2 repeat its edge. Otherwise, for even D repeat the cycle D/2 times. For odd D≥3, start with the cycle plus an antipodal perfect matching if m is even. For m=2k+1 odd add edges (i,i+k) for i=0…k with indices in 0…2k. This covers every vertex. A cut with only two cycle edges has a contiguous smaller shore of at most k vertices, so no length-k chord is internal to it and an added edge crosses. The starting bank has connectivity three and ceil(3m/2) edges; add (D−3)/2 copies of the cycle. If named and paired reads are both allowed, the clean count still cannot beat m−1: attach singletons to a fixed dummy vertex and take a proper component avoiding that dummy. For D≥2, incidences still give at least ceil(mD/2).

This differs from the [Newton pair bank](https://github.com/eliottcassidy2000/math/blob/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81/research/project04-native-distinct-circulant-pair-bank.md): global complementation here preserves the verdict, so no nonbipartite full-support detection is needed. The [AP odd-shell tree synchronizer](https://github.com/eliottcassidy2000/math/blob/ebc25383379bfdab8d65e9614efe1626a468ee65/01-canon/theorems/THM-4116-boundary-state-gluing-and-ap-odd-shell-tree-synchronizers.md) has the same surviving phase sheet per component, though its original inputs are not prime signs. The [integral tournament cocycle audit](https://github.com/eliottcassidy2000/math/blob/ebc25383379bfdab8d65e9614efe1626a468ee65/05-knowledge/results/session139_incidence_moduli_and_stability_20261102/independent/audit_integral_cocycle.py) keeps face signs for a different operator; here only a graph coboundary is read. The [square-sum attachment atlas](https://github.com/eliottcassidy2000/math/blob/ebc25383379bfdab8d65e9614efe1626a468ee65/05-knowledge/results/attachment_lattices_square_sum_20261023/README.md) separates named observer addresses from histograms, which similarly matters here.

## Exact adaptive cost for named signs

For m≥2, the exact adaptive named-sign budget with e wrong replies and s marked erasures is

    m(e+1)+e+s.

Here is a difference from the fixed m(2e+s+1) bank. Erased replies can simply be skipped, so first take s=0. For the lower bound, follow a truthful path for a good constant vector, say all zero. Each name must be read e+1 times before acceptance: otherwise its one-position flip is still possible. Let j be the last name to reach that threshold on this path. Follow the same truthful prefix up to just before its (e+1)-st reply. Then answer truthfully for the bad alternative whose only one is at j. It has used exactly e lies on the earlier reads of j, while the good vector cannot be ruled out until e+1 further replies of one have arrived there. The prefix has length at least (m−1)(e+1)+e; adding the e+1 necessary further replies gives the desired lower bound. This argument uses only the good vector and its m one-flips, so the prime windows below witness it through m=10, for every budget. Erasing the first s replies adds s to the lower bound.

For the upper bound, read the first sign until one bit appears e+1 times. That fixes a reference; if a opposite replies appeared, exactly a of the errors have already been spent. Write k=e−a. For the remaining signs, track each number R_i of reference replies and O_i of opposite replies, and their total O=ΣO_i. Reject if O>k. Otherwise check signs in any order, continuing on a sign until R_i−O_i≥k+1−O, then move on. Later replies can only lower the required margin. Once every sign passes, any nonempty set S of signs differing from the reference would need O+Σ_(i∈S)(R_i−O_i)≥k+1 errors, so accept. No sign receives more than k+1 reference replies. On an accepting path there are at most k opposite replies. On a rejecting path, the (k+1)-st opposite reply must arrive before all (m−1)(k+1) reference slots have been used, because those slots would have sufficed for acceptance. Thus at most (m−1)(k+1)+k further nonerased reads are needed. Including the reference reads gives m(e+1)+e−(m−1)a, never more than the bound.

## Exact adaptive cost for paired signs

Let A(m,k)=m−1 for k=1 and A(m,k)=ceil(mk/2) for k≥2. If pairs may be repeated, the exact adaptive paired-sign budget is

    A(m,e+1)+e+s.

Every good vector has the **same** pair-report transcript (all zero after the known correction). Start with an edge bank of distance e+1 from that reference, of minimum size A(m,e+1). Read its edges in order, advancing only when an answer matches the reference. Count mismatching answers, rejecting at e+1 mismatches. Erasures do not advance either counter. If a nonconstant vector passed all the scheduled edges, an incorrect reference answer was required at each of at least e+1 differing edges, impossible. At most A(m,e+1)+e nonerased reports are needed.

For the lower bound, on the all-reference path keep track of how many named reports each nonconstant vector would disagree with. Before accepting, every such vector needs at least e+1 discrepancies. The first time all reach that threshold cannot be earlier than query A(m,e+1). Stop just before it; some nonconstant vector had at most e discrepancies, and the next report is one that separates it. From there answer as that vector. It remains feasible, and the reference remains feasible until at least e+1 further separating reports. This forces A(m,e+1)+e reports. Erasing the first s yields the additional s. This is the one-reference mechanism in the [named-phase adaptive fault bank](https://github.com/eliottcassidy2000/math/blob/a166a85e6313ddb08b0be01e3f8be810d7ebf3e3/research/project11_hinge_adaptive_faults_and_universal_phase_budget.md), applied to the exact graph of this arithmetic observer.

For actual primes with e≥1, the same threshold argument may track just the m one-flip witnesses: each name must appear e+1 times, forcing at least ceil(m(e+1)/2) reports before the switch. Thus the finite one-flip certificates also witness the adaptive paired bound through m=10 for e≥1. At e=0 use the all-complement-classes certificate through m=7.

## Actual primes: two kinds of witnesses

For the named lower bound, find **one** raw residue word supporting a good sign vector and all m of its single-coordinate flips. For the paired clean lower bound, a stronger sufficient witness is a raw word exhibiting all 2^(m−1) sign classes modulo common complement. This covers every nontrivial cut and at least one good vector. The scan checks consecutive primes below 10 million; for each required inventory it records where the necessary witnesses have all been seen. The following are the terminal primes in the two searches:

| m | All single flips of one good vector | All complement classes of one raw word |
|---:|---:|---:|
| 2 | 127 | 97 |
| 3 | 1669 | 701 |
| 4 | 3467 | 12413 |
| 5 | 15569 | 85571 |
| 6 | 43961 | 631459 |
| 7 | 96847 | 7496893 |
| 8 | 357347 | not found |
| 9 | 1155053 | not found |
| 10 | 2177531 | not found |

The primes realizing the different profiles are generally different windows with the same supplied residue word. In the paired robust lower bound for D≥2 only single-position flips are needed, because a pair differing at one position charges the incident edges. Thus the finite actual-prime claims do not require all complement classes at m=8,9,10.

```js
console.log((()=>{
const N=10000000,B=new Uint8Array((N>>1)+1),P=[];
for(let p=3;p*p<=N;p+=2)if(!B[p>>1])for(let x=p*p;x<=N;x+=2*p)B[x>>1]=1;
for(let p=5;p<=N;p+=2)if(!B[p>>1])P.push(p);
let out=[];
for(let m=2;m<=10;m++){const bank=new Map,W=1<<m;let found=null,hit1=null,hitQ=null,highest=0,highestWord=0;
 for(let j=0;j+m+1<P.length;j++){
  let w=0,v=0,ok=true;
  for(let i=0;i<m+2;i++){w+=((P[j+i]%3)-1)<<i;
   if(i>=2){const s=P[j+i]+P[j+i-2]-2*P[j+i-1];if(s%3===0){ok=false;break;}if(s>0)v|=1<<(i-2);}
  }
  if(!ok)continue;let o=bank.get(w);if(!o){o=[0,new Uint8Array(W)];bank.set(w,o);}
  if(o[1][v])continue;o[1][v]=1;o[0]++;
  if(o[0]>highest){highest=o[0];highestWord=w;}
  if(o[0]===W&&!found)found=[P[j],P[j+m+1],w];
  let y=0;for(let i=0;i<m;i++){const dif=P[j+i]+P[j+i+2]-2*P[j+i+1];if((dif%3+3)%3===1)y|=1<<i;}
  if(!hit1&&[y,y^(W-1)].some(k=>o[1][k]&&Array.from({length:m},(_,t)=>o[1][k^(1<<t)]).every(Boolean)))hit1=[P[j],P[j+m+1],w];
  if(!hitQ&&o[0]>=W/2&&Array.from({length:W/2},(_,i)=>o[1][i]||o[1][(W-1)^i]).every(Boolean))hitQ=[P[j],P[j+m+1],w];
  if(found&&hit1&&hitQ)break;
 }
 out.push([m,W,highest,highestWord,found,hit1,hitQ]);
}
if(out.some(([m,_,__,___,____,h,q])=>!h||(m<=7&&!q)))throw Error('witnesses');return out;
})());
```
