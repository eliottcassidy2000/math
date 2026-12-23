# Weighted handoff Ferrers tariff and one odd-modulus descent chart

2026-12-23. Combines the [Zero-Regiment handoff affine compression](https://github.com/eliottcassidy2000/math/commit/b359c9ce5c422fd0e99383c86a1a65bf0793c7e4), [Kaczynski's unbounded residue-height tariff for individual Syracuse steps](https://github.com/eliottcassidy2000/math/commit/11b64d4f5d5fbf05aa3633b100e214269aa2af6b), and [Euler's marked first-crossing cylinders](https://github.com/eliottcassidy2000/math/commit/cb00091b2d1242d962a51945a451790610323014). Here pack the actual compressed handoffs, weighted by their distinct drain depths, and certify injectivity without storing endpoint heights.

## Weighted Ferrers packing

For odd input n_i let m_i=v2(n_i+1), w_i=v2(3^m_i (n_i+1)/2^m_i−1)>=1. The handoff endpoint obeys

    (n_(i+1)+1)/(n_i+1) =
      (3^m_i/2^(m_i+w_i)) * (n_(i+1)+1)/(n_(i+1)+2^(-w_i)).

Modulo three, n_(i+1)=−2^(-w_i), giving class c=1 for odd w and c=2 for even w. Suppose the r endpoints are distinct and none falls below n0. Let n_c be the smallest odd integer >=n0 congruent to c mod3; arrange each class's depths in nonincreasing order w_(c,0),...,w_(c,r_c−1). Then

    (n_r+1)/(n0+1) <= 3^K/2^(K+W) *
      product_(c=1,2) product_(j=0)^(r_c−1)
      (n_c+6j+1)/(n_c+6j+2^(-w_(c,j))),

where K=sum m_i,W=sum w_i.

Proof: f_w(x)=log((x+1)/(x+2^(-w))) decreases with x. If w>w', then f_w−f_w'=log((x+2^(-w'))/(x+2^(-w))) also decreases with x. Thus assigning a larger w to a smaller height only increases the product. Pack the distinct odd heights of each class in their progression with spacing six. This is the exact optimal product bound for these stated distinct-height and depth constraints, not a claim that an actual orbit attains equality. When the bound is <1, either a strict drop or a collision has occurred. Residue-injectivity excludes the latter.

## One odd chart certifies an entire congruence cylinder

The 15 actual handoffs of seed 27 are

    (2,1),(5,1),(1,1),(2,1),(3,1),(4,1),(1,2),(3,1),
    (2,1),(6,2),(4,3),(1,1),(1,1),(1,3),(1,2).

K=37,W=22,S=59. The packed bound at n0=27 is about 0.9453035424914374<1, at handoff 14 it is >1. So the unordered drain depths plus marked total length force a drop or collision at or before the fifteenth handoff, without the two chronology separators of the independent affine certificate. The remaining mark is endpoint distinctness.

Read the shifted affine equation modulo 61, with 2 invertible. For seed 27 the 16 endpoint residues, including the start, are

    27,31,60,30,42,53,18,45,39,14,57,28,6,20,0,23.

All distinct, so collision is excluded. Mod61 exactly nine starting residues distinguish all endpoints: {7,13,27,28,38,41,44,55,57}. No smaller odd modulus distinguishes all for actual seed 27. If a different starting chart is allowed, modulus29 is the FIRST odd modulus that can distinguish all 16 affine endpoints, with the unique starting residue 10 (fewer than 16 residues impossible by pigeonhole).

Every positive n congruent to 27 modulo 2^60 has the same finite odd-step valuation word and the same handoff types: along the first j steps its difference from the reference is 3^j·2^(60−S_j) times an integer, so each next valuation guard is preserved. Then n>=27 and the packed correction product only decreases with n. Further impose one of the nine valid residues mod61, or n≡10 mod29. CRT gives infinite explicit families with certified strict descent by 37 odd steps, without storing their actual large integer endpoint heights. The chronological affine certificate covers this cylinder by a separate method; the new result is an alternate weighted compression and modular collision certificate, not a new numerical stopping-time claim.

Exact replay:
```js
const W=[[2,1],[5,1],[1,1],[2,1],[3,1],[4,1],[1,2],[3,1],[2,1],[6,2],[4,3],[1,1],[1,1],[1,3],[1,2]];
const n=27n;let K=0,S=0,G=[[],[]],first=0;
for(let r=0;r<W.length;r++){let [m,w]=W[r];K+=m;S+=m+w;G[w%2?0:1].push(w);
 let A=1n,D=1n;
 for(let c=0;c<2;c++){let t=n;while(t%2n===0n||t%3n!==BigInt(c+1))t++;
  let g=G[c].slice().sort((a,b)=>b-a);
  for(let i=0;i<g.length;i++){let P=2n**BigInt(g[i]),x=t+6n*BigInt(i);A*=P*(x+1n);D*=P*x+1n}
 }if(!first&&3n**BigInt(K)*A<2n**BigInt(S)*D)first=r+1;
}
if(first!==15||K!==37||S!==59)throw Error("tariff");
function chart(M,u){let inv2=(M+1)/2,z=(u+1)%M,R=[u];for(let [m,w] of W){let P=1,D=1,E=1;for(let i=0;i<m;i++)P=P*3%M;for(let i=0;i<m+w;i++){D=D*2%M;E=E*inv2%M}let U=1;for(let i=0;i<m;i++)U=2*U%M;z=(P*z+D-U+M)%M*E%M;R.push((z+M-1)%M)}return R}
let firstAny=null,first27=null,at61=[];
for(let M=17;M<=61;M+=2){let ok=[];for(let u=0;u<M;u++)if(new Set(chart(M,u)).size===16)ok.push(u);
 if(ok.length&&firstAny===null)firstAny=[M,ok];
 if(ok.includes(27%M)&&first27===null)first27=M;
 if(M===61)at61=ok;
}
if(JSON.stringify(firstAny)!=="[29,[10]]"||first27!==61||at61.join()!=="7,13,27,28,38,41,44,55,57")throw Error("chart");
```

## Three archive bridges
- [Session255 central tables and signed finite carriers](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session255_modular_collatz_20261111/README.md): a modular chart needs exact residue realization and guards. The 61 read now carries collision exclusion rather than height.
- [Farey phase-occupancy harmonic height fence](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-collatz-farey-occupancy-harmonic-height-lift-fence.md): occupancy adds harmonic corrections to slope. Here true drain weights order the actual distinct residue shores.
- [Ramanujan first-crossing Ferrers signed-table joins](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan-collatz-first-crossing-ferrers-signed-table-joins.md): preserve the initial boundary and distinguish a modular collision from a shared integer point. Residue separation certifies inequality in one direction, exactly what this descent proof needs.

The global target is to give a weighted surplus or forced residue-injection certificate for every starting cylinder, not to assume the source's false capacity premise.
