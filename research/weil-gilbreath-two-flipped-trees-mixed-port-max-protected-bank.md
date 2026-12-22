# One unchanged leaf-to-interior bridge: all maximal-erasure optima

2026-12-22. Complement [Cauchy's general leaf-joined reversal forest](https://github.com/eliottcassidy2000/math/blob/0e0b814532ef9c2a85a230c949ea47bd99ef4060/research/cauchy-gilbreath-leaf-joined-reversal-forest-maximal-erasure-banks.md) and [our independent two-tree leaf-to-leaf proof](https://github.com/eliottcassidy2000/math/blob/9a68c7d855df114c4d1d9bea5b12bbacc3b8e1e8/research/weil-gilbreath-two-flipped-trees-leaf-bridge-max-protected-bank.md). Mixed ports change the optimum and its equality count. This remains a local residue bank result.

## Theorem

Two nontrivial trees A,B have all internal edges flipped between two charts. Their sole unflipped connecting edge joins a leaf a of A to an interior vertex b of B. Write A's leaf count l, B's m, L=l+m, and interior counts I_A,I_B, I=I_A+I_B. At maximum feasible tolerance e=L-3, d=L-2, the exact optimum bank size is

    L(L-1) - D_l + 2I(L-2), where D_2=2 and D_l=l+1 for l>=3.

Let W be all leaves, A'=leaves of A excluding a. The complete family of optimum banks is:

* Start with all ordered distinct leaf pairs. If l>=3, omit a->x and y->a for any two B leaves x,y, and omit the arcs of an arbitrary derangement permutation on A'. If l=2, omit a->x and y->a independently for any leaves x,y other than a (A' or B). No other leaf pair is omitted.
* Each interior vertex of A has exactly d outgoing and d incoming contacts to W, independently chosen. Each interior vertex of B has exactly d outgoing and d incoming contacts to W minus {a}, independently chosen.
* No other contacts.

Consequently the number of named optima is

    F_l * binom(L,2)^(2 I_A) * (L-1)^(2 I_B),

where F_2=(m+1)^2 and F_l=m² !(l-1) for l>=3, with !n the derangement number. For example two three-vertex stars joined leaf-to-center have L=4,I_A=I_B=1, optimum 18 contacts and 2,916 labeled optima, versus 81 for the leaf-to-leaf join and 256 at the interior-to-interior maximum-protection instance (the latter has a different tolerance).

## Proof

The rooted outward orientations in either chart are enough to give the lower bound. A root in B has its opposite-chart source leaves all except a, and also except itself if a leaf. A root in A has all leaves except itself if a leaf. In particular any B leaf root has exactly d eligible pairs, so d is the maximum feasible multiplicity if we construct a bank attaining it. Vary those B roots in both charts: all leaf pairs incident to a B leaf are forced except contacts with a. Every A leaf needs d=L-2 incoming and d outgoing contacts by its own two root orientations. Therefore its row and its column can each omit at most one of the L-1 possible leaf contacts. A B row can only omit its contact to a. Because a column can omit at most one, all leaf omissions total at most l+1. If l=2, reaching l+1=3 would require both A rows to omit one, and a B row to omit B->a. But the unique A' leaf then cannot omit anything: its sole nonforced outgoing leaf contact is to a, whose column is already saturated. Thus D_2=2. For l>=3 equality forces one omitted pair in every A row plus one B->a; the reverse count requires one omitted in every A column plus one a->B. The remaining A' omissions form a fixed-point-free permutation. For l=2 all possible omissions touch a, so at most one in each direction and the equality choices are the menus stated above.

The interior roots force independently d incoming/outgoing contacts to W for A interiors and W minus {a} for B interiors. These are disjoint bills and cannot be paid with interior-interior contacts. Summing proves the lower bound and the necessary equality classification.

To prove sufficiency, let the first and second chart leaf-source counts be s,t. The bridge either leaves all L leaves active (a->b) or kills exactly a (b->a). In the all-active case with s,t both positive the omitted leaf pairs form a partial permutation, so at most min(s,t) eligible pairs are missing. Then st-min(s,t)>=L-2=d. If only one chart has leaf sources, the tree A has all leaves active in that chart. It must have an interior source in the other chart (otherwise its internal edge orientations have no source; if A is a single edge this uniform case cannot occur). The common edge meets a leaf, so this interior remains a global source. Its d leaf contacts all count.

If a is killed and l=2, none of the omitted leaf pairs is eligible, so st>=L-2 whenever s,t>0. For l>=3 and a killed, the only possible omitted active contacts are the derangement arcs on A'. If s,t>=2, st-min(s,t)>=L-2 except possibly s=t=2, L=5; then l=3,m=2 and A' has two leaves, so at most one of its two directed omissions is eligible, giving 4-1=3=d. If one chart has exactly one source leaf x, the leaf product can miss at most one required pair. Such a missed pair would require x to be in A', so every B leaf is in the other chart. In the chart containing x, B then has an internal source. The unchanged edge points out of B, so this source remains a global source. Its d contacts exclude a and at most the one same-chart leaf x; since d>=2, at least one new eligible pair fills the deficit. Finally if all active leaves occur in one chart, the same B argument gives an internal source in the opposite chart, and its d contacts all meet active leaves. This proves every specified optimum works and the maximum protection is exactly d-1.

## Exact replay

966 tree/port fixtures through total order seven, every classified leaf omission choice, and two opposite extreme choices for the interior menus gave 21,156 candidate banks and 1,302,592 orientation-bank tests. Every one had minimum hit count d. The proof covers all independent interior omissions.

```js
function* trees(n){if(n===2){yield [[0,1]];return}for(let z=0;z<n**(n-2);z++){let s=[],x=z;for(let i=0;i<n-2;i++){s.push(x%n);x=Math.floor(x/n)}let deg=Array(n).fill(1);for(let a of s)deg[a]++;let E=[];for(let a of s){let b=deg.indexOf(1);E.push([a,b]);deg[a]--;deg[b]--}E.push([deg.indexOf(1),deg.lastIndexOf(1)]);yield E}}
function* perms(a){if(!a.length){yield [];return}for(let i=0;i<a.length;i++)for(let b of perms(a.filter((_,j)=>i!==j)))yield [a[i],...b]}
let cases=0,checks=0,banks=0;
for(let n=5;n<=7;n++)for(let n1=2;n1<=n-3;n1++)for(let A of trees(n1))for(let B0 of trees(n-n1)){let B=B0.map(e=>e.map(v=>v+n1)),F=A.concat(B),deg=Array(n).fill(0);for(let [u,v] of F){deg[u]++;deg[v]++}let W=deg.map((d,i)=>d===1?i:-1).filter(i=>i>=0),IA=deg.map((d,i)=>d>1&&i<n1?i:-1).filter(i=>i>=0),IB=deg.map((d,i)=>d>1&&i>=n1?i:-1).filter(i=>i>=0),WA=W.filter(x=>x<n1),WB=W.filter(x=>x>=n1),L=W.length,l=WA.length,d=L-2;for(let a of WA)for(let b of IB){let E=F.concat([[a,b]]),R=WA.filter(x=>x!==a),omits=[];if(l===2){for(let x of [...R,...WB])for(let y of [...R,...WB])omits.push([[a,x],[y,a]])}else{for(let x of WB)for(let y of WB)for(let perm of perms(R))if(perm.every((v,i)=>v!==R[i]))omits.push([[a,x],[y,a],...R.map((v,i)=>[v,perm[i]])])}let masks=[];for(let o=0;o<2**E.length;o++){let u=0,v=0;for(let j=0;j<E.length;j++){let [x,y]=E[j];if(o>>j&1)[x,y]=[y,x];u|=1<<y;v|=1<<(j<F.length?x:y)}masks.push([u,v])}for(let omit of omits)for(let mode=0;mode<2;mode++){let ban=new Set(omit.map(e=>e.join(","))),bank=[];for(let x of W)for(let y of W)if(x!==y&&!ban.has([x,y].join(",")))bank.push([x,y]);for(let v of [...IA,...IB]){let menu=W.filter(w=>v<n1||w!==a);for(let w of (mode?menu.slice(-d):menu.slice(0,d)))bank.push([v,w]);for(let w of (mode?menu.slice(0,d):menu.slice(-d)))bank.push([w,v])}let size=L*(L-1)-(l===2?2:l+1)+2*(IA.length+IB.length)*d;if(bank.length!==size)throw "size";let min=100;for(let [u,v] of masks){let m=0;for(let [x,y] of bank)if(!(u>>x&1)&&!(v>>y&1))m++;min=Math.min(min,m);if(m<d)throw{A,B,a,b,bank,m,d};checks++}if(min!==d)throw "min";banks++}cases++}}
if(cases!==966||banks!==21156||checks!==1302592)throw Error("census");
```

## Archive connections

The leaf-to-leaf companion has three separately retrieved archive mechanisms: [S209 cyclic-port decoder](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session209/cyclic-port-decoder/PROOF.md) makes nonuniform external attachment a real sidecar, [October SCC basin and blue-bridge leaf convention](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/scc_basins_20261020d/README.md) distinguishes different notions of leaf, and [Moore even/odd pentagon root votes](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/moore_even_odd_pentagon_20261202/ROOT-VOTES.md) retains actual leaf pairs after the quotient. Here the bridge direction decides whether a single leaf is disqualified, a further case distinction on the same physical carrier. The comparison does not assert actual prime-adjacency realization or Moore57 existence.
