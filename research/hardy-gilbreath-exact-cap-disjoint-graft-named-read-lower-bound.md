# Disjoint bad Gilbreath grafts under the actual global maximal gap

2026-12-22. Extends [our anchored near-minimal global-gap countermodel](https://github.com/eliottcassidy2000/math/blob/6300d5913b4668ffbb2435157972086db30b26d1/research/hardy-gilbreath-indexed-wheel-near-minimum-global-gap-counterfeit.md) and [Fermat's disjoint local-read packing](https://github.com/eliottcassidy2000/math/blob/568b711d9ff23d020b1f3bf5a7dc0d90dd7c8b12/research/fermat-gilbreath-sharp-named-read-packing-and-indexed-wheel-growth-obstruction.md). This time every bad tape equals the actual prime tape everywhere outside ONE open anchor interval, and respects even the *exact observed* maximum full gap. We count named single-rank or single-composite tests along the actual-answer transcript. No multi-rank oracle lower bound or actual-prime failure is asserted.

## 1. Exact cap-limited restoration by interval reachability

Let C_i be the sorted list of candidate labels with the prescribed residue at rank i, passing the wheel in a fixed numerical window. Impose full gap cap H. Suppose every adjacent pair in each C_i has distance at most H (singleton lists allowed). If the reachable endpoints at rank i are precisely C_i intersect [e,l], then at the next rank the reachable endpoints are exactly

    C_(i+1) intersect (e,l+H].

Indeed every reachable x at rank i gives the integer interval [x+1,x+H] of allowed next labels. Successive such intervals touch or overlap since their start separation is at most H. Their union is the interval [e+1,l+H], with no holes. Intersect with the named next list, not a different residue list; the new e,l are its first and last elements in that interval. This tests EXISTENCE under a cap, unlike the earlier earliest/latest **unrestricted** path test for whether ALL paths satisfy a cap. A backward reconstruction chooses a reachable predecessor in [y-H,y-1]; existence follows from the union proof.

Fix a true prime prefix through rank j. Let d_0,...,d_(j-1) be its right diagonal of half-gap values. With C=H/2 and a new half-gap x, the apex is F(x)=|...||x-d_0|-d_1|...-d_(j-1)|. The complete set of bad feeds x in {1,...,C} is computable by backward preimages: start with {2,...,C} and for each driver in reverse order replace the set by {x in [0,C]: |x-d| belongs to the current set}. Restrict to positive x only at the top, since intermediate zero is legal. Empty set stays empty. Every driver of that actual prefix belongs to [0,C].

Retain only bad feeds for which p_j+2x is a wheel and named-residue survivor. The initial allowed bad candidate set can be sparse. But all its elements lie within one H-wide interval after p_j. Consequently at the NEXT successor step its outgoing intervals overlap and the exact interval rule applies, even without any adjacent-gap condition on that initial sparse set. If the very first successor equals its actual rank and is bad, that would be a real bad apex; our finite replay finds no such case. Otherwise the earliest rank k at which the true p_k is reachable is exactly the earliest restoration in this single-feed graft class. The reverse reconstruction uses the actual sparse set at its first step.

For every successful interval (j,k), only its interior ranks differ and any introduced composite labels are strictly between p_j,p_k. Earliest-finish interval scheduling selects the maximum number of disjoint open interiors among these candidate intervals. Keeping the *earliest* restoration per j is optimal for this packing class because any later restoration is a superset interval. Thus on the actual-answer path any named single-rank probe or individual composite deletion removes at most one packed witness. This is an exact lower bound within this fixed-first-perturbation model; other failure mechanisms may enlarge the packing.

## 2. Unbounded quantitative lower bound even with exact global cap

Let L=log N, H_N=max_{i<=N}(p_i-p_(i-1)) on the actual primes, so H_N>=(1+o(1))L without any prime-gap conjecture. Fix all desired finite true named pins and excluded composites. Let even m_N and cutoff c_N satisfy

    m_N(1+c_N²)=o(log L).

Then for all large N the number of needed extra named single-coordinate or single-composite tests to exclude every bad tape consistent with these data is at least

    log_2(log log N / [m_N(1+c_N²)]) - O(1)

(round down and take zero if needed), even with the exact observed global cap H_N given. The constant includes the fixed pins and exclusions. In particular the bound tends to infinity in this growing-wheel regime. This uses the same indexed residue modulo m_N at every rank and the exact true endpoint, and remains valid if any fixed finite number of macroscopic indexed actual anchors are supplied.

Proof: as in the previous global countermodel, Iwaniec's Jacobsthal result bounds physical waiting by J=O(m_N(1+c_N²)) uniformly for every post-small-prime named residue. Choose a starting rank j0 large enough to move beyond fixed pins/excluded values, beyond the prime factors of m_N and c_N, and with log j0 >= a sufficiently large constant times J+1. It can be chosen with log j0=O(J+1) (enlarge fixed constant for all fixed constraints).

For a given j>=j0, the true half-gap right diagonal has sum S<=j p_j/2=O(j² log j). Choose the first candidate at rank j+1 whose gap is at least 2(S+2) and whose residue is the actual one. Its extra waiting is <=J. The new apex is >=2 by the monotone right-edge formula. The entire first changed gap is <=C1 j² log j for an absolute constant C1. Choose k=ceil(C2 j²), for a sufficiently large fixed absolute C2. PNT ensures the remaining span from that candidate to p_k divided by k-j-1 is between positive constant multiples of log j. Since log j0 dominates J, the piecewise-affine rounding construction works: every intermediate named label can be chosen within an interval of width J above its ideal linear position. The next gap after the spike and every later gap through p_k are O(log j). This restores the exact original tape at rank k, not a separately constructed common counterfeit tail.

For all j<=L^(1/3) the spike O(j² log j) is o(L) and therefore <H_N. All other changed gaps fit as well; outside the graft every gap is an actual one. In particular the bound is unconditional even if true prime gaps are much bigger than their average. Each witness differs only inside (j,k). Iterate j_next=k so open interiors are disjoint. Since log j_next=2 log j+O(1), there are at least log_2((log L)/(log j0+1))-O(1) starts j<=L^(1/3), with k=O(L^(2/3))<<N, before any fixed positive macroscopic rank. This proves the bound. In this asymptotic argument the interval algorithm from §1 is not necessary; its explicit finite replay provides a complementary certificate.

This is the obstruction for a verifier given the exact *global* maximum of the real finite record, not a local pointwise bound G(x) evaluated at each candidate x. Although all graft gaps are o(log N), the planted gap may be much larger than log²(p_j). A model imposing the latter local constraint is not excluded. Also the lower bound does not apply to bundled predicates of many ranks, or to a theorem using genuine consecutiveness rather than those tests.

## 3. Exact finite check

Use the real first 1,048,576 half-gaps after 3, endpoint 16,290,089, exact maximal full gap H=154. Compute the entire inverse bad-feed set at each j=1..4096: exactly 133 ranks have a bad feed in 1..77, last such rank 152. This excludes any single new failing apex from a bounded next-gap insertion into the frozen actual prefixes at later tested ranks (not all later ranks). For each c and m, filter wheel-compatible named bad candidates, consider earliest restoration within 10,000 further ranks, and check every reconstructed witness. Adjacent candidate cap premise checked on physical interval through rank 14,096; if it fails, skip that chart. Some representative results:
```
wheel c  modulus m  eligible bad seams  restored grafts   disjoint count
 3          4              131              131                4
 3          6              131              131                6
 3         12              126              126                3
 5          4              130              130                2
 5          6              130              130                2
 7          4              128              128                1
17          4              120              120                1
23          4              117              117                1
31          4              115                0                0
```
The m=6 reading is a different named residue bank, not a strengthening of mod4. Mod12 retains both. At c=3,m=4, the four packed intervals are (1,29),(38,65),(66,126),(126,192), apices 6,2,5,3. At c=3,m=12, three intervals are (4,29),(38,98),(104,204), apices 5,2,4. These obey the actual full maximum gap even before any artificial bound. Zero in the table means failure to restore within the declared 10,000-rank search, not a global certification. Exact replay below returns the full packed receipts and sources, including literal changed labels of first witness.

## Three fresh archived mechanisms

- [THM-4118 stateful unit-component intervals](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/01-canon/theorems/THM-4118-ear-response-lattice-and-stateful-unit-component-intervals.md): exact interval coverage follows from adjacent actual states, not just a gcd lattice. The overlapping successor intervals are a concrete transfer of the same intermediate-value operation, not an identification of tournament counts and wheel candidates.
- [Shannon's robust indexed cap witnesses](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/shannon-gilbreath-wheel-robust-cap-witness-and-rank-tolerance.md): earliest/latest corridors are exact when the addressed predicate is preserved; here the cap is imposed on each transition and we prove the required new solid interval lemma.
- [Riemann's row110 interval-scheduled coarse erasures](https://github.com/eliottcassidy2000/math/blob/710822ea9d79669770262c70f2118acc6bdfe8f0/research/riemann-gilbreath-row110-coarse-gap-erasure-by-extinction.md): disjoint intervals price independent freedoms; the dual here packs unsafe grafts to lower-bound needed physical tests rather than safely erase heights.

## Exact replay (JS function body)

```js
const M=16500000,F=new Uint8Array(M+1),ps=[];for(let p=2;p*p<=M;p++)if(!F[p])for(let j=p*p;j<=M;j+=p)F[j]=1;for(let x=3;x<=M;x+=2)if(!F[x])ps.push(x);
const N=1048576,X=ps[N];if(X!==16290089)throw Error("endpoint");let H=0;for(let i=1;i<=N;i++)H=Math.max(H,ps[i]-ps[i-1]);const C=H/2,Jmax=4096,Kmax=10000,endmax=Jmax+Kmax,Vmax=ps[endmax];
function lb(a,x){let l=0,r=a.length;while(l<r){let m=(l+r)>>1;if(a[m]<x)l=m+1;else r=m}return l}
let d=[],bad=[],total=0,amax=0;for(let j=1;j<=Jmax;j++){let a=(ps[j]-ps[j-1])/2,next=[a];for(let r=0;r<d.length;r++){a=Math.abs(a-d[r]);next.push(a)}d=next;let z=new Uint8Array(C+1).fill(1);z[0]=z[1]=0;for(let r=d.length-1;r>=0;r--){let nz=new Uint8Array(C+1),count=0;for(let x=0;x<=C;x++)count+=nz[x]=z[Math.abs(x-d[r])];z=nz;if(!count)break}let g=[];for(let x=1;x<=C;x++)if(z[x])g.push(x);bad[j]={g,d:d.slice()};if(g.length){total++;amax=j}}
// Exact finite phase reachability in the bounded physical interval.
function scan(c,m){let W=new Uint8Array(Vmax+1);for(let p of ps){if(p>c)break;for(let v=p;v<=Vmax;v+=p)W[v]=1}let A=Array.from({length:m},()=>[]);for(let x=3;x<=Vmax;x+=2)if(!W[x]||!F[x])A[x%m].push(x);
let J=0;for(let a of A)for(let k=1;k<a.length;k++)J=Math.max(J,a[k]-a[k-1]);if(J>H)return {c,m,J,H,skipped:true};
let first=ps.findIndex(p=>p>Math.max(c,m)),grafts=[],eligible=0,trans=0;
for(let j=Math.max(1,first);j<Jmax;j++){let b=bad[j].g.map(g=>ps[j]+2*g).filter(x=>x<=Vmax&&x%m===ps[j+1]%m&&(!W[x]||!F[x]));if(!b.length)continue;eligible++;let e=b[0],l=b.at(-1),es=[e],ls=[l],end=-1;for(let i=j+1;i<=j+Kmax;i++){let q=ps[i];if((i===j+1?b.includes(q):q>=e&&q<=l)){end=i;break}let a=A[ps[i+1]%m];e=a[lb(a,e+1)];l=a[lb(a,l+H+1)-1];if(e===undefined||l===undefined||e>l)break;es.push(e);ls.push(l);trans++}
if(end<0||end===j+1)continue;let ys=[ps[end]];for(let i=end-1;i>=j+1;i--){let aa=i===j+1?b:A[ps[i]%m],v=aa[lb(aa,Math.min(ls[i-j-1],ys.at(-1)-1)+1)-1];if(v===undefined||v<es[i-j-1]||v<ys.at(-1)-H)throw Error("reconstruct");ys.push(v)}ys.reverse();let prev=ps[j],changed=0,composites=0;for(let i=j+1;i<=end;i++){let v=ys[i-j-1];if(v<=prev||v-prev>H||v%m!==ps[i]%m||(W[v]&&F[v]))throw Error("physical");if(v!==ps[i])changed++;if(F[v])composites++;prev=v}let g=(ys[0]-ps[j])/2,a0=g;for(let v of bad[j].d)a0=Math.abs(a0-v);if(a0<2)throw Error("bad");grafts.push({j,end,span:ps[end]-ps[j],gap:2*g,apex:a0,changed,composites,ys});}
grafts.sort((a,b)=>a.end-b.end||a.j-b.j);let packed=[],last=-1;for(let a of grafts)if(a.j>=last){packed.push(a);last=a.end}return {c,m,J,H,eligible,trans,grafts:grafts.length,packed:packed.map(({ys,...a})=>a),example:packed[0]}}
let r=[];for(let c of [3,5,7,11,17,23,31,41,61,101])for(let m of [4,6,12])r.push(scan(c,m));return {N,X,H,total,amax,r};
```
