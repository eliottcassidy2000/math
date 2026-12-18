# The balanced pair-XOR banks have a second sharp omission interval

For balanced positive even shores of size s, call a cut relevant if it meets both shores oddly. Let k be the required minimum queried cut size. Equivalently the bank tolerates any e wrong edge reports and f flagged erasures with 2e+f<k in the binary apex-observation model. This is an information budget, not a statement about actual prime windows.

**Theorem.** Take even s≥6 and put t=s−2+j, k=4s−4−t=3s−2−j. For
```
1 ≤ j ≤ floor((s+2)/3)
```
the maximum number of omitted pairs is **st/2+j**. The first rung also holds at s=4. For floor((s+2)/3)<j<s, this mixed-pair upper bound **cannot** be attained, even before larger relevant cuts are tested. The result extends [Hadamard’s initial interval](https://github.com/eliottcassidy2000/math/blob/102cce1ca23517c739cfdec789a22d90f6f123ae/research/gilbreath-pair-xor-even-high-noise-sharp-omission-interval.md), [his first extra omission](https://github.com/eliottcassidy2000/math/blob/27317b98f27e3fba41959c8e58432e44c7166c49/research/gilbreath-pair-xor-balanced-first-extra-omission.md), and [the endpoint block classification](https://github.com/eliottcassidy2000/math/blob/cb180260bd489dbca120b9d7444119a7160c67e9/research/gilbreath-pair-xor-balanced-endpoint-all-optimal-banks.md).

For example s=6 gives 50 reads at distance 15 and 46 at distance 14, and s=8 gives 91, 86 and 81 reads at distances 21, 20 and 19. These cover marked balanced models; a requested shore size should not be assumed to occur as a literal Lucas mask without checking.

## Mixed-pair upper bound and where saturation dies

Write α,β for the two maximum omitted degrees. For every mixed pair (x,y), the omitted cut has size d(x)+d(y)−2H_xy≤t. In particular α+β≤t+2.

* For α+β≤t, the omitted degree sum is at most st.
* For α+β=t+1, maximum-degree vertices on either side must connect to the maximum-degree vertices opposite. At most β vertices on the first shore attain α and at most α on the second attain β. The total degree is at most s(t−1)+α+β=st+j−1.
* For α+β=t+2, at most β vertices on the first shore have degree above α−2: each must touch one fixed degree-β vertex opposite. The mirrored bound is α. The total degree is at most s(t−2)+2(α+β)=st+2j.

At equality in the last line, the exceptional vertices all have the maximum degree; they form an isolated omitted K_(β,α), with every high vertex saturated. The remaining shore sizes are u=s−β and v=s−α. Their degrees are α−2 and β−2. Even a complete internal low shore leaves at least j−1 missing neighbors per low vertex that must be supplied across the other low shore: α−2−(u−1)=j−1 and similarly on the other side. For 1<j<s, a single empty low shore makes this impossible, and if both low shores are nonempty then u,v≥j−1. Thus s−j=u+v≥2j−2, giving 3j≤s+2. The case j=s is not covered by the obstruction: both low shores are then empty.

## Construction and higher cuts

Take α=ceil((s+j)/2), β=floor((s+j)/2). Keep the complete omitted high cross block described above. For even j, u=v. On the low vertices omit both cliques and a (j−1)-regular bipartite graph, e.g. cyclic offsets 0,…,j−2. For odd j, u=v+1 and j−1 is even. Use the analogous (j−1)-regular cross graph on v vertices per shore, and connect the extra low vertex on the larger low shore to j−1 low vertices opposite. In that smaller low shore omit its internal clique *minus* a matching on those j−1 selected vertices. The larger low shore still omits its full clique. This gives all low vertices exactly their required degrees. The capacity j−1≤v holds for even or odd j by 3j≤s+2 and parity.

High–high mixed pairs attain cut loss t including their adjacency correction. High–low pairs are nonadjacent and also attain t. A low–low pair loses at most t−2. For larger cuts, let q be the smaller side size, so 4≤q≤s and q is even. The omitted cut has size at most min(qα,st/2+j). If s≥10, use qα and concavity of q(2s−q−α): it suffices to check q=4 and q=s. The excess over k at q=4 is at least 3s−16−j≥0. At q=s it is at least s(s−j−7)/2+2+j, positive for s≥12 since 3j≤s+2, and direct substitution of j=1,2,3,4 handles s=10. For s=8 use qα at q=4 and the total omitted count at q=6,8. For s=6 use qα at q=4 and the total at q=6. For s=4,j=1 the total omitted count is 7 and q=4 permits 7. Hence the construction attains the bound on every relevant cut.

## Structural inputs

- The [pair-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/9c81a8fd5200444d3917e92aea05753be0f484f3/abstract-concepts/gilbreath-moment-adaptive-fault-and-pair-read-budgets.md) supplies the marked linear observer, not the optimal fault graph. The [near-by balanced endpoint](https://github.com/eliottcassidy2000/math/blob/cb180260bd489dbca120b9d7444119a7160c67e9/research/gilbreath-pair-xor-balanced-endpoint-all-optimal-banks.md) suggests paying attention to a saturated high block and then its leftovers.
- [March Petersen tournament](https://github.com/eliottcassidy2000/math/blob/6521f5de10d8b0197f6e8a16e57acd6455679c48/04-computation/petersen_tournament_s288.py) records a host graph by retaining marked unflipped edges rather than by a bare count. Here remembering which pairs were omitted, especially mixed pairs, is indispensable. Hamilton-path counts do not transfer to the fault budget.
- [June Farey–Kuratowski carrier](https://github.com/eliottcassidy2000/math/blob/19d1cfec6e2c9a6e6d14615018e869da8426230d/04-computation/lrc14_farey_perfect_kuratowski_codex_s144.py) suggests first separating the rectangular cross-block cost from graph constraints. Planarity plays no role here; the mixed cut supplies the real constraint.
- [November aliquot–Mahler two-window law](https://github.com/eliottcassidy2000/math/blob/52e108f2aff6e97eb3e2ee158f2fb4073dc1ad8f/05-knowledge/results/aliquot_mahler_exponent_sieve_20261130/README.md) is a contrast between parity-dependent regimes, not a source of graph degree bounds. The parity-specific correction here is deleting a matching when the two low shores differ by one.

Replay checks 318 constructions, 588,760 mixed-pair cuts and 25,632 explicit relevant cuts through s=8 in addition to the larger cut bounds through s=60.

```js
const pop=u=>{let z=0;while(u){u&=u-1;z++;}return z;};
let constructions=0,mixed=0,cuts=0;
for(let s=4;s<=60;s+=2)for(let j=1;3*j<=s+2;j++){
 if(s===4&&j!==1)continue;
 const t=s-2+j,k=3*s-2-j,a=Math.ceil((s+j)/2),b=Math.floor((s+j)/2),u=s-b,v=s-a,h=j-1,H=[];
 for(let i=0;i<b;i++)for(let l=0;l<a;l++)H.push([i,s+l]);
 for(let i=0;i<u;i++)for(let l=i+1;l<u;l++)H.push([b+i,b+l]);
 for(let i=0;i<v;i++)for(let l=i+1;l<v;l++)
  if(!(u>v&&i<h&&i%2===0&&l===i+1))H.push([s+a+i,s+a+l]);
 for(let i=0;i<v;i++)for(let l=0;l<h;l++)H.push([b+i,s+a+(i+l)%v]);
 if(u>v)for(let i=0;i<h;i++)H.push([b+v,s+a+i]);
 const D=new Array(2*s).fill(0), E=new Set(H.map(([i,l])=>i*2*s+l));
 if(H.length!==s*t/2+j||E.size!==H.length)throw Error("count");
 for(const [i,l] of H){D[i]++;D[l]++;}
 for(let i=0;i<s;i++)for(let l=s;l<2*s;l++){
  if(D[i]+D[l]-2*E.has(i*2*s+l)>t)throw Error("mixed pair");mixed++;
 }
 const d=Math.max(...D);
 for(let q=4;q<=s;q+=2)if(q*(2*s-q)-Math.min(H.length,q*d)<k)throw Error("larger cuts");
 if(s<=8){for(let S=0;S<(1<<(2*s-1));S++){
  if(!(pop(S&((1<<s)-1))%2&&pop(S>>s)%2))continue;
  const q=pop(S), h=H.reduce((z,[i,l])=>z+(((S>>i)^(S>>l))&1),0);
  if(q*(2*s-q)-h<k)throw Error("explicit cut");cuts++;
 }}
 constructions++;
}
console.log(JSON.stringify({constructions,mixed,cuts}));
```
