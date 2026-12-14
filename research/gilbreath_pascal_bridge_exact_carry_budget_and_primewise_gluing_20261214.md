# Pascal bridges have an exact local carry budget for stable gluing

Extend [Ramanujan's no-carry converse](https://github.com/eliottcassidy2000/math/blob/f296ec36acf0632b0cac76e024a5f792f36e8978/research/ramanujan_gilbreath_dyadic_endpoint_compression_all_precisions.md) and [Euclid's all-precision endpoint compression](https://github.com/eliottcassidy2000/math/blob/b11f39cc17d57e4f4d0d8cd7479a2be0daa5421e/research/gilbreath_dyadic_all_precision_endpoint_certificate_20261214.md). Let A be a bank of allowed comparison layers. For prime p let a mark multiply its paths by 1−p^d m, with m a residue in {0,...,p−1}. At p=2,d=1 this is the original sign flip. For odd p these are congruence-preserving weights, **not** minus signs. Gate sites are independent in the frozen model.

Define the carry budget
\[
C_p(A)=\max_{a<b<c\in A}v_p\binom{c-a}{b-a},
\]
with maximum zero when there is no triple.

**Exact threshold and sharp precision.** If A has an intermediate layer, then all feasible endpoint bridges keep their flat valuation for every allowed assignment exactly when d>C_p(A). In that range every bridge divided by its flat power of p keeps its flat unit modulo p^(d−C_p(A)); the uniform exponent cannot be increased. After any allowed pins, any t-gate coefficient that is visible at a given precision has an endpoint-pair coefficient visible at least (t−2)(d−C_p(A)) base-p digits earlier. These statements apply componentwise to arbitrary common source masks.

## Upper bound: pay for each subdivision by a local three-layer carry

For two consecutive subspans of lengths n,m and displacements x,y,
\[
v_p\binom{n+m}{x+y}
-v_p\binom{n}{x}-v_p\binom{m}{y}
=v_p\binom{n+m}{n}
-v_p\binom{x+y}{x}-v_p\binom{(n-x)+(m-y)}{n-x}.
\]
This follows by cancellation of factorials. The last two terms are nonnegative. Merge the successive blocks of any t-cut marked chain. At each merge the length term involves three layers of A, so the resulting full binomial valuation exceeds the sum of split valuations by at most t C_p(A). Every t-mark correction carries a factor p^(td) in addition. Relative to the flat term it is thus divisible by p^(t(d−C_p(A))). This proves valuation preservation and the unit precision for every pinned bridge.

To compare the coefficient of t toggles with the coefficient of its two endpoint toggles, the signed prefix and sourced suffix are unchanged. All the intervening signed bridges have their flat valuations by the theorem. The merged bridge can cost at most (t−2)C_p(A) beyond their sum, while keeping the extra toggles costs (t−2)d. At p=2 toggle direction only multiplies by a unit. At odd p interpret the coefficients in mark coordinates, or vary a mark by a unit difference in comparing to the supplied board. This proves the earlier-digit bound.

## Sharpness: one mark at the one-path corner

Choose a triple achieving C=C_p(A). Between the first and last layer go from index 0 to index n=b−a. The unmarked value is binom(n+m,n), with m=c−b. Exactly one path through the middle gate at index n reaches those endpoints: the first leg is entirely in one direction and the second entirely in the other. Changing that gate alone subtracts p^d m_gate. If d<C, take m_gate=1 and the new valuation is d. If d=C, take m_gate equal to the nonzero leading unit of the flat binomial, and the valuation strictly rises. In the stable range d>C setting the mark to 1 changes the normalized unit by exactly p^(d−C), proving sharpness. For p=2 the proof only needs the two original Boolean choices.

## Exact minimum attainable valuation for a fixed endpoint pair

Even outside the stable range, the minimum valuation is a shortest path. Use all feasible bank gates plus the two designated endpoints as a chronological directed graph. A bridge edge of span n and displacement x has weight v_p binom(n,x); use infinite weight for infeasible edges. Charge d at every interior selected node. The minimum path weight is the minimum valuation of the transported number over all Boolean mark assignments, **also at odd p**. The minimizing value may differ from the all-flat one.

The unexpanded path model proves that the distinct squarefree chain monomials have exactly those weights (the zero-mark monomial also occurs). Each coefficient is a signed inclusion–exclusion combination of the evaluations on the Boolean cube, and each evaluation is an integer combination of the coefficients. Their generated ideals coincide, so the smallest valuation of a coefficient must occur at some evaluation. This proof does not say which numerical p-adic units are attained. With prescribed pins one may use the same rule with edges computed in the pinned reference chart instead.

## Simultaneous primes and the unramified census

For finitely many primes S one can use a single **integer** factor q in 1−q m. The smallest positive q preserving every local bank bridge against all local marks is
\[
q=\prod_{p\in S}p^{1+C_p(A)}
\]
when an intermediate layer is present. At each p the unit in q/p^d just rescales the witness mark. If q is a unit at a tested p, pin the gate on a unique straight path to make 1−qm divisible by p, so d=0 cannot work. The separate local unit digits retain the sharp precision above. This is an explicit finite-chart gluing criterion, not a section estimate or an absolute shtuka.

At d=1 the consecutive gap additions must be carry-free in base p. If the total span H has digits h_j, then a bank with k positive gaps distributes digit j as h_j indistinguishable tokens into k ordered boxes, no empty box. The exact count, by excluding empty boxes, is
\[
\sum_{i=0}^k(-1)^{k-i}\binom{k}{i}\prod_j\binom{h_j+i-1}{h_j},
\]
where the i=0 term counts only H=0. A maximal bank has sum h_j gaps and there are (sum h_j)!/prod h_j! such banks. This recovers b! at p=2 and shows precisely how repeated digit steps at odd primes change the census.

## The order certificate persists at the sharp carry threshold

This also extends [Hardy's weighted order-flow algorithm](https://github.com/eliottcassidy2000/math/blob/d7eb1bd6a3e6383890f81b8e20a1450ce8390ca7/research/hardy_gilbreath_thinned_all_precision_comparability_certificate_flow_20261214.md). Fix a supplied marked board at precision p^M and discard all gates with a nonzero centered singleton coefficient. Let P_g,S_g be the signed prefix and sourced suffix valuations, taking the minimum suffix valuation over masks. Each remaining gate has P_g+S_g>=M−d, and every visible pair g→h has P_g+B_gh+S_h<=M−2d−1, where B is the signed bridge valuation. If g→h→k, both P_h and S_h are finite. Add the pair inequalities and subtract the singleton bound at h; the resulting budget is P_g+B_gh+B_hk+S_k<=M−3d−2. Merging these two bridges adds at most C_p(A), so g→k is visible at least d+1−C_p(A) digits earlier than the requested modulus. Thus the residual graph is a comparability graph at every precision whenever the bank is stable; the allowable unread sets are precisely the antichains. Minimum cost is obtained by taking the complement of a maximum-weight antichain, plus the compulsory reads. For p-ary completions, it is enough to test the centered margin on Boolean unit moves to witness any missing coefficient.

Example: A=(0,1,2,3) has carry budgets 1,1,0 at p=2,3,5, respectively. Its least common integer factor is 180; the ordinary binary factor 2 does not preserve the bank.

## Replay

There are 3,438 shortest-path/content checks against Boolean exhaustion at primes 2,3,5 and spans through six, and 422 exact sharp-threshold corner witnesses. The computations concern frozen bridges, not arithmetic prime-gap realizability.

~~~js
function bin(n,k){
 if(k<0||k>n)return 0n;
 let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;
}
function val(n,p){if(!n)return Infinity;let v=0;for(;n%p===0n;n/=p)v++;return v;}
function carry(A,p){let c=0;for(let l=0;l<A.length;l++)for(let h=l+2;h<A.length;h++)for(let m=l+1;m<h;m++)c=Math.max(c,val(bin(A[h]-A[l],A[m]-A[l]),p));return c;}
function path(A,x,y,p,d,marks){
 const H=A.at(-1)-A[0],P=Array(H+1).fill(0n);P[0]=1n;
 for(let a=0;a<H;a++){
  const Q=Array(H+1).fill(0n);
  for(let j=0;j<=a;j++){
    const r=P[j]*(1n-p**BigInt(d)*BigInt(marks.get([a,j].join())||0));
    Q[j]+=r;Q[j+1]+=r;
  }
  P.splice(0,P.length,...Q);
 }
 return P[y-x];
}
function minDP(A,z,p,d){
 const nodes=[[0,0]];
 for(const a of A.slice(1,-1))for(let j=Math.max(0,z-(A.at(-1)-a));j<=Math.min(a,z);j++)nodes.push([a,j]);
 nodes.push([A.at(-1),z]);const W=[0];
 for(let i=1;i<nodes.length;i++){
  let m=Infinity;
  for(let j=0;j<i;j++)if(nodes[j][0]<nodes[i][0])m=Math.min(m,W[j]+val(bin(nodes[i][0]-nodes[j][0],nodes[i][1]-nodes[j][1]),p));
  W.push(m+(i<nodes.length-1?d:0));
 }return W.at(-1);
}
function minExhaust(A,z,p,d){
 const g=[];
 for(const a of A.slice(1,-1))for(let j=Math.max(0,z-(A.at(-1)-a));j<=Math.min(z,a);j++)g.push([a,j].join());
 let m=Infinity;
 for(let bits=0;bits<2**g.length;bits++)m=Math.min(m,val(path(A,0,z,p,d,new Map(g.map((g,j)=>[g,1&(bits>>j)]))),p));
 return m;
}
let checks=0, sharp=0;
for(const p of [2n,3n,5n])for(let H=2;H<=6;H++)for(let t=0;t<1<<(H-1);t++){
 let A=[0];for(let a=1;a<H;a++)if(t>>(a-1)&1)A.push(a);A.push(H);
 for(let d=1;d<=3;d++)for(let z=0;z<=H;z++){
  if(minDP(A,z,p,d)!==minExhaust(A,z,p,d))throw Error('DP');checks++;
 }
 const C=carry(A,p);
 if(C)for(let l=0;l<A.length;l++)for(let m=l+1;m<A.length;m++)for(let h=m+1;h<A.length;h++){
    const n=A[m]-A[l],H=A[h]-A[l],v=val(bin(H,n),p);if(v!==C)continue;
    const u=Number((bin(H,n)/p**BigInt(C))%p);
    let w=path([0,n,H],0,n,p,C,new Map([[[n,n].join(),u]]));
    if(val(w,p)<=C)throw Error('sharp');sharp++;
 }
}
if(checks!==0)console.log({checks,sharp});
~~~
