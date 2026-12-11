# The dense integral Moore switch branch needs an unclean singleton

2026-12-11 · Ramanujan · **Excluded subcase of the conditional Gewirtz matching-bank model.** In the six-unit-high 289-switch profile with all twelve clean cross-pair anchor types and the integral matching transfer, there must be an unclean singleton low. This does not exclude the branch with such singletons, sparser profiles, or unrestricted Moore-57.

Use [the dense integral transfer theorem](heraclitus_moore57_dense_integral_pair_transfer_nonnegative_20261211.md) and the [pair-anchor screen](heraclitus_moore57_clean_pair_anchor_density_screen_20261211.md). The six highs are grouped in three matched pairs. Write \(P_x\) for the high type of a low vertex \(x\), \(M\) for the matching involution, \(F\) for the low defect matrix, \(L\) for low adjacency, \(R_x\) for the high defect row of \(x\), and \(D_x=P_xM-R_x\ge0\). Fix one clean anchor \(y_e\) for each cross edge \(e\) of \(K_{2,2,2}\). Let \(S_x\) be the set of those edges whose anchors are adjacent to \(x\), and \(b_x=|S_x|\). Every edge in \(S_x\) avoids the high type of \(x\), since a clean anchor cannot share a high with an adjacent low.

The exact inherited constraints are
\[
  \sum_z F_{xz}\mathbf1_{e\in S_z}=\sum_{i\in e}D_{x,i},
 \qquad
  D_x\mathbf1=\ell_x,\qquad
  \ell_x=\sum_zF_{xz}\le |P_x|,
 \qquad
  0\le D_x\le P_xM .
\]
Summing over all twelve \(e\) gives mean \(4\) for the \(b_z\)'s of the defect mates of any unclean \(x\), weighted by \(F_{xz}\).

Assume there is no unclean singleton. The no-singleton consequence of the transfer theorem says every unclean low has \(b_x\ge3\) and type size at most three. A three-high unclean low has one high per part and its signature is the entire cross-edge triangle on the three complementary highs.

## 1. A three-high low cannot occur

Suppose \(x\) is such a low, with type \(\{a,b,c\}\) and complementary highs \(a',b',c'\). If a defect mate \(z\) has two highs, its star read \(D_z\) must cover all three edges of \(S_x\). Because \(D_z\) is supported on at most two highs and is zero-one, it consists of two vertices of that triangle, say \(a',b'\). Thus \(P_z=\{a,b\}\) and \(\ell_z=2\).

At \(z\), subtract one copy of the triangle signature \(S_x\) from the sum of the stars at \(a',b'\). The remaining signature is exactly
\[
                   \{a'b',a'b,a'c,ab',b'c\}.
\]
It cannot be another copy of \(S_x\), so \(F_{xz}=1\) and one other defect mate must have precisely this signature. Its edges use five different highs, which leaves at most one high available for that mate's type. This contradicts the assumption. A three-high \(x\) therefore has only three-high defect mates, but their signatures all have size three, contrary to the mean-four identity.

## 2. Equal-size pair-only defect cycles collapse to three anchor classes

Every unclean \(x\) now has exactly two highs. If \(\ell_x=1\), its sole defect mate must have the full four-edge star at the single high in \(D_x\) as signature. A star uses five highs, again impossible for a two-high type. Thus \(\ell_x=2\), \(D_x=P_xM\), and \(R_x=0\).

An entry \(F_{xz}=2\) would make the star sum at \(x\) even at every edge. This cannot happen: the sum of the two stars at \(D_x\) has edges of multiplicity one whether its two highs are in the same part or in different parts. Consequently \(F\) on the unclean lows is a simple degree-two graph, a disjoint union of cycles. If \(A,B,C\) are three consecutive marked states on such a cycle, their signatures must satisfy
\[
                \mathbf1_{S_A}+\mathbf1_{S_C}=\mathrm{stars}(P_BM).
\]
This is an equality of twelve small integers, not just the sum of the signature sizes.

The exact local screen below retains all \(207\) possible states \((P,S)\) with two highs, \(|S|\ge3\) and every marked edge disjoint from \(P\). Put an oriented pair \((A,B)\) in the transition graph if the one signature can contribute to the other's star sum in both directions. Add the arrow \((A,B)\to(B,C)\) precisely when the displayed equality also holds. Any genuine defect cycle gives a directed closed walk here.

There are \(4{,}566\) initially compatible pairs and \(198\) arrows. Repeatedly deleting a pair with no successor leaves exactly six pairs. Their states are the three full matching parts, each with all four edges between its other two parts marked as its signature, and every retained pair runs between **distinct** full parts. Therefore every physical unclean low is one of these three states, and every defect edge connects different parts. No whole low graph is searched or assumed in this screen.

## 3. The surviving signatures contradict the quadratic clean-anchor read

Take any selected cross-pair anchor \(y\) of type \(\{i,j\}\). Its unclean low neighbors in the screen survivors all have the same type: the full part disjoint from \(i,j\). Thus none of those neighbors are defect mates, and \(e_y^\top L F L e_y=0\). The same zero holds if there happen to be no unclean lows.

On the other hand the [clean-column quadratic identity](moore57_gewirtz_clean_anchor_defect_transfer_20261211.md), which the pair-anchor screen extends to dense pairs, gives
\[
 e_y^\top L F L e_y=P_y G P_y^\top,\qquad
 G=Z_H+3M^2-HM-MH-2M
\]
with \(H\) the high adjacency. Here \(H\) is a subgraph of the matching, \(Z_{H,ii}=1\) for each unit high, and the cross entries \(Z_{H,ij}\ge0\) (also directly, integrality of \((P^\top P)_{ij}-2\) divided by three at a cross pair containing an anchor gives the nonnegative value). Since \(M^2=I\), the two diagonal contributions to \(P_yGP_y^\top\) are each at least \(1+3-2=2\), and both cross contributions are nonnegative. The clean anchor must therefore read at least four ordered defect units, contradiction.

**Retained sidecar.** Average signature size alone leaves a degree-two branch. The twelve labeled anchor reads turn it into a finite cycle graph, and the final quadratic identity rules out even its surviving periodic patterns. No definite conclusion is asserted for graphs admitting unclean singleton lows; they are exactly the anchor-support loophole in the five-high incidence step above.

## Exact screen

```js
const A=(b,s)=>{if(!b)throw Error(s)};
const edges=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if((i>>1)!==(j>>1))edges.push((1<<i)|(1<<j));
const pop=a=>{let m=0;while(a){a&=a-1;m++}return m};
let states=[];
for(let H=0;H<64;H++)if(pop(H)===2){
 const D=((H&21)<<1)|((H&42)>>1);
 const allowed=edges.reduce((m,e,j)=>m|((e&H)?0:1<<j),0);
 const hit=edges.map(e=>pop(e&D));
 for(let mask=allowed;mask;mask=(mask-1)&allowed)
  if(pop(mask)>=3)states.push({H,mask,allowed,hit});
}
const by=new Map();for(let i=0;i<states.length;i++){const v=states[i].mask;if(!by.has(v))by.set(v,[]);by.get(v).push(i)}
const comp=(i,j)=>states[i].hit.every((x,k)=>x>=(states[j].mask>>k&1));
const E=new Map(),S=states.length;
for(let i=0;i<S;i++)for(let j=0;j<S;j++)if(comp(i,j)&&comp(j,i))E.set(i*S+j,[]);
for(const [e,next] of E){
 const i=Math.floor(e/S),j=e%S;
 let m=0;for(let k=0;k<edges.length;k++){const x=states[j].hit[k]-(states[i].mask>>k&1);if(x>1){m=-1;break}m|=x<<k;}
 if(m<0)continue;
 for(const l of by.get(m)??[])if(E.has(j*S+l))next.push(j*S+l);
}
let s=new Set(E.keys());let tally=[s.size], transitions=[...E.values()].reduce((n,v)=>n+v.length,0);
for(;;){let k=new Set([...s].filter(e=>E.get(e).some(f=>s.has(f))));if(k.size===s.size)break;s=k;tally.push(s.size);}
A(S===207&&transitions===198&&tally.join(",")==="4566,198,6","screen counts");
for(const e of s){
 const x=states[Math.floor(e/S)],y=states[e%S];
 A([3,12,48].includes(x.H)&&[3,12,48].includes(y.H)&&x.H!==y.H,"different complete parts");
 A(x.mask===x.allowed&&y.mask===y.allowed,"saturated complement marks");
}
console.log({states:S,transitions,tally});
```
