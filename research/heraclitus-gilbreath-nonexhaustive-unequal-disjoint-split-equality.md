# Nonexhaustive disjoint mixed splits: exact equality and the lone common row

Extends [Kaczynski's ten-transition triple threshold](https://github.com/eliottcassidy2000/math/blob/e125b2bb0aa0d21973bb72634d7549c2db828008/research/gilbreath-ten-transition-first-three-split-threshold.md), [Euler's count](https://github.com/eliottcassidy2000/math/blob/08b71b21afe9da7abb31d22aae0f03215b7dcb34/research/euler-gilbreath-59-mark-triple-correction-sharp-census.md) and [Cauchy's full equal-block partition](https://github.com/eliottcassidy2000/math/blob/6c15c469b89e33ce5c25202159a5b56e3724d1b4/research/cauchy-gilbreath-equal-disjoint-multisplit-sharp-deficit.md) in the complementary case where at least one ordinary transition is on the ground shore of every prescribed cut.

Let u=T−1, M=K−T, delta=K−d, R=M−delta, b=R−u+1. There are s>=2 pairwise-disjoint prescribed odd opposite transition blocks of sizes l_i>=3. Put a0=u−sum l_i>=1 and A_i=l_i(u−l_i+2)−u. Each ordinary row has R bought neutral contacts, ground buys b physical lifts, and an isolating cut must pay at least d=T+R. The fixed transition bill for cut i is l_i(u−l_i+2), so its neutral crossing budget is R−A_i. Consequently R>=max A_i.

**Theorem.** Every bank with those s disjoint failed cuts needs

    delta >= S = sum A_i.

At equality there are precisely the following possibilities (up to the cyclic-layout feasibility of the named cuts):

- If a0>=2, all A_i must equal R. Every block has its private R-site neutral region; the common region has R sites; every row buys its whole region and ground spends its b lifts there. Conversely when all A_i agree a layout realizing this equality and passing every isolating cut exists.
- If a0=1, the equality is attainable at exactly the integers
    max A_i <= R <= floor((2S+u−1)/(2s−1)),
  where the usual observer constraints d>=2u and b>=0 apply (automatic for these mixed sizes). Every private region has exactly R sites. Common region size w=S−(s−1)R. The lone common ordinary row buys the whole common region and exactly R−A_i sites in private region i. Ground uses b out of the 2w physical common lifts. All other purchases are forced. For each permitted R there is a cyclic layout passing all isolating cuts.

This covers *unequal* split sizes at equality, without claiming a global first s-split threshold where overlapping opposite sets are allowed.

## Proof

Assign each neutral column its s-bit vector of opposite-shore membership. For a private group i each row has type e_i and for a common row the type is zero. Let z_i count exact e_i columns and z0 the zero columns. Any row with R contacts pays at least (R−z_i)_+ crossings summed across the s cuts (or z0 for common type); each other column mismatches at least one bit. Select one representative row of each of the s+1 types. The sum of the selected row crossing bills is at least

    (s+1)R − (z0+sum z_i) >= (s+1)R−M = sR−delta.

All rows and ground together can pay at most sum(R−A_i)=sR−S. Hence delta>=S. At equality all inequalities for *every* representative choice are equalities. In particular every omitted row and ground pays zero; no exact type has more than R columns, and every column has one of the selected types.

Each private group contains at least three rows, so any private row can be omitted. Its zero crossing bill forces at least R columns of its type. Thus every private region has exactly R sites. If a0>=2 the same reasoning applies to the common region. Every row then pays zero, and since the crossing-budget sum must be attained, R=A_i for all i. At a0=1, z0=w=M−sR=S−(s−1)R. The lone common row pays exactly R−w, buys all w and makes only one crossing per private contact. Each cut must exhaust its own crossing budget, hence this row buys precisely R−A_i in block i. Ground has zero crossings and must buy all b lifts within the zero region. The inequality b<=2w is exactly (2s−1)R<=2S+u−1.

For the converse arrange the ordinary blocks consecutively in the linear order cut at ground, each private neutral region alongside its own block; put the common neutral region into an interior exterior gap between two private blocks. Put the common ordinary block next to ground, separated from the common neutral region by a private transition block (choose the order g,P1,Y1,X,P2,Y2,...,Ps,Ys,O). In the lone-common case buy all w common neutral sites in row O, the specified t_i=R−A_i in each Y_i, and b arbitrary available ground lifts on X. For a0>=2 buy X in every common row, with b common ground lifts. Then each prescribed cut P_i,Y_i has cut weight d−1. Ordinary isolating prefixes have nonnegative increments: a column bought by a private row has at least l_i>=3 ordinary payments, all other neutral columns do not reduce its bill. The lone common row can reduce its bill only upon reaching X, but X is not adjacent to it and a prefix isolating that single transition cannot reach X across another transition. If a0>=2 each X has at least two ordinary purchases so even common ordinary prefixes have nonnegative increments. Ground has no adjacent X and private columns have no ground purchases (indeed in the displayed order its adjacent marks are transitions). Thus all isolating tests pass.

## Exact unequal example

At T=10 (u=9), sizes (3,5) leave one common ordinary row. A=(15,21), S=36. Equality holds exactly R=21,...,26, so K=67,...,72, not a single mark count. At R=21 the two private regions each have 21 sites and the common region has 15 sites; the common row buys its 15 plus six private sites from the triple. Ground buys 13 of the 30 common lifts. The two mixed cuts pay 30 at distance d=31; every isolating cut passes. At R=26, w=10 and b=18. This is strictly a two-size disjoint alias, not the previous full triple alias.

The following literal replay covers every permitted R for this example; a prefix cut scans all intervals avoiding ground, since complements cover intervals containing ground. It also works for the equal sizes (3,3) with u=7.
```js
function run(ls,R){
 let s=ls.length,u=ls.reduce((a,b)=>a+b,0)+1,A=ls.map(l=>l*(u-l+2)-u),t=A.map(a=>R-a),w=R-t.reduce((a,b)=>a+b,0),b=R-u+1,M=s*R+w,K=u+1+M,d=u+1+R;
 if(w<0||b>2*w||t.some(x=>x<0))throw Error("capacity");
 let tags=[["g",0,0]];
 for(let i=0;i<s;i++){for(let j=0;j<ls[i];j++)tags.push(["o",i,j]);for(let j=0;j<R;j++)tags.push(["n",i,j]);if(i===0)for(let j=0;j<w;j++)tags.push(["n",s,j]);}tags.push(["o",s,0]);
 let mat=Array(K).fill(0).map(()=>new Int16Array(K));
 for(let i=0;i<K;i++)for(let j=i+1;j<K;j++){let [a,g,k]=tags[i],[z,h,m]=tags[j],val=0;
 if(a==="g")val=z==="o"?2:h===s?Math.min(2,Math.max(0,b-2*m)):0;
 else if(a==="o"&&z==="o")val=1;else if(a!==z){let o=a==="o"?g:h,n=a==="n"?g:h,idx=a==="n"?k:m;val=o===n||o===s&&idx<t[n]?1:0}
 mat[i][j]=mat[j][i]=val}
 let row=mat.map(x=>x.reduce((a,b)=>a+b,0));for(let i=0;i<K;i++)if(tags[i][0]==="o"&&row[i]!==u+1+R)throw Error("ordinary row");
 let minIso=Infinity,failed=[];
 for(let i=1;i<K;i++){let cut=0,l=0;for(let j=i;j<K;j++){cut+=row[j];for(let k=i;k<j;k++)cut-=2*mat[j][k];if(tags[j][0]==="o")l++;if(l%2===0)continue;if(l===1||l===u)minIso=Math.min(minIso,cut);else if(cut<d)failed.push([l,cut]);}}
 if(minIso!==d||failed.length!==s||failed.some(([l,cut])=>cut!==d-1))throw Error("cut");
 return [K,d,w,b];
}
for(let R=21;R<=26;R++)console.log(run([3,5],R));
```

## Historical connections

- [March S85 Zeckendorf weighted independent sets](https://github.com/eliottcassidy2000/math/blob/5466c209e2ae298bd31deab02b4abd5325ca26dc/04-computation/zeckendorf_tournament.py) makes disjoint cycle choices an independent-set condition rather than a scalar count; our prescribed intervals likewise form independent choices on consecutive transition blocks until the common row couples them.
- [May summand-graph dependency module](https://github.com/eliottcassidy2000/math/blob/892678d380afefece009d99b39445e2add9cb201/07-reflections/summand-graph-fermat-zeckendorf.md) separates the exceptional 1-dependent complement from the ordinary reachable component. Here one common row is decisive: the representative-selection equality does not force it free, unlike every row in a multiple-row class.
- [October knight-torus Hall/star conjecture](https://github.com/eliottcassidy2000/math/blob/c76dac97681b4ec10300978fff056ac21f246f31/05-knowledge/hypotheses/HYP-9211-knight-torus-blocking-number-is-seven-by-stars-only.md) isolates equality of an aggregate blocking budget from actual Hamiltonicity. Our representative-row budget is exact for these named disjoint cuts and its saturation forces a precise private-block structure; it does not import the conjectured global knight-torus classification.

All statements concern the latent interval observer, not actual consecutive prime gaps or Gilbreath's conjecture.
