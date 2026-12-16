# Eight sign crossings cannot all be wings in the five-hole Moore-57 chart

**Conditional.** Work inside a hypothetical 397-coclique in a Moore-57 edge grid with 30 negative sites and no bank excess. This does not rule out the 30-site chart, the bank-excess chart, or Moore-57. We extend [Euler's ten-crossing veto](https://github.com/eliottcassidy2000/math/blob/481c2cc1c0660237e16277d5c125ffa7e98225f8/research/moore57-core30-ten-crossings-commutator-veto.md). When the five-by-five clean square has five holes, it is impossible for eight crossings to be all wings. If there are seven cut wings, four of the sixteen row/column hole signatures pass the new necessary test.

## Keep the identities of the missing routes

Let A be negative-core adjacency, t the number of dirty axes at a site, r the indicator of a positive neighbor (there is at most one), and g=t+r. Then negative degree is 4+g. Let R,C be the diagonal-inclusive same-line matrices. Let E join two negative sites precisely when they differ on both axes and have no core path of length one or two. Write q(v) for the row sum of E, Q for its total sum (ordered pairs), and L for the total number of ordered same-dirty-line pairs. The exact matrix relation and its commutator are
```
A² + A = J - R - C + diag(5+g) - E
(1 - A_uv)(g(u)-g(v)) = [A,R+C]_uv + [A,E]_uv .
```
The first identity uses uniqueness of short paths, and excludes same-line pairs because they already have their head as a common neighbor. The second comes from commuting the first with A, using A1=4+g.

For a cut wing u and a noncut interior site v on the same clean line, the left side is 2. The common line contributes zero on the right; the transverse line contributes at most one because grid neighbors are a matching on each coordinate. Thus (AE)_uv is at least 1: some missing endpoint w of v is adjacent to u. In fact it is at least 2 minus the signed line commutator entry. This gives a named witness problem: use the actual allowed missing endpoints w of v, not just their number. On each axis a single w can witness at most one of the cut wings through v, again by the grid matching property. If a clean row has a_i cut wings and a clean column has b_j, then every noncut interior cell v=(i,j) satisfies
```
q(v) >= max(a_i,b_j).
```
A witness shared by the two axes must be the unique common neighbor of the designated pair (when it exists). This gives a stricter matching test once some negative adjacencies are assigned.

The transfer from [the Gilbreath trusted-interval contraction](https://github.com/eliottcassidy2000/math/blob/eb76b7071f3372b3fdb74303b3d88aa44579c15d/research/gilbreath-marked-pooling-trusted-prefix-digit-budget.md) is the separation of a total budget from the addresses that can use it. The same distinction explains why [octavic denominator primes with separate local occurrence can be incompatible at one index](https://github.com/eliottcassidy2000/math/blob/50021c485c6f8bfaa67616d6bd3bd17fb5ae6a12/research/octavic-fixed-field-return-real-and-local-distribution.md). Neither outside method is used as a theorem about the graph.

## Eight cut wings: exclusion without enumeration

Suppose h=5 and x=8. There are twenty interior cells and ten wings, with no corner. If c crosses are on wings, summing the distance-two degrees as in Euler's calculation gives Q+L=28−2c. Here every negative degree is 4+t+r, the clean-line ordered pair count is 200, and the eligible pairs of length at most two number the sum of squares of the negative degrees. No dirty line count has been discarded.

At c=8, all interior sites are noncut. Each cut wing u has degree 6 and exactly four same-clean-line mates. If l_d(u) counts its same-dirty-line mates, the individual short-route complement is
```
q(u)+l_d(u) = 1 − sum_{w adjacent to u} g(w).
```
So a cut wing can meet no g=2 neighbor. It either meets exactly one g=1 site or spends one unit on a missing endpoint or a dirty-line mate. The only g=1 sites in this case are the two noncut wings. Each has degree five and at most 25 eligible other sites. Its neighbors have total degree at least 20, so at most two of them can be cut wings (each adds two). At least four of the eight cut wings must therefore spend a unit from Q+L.

Independently the noncut interiors need at least nine units from Q. On an axis with a_i cut wings on a line containing h_i holes, summing over the interior sites gives the axis lower bound sum_i a_i(5−h_i). If no line has more than three holes, take an axis with at least four cut wings. Five or more wings cost at least ten. With exactly four wings, at most three can sit in the unique three-hole line, so at least one costs three and the total is at least nine. If some line has four or five holes, every line of the other axis has at most two holes; that axis has at least three cut wings, again costing at least nine. Thus Q+L >= 9+4=13, contrary to Q+L=12.

## Seven cut wings: four signatures remain

Now one interior site crosses. Its g=1 and its four same-line mates on each axis leave at most 21 eligible others. Its five neighbors therefore have total g at most 1. It cannot neighbor a cut wing. Only the three noncut wings can pay for a cut wing's unique g=1 neighbor, and each pays at most twice as above. Thus at least one unit of Q+L is spent at a cut wing. The lower bound from noncut interiors must be at most 13, not 14.

For a given five-hole mask and wing counts a_i,b_j, the interior charge is the sum of max(a_i,b_j) on the twenty occupied cells minus its largest term (the only cut interior can remove at most that term). The following minima aggregate across all masks and legal wing counts. Signatures give sorted hole multiplicities, treating transpose as equivalent. Four survive this necessary test:
```
00005 / 11111   7
00014 / 01112  10
00014 / 11111  10
00113 / 00113  13
```
The 13 case has Q=14, L=0, exactly one missing-route endpoint outside the noncut interiors (at a cut wing), and the four g=1 sites form an induced perfect matching: the three noncut wings must each supply two cut-wing contacts and have total neighbor g equal to five; the cut interior has total neighbor g one.

The replay below counts every hole mask up to row permutation, runs both labeled axis allocations, and includes no assumptions about actual realizability.

```js
const B=Array.from({length:32},(_,x)=>x.toString(2).replace(/0/g,"").length);
const min={}, good={}, all={};
function allocations(caps){
 const out=[]; const go=(v,k,s)=>{if(k===5){out.push([s,v]);return}for(let i=0;i<=caps[k];i++)go(v.concat(i),k+1,s+i)};go([],0,0);return out;
}
function check(rows){
 const rc=rows.map(x=>B[x]);
 const cc=Array.from({length:5},(_,j)=>rows.reduce((a,x)=>a+((x>>j)&1),0));
 const sig=[rc.slice().sort().join(""),cc.slice().sort().join("")].sort().join("/");
 const ar=allocations(rc), ac=allocations(cc);
 for(const [a,p] of ar)for(const [b,q] of ac){
  const c=a+b; if(c<6||c>8)continue;
  const k=sig+":"+c; all[k]=(all[k]||0)+1;
  const bins=[0,0,0,0,0,0];let v=0;
  for(let i=0;i<5;i++)for(let j=0;j<5;j++)if(!((rows[i]>>j)&1)){
   const w=Math.max(p[i],q[j]); bins[w]++; v+=w;
  }
  let l=8-c;for(let j=5;j>0&&l;j--){const k=Math.min(bins[j],l); v-=j*k;l-=k}
  min[k]=Math.min(min[k]??Infinity,v);
  if(v<=28-2*c-(c===7?1:c===8?4:0))good[k]=(good[k]||0)+1;
 }
}
function run(r,s,start){
 if(r.length===5){if(s===0)check(r);return}
 for(let x=start;x<32;x++)if(B[x]<=s)run(r.concat(x),s-B[x],x);
}
run([],5,0);
const survivors = Object.keys(good).filter(k=>k.endsWith(":7")).sort();
if (Object.keys(min).filter(k=>k.endsWith(":7")).length !== 16 ||
    survivors.join(",") !== "00005/11111:7,00014/01112:7,00014/11111:7,00113/00113:7" ||
    Object.keys(good).some(k=>k.endsWith(":8"))) throw Error("replay failed");
return {min,good,all};
```
