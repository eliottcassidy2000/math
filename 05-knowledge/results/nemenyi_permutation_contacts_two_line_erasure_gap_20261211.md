# Exact two-line erasure costs in permutation contacts

**Proved.** For the [permutation-contact fusion model](https://github.com/eliottcassidy2000/math/commit/f1c2261ee8159bc8fc5b821ae12817a836d0cc2b) with one marked factor per cell, start with the coordinate gluing and change just two of its groups (or dually start with the symbol gluing). For every n≥3 the least number of erased contacts that realizes a nontrivial change while retaining every cell is

    2(n−2)(n−2)!.

At n≥5 the minimizers exchange exactly one cell in each group, at different symbols. At n=4 there are also balanced two-for-two exchanges. For n≥6 the next distinct cost in this sector is `(3n−7)(n−2)!`; it exchanges one cell for two at disjoint symbols. The minimum gives an explicit upper bound for the unrestricted erasure problem at every n, not a matching global lower bound.

## Reduction to ordered pairs

Fix affected coordinate rows i,j. Let A be the symbol set of the cells sent from group i to j, and B the set sent from j to i. Up to swapping the names of these two groups, replacing (A,B) by (A^c,B^c) represents the same gluing. All remaining groups are untouched. A permutation with x=π(i), y=π(j), x≠y, has one factor in each edited group exactly when

    1_(x∈A) = 1_(y∈B).

Consequently all mismatching ordered pairs must be erased (and it is optimal for that gluing to keep every matching pair). With a=|A|, b=|B| and z=|A∩B|, the number of mismatching pairs is

    E=(n−1)(a+b)−2ab+2z.

Indeed the two individual membership counts are (n−1)a,(n−1)b, and simultaneous membership occurs for exactly ab−z distinct ordered pairs. Each pair has (n−2)! completions. The criterion for cell survival is exact: every symbol must occur in the first slot of some matching pair and in the second slot of one, and for every symbol v at least one matching pair must avoid v entirely (then v can be used in any one untouched row and the permutation can be completed). This also shows that, except for the unmodified partition, both A and B must be nonempty and proper: a constant membership bit on one side would force the other to be constant or erase some cells.

## The first two costs

Simultaneous complementation lets us take s=a+b≤n. Then

    E ≥ (n−1)s−2 floor(s²/4),     2≤s≤n.

For n≥4 the concave lower envelope (n−1)s−s²/2 has its minimum on [2,n] at s=2, with a tie at n=4 only. Equality at s=2 requires a=b=1 and A∩B=∅. For n=4, equality at s=4 requires a=b=2 and A∩B=∅. At n=3 the additional arithmetic tie at s=3 would have A and B complementary of sizes 1 and 2; every matching pair then uses the singleton symbol in A or B. Its cell in the untouched row disappears, so this tie is inadmissible. Equal singleton symbols are inadmissible as well, since the sole matching partner for that symbol would be itself, which cannot happen in a permutation.

The distinct singleton swap retains every cell: (a,b) itself is matching for the two swapped symbols, and any other occurrence in the two edited slots can use a distinct partner in the corresponding opposite complement. For an untouched row, a symbol outside {a,b} is witnessed by (a,b); if the symbol is a or b, take a matching pair in the two complements avoiding that symbol (possible already at n=3). For the balanced n=4 case the matching pairs choose one symbol from each of the two disjoint two-sets, in either order, so they also retain every cell. This proves the minimum and its classification. Per fixed unordered pair of coordinate rows there are n(n−1) minimizing gluings, plus three at n=4 from the unordered partitions of the symbols into two two-sets.

For n≥6, any admissible nonminimizer has s≥3. At s=3, the integer lower bound is 3n−7, attained by disjoint size-one and size-two sets. For 4≤s≤n the concave lower envelope has endpoint values 4n−12 and n(n−2)/2, both strictly larger than 3n−7 for n≥6. The disjoint size-one/size-two example retains every cell: any member has a matching partner of opposite slot with membership 1, since the two sets are disjoint, and any nonmember can use a distinct partner of membership 0. Both complement sets stay at least three large after excluding a given symbol, so there is a matching pair avoiding it. This proves the exact second cost.

The gap between these two costs is `(n−3)(n−2)!`. Global gluings that change three or more groups simultaneously are not assumed reducible to two-group moves.

## Replay

Check all subset pairs modulo simultaneous complement through n=9, inspecting all ordered distinct symbol pairs and verifying the full cell-survival criterion. There are 164,872 admissible candidates in these sizes. The code also checks the exact second cost for n=6,…,9.

```js
function pop(x){let n=0;while(x){n++;x&=x-1}return n}
const census=[];
for(let n=3;n<=9;n++){
 const U=(1<<n)-1;let best=Infinity,second=Infinity,count=0,tested=0,shapes={};
 for(let A=1;A<U;A++)for(let B=1;B<U;B++){
  if(A>(U^A))continue; // identify simultaneous complement/color swap
  const a=pop(A),b=pop(B),i=pop(A&B);
  let bad=0,seenX=0,seenY=0,seenOther=0;
  for(let x=0;x<n;x++)for(let y=0;y<n;y++)if(x!==y){
   if(((A>>x)^(B>>y))&1)bad++;
   else {seenX|=1<<x;seenY|=1<<y;seenOther|=U^((1<<x)|(1<<y));}
  }
  if(bad!==(n-1)*(a+b)-2*a*b+2*i)throw Error("pair count");
  if(seenX!==U||seenY!==U||seenOther!==U)continue;
  tested++;
  if(bad<best){second=best;best=bad;count=0;shapes={};}else if(bad>best&&bad<second)second=bad;
  if(bad===best){count++;const k=Math.min(a+b,2*n-a-b);shapes[k]=(shapes[k]??0)+1;}
 }
 if(best!==2*(n-2)||count!==n*(n-1)+(n===4?3:0))throw Error([n,best,count]);
 if(n>=6&&second!==3*n-7)throw Error([n,second]);
 census.push({n,tested,best,second,count,shapes});
}
console.log(census);
```
