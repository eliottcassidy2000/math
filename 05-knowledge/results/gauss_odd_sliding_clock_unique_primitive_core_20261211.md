# Odd sliding clock: one primitive core at every width

This resolves the component pattern observed in the [width-seven, nine and eleven census](./gauss_sliding_clock_odd_width_seven_exact_and_growth_brackets_20261211.md). Use the same unlabelled-color transfer with odd width m=2q+1≥3: one singleton, q pairs, and two possible successors A/B when the first slot belongs to a pair.

**Theorem.** The unique recurrent strongly connected component consists of all states with singleton at neither end. It has exactly (m−2)(m−2)!! states and is primitive. Singleton-at-back states have no predecessor; singleton-at-front states have no successor. There is an explicit path between any two core states of length at most
[
2(m-2)rac{q(q+1)}2+(m-3).
]
There is also one unique self-loop, of type B. In particular every sufficiently large length occurs between every ordered pair of core states, with a uniform O(m³) sufficiency bound (go through that self-loop).

## Constructive proof

Put the m actual slots on a circle and keep the moving pointer. The singleton s has a ghost partner *, so a state is a perfect matching after adding *. A leaves the matching alone and advances the pointer one step. B swaps the labels * and the current slot x in the matching, then advances. If the pointer is the singleton neither move is allowed. Its partner after an allowed move can never be the slot just vacated, so a state with back singleton has no predecessor. Reversing the slot order reverses every allowed edge: before undoing the shift, the same transposition, or the identity, is applied to the slot just visited. Consequently reflection is an involutive anti-isomorphism of the directed graph.

For a core state, take A until the pointer is at x=s−1 around the circle, then take B. If y is the old partner of x, this makes (x,s) a literal adjacent pair and moves the singleton to y. Nothing else changes. No intermediate step leaves the core: the next singleton cannot be the pointer because y≠s, and cannot be the back slot x. An iteration uses at most m−2 ticks because the distance to the starting singleton is at most m−2.

Let a be the number of literal adjacent pairs. If (x,y) was nonadjacent, a increases by one. Otherwise y=s−2, so the hole moves two slots backward across a domino; the newly laid domino is behind the direction of motion. Thus if a<q, at most a neutral hops occur before hitting a nonadjacent pair: consecutive neutral hops traverse distinct original dominoes in the backward run. More formally after t neutral hops the tested original dominoes occupy the 2t consecutive slots immediately behind the initial hole; t≤a≤q−1 prevents wraparound into the new dominoes. The next hop increases a. Summing a+1 for a from 0 to q−1 bounds the number of B moves before all pairs are adjacent by q(q+1)/2.

For any singleton location there is exactly one fully adjacent matching: the remaining slots form an even path, whose matching is forced from its endpoints. In normalized coordinates the all-adjacent core states therefore have singleton distances d=1,…,m−2. The prescribed rule A reduces d by one when d>1; B at d=1 resets it to m−2. These states form one directed cycle of length m−2. Every core state reaches this cycle, and reflection preserves the cycle's vertex set. Reflecting a normalizing path now supplies a path **out** of the cycle to every core state. Concatenating gives the diameter bound and proves the component count without enumerating states.

For primitivity, write B in coordinates fixed to the moving pointer. The label swap (0,*) followed by rotation is the one (m+1)-cycle (*,m−1,m−2,…,0). Its unique invariant perfect matching is antipodal: a matching is a fixed-point-free involution on these labels, and commuting with this cycle makes it a power of the cycle. The antipodal matching is legal since 0 is not the ghost's antipode for m≥3, and its normalized state is a B self-loop. A cannot loop since it changes the singleton's normalized position. Routing via the B loop and inserting arbitrary waits gives the O(m³) prescribed-length bound (at most twice the displayed diameter is sufficient).

This separates two issues: irreducibility of the finite transfer is exact for every odd width; the entropy limit two follows by [Hadamard's independent composition construction](./hadamard_sliding_clock_entropy_tends_to_two_20261211.md), not from irreducibility alone.

## Exact finite replay

The following checked every interior state at widths 3–13, 123,670 in all. Maximum observed normalizing B counts were 0,2,4,7,11,16 and corresponding maximum tick counts were 0,5,18,41,83,150; these are checks, not claims of a closed formula.

```js
let total=0;
for(let m=3;m<=13;m+=2){
 let q=(m-1)/2, n=0, maxB=0,maxT=0;
 function run(a,s){
  n++;
  let pivot=0, budget=0, moves=0;
  const adjacent=(x,y)=>((x-y+m)%m===1||(y-x+m)%m===1);
  function count(){let d=0;for(let i=0;i<m;i++)if(a[i]>i&&adjacent(i,a[i]))d++;return d}
  while(count()<q){
   let old=count(), visits=0;
   while(count()===old){
    let x=(s+m-1)%m,y=a[x],d=(x-pivot+m)%m;
    if(y<0||d>m-2)throw Error("dead");
    a[x]=s;a[s]=x;a[y]=-1;s=y;pivot=(x+1)%m;
    visits++;budget++;moves+=d+1;
    if(visits>old+1)throw Error("no increase");
   }
   if(count()!==old+1)throw Error("jump");
  }
  maxB=Math.max(maxB,budget);maxT=Math.max(maxT,moves);
 }
 function all(a,rest,s){
  if(!rest.length){run(a.slice(),s);return;}
  const x=rest[0];for(let j=1;j<rest.length;j++){let y=rest[j];a[x]=y;a[y]=x;all(a,rest.slice(1,j).concat(rest.slice(j+1)),s);}
 }
 for(let s=1;s<m-1;s++){let a=Array(m).fill(-1);all(a,Array.from({length:m},(_,j)=>j).filter(j=>j!==s),s);}
 total+=n; text({m,n,maxB,maxT});
}
text(total);
```
