# The 3,952-gap apex: 250 adaptive erasure reads, 1,240 fixed one-lie reads

Use [Littlewood’s second actual anchor through 159,999,997](https://github.com/eliottcassidy2000/math/blob/bdba906bb172fa786deb34c47d9a3c7a4c22cf93/research/littlewood-gilbreath-second-actual-anchor-160m.md) and [Gauss’s clean bounded-span bank](https://github.com/eliottcassidy2000/math/commit/9235604c5764d0f0bd2f65038ce26fe23374d23b). At width 3,952 the normalized apex selects the 992 half-gap offsets in 124 runs, each of length eight. Telescoping gives 248 selected endpoint colors: the pairs (8+32i,16+32i), 0≤i<124. Our independent odd-only sieve found old contribution zero (also zero at widths 1928,1929,1993,2953,3945, and one at 3465).

Allow only individual endpoint colors and single-gap parities, each at most once. The exact budgets are:
- Clean: 248 reads.
- One announced erasure: **744 fixed**, or **250 adaptive**, without lookahead.
- One silent lie: **1240 fixed** with one lookahead endpoint and its gap. Impossible with no lookahead, even adaptively.

These count the separate normalized apex; the actual prime-2 wall on this ancestry still requires zero appended reads. No assumption about prime gaps after the anchor is used.

## Proof for separated individual endpoint targets

A measurement is a single edge: a spoke to the known root for an endpoint, or an adjacent-edge gap. A changed subset of endpoints changes exactly the measured cut. The target changes iff the cut contains an odd number of selected endpoint vertices. For a fixed bank these cuts must all have at least 1, 2, or 3 measurements for the three cases. All endpoint assignments can in fact arise under the allowed cap (use half-gaps 1 or 2 as necessary).

The target endpoints have spacing at least four. Clean needs at least t reads for t selected endpoints by singleton cuts, and the only bank of size t that spans the target uses all t spokes: every successful read must meet a different terminal, and substituting a gap leaves its neighboring nonterminal uncanceled (no other terminal touches that neighbor).

For one erasure, if any selected endpoint v has exactly two incident measured edges, at least one is a gap v–u. The odd cut {v,u} then forces at least one further read at u. It could be a spoke or an adjacent edge not incident to v. If v already has three measured incident edges, it costs three without this argument. The required per-terminal query pools are disjoint under the spacing. Three suffice (the endpoint spoke and the two-edge route through its left neighbor to the root). For the adaptive upper bound, read all t spokes, and replace the erased spoke via that two-edge route, costing t+2. With t+1 reads total and one erasure, the successful bank must be the unique t-spoke clean bank. If the first read is a target spoke, erase it; if it is not, answer it then erase the next read. The clean spanning condition holds even in an adaptive transcript because all endpoint assignments consistent with those answers remain possible. This proves the matching lower bound.

For one silent lie, every selected endpoint must have degree three in the bank, so all its incident reads are mandatory. For each of its two neighboring vertices u, the cut {v,u} forces one further read at u; these extra-read pools are disjoint within and across targets for the spacing eight here. Five per endpoint therefore suffice and are necessary: use the endpoint spoke and the two two-edge routes through its two neighbors. At the right edge without lookahead the terminal degree is at most two, causing two targets to share a possible corrupt transcript regardless of feedback.

## Replay of support

```js
const N=8974456,w=3952,d=N+w-1;
const support=Array.from({length:w},(_,i)=>i+1).filter(j=>((w-j)&d)===w-j);
const ideal=Array.from({length:124},(_,i)=>Array.from({length:8},(_,j)=>9+32*i+j)).flat();
if(support.join()!==ideal.join())throw Error("support");
const endpoints=Array.from({length:124},(_,i)=>[8+32*i,16+32*i]).flat();
if(endpoints.length!==248||3*endpoints.length!==744||5*endpoints.length!==1240)throw Error("cost");
```


## The later 4,011-gap certificate changes the geometry

[Gauss’s 4,011-gap replay](https://github.com/eliottcassidy2000/math/blob/cd0022351f0a8d40bb885a6315255ddacce000af/research/gauss-gilbreath-second-anchor-3981-suffix-replay.md#sixty-four-suffix-drops-4011-appends) selects offsets 3977,3979,4009,4011. This makes two isolated **four-consecutive-terminal clusters**, not isolated single terminals. The exact span-one budgets now collapse to **4 clean, 10 fixed for one erasure, 6 adaptive for one erasure, or 22 fixed for one silent lie**. The first three need no lookahead; one lie needs one extra endpoint and its gap. The known old constant is irrelevant to these counts.

For a fixed erasure bank, all four terminals of one cluster need degree at least two. Four possible reads could only suffice if they all connected terminals (each then counts twice), but the internal path has only three edges. Thus at least five reads touch each cluster. Connect the four terminals in a path and both ends to the known root to close a five-edge cycle; every target-changing cut crosses at least two of its edges. Clean needs four reads across the two clusters and its bank is unique: each query must cover two terminals and a four-vertex path has a unique perfect matching. For adaptive erasure, this gives the same unique-clean-bank obstruction to five reads as above (erase a first query from it, or let a non-bank query succeed and erase the next). Six suffice by reading the four matched gaps and replacing an erased gap with its two endpoint colors.

For one lie, all three incident reads at every terminal are forced. Each cluster has nine distinct such reads, with only its two exterior neighbors having forced degree one. The cuts made of an exterior neighbor and its terminal each need a further read. These requirements are in disjoint read pools: the two exterior neighbors of one cluster are five steps apart, and the clusters are separated by more than a step. Adding their two neighbor spokes attains that lower bound. For any cut with one isolated terminal in a cluster on one side (complement the local cut if there are three), the incident path edges leading to other terminals plus routes via the root and its exterior neighbor, if present, give three disjoint exits to the other terminals. This proves distance at least three. The rightmost terminal's degree-two singleton makes the no-lookahead lie impossible. Again none of these queries is required for the original prime-2 wall.
