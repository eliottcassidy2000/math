# Three guards drop together on a physical dyadic grid

Extend [the physical two-guard drop](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md). Let N=2^h≥16. All anchor speeds (multiples of N) are assumed not divisible by N². At the physical times t=(r+kN)/N², for r odd and k modulo N, anchors are safe at threshold 1/N. A guard means a nonanchor of valuation j≥2.

**Theorem.** If at most one of three marked guards has valuation 2, they can all be made safe on all N shifts at a common odd r, for every N≥32. For N=16 there is exactly one exceptional configuration: the valuations are (2,3,3) and the two higher guards' odd parts, divided by the valuation-2 guard's odd part and taken up to sign modulo 16, are {3,7}.

Consequently let B be the nominal number of bad shifts summed over all nonanchors, counting two for each odd speed and 2^j for each speed of valuation j≥1. Outside the exception, a lonely time exists whenever B minus the three marked capacities is less than N. This can apply when the deletion of any two capacities is insufficient.

## Proof

For a guard v=2^j u with u odd, bad odd phases r are precisely those with centered absolute residue |ur|_N < N/2^j. A bad phase here means that at least one shift is bad for this guard. Indeed the locations on the shift grid are equally spaced by 2^j/N and their distance to the nearest integer has minimum (2^j/N)||ur/N||. The strict bad band contains exactly N/2^j odd residues out of N/2, since j<h and the band endpoints are even. Multiplication by u permutes the odd phases. The proportions are therefore 1/2, 1/4, 1/8, … for j=2,3,4, … . If all the j are at least 3, or if one is 2 and at least one is 4 or higher, their sum is strictly less than 1. The sole equality case is (2,3,3). To cover every phase at equality the three bad bands must partition the phase set.

Normalize the valuation-2 guard's odd part to 1 by a common change of variable. Its safe set S is the odd middle half. A valuation-3 guard has bad band wT, where w is its inverse normalized odd part and T consists of odd residues of centered absolute value less than N/8. If wT is contained in S then w is in S by testing 1. After folding the sign write w=N/2−c with 0<c<N/4 and c odd. For odd x, multiplication by w is multiplication by −c followed by translation by N/2. Thus containment is equivalent to |cx|_N<N/4 for every positive odd x<N/8.

If c≥3 and N≥64, take the first odd x at or above N/(4c). It is less than N/(4c)+2≤N/12+2<N/8. Its product satisfies N/4≤cx<N/4+2c<3N/4, a contradiction. At N=32, x=3 excludes c=3,5,7 directly. Only c=1 survives, and it does give containment. There is then only one contained band (the two signs of w give the same band), so two bands cannot partition S. In fact, at least two phases survive because all the sets are invariant under r↦−r. At N=16 the sign-folded S consists of 5 and 7, and each sign-folded T is a single point. The inverse odd parts must be 5 and 7 to partition S, giving the claimed normalized ratios {3,7}.

For the weighted conclusion, at a common safe phase the three guards hit no shift. A nonanchor of valuation j≥1 hits at most 2^j shifts since the bad interval is open of length 2/N and the reduced cycle is spaced by 2^j/N. An odd speed hits at most two. Therefore a strict capacity deficit guarantees a surviving shift.

## Thirty-two runners beyond the two-deletion budget

Take the fifteen odd speeds 1,3,…,29, the guards 4,24,120, the thirteen anchors 32,64,…,416, and a stationary runner. B=50, and even deleting the two largest capacities leaves 34>32. Deleting the three marked capacities leaves 30. The common clean phases are exactly 9 and 23. At r=9 and k=2 the time is 73/1024. The following integer replay checks both phases and the explicit time.

```js
const N=32, D=N*N, g=[4,24,120], rr=[];
const v=[...Array.from({length:15},(_,i)=>2*i+1), ...g,
         ...Array.from({length:13},(_,i)=>(i+1)*N)];
const safe=(b,a)=>{const x=b*a%D;return Math.min(x,D-x)>=N;};
for(let r=1;r<N;r+=2)
 if(g.every(b=>Array.from({length:N},(_,k)=>safe(b,r+k*N)).every(Boolean)))rr.push(r);
if(rr.join()!=="9,23"||v.length!==31||!v.every(b=>safe(b,73)))throw Error("witness");
```

## All saturated continuations after the first two tiers

For N≥32 take exactly one marked guard at valuation 2, exactly one at 3, and any others at 4 or above. If the bad-phase proportions sum to at most one, the entire collection clears together **except** for the following precisely specified equality bank:

1. Normalize the valuation-2 guard to odd part 1. The valuation-3 guard then has folded odd part N/2−1.
2. Every other guard has valuation h−1. Their normalized inverse odd parts, folded by sign, occur exactly once each across the positive odd integers in the interval (N/4,3N/8).

In particular the number of guards in the exceptional bank is exactly 2+N/16. At N=32 the valuation sequence (2,3,4,4) fails only with the normalized valuation-3 odd part 15 and the valuation-4 odd parts {3,7} after folding signs. At N≥64 every (2,3,4,4) bank clears.

Proof: strict slack is immediate. At equality every band must be disjoint and the valuation-3 band must lie in S. The containment classification proved above forces the unique central band. Folding sign, its removal from S leaves precisely the odd interval (N/4,3N/8). Each remaining band's inverse odd part w must itself lie in this annulus (test x=1). If its band contains x=3, then 3w lies in (3N/4,9N/8) and has folded distance less than N/4, which is outside the annulus. So each remaining band must contain just one folded point; this is precisely valuation h−1. The exact partition is now equivalent to reading every odd annulus point once. Conversely those singleton bands and the first two bands partition the physical phase set. This classifies the saturation case without enumerating increasingly large guard tuples.

## Transfer notes

The [Gilbreath weighted guard ledger](https://github.com/eliottcassidy2000/math/blob/684f453dead4abca07652ecd56b341ad94d1bf19/research/gilbreath-cap108-guard-budget-weighted-overlap-32-36.md) suggests looking for a forced exact partition at equality rather than stopping at a union estimate. The [Paley chart phase bank](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc765c7156baa89b84d910030f5c) suggests normalizing one coordinate by a common unit without discarding relative phases. The [marked periodic Witt comparison](https://github.com/eliottcassidy2000/math/commit/15b5f16216c4bddb104b80ee92c3ef455274d638) supplies the general caution: compatibility belongs to a common level or phase, not to unrelated local witnesses. Here that principle is implemented by the single r and the rigidity of containment. No assertion is made for arbitrary speed sets, or for the p=31 gate.
