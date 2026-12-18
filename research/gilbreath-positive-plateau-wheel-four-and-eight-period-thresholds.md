# First positive-height four- and eight-gap Gilbreath wheel cycles

Consider the [two-height high plateau](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-zero-alternating-plateau-first-wheel-cycle.md): half-gaps in [1,H], first absolute differences alternating a and b=a+c with a>0 and c≥H/2. Let W be a square-free product of odd primes containing 3, and require endpoints of the repeated word to avoid 0 modulo all those primes. Then:

* For least period four the first possible cap is **2W/3+2**, for W≥15.
* For least period eight the first possible cap is **W−3 floor(W/9)+6**, for W≥27.

Thus on 3×5×7 the caps are 72 and 78, and on **3×5×7×11 they are 772 and 777**. The zero-height period-four word already works at 771 on the latter wheel. These are thresholds by period, not across unrestricted periods, and are about a local sieve rather than actual consecutive primes.

## The marked pair reduction

Two successive b-moves cannot have the same sign: even with the intervening a-step opposing them, the displacement would be at least 2b−a≥H, impossible in [1,H]. In the b-pair decomposition each pair consequently consists of a lower coordinate y and its raised copy y+b. Their order alternates low–high, high–low, and the lower coordinates move by ±a. For two pairs the lower coordinates must be x,x+a up to rotation. For four pairs with no smaller period they must be x,x+a,x+2a,x+a up to rotation: a closed four-step nearest-neighbor walk on a line either repeatedly retraces one edge or visits three levels. The actual pair order remains marked.

Write L=2x+a+b in period four and L=2x+2a+b in period eight. The total advance in prime units is 4L or 8L respectively. For an odd wheel prime p, all its residues are hit across infinitely many periods unless p divides L; so L is a positive multiple of W. Once p divides L, the starting residue only needs to avoid the within-period offsets. Dividing them by two doesn't change coverage.

## Period four

The word is (x,x+b,x+a+b,x+a) up to rotation and reversal. After b≡−2x−a modulo p, the within-period offset set is {0,x,−a,−x−a}. For p≥5 it is not full. At p=3 it is not full exactly when x≡0 or a≡−x. The maximum half-gap is L−x and the high condition at that cap is 3x+4a≤L. Thus x≤L/3−2. At L=W, equality works with a=1: W/3 is not divisible by 3 by squarefreeness, so x is 0 or 2 modulo 3. At any larger multiple of W the lower bound 2L/3+2 is already strictly larger. For W=1155 the word is (383,771,772,384).

## Period eight

Beginning low–high, the within-period offsets reduce to {0,x,−2a,−x−3a,−x−a}; in the other order they are {0,−x−2a,−2a,x−a,x+a}. In either set, checking x,a modulo 3 gives a non-full set only if x≡a≡0. Primes at least 7 cannot be covered by five residues. The high condition is 3x+6a≤L. At L=W choose a=3 and x the largest positive multiple of 3 at most W/3−6. This gives the claimed cap, and the lower bound W−3 floor(W/9)+6 with W replaced by L strictly increases with L. If 5 divides W, x≡2,3, or 4 mod 5 (since W/3 is a multiple of 5). With a=3 the first offset set misses a residue for each x. This proves simultaneous admissibility by CRT. The least period is eight because the lower walk visits three levels. For W=1155 one word is (378,771,774,381,384,777,774,381).

This is a small counterpart of the [marked binary matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the order matters even when totals agree. The extra lower level makes the mod-3 test force two divisibilities instead of an alternative.

```js
function admissible(g,P){
 return P.every(p=>{let z=0;const R=new Set([0]);
   for(const h of g){z=(z+h)%p;R.add(z);}
   return z===0&&R.size<p;
 });
}
function first(P,n,Hmax){
 const W=P.reduce((s,p)=>s*p,1), h0=n===4?4:6;let best=Infinity;
 for(let L=W;L<=2*Hmax;L+=W)for(let x=1;3*x+h0<=L;x++){
  const h=L-x;if(h>Hmax||h>=best)continue;
  for(let a=1;3*x+h0*a<=L;a++){
   const b=L-2*x-(n===4?a:2*a);
   const base=n===4?[x,x+a]:[x,x+a,x+2*a,x+a];
   for(let s=0;s<2;s++){
    const g=base.flatMap((y,i)=>(i+s)%2?[y+b,y]:[y,y+b]);
    if(admissible(g,P))best=h;
   }
  }
 }
 return best;
}
for(const [P,A,B] of [[[3,5,7],72,78],[[3,5,7,11],772,777],[[3,11],24,30]]){
 if(first(P,4,A)!==A||first(P,8,B)!==B)throw Error('first cap');
}
```
