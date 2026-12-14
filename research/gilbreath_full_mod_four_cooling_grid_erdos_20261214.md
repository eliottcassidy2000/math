# A full modulo-four cooling grid with arbitrary hot sites

[The two dominant-pulse lanes](https://github.com/eliottcassidy2000/math/commit/ff6ac6cda4e8959792b2947843223acd306f366e) track two fixed offsets with a linear dominance guard. A different mechanism makes their bounded-return conclusion spatial: the full modulo-four grid is invariant, without any dominance, and even with arbitrarily many unbounded sites. Compare the [marked dyadic comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-comparison-generalized-erasure-weights.md): here the retained mark is the input residue class, not the impulse size.

Let D(a)[i]=|a[i+1]-a[i]|, indexed by the left source endpoint; only claim cells whose whole cone is present. Fix B≥0. Suppose every odd site of a nonnegative row is at most B, and every site 2 modulo 4 is at most 2B. No restriction at sites 0 modulo 4. Then:
- every odd site in D^(2t)(a) is at most B;
- every site 2 modulo 4 in D^(4t)(a) is at most 2B.

Thus at a four-tick return, three of the four position classes stay bounded, including at intersections of arbitrarily many pulse cones. The residue classes may be translated together. The finer hypothesis may be imposed on any known intermediate row, not just at the top.

## Shared pivot and clipped debt

Put F_P(X,Y)=||X-P|-|Y-P||. This is a two-tick output; the reverse triangle inequality gives F_P(X,Y)≤|X-Y|. For an odd target at an even time both source endpoints two ticks earlier are odd, so their shared center can be arbitrarily large without breaking the cap B.

A target at 2 modulo 4 sees five consecutive values
```
(X, P, A, Q, Y),  X,Y≤2B; P,Q≤B; A arbitrary.
```
After two ticks the two outer entries are U=F_P(X,A), V=F_Q(A,Y), with shared middle T=F_A(P,Q)≤B. After four ticks the target is F_T(U,V)≤|U-V|. If A≤2B, all U,V≤2B by the usual maximum principle. If A>2B, use
```
U = A - (P + |X-P|),   V = A - (Q + |Y-Q|).
```
Both parenthesized deficits belong to [0,2B]: each equals max(X,2P−X) or its Q,Y counterpart. Their common A cancels, so |U-V|≤2B. If A≥3B, both U,V≥T; in that case the four-tick value is exactly the difference in absolute value between these two deficits. This also locates the winner at that final comparison, without reading the high value. The odd cap and the four-step cap now iterate together.

The bounds are sharp already at the first return. The 2-tick pattern (B,0,0) gives B at an odd target. The 4-tick segment (0,0,3B,B,0), indexed from a site 2 mod 4, returns 2B. Thus a single pulse with surrounding gaps ≤B gives a full three-residue grid of cooled cells, with no lower bound on its amplitude. With a finite window from [Pintz's dominant-gap route](https://github.com/eliottcassidy2000/math/commit/77b29549cf5a3e5948af00b58cc9dbf18b7a59a3), the same three-of-four cap applies near that actual prime gap at every four-tick return within the window. It is relative to the surrounding gap cap B and does not make that cap small, uniform over growing windows, or valid at the prime-3 wall.

## Coarse error control

At a site 0 modulo 4 the five inputs instead look like (X,P,Z,Q,Y), with P,Q≤B and Z≤2B. The outer two-tick outputs U,V are within 2B of X,Y, since P+|P−Z|≤2B and likewise for Q. The middle output T is ≤B. If both X,Y≤3B, both the actual output and |X−Y| are ≤3B. Otherwise reflect if needed to take X≥3B. Then U≥B≥T and F_T(U,V)=|U−max(V,2T−V)|. If V≥T the second argument is within 2B of Y already. If V<T then 0≤max(V,2T−V)≤2B, and it is ≥V≥Y−2B. So the second argument is still within 2B of Y. Changing both arguments now gives a bound of **4B**, attained on (X,0,2B,0,0) for X≥4B. On the remaining grid this is a sharp uniform one-step error relative to a coarse absolute difference. This does not imply stable long-time error under repeated coarse steps.

## Exact replay

```js
function D(a){return a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
let seed=56081, count=0, slices=0;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0; return (seed>>>11)%n;}
for(let t=0;t<1600;t++){
  const B=rnd(100)+1, n=rnd(50)+12;
  let a=Array.from({length:n},(_,i)=>i%2?rnd(B+1):i%4===2?rnd(2*B+1):rnd(100000*B));
  for(let k=0;a.length;k++){
    if(k%2===0) for(let j=1;j<a.length;j+=2) if(a[j]>B) throw Error('odd cap');
    if(k%4===0){
      for(let j=2;j<a.length;j+=4)if(a[j]>2*B)throw Error('second cap');
      let b=D(D(D(D(a))));
      for(let j=0;j<b.length;j+=4)if(Math.abs(b[j]-Math.abs(a[j+4]-a[j]))>4*B)throw Error('coarse error');
      slices++;
    }
    a=D(a);count++;
  }
}
console.log({count,slices});
```

Observed: `{"count":58011,"slices":15095}`.
