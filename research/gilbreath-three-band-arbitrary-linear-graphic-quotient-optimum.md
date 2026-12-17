# The exact linear price of turning three Pascal bands into a graph

The [coordinate-deletion calculation](https://github.com/eliottcassidy2000/math/blob/de05fc5f4d6c6455267601fd556f1a29828240b4/research/gilbreath-three-band-coordinate-deletion-sharp-graphic-repair.md) requires floor(N/3) deleted coordinates in the full abstract three-band register. In fact the minimum dimension of an **arbitrary linear kernel** giving a graphic projection is exactly
```
ceil((N−3)/3) = floor((N−1)/3),     N≥4.
```
The saving over coordinate deletion is one dimension when 3 divides N, and zero otherwise. This concerns the full dictionary of singletons, pairs at distance at most two, and consecutive quadruples.

## Lower bound: count local witnesses in a predictable-span basis

For a graphic projection with kernel U, every four-coordinate interval W must meet U nontrivially. Otherwise the local dictionary embeds unchanged, and contracting one of its two end coordinates leaves the seven Fano rows. Moreover, if U∩W has dimension one, its sole nonzero word cannot be a singleton at either end of W. Deleting that one endpoint still leaves the seven Fano rows on the other three coordinates. These local restrictions apply to the image of the full dictionary because restrictions and edge contractions preserve graphic representability.

Choose a basis of U minimizing the sum of the lengths of its support spans. Its members have distinct first nonzero coordinates and distinct last nonzero coordinates. Indeed, if two share a first coordinate, replace the longer-spanning one by their sum, which starts later and goes no farther to the right. With a shared last coordinate use the reversed argument. Thus every linear combination has first and last coordinates equal to the extreme first and last coordinates of its contributing words: neither extreme can cancel. In particular U∩W is spanned by exactly the basis words whose entire span lies in W.

Charge each four-coordinate interval as follows. Every basis word it fully contains pays one unit, except a singleton lying at an end of the interval pays only one half. Each interval receives at least one unit: it has at least one contained basis word, and a lone endpoint singleton is forbidden. Across the sliding windows any nonsingleton word belongs to at most three windows. A singleton belongs to at most four, but pays full price in at most two and half price in at most two. Thus **each basis word pays at most three**, so N−3≤3 dim U. This accounts for overlapping local obstructions without pretending they are independent.

## Upper bound: identify pairs rather than deleting vertices

If N is not a multiple of three, the sharp coordinate construction already has the required dimension. If N=3t, number coordinates from one and take the independent kernel words
```
e_3 + e_4, e_6 + e_7, …, e_(3t−3) + e_(3t−2).
```
Every four-consecutive-coordinate interval contains at least one identified adjacent pair. Its four-term row therefore projects to at most two nonzero terms in the basis of equivalence classes. Singletons and pairs already have that property. Represent the basis coordinates by the edges of a star: a one-term vector is a spoke, a two-term vector is the edge joining two leaves, and zero is a loop. This is a graphic representation of every projected row with the desired kernel dimension.

## Finite replay

The following checks coverage, the quotient dimensions, and the star construction in the multiple-of-three cases.
```js
for(let N=6;N<=300;N+=3){
 const cls=Array.from({length:N},(_,j)=>j);
 for(let j=3;j<N;j+=3)cls[j]=cls[j-1];
 if(new Set(cls).size!==N-Math.floor((N-1)/3))throw Error("rank");
 for(let i=0;i+3<N;i++){
   const z=new Set();
   for(const a of cls.slice(i,i+4))if(z.has(a))z.delete(a);else z.add(a);
   if(z.size>2)throw Error("non-edge");
 }
}
```
The full phase register still needs the kernel information for its original ranks; the graphic quotient alone cannot supply them. This calculation makes no claim that the full dictionary is simultaneously realized on an actual prime route.
