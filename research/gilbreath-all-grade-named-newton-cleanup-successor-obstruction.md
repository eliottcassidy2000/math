# Every named center can be indispensable for integral Newton cleanup

This extends the [cubic three-center obstruction](https://github.com/eliottcassidy2000/math/blob/aef3dbc28df2a10365b0184f3cc5c879086fff39/research/gilbreath-three-center-cubic-cleanup-exact-smith-obstruction.md). Work in the formal impulse lattice through payment grade r, ignoring grade zero. All r first-jet columns are available. Choose a subset J of named centers at which a second jet is also available.

## Exact reduction to an enlarged set of evaluation addresses

The first jet at c is E(c)=(binom(c,0),…,binom(c,r−1)). Pascal’s identity says its second jet is E(c+1)−E(c). Thus the column lattice is exactly the ordinary Newton evaluation lattice on
    X = C ∪ (J+1).
For each r-subset Y={y_1,…,y_r} the maximal determinant in absolute value is
    ∏_(i<j)|y_j−y_i| / ∏_(k=0)^(r−1) k!.
The index is the gcd of these integers, or infinite if there are fewer than r distinct addresses. For p≥r, the columns have full rank mod p iff X has at least r different residues, by the Vandermonde determinant and invertibility of all those factorials. More generally, local jets of successive orders 1 through k at a center are equivalent over the integers to first jets at its entire consecutive block of k addresses (the unitriangular finite-difference matrix). It matters that the lower jets travel with the higher ones.

## Four exact single-prime obstructions

Take the ordered centers (0,128557,114842,100947). All four second jets give index 1. Omit the second jet at the respective named center and the exact indices are (5,7,11,13), respectively. Modulo each witness prime, the named site is alone in one residue class and the other three centers share a class; the two classes are 0 and 2. Their two successors are both new, so the missing named successor lowers rank. This is an integral routing obstruction before any physical sign restriction.

```js
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const C=[0n,128557n,114842n,100947n];
function index(X){
 let q=0n;
 for(let i=0;i<X.length;i++)for(let j=i+1;j<X.length;j++)
 for(let k=j+1;k<X.length;k++)for(let l=k+1;l<X.length;l++){
   const y=[X[i],X[j],X[k],X[l]];
   let d=1n;
   for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)d*=y[b]-y[a];
   q=g(q,d/12n);
 }
 return q;
}
const all=[-1,0,1,2,3].map(skip=>index([...C,...C.filter((_,i)=>i!==skip).map(c=>c+1n)]));
if(all.join()!=="1,5,7,11,13")throw Error(String(all));
```

## Every grade r≥3 can require every named second jet

Choose a different prime p_i>r for each of the r centers. For even r=2s, prescribe the represented classes {0,2,…,2s−2} at p_i. For odd r=2s−1, prescribe {0,1,3,5,…,2s−3}. In either case their union with their successors has exactly r classes. Assign the last class to center i alone and distribute the other centers over the remaining classes, each used. The successor of that isolated last class is new and occurs only through that center’s second jet. Omitting it loses a rank at p_i.

At each small prime p<r, prescribe the centers congruent to 0,1,…,r−1 in order modulo the least power of p exceeding r−1. Evaluation of the binomial indices through r−1 is periodic mod p with this modulus, by expanding (1+T)^c mod p, so these first jets already give full rank.

Choose the centers successively by CRT, including all those fixed congruences. At any unplanned prime p≥r that has already appeared in a pairwise difference, choose each new center to avoid *all* earlier residues modulo p. At most r−1 residue classes are banned, so this is compatible. At an as yet unseen prime a new center cannot collide with two earlier centers, since they are distinct mod p. Thus every unplanned prime has at most one pair collision in the completed list. With all second jets, the r−1 or r old classes plus their successors give at least r, since a nonempty proper subset of a prime clock cannot be invariant under +1. This proves full rank mod every prime, hence index one integrally. Centers can be arbitrarily widely spaced by taking a large representative at each CRT step.

The obstruction is a simultaneous choice of named successor sites, not simply the size or cyclicity of the first-jet quotient. This argument does not assert signs are available on any frozen repair board.
