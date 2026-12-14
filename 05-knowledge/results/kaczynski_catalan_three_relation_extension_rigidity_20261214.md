# An extremal eight-port mod-five chart can only extend by a new four-port block

Use [Hadamard's physical-price four-port circuit](https://github.com/eliottcassidy2000/math/commit/33c44f9ee8864e22059ee019bfa8e5bba82fbfbf), [Shannon's two-relation rigidity](https://github.com/eliottcassidy2000/math/commit/3c0e6696f4768a6e808de1b966a1dd82cd3583e5), and [the marked comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-even-modulus-odd-cycle-gluing.md). Work at their actual scaled price L=(0,8,11,14,12) on F5 and at a sparsest cheapest supported certificate.

**Theorem.** A three-dimensional feasible move space containing a two-dimensional eight-port move space must move at least twelve ports. At twelve it is exactly the direct sum of three disjoint four-port circuits, from label one on every moved port. Without the contained-space hypothesis, a three-dimensional move space moves at least ten ports. At ten the ten coordinate forms must give distinct projective points; at eleven their projective multiplicities are at most two. More generally a d-dimensional move space, d≥3, moves at least d+7 ports, and if it contains an eight-port two-dimensional subspace then it moves at least d+9. These are marked physical-price statements, not bounds for unrestricted #600.

## Four-port extension profile

Let W be a two-space on exactly eight ports. Shannon's theorem splits them into two blocks whose restricted forms are all four nonzero multiples of x and of y respectively, with every starting label one. In a three-space adjoining parameter t, the labels on one block are 1+λx+a_λ t, λ=1,2,3,4. Absorb a multiple of t into x to normalize a_4=0, leaving 125 possibilities. Define the four-entry profile at t=1,2,3,4 by minimizing each block over x and subtracting 32. The small table below proves:
1. Every entry is at most 2.
2. Any profile with a positive entry has an entry −32.
3. The unique profile with all entries at least −5 comes from a=(0,0,0,0).

On each of the l outside ports the form depends only on t and can raise the loss by at most six. If l≤4 and either block profile has a positive entry, use its −32 entry and minimize independently on the other block. This gives margin at most −32+2+6l<0. Hence both block profiles are nonpositive everywhere. If 1≤l≤3, the outside one-dimensional circuit has a strictly cheaper move deleting a port (Hadamard's finite short-relation theorem), and the inside cannot make that move costlier. If l=0, the same profile test forces both profiles to be identically zero; point 3 then makes the entire t-direction redundant, impossible.

For l=4 the outside move must itself preserve sparsest optimality, because inside one can always minimize with margins ≤0; a support-deleting tie outside would also be a forbidden tie in the full chart. The normalized four-port check below shows that the only such circuit starts with all labels one and uses all four nonzero slopes. Its margin is exactly five at every t. Thus neither inside block can have an entry below −5, and point 3 removes both twists. The three circuits are supported on disjoint ports and their three forms are independent. Conversely these three untwisted physical blocks give a strict feasible witness at twelve, by the same marked disjoint-edge construction.

## Projective implications

For a three-space on h movable ports and any nonzero coordinate form direction with multiplicity m, its kernel is a two-space moving exactly h−m ports. The lower bound eight and the just-proved extension obstruction give h−m≥9 whenever h≤11. This yields h≥10, with m≤1 at ten and m≤2 at eleven. For dimension d≥3, pin any d−3 independent coordinate forms to zero inside the move space. The remaining three-space moves at most h−d+3 ports, yielding h≥d+7.

If the original d-space contains W of support eight, restrict all moves to the other h−8 ports. The induced map from the quotient by W is injective: otherwise an independent extension would move no new port. Each nonzero quotient word has at least four nonzero entries, by applying the extension bound to its span with W. Puncturing any three of those ports remains injective, so h−8−3≥d−2, or h≥d+9. This narrows the search for short three-relation charts to the projectively thin alternatives; it does not rule out all ten- or eleven-port charts.

## Exact replay

```js
const L=[0,8,11,14,12], range=n=>Array.from({length:n},(_,i)=>i);
const digits=(x,n,b)=>range(n).map(i=>Math.floor(x/b**i)%b);
for(let n=0;n<125;n++){
 const a=[...digits(n,3,5),0];
 const M=range(4).map(j=>Math.min(...range(5).map(x=>
   a.reduce((s,c,k)=>s+L[(1+(k+1)*x+c*(j+1))%5],0)))-32);
 if(Math.max(...M)>2 || (Math.max(...M)>0 && Math.min(...M)!==-32)
    || ((Math.min(...M)>=-5)!==(n===0))) throw Error([n,M]);
}
let wins=0;
for(let i=0;i<256;i++)for(let j=0;j<64;j++){
 const a=digits(i,4,4).map(x=>x+1),c=[1,...digits(j,3,4).map(x=>x+1)];
 const old=a.reduce((s,v)=>s+L[v],0);
 const pass=range(4).every(t=>{const w=a.map((v,k)=>(v+(t+1)*c[k])%5);
   const d=w.reduce((s,v)=>s+L[v],0)-old;return d>0||(d===0&&!w.includes(0));});
 if(pass){wins++;if(i||new Set(c).size!==4)throw Error([a,c]);}
}
if(wins!==6)throw Error(wins);
```

Archive routes: the [Schläfli connected tensor barrier](https://github.com/eliottcassidy2000/math/commit/baf35df54ab268cb25d3433fb3c3b1667cb28934) prompted keeping separate components until a move actually links them; the [Borsuk–Ulam saddle-index census](https://github.com/eliottcassidy2000/math/commit/526573892a4da5a7366dbb3a929884142c69ad7b) prompted examining all scalar phases of one form; [Golay centroid bracketing repair](https://github.com/eliottcassidy2000/math/commit/518af4cbf29eaf2064a507aab1476e2b3bfbb07a) prompted retaining the profile of a local repair rather than only its total price.
