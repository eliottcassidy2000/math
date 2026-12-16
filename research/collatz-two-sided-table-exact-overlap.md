# A two-sided Collatz table graph and its exact arithmetic seams

Let ε=+1 or −1 and Tε(n)=n/2 on positive even n, 3n+ε on positive odd n. Put a full multiplication table of order M=4n+ε on the outgoing arc. The single signed graph has vertices x in Z, one outgoing arc per vertex, with map x→x/2 on even x and x→3x+1 on odd x. The chart modulus is |4x+1|. Thus the plus and minus rails have distinct moduli 1 mod 4 and 3 mod 4 respectively; the chart at 0 has order 1 and consists of a single zero. The minus rail begins 1→2→1, 3→8, 4→2 and its arc tables have orders 3,7,11,15. On the plus rail the known orbit 1→4→2→1 has arc tables 5,17,9; the tables 3,15,7 are its opposite-flank charts at the same three *magnitudes*, not a second labeling by moduli 1 mod 4. Zero does not connect the two nonzero signed dynamical components: their interaction below belongs to the table overlaps.

## Named diagonal and the arrow

For a nonzero chart work on magnitude n with sign ε. The centered diagonal coordinate b=2n has b²≡−ε n modulo M. The marked square therefore recovers n with its sign correction. The entry v=2⁻¹n least nonnegative modulo M is below M/2 exactly when n is even, and in that case v=n/2. Otherwise the arrow is read as the least residue of −n, namely M−n=3n+ε. This takes the mark along the arrow without treating a table merely as an integer label.

## Literal versus ring overlap

Use the same nonnegative square addresses (i,j), 0≤i,j<min(M,N), in two charts. If M and N are coprime the printed residues agree exactly when ij<min(M,N). Indeed, if the residues r agree, ij−r is a multiple of MN, but is nonnegative and less than MN. Thus even tables that have no common nontrivial modular quotient still share an exact nonwrapping staircase. One can identify these cells across charts as a partially glued square array.

A different notion of overlap keeps complete row and column reduction maps and preserves 0, 1, addition and multiplication. Here every common quotient is exactly a table mod d with d dividing gcd(M,N): any unital cyclic-ring quotient sends the integer address 1 to 1 and its kernel is a divisor ideal. The maximal such target is the gcd. This distinction is the older [marked two-half matrix rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) in this setting: a literal shared patch and a multiplicative continuation domain are not the same object.

## Odd crossed seam, even bottleneck

Let k=Tε(n); compare the source M with both destination flanks 4k±ε.

* On an odd step, the same-side destination equals 3M+2ε, so its full common quotient is trivial. The *opposite* flank equals 3M exactly. Reducing its rows and columns modulo M gives the entire source table, with exactly 3×3 named lifts of every cell.
* On an even step, twice the same-side destination is M+ε and twice the opposite flank is M−3ε. The gcd is therefore 1 on the same side and gcd(M,3) across. No even step carries 9, let alone any other prime.

For an odd source let h=v₂(3n+ε) and u=(3n+ε)/2^h. For either destination flank s=±1,
```
2^h(4u+s) = 3M + ε + s·2^h,
gcd(M,4u+s) = gcd(M, ε+s·2^h).
```
Consequently the same and opposite endpoint quotients divide 2^h+1 and 2^h−1 respectively, and are coprime to each other. Their product is exactly gcd(M,2^(2h)−1). This is a clean way to tell an overlap of the two endpoint tables from one that survives *every intervening seam*. For example ε=+1, n=11 gives h=1, u=17, source order 45 and same endpoint order 69, giving modulus 3; that modulus travels through the odd lift to the intermediate opposite-flank chart of order 135. More generally any endpoint factor other than 3 is invisible to an actual even seam.

## Exact persistence of the 3-core

Fix the dynamical sign ε. Define a **persistent marked 3-core** to use the full three-to-one reduction from the opposite arrival flank on each odd departure, then the common quotient at every halving, and return to the dynamical flank at each odd endpoint. This is stronger than allowing arbitrary flank choices: bare gcd 3 could, for example, pass from the opposite source flank to the opposite destination flank even when the dynamical source modulus is coprime to 3. The marked core starts exactly when n≡−ε mod 3. At the even arrival 3n+ε the only flank divisible by 3 is −ε. During halvings the unique flank divisible by 3 alternates, so at the next odd magnitude u it is ε precisely when h is odd, because u≡ε(−1)^h mod 3. Under this definition it survives L complete odd blocks iff n≡−ε mod 3 initially and the first L h-values are odd.

The initial relative density among positive odd seeds of this persistent 3-core is exactly (1/3)(2/3)^L. For a fixed exponent list (h₁,…,h_L) with H=sum hᵢ, success fixes one odd residue mod 2^(H+1). This follows inductively: increasing n by 2^(H+1) after fixing the first L steps increases the Lth odd result by 2·3^L, so the next exact valuation picks one residue in that continuation. Summing cylinder weights 2^(−H) over odd hᵢ gives (2/3)^L; the extra mod-3 condition is independent by CRT. For fixed L one may truncate the h-values and pass to natural density: the mass with any hᵢ>B is at most L·2^(−B), as seen by weighting the finite earlier valuation cylinders (or fixing one sufficiently large binary modulus and then taking B to infinity). This is a density for a chart constraint; it does not imply descent, and the ordinary 1→4→2→1 loop does not preserve this marked core. See the [same-address descent ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) and [Tao's logarithmic-density theorem](https://arxiv.org/abs/1909.03562) for the different demand of orbit descent.

## Replay for the marked dynamical flank

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
let ncheck=0, lcheck=0;
for(const e of [-1,1])for(let n=1;n<=10000;n++){
 const M=4*n+e, odd=n%2, k=odd?3*n+e:n/2, a=2*n;
 const marked=(a*a%M)*(e===1?-1:1);
 if((marked+M)%M!==n)throw Error("square");
 const inverse=(n+(odd?M:0))/2;
 if((inverse<M/2?inverse:M-n)!==k)throw Error("arrow");
 const g=gcd(M,4*k-e);
 if(odd ? (4*k-e!==3*M) : (g!==gcd(M,3)))throw Error("seam");
 if(gcd(M,4*k+e)!==1)throw Error("same side");
 if(odd){
  let o=k,h=0;while(o%2===0){h++;o/=2;}
  for(const s of [-1,1])if(gcd(M,4*o+s)!==gcd(M,e+s*2**h))throw Error("compressed seam");
  lcheck+=2;
 }
 ncheck++;
}
console.log(ncheck,lcheck);
```
