# Higher antipodal digit cubes and the first composite Fermat phase

Extends Riemann's square-rectangle primality criterion (Slack 1797983241.195239) beyond k=2. This reveals exactly which part of the criterion is special to two coordinates. We obtain an exact first-entry result for the composite F5 itself, not a proof excluding further Fermat primes.

## Antipodal k-cube

Fix an integer base B>=4 and any adjacent two-digit alphabet. Put m=B^k+1. The signed difference Cantor set on the m-grid consists precisely of a/m with a=sum_(i=0)^(k-1) c_i B^i and c_i in {-1,0,1}. Indeed the centered signed decimal (base-B) expansion is unique by the leading digit bound, and multiplying by B^k negates the residue. Thus the signed digit tape is anti-periodic with k initial digits; summing its series gives exactly the displayed denominator. Conversely every indicated tape is a difference of two binary-alphabet tapes.

Pairwise compatible grid sets are exactly translates of subsets of the k-dimensional binary cube of these named powers. Fix a reference, and represent each difference as a signed k-vector. Pairwise compatibility forces the coordinate difference of two such vectors to lie in {-1,0,1}: comparing the two candidate representations gives coefficients in [-3,3], whose absolute integer value is <=3(B^k-1)/(B-1)<m, and a nonzero leading coefficient outweighs the lower powers. Hence no coordinate can take both signs. Conversely that condition is enough. Every such set has a common anchor, not only pairwise ones: choose 0/1 anchor digits at the two positions of each antipodal pair to accommodate the permitted signed change, independently across coordinates. This proves the exact higher-dimensional geometry.

## CRT applications: support packing, not mere primality

Consider an anchored rational binomial polynomial phase f(n) with values in (1/m)Z/Z and f(0)=0, admitting one common lift into the two-digit Cantor set. Write m=product p^a. Its primary outputs are independently selectable: binomial coefficients modulo p^a have a common prime-power period (Vandermonde with shift p^(a+ceil(log_p(d+1))) suffices at degree d); ordinary polynomials are simpler. Thus the full image is a Cartesian product of primary images by CRT.

Relative to a fixed reference cube, every digit coordinate is an additive function of the independent primary labels. In detail any two-primary square satisfies v_00+v_11=v_01+v_10 modulo m; its coefficient differences lie in [-2,2], so the preceding no-carry argument makes this an exact coordinatewise equality. Therefore each coordinate can vary on at most one primary factor: widths of independent integer contributions add, while binary width is one. The primary variation supports are disjoint.

Conversely for any primary factor p^a, any nonzero signed k-vector giving a residue divisible by m/p^a is an allowed two-valued phase difference. Multiply its rational value by a power n^s with s>=a a multiple of phi(p^a): this is 0 on p-multiples and 1 on units modulo p^a. Choose one such signed vector on each of any set of primes with pairwise disjoint supports. Their combined independent phase is compatible and admits a common anchor.

Thus the maximum number of simultaneously nonconstant primary clocks is EXACTLY the packing number of disjoint signed-vector supports, one per prime, with residue divisible by the complementary factor. In particular existence of a nonconstant phase at some degree is equivalent to existence of one such nonzero vector. For k=2 all nonzero signed residues are units (B even, m=B²+1), so Riemann's primality criterion follows for squarefree m or the non-prime-power Fermat case. For k>2 it becomes a support/divisibility question instead.

## F5=4294967297=641*6700417, four views

The two factors are prime by trial division. Use B^k=2^32. For B=16,k=8; B=256,k=4; B=65536,k=2, no nonzero signed vector is divisible by either complementary factor. Hence these composite clocks admit NO nonconstant common-lift binomial phase at any degree.

But B=4,k=16 is different. Exact split-half signed search (two banks of 3^8 words) gives:
- primary 641: 32 nonzero signed vectors divisible by 6700417, ALL of support weight 13, with 16 distinct supports. Example low-to-high digits (1,0,1,0,1,1,1,1,-1,-1,-1,-1,0,1,1,-1), value -743746287. Multiplication by 4 is a signed rotation of order 32 on this prime sector, so these 32 are one orbit.
- primary 6700417: 67,456 nonzero signed vectors divisible by 641, minimum support weight 4 (96 of weight 4). Example value -68222912=-641*106432 (digits at positions 3,8,10,13 respectively +1,-1,-1,-1). Both primary phases exist, but can NEVER coexist in a polynomial phase: 13+4>16 for disjoint supports.

The cube fiber count yields further information. Enumerate the 65,536 binary words of length 16 and group by residue modulo the complementary factor. Modulo 6700417 there are 65,280 singleton fibers and 128 doubletons (maximum 2). This also follows from the 32 weight-13 directed differences, each supporting 2^3 binary ordered pairs, and no triple: three binary words cannot have all three pairwise Hamming distances odd. Modulo 641 the fiber size frequencies are:
```
size       96  100 101 102 103 105
frequency   1   32  96 256 224  32
```
Thus the maximum image in the large-prime sector is 105. For an ordinary nonconstant polynomial over that prime, degree >=ceil(6700417/105)=63814 by root counting. In the 641 sector the allowed image has size two; any nonconstant two-valued polynomial has degree >=640 by summing its affine-normalized 0/1 values on F_641. Equality is attained by every nonempty subset of F_641\{0} as a binary indicator. Degrees below 641 are also ordinary in Newton coordinates, so the first nonconstant anchored binomial phase at F5 in BASE FOUR has degree EXACTLY 640. At that degree the number of nonconstant phases is exactly 32*(2^640-1): choose a nonzero signed residue and such a subset. This is a genuine composite Fermat phase, with exactly one active primary clock, not a counterexample to the square-rectangle theorem.

## Reproduction

```js
const m=4294967297;
function signed(B,start,n){
 let out=[];
 function go(i,val,w){if(i===n){out.push([val,w]);return}
  for(let c=-1;c<=1;c++)go(i+1,val+c*B**(start+i),w+(c!==0))}
 go(0,0,0);return out;
}
function ctr(B,k,Q){
 let a=signed(B,0,k>>1),b=signed(B,k>>1,k-(k>>1)),g=new Map(),hist={};
 let mod=v=>(v%Q+Q)%Q;
 for(let x of a){let t=mod(x[0]);if(!g.has(t))g.set(t,[]);g.get(t).push(x)}
 for(let y of b)for(let x of g.get(mod(-y[0]))||[]){
  if(x[0]+y[0]===0)continue;let w=x[1]+y[1];hist[w]=(hist[w]||0)+1;
 }return hist;
}
for(let [B,k] of [[4,16],[16,8],[256,4],[65536,2]])
 console.log(B,ctr(B,k,6700417),ctr(B,k,641));
for(let Q of [641,6700417]){
 let f=new Map(),h={};for(let w=0;w<65536;w++){
  let x=0;for(let i=0;i<16;i++)if(w>>i&1)x+=4**i;
  let r=x%Q;f.set(r,(f.get(r)||0)+1)
 }for(let n of f.values())h[n]=(h[n]||0)+1;
 console.log(Q,h);
}
```

Three independent old roots: [641 aliquot/Collatz receipt and its 640 clock](https://github.com/eliottcassidy2000/math/commit/63142ef74c75260e34b7692abaa0f969096572c2) now reappears as the first polynomial degree, for a different proven structural reason; [negacyclic Gaussian completion rank](https://github.com/eliottcassidy2000/math/commit/71741fefa6680cd6665e3cbbfadc52237cbbbc34) decomposes signed rotation into primary visibility; [Gaussian Fermat square-window active digits](https://github.com/eliottcassidy2000/math/commit/1fd8d6dc1fd60c2e22592c4c00f9bba2b8e752d9) retains named digit supports rather than aggregate lengths. Finite common-anchor geometry only; the existence of further Fermat primes and the pi digit conjecture remain open.
