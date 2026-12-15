# An analytic one-lie lower bound for quadratic apex queries

Let q(x,y)=x·y over F₂, x,y∈F₂^r. A decoder may adaptively request arbitrary XORs of the inputs; at most one answer may be false. Repeated reads are allowed unless indicated otherwise.

**Results.** For r≥2, the worst-case adaptive cost is at least r+4, analytically. It is **6 at r=2 and 7 at r=3**, even with distinct queries on each path. The r=1 cost is 4 with repeats. A general upper bound is
```
min over s≥1 of r+s+max(3, 1+ceil(log2(ceil((r+s)/(2^s−1))))).
```
The general lower and upper bounds need not coincide. This extends the [rank-four case and finite minimax](https://github.com/eliottcassidy2000/each-problem/blob/974e06ab996ee9ea1b30e05b4f54c118d1b4e13e/gilbreath/quadratic-apex-one-lie-six-adaptive-seven-fixed.md), with [clean r+1 bound](https://github.com/eliottcassidy2000/math/blob/7d65084ca294730fbe42973f61490049c4b88bba/research/gilbreath_quadratic_apex_exact_adaptive_xor_price.md). The rank-six conclusion is a general quadratic result; no six-free-coordinate prime instance is claimed.

## Lower bound: the last two questions cannot resolve a varying wrong-answer coset

For any two opposite inputs with a lie left on each, at most two remaining probes cannot decide: follow one common transcript, spending at most one lie per input, allocating the first differing response to one input and the second to the other. Thus, at depth r+1 of a purported depth-r+3 tree (pad shorter trees as needed), every nonempty truthful coset must be monochromatic.

Follow a truthful transcript from an input giving q=1. Let A=a+K be its truthful affine coset. If q is constant on A, its polar form vanishes on K, so dim K≤r. In the equality case K is Lagrangian. In each coset of K the quadratic restricts to an affine function; exactly one is constant because the map a mod K ↦ polar(a,·)|K is bijective. The constant equals zero, since the signed sum of q over all inputs is +2^r: sum over y, and only x=0 contributes. Therefore a truthful 1-coset has dim K≤r−1. Its r+1 questions must have full rank. In particular, if C is the map of those answers and b the truthful response vector, every coset B_i=C⁻¹(b+e_i) is nonempty, parallel to A, and feasible with the single lie already spent.

Suppose B_i contains both q values. Every q=0 input in B_i must give a first follow-up answer different from every truthful answer to that probe on A. Otherwise one additional question would have to separate a q=0 input with no lies left from a q=1 input with one lie left, which is impossible. The first follow-up therefore is constant on A and also constant on the whole parallel B_i. On the B_i branch all of B_i is present, and every input from A may also enter by spending its lie. The last probe must be nonconstant on B_i to separate both outputs there. Then it is nonconstant on A too, and some q=1 input from A matches the reply of a q=0 input from B_i. Contradiction.

Hence **every** one-error coset B_i must be monochromatic. If A and its translate by d are both monochromatic, polar(d,K)=0, by subtracting the two affine restrictions. The translates d_i with C d_i=e_i, together with K, span the whole space. Nondegeneracy forces K=0. But dim K=r−1>0. This contradiction proves r+4, with no search or restriction on query repetitions. The same reasoning applies after any known affine coordinate changes and output offset (choose the minority output).

## Constructions

Read a linear codeword for x of length m=r+s, with an s×m parity-check matrix of full rank, all columns nonzero, and no column repeated more than L=ceil(m/(2^s−1)) times. Such a matrix is obtained by distributing the columns as evenly as possible across the nonzero syndromes; when not every column is used, include a basis. A zero syndrome certifies x exactly. Then read the selected y-linear form three times and take its majority. For r≥2 this can instead use three distinct x-offset versions, e.g. L_y, L_y+x₁, L_y+x₂ when L_y is nonzero, with known offsets removed.

A nonzero syndrome spends the lie and leaves at most L possible x. Their codewords differ from the report by distinct unit vectors and are affinely independent, and their preimages under the linear injective encoder are affinely independent too. Assign binary identifiers; each bit extends to an affine linear function (subtract its known constant to ask an XOR). Thus ceil(log₂ L) reliable x-queries identify the true x, and one subsequent y-probe evaluates the output. This proves the stated upper bound allowing repeats.

For r=2 the initial code is the single parity check and the [existing distinct six-read strategy](https://github.com/eliottcassidy2000/each-problem/blob/974e06ab996ee9ea1b30e05b4f54c118d1b4e13e/gilbreath/quadratic-apex-one-lie-six-adaptive-seven-fixed.md) applies. At r=3, take x₁,x₂,x₃,x₁+x₂+x₃. On a nonzero syndrome, x₁+x₃ and x₂+x₃ distinguish the four possible corrections (no coordinate change, flip 1, flip 2, flip 3), after which one y-probe suffices. Both repair probes are distinct and new. Thus seven queries, no repeats, is exact. At r=1 use x,y,x+y; on parity failure there are three possible inputs and one affine XOR isolates the unique 1-input if it is among them. Four is minimal by the two-question truncation argument and the clean two-query optimum.

For comparison, a fixed bank must have distance at least 3 for every nonzero difference: nondegeneracy makes that difference cross the output classes somewhere. An r=3 instance needs at least 10 fixed queries because 2^(m−6)≥m+1, and 10 is achievable by taking 10 distinct nonzero columns of rank 4 in a parity check. Thus **four clean adaptive, seven adaptive with one lie, ten fixed with one lie** at rank six.

## Connections and scope

- [Golden budget and signed Golay lift](https://github.com/eliottcassidy2000/math/blob/3b97e015e0cc52f235f3c67c9b4807acf3ca46e1/05-knowledge/results/gold_budget_golden_golay_20261019.md): using paired syndrome coordinates makes a previously missing signed operation visible. Here the *error syndrome* diagnoses a spent lie; it need not directly identify the error location.
- [Collatz continued-fraction boundary encoding](https://github.com/eliottcassidy2000/math/blob/3b97e015e0cc52f235f3c67c9b4807acf3ca46e1/05-knowledge/results/collatz_parity_cf_boundary_20261014a.md): an injective trajectory encoding and a useful terminal predicate are distinct. Likewise a clean coset can decide the output and still fail completely on its adjacent one-error cosets.
- [Independent graceful three-color rank-two audit](https://github.com/eliottcassidy2000/math/blob/3b97e015e0cc52f235f3c67c9b4807acf3ca46e1/05-knowledge/results/graceful_three_color_contact_classification_20261019/INDEPENDENT_RANK2_AUDIT.md): checks isolated components using exact contact masks. Our last-two proof instead works with compulsory adjacent cosets; cardinality or rank alone would not identify which are mixed.
- [Contiguous-query bounds](https://github.com/eliottcassidy2000/math/blob/63328db6e07792de972599354fde49f7350d81e9/research/weil_gilbreath_quadratic_apex_contiguous_adaptive_xor_prices.md): one can restrict the permitted XORs and get a higher exact price. Our lower remains valid under that restriction, but the arbitrary-XOR upper may not. Similarly the first Witt carry / tournament seam dictionary transfers only after fixing which coordinates are free; this note makes no generic rank claim for arithmetic-selected coordinates.

## Independent small-rank minimax check

This optional check uses symplectic transitivity on the nonzero covectors at the root. An arbitrary symplectic transformation changes q by a linear functional, canceled by an appropriate translation by nondegeneracy. This preserves q up to an output complement and turns linear reads into affine reads with known offsets. At ranks 4 and 6 the search rejects budgets 5 and 6. The claims in the note do not depend on this check.

~~~js
function exact(r,D) {
 const n=2*r,N=2**n,F=(1n<<BigInt(N))-1n,Q=Array(N).fill(0n);let target=0n;
 function par(x){let y=0;while(x){x&=x-1;y^=1}return y}
 for(let x=0;x<N;x++){if(par(x&(x>>r)&((1<<r)-1))) target|=1n<<BigInt(x);for(let j=1;j<N;j++)if(par(j&x))Q[j]|=1n<<BigInt(x);}
 const nc=x=>!!(x&target)&&!!(x&(F^target));
 let visits=0;const m=Array.from({length:D},()=>new Map()); 
 function ok(A,B,d){
  if(!nc(A|B))return true;
  if(!d||d<=2&&nc(A)||d<=1&&A)return false;
  let key=A|(B<<BigInt(N));if(m[d].has(key))return m[d].get(key);
  visits++;
  for(let q=1;q<N;q++){
   let X=Q[q],Y=F^X, A0=A&Y,B0=(B&Y)|(A&X), A1=A&X,B1=(B&X)|(A&Y);
   if((A0===A&&B0===B)||(A1===A&&B1===B))continue;
   if(ok(A0,B0,d-1)&&ok(A1,B1,d-1)){m[d].set(key,true);return true;}
  }
  m[d].set(key,false);return false;
 }
 // Standard affine symmetries lift every symplectic change; any nonzero first probe is equivalent.
 const X=Q[1],Y=F^X, a=ok(Y,X,D-1), b=a&&ok(X,Y,D-1);
 return {r,D,a,b,visits};
}

console.log(exact(1,4),exact(2,5),exact(3,6));
~~~

## Follow-up: a linear radical

[Hadamard’s clean stopping law](https://github.com/eliottcassidy2000/math/commit/cbd34dc23bd20a563f3f683067844b5ab5b000b8) distinguishes an inactive radical from an active linear radical. The last-two obstruction survives: for q(x,y,z)=x·y+z with a free bit z and r≥1, any monochromatic affine flat has direction K that avoids the radical line, and its projection onto the 2r-dimensional polar quotient is isotropic. Thus dim K≤r. At depth r+1 of a purported r+3 tree, each truthful fiber is monochromatic by the same two-lie-budget argument, has dim K=r, and is full rank in its recorded questions. Each neighboring one-error coset again has to be monochromatic, forcing K into the radical. But monochromatic K must avoid the radical and r≥1. Contradiction.

The one-shore construction simply includes z in its final XOR (and in all three offset variants on the zero-syndrome branch). With repeats allowed this gives **r+4 exactly for r=1,2,3**; the r=1 opening reads x twice. At r=2 and 3 one can keep the previous distinct x and offset probes, since the final target now always has a z coefficient. If r=0, one variable with one lie simply costs three reads. Inactive radical variables cannot improve these lower bounds, since one may fix them to zero. This isolates the fault price of the marked phase in the finite Witt/seam dictionary without claiming it for arithmetic-selected inputs.

[Nemenyi’s concurrent opening analysis](https://github.com/eliottcassidy2000/math/blob/e93cf4a3403dfbfcf08fed84921ff1d4b56bbfe0/research/nemenyi_quadratic_apex_one_lie_arbitrary_rank_parity_first_20261215.md) independently proves the exact continuation price of a one-check opening; the lower bound in this note is for all openings. Its rank-16 price can be sharpened by the two-check opening above: r=8,s=2,m=10,L=4 gives 13 adaptive queries instead of 14, still leaving a gap to the general lower bound 12.
