# Exact interior saturation of the binomial-moment zonotope

**Theorem.** Fix a moment degree r. There are constants C_r, ε_r>0 such that for all sufficiently large b, the following holds uniformly. Retain any A⊆{0,…,b−1} omitting at most ε_r b slots. Let v_i=(binom(i,0),…,binom(i,r)) and let
```
Z = Σ_(i∈A)[0,v_i],          c = (1/2) Σ_(i∈A)v_i.
```
Every integer vector in the contraction c+(1−η)(Z−c), for η≥C_r log(b)/b and η≤1, is the sum of **distinct** v_i with i in A. A constructive proof reserves only O_r(log b) slots before rounding and changes at most that many slots after rounding. All constants may depend strongly on r; this is not a smaller numerical onset for degree eight or nine.

[Shannon's exact frozen octic](gilbreath-four-hole-octic-exact-onset-1048576.md) reserves both signs of the digit switches before fitting. [Fermat's local units](fermat-gilbreath-octic-primitive-local-gadgets-and-explicit-width.md) and [the prior eventual lift](gilbreath-four-hole-octic-eventual-integral-jet-construction.md) give the primitive mechanism. The change here is a single all-degrees theorem for the *moving interior of the exact fractional moment polytope*, with sparse forbidden slots, small corrective support, and no need to choose a tailored slab layout.

## Primitive grades and uniform reservation

For grade k≥1, the coefficients of the two polynomials ∏_(j<k)(W^(2^j)−1) and ∏_(j<k)(W^(3^j)−1) are ±1 at distinct slots; their binomial moments below k vanish and their grade k values are respectively 2^(k(k−1)/2) and 3^(k(k−1)/2). Bézout, using translated disjoint copies and either sign, gives one fixed unit stencil P_k of width L_k for each k≤r. It has no repeated slot and its first surviving binomial moment is 1. Translation by t and dilation by f preserve the lower zeros and make that first value f^k. For j≥k the absolute grade-j response of any such copy wholly on the board is at most C_(r,k,j) f^k b^(j−k). Expand each binomial in the fixed stencil coordinate; only terms with degree ≥k survive and f≤b.

For each k reserve a predetermined radix bank. Let f_k be the largest power of two with f_k L_k≤(b−1)/2. Use dilations 1,2,4,…,f_k, digits of base 2^k, and disjoint copies for both signs. For every dilation below f_k reserve 2^k−1 copies per sign. At the top dilation permit O_r(1) more copies: f_k is a positive r-dependent multiple of b, so this bank pays any integer residual of size ≤C_k b^k, for a fixed C_k. A correction uses ordinary unsigned digits with one sign across the entire grade, so the sum of the activated f^k is exactly the absolute residual. Bounds C_k can be taken inductively *before* placing anything: cumulative rounding alone leaves grade j at O_r(b^j); repairing an earlier grade k then perturbs grade j by at most C_(r,k,j) C_k b^j. This specifies the capacity for every later grade without any circular dependency on the layout.

The bank uses O_r(log b) physical sites. Each stencil has at least b/2 possible translations; a forbidden site forbids at most the stencil's fixed support size in translations. Choose ε_r small compared with the largest unit support. Excluding both the original holes and the previously placed O_r(log b) sites still leaves a translation for every copy. Initialize its negative sites selected and its positive sites unselected.

## Refit without slabs, then round

The contraction assumption supplies initial real weights q_i∈[η/2,1−η/2]. Indeed, mix a representing [0,1]-weight vector with constant 1/2. Freezing the reserved slots to their initial states moves the **normalized** target residual by O_r(log b) in each coordinate. Here normalized columns are φ_j(i)=b^(−j) binom(i,j). Let F be the free slots and
```
G_F = (1/b) Σ_(i∈F) φ(i)φ(i)^T.
```
The complete-board matrix tends to the positive-definite Gram matrix with (j,k) entry 1/(j! k! (j+k+1)), the integral pairing of the monomials x^j/j!. Omitting ε_r b+O_r(log b) uniformly bounded columns keeps the least eigenvalue bounded away from zero, by shrinking ε_r further if necessary. Thus if e is the normalized residual after freezing, adding (1/b) φ(i)^T G_F^(−1)e to each free weight exactly restores the moment target. Each change is O_r(log b/b), so the weights are still in [0,1] once C_r is sufficiently large.

Round the free weights in increasing order by differences of the floors of cumulative mass plus 1/2. The rounded count is exact since the free count target is an integer. The cumulative discrepancy is bounded by 1/2. Summation by parts with the nondecreasing binomial weights gives |R_j|≤binom(b−1,j)/2 at each grade j≥1. Use the reserved bank in increasing grade: it has the required capacity, its lower moments vanish, and a switch only adds its initialized-zero slots and removes its initialized-one slots. Thus the final integer vector is realized without ever paying for a position twice.

This is a genuine distinction from a single modular test or an unrestricted integer lattice combination. It identifies a shrinking interior in which real feasibility already implies an exact distinct-slot selection. It does not certify a particular bounded window if the spare margin, position stock or physical availability of the independent switches has not been proved. In particular frozen virtual signs, real consecutive prime gaps, and a global arithmetic-geometric construction remain different objects.

## Replay of the all-grade primitive construction (Node)
The analytic estimates above establish saturation; this replay checks grade, dilation and translation and no repeated sites for grades 1–4.

```js
function gcd(a,b){return b===0n?[a,1n,0n]:(()=>{const[g,x,y]=gcd(b,a%b);return[g,y,x-a/b*y]})()}
function kernel(k,p){
 let H=[[0n,1n]],s=1n;
 for(let i=0;i<k;i++){H=H.flatMap(([x,e])=>[[x,-e],[x+s,e]]);s*=p;}
 return H;
}
function unit(k){
 let H=kernel(k,2n),I=kernel(k,3n),z=BigInt(k*(k-1)/2);
 let [g,a,b]=gcd(2n**z,3n**z);if(g!==1n)throw Error('not primitive');
 let rows=[],off=0n;
 for(let [K,c] of [[H,a],[I,b]]){
  for(let j=0n;j<(c<0n?-c:c);j++){
   for(let [s,e] of K)rows.push([off+s,c<0n?-e:e]);
   off+=K.at(-1)[0]+1n;
  }
 }
 return rows;
}
function C(n,k){let q=1n;for(let j=0;j<k;j++)q=q*(n-BigInt(j))/BigInt(j+1);return q;}
let sizes=[];
for(let k=1;k<=4;k++){
 let h=unit(k); sizes.push(h.length);
 if(new Set(h.map(v=>v[0])).size!==h.length)throw Error('reuse');
 for(let f of [1n,2n,7n,32n])for(let t of [0n,1n,177n]){
   for(let j=0;j<=k;j++){
    let v=h.reduce((s,[i,e])=>s+e*C(t+f*i,j),0n);
    if(v!==(j===k?f**BigInt(k):0n))throw Error('bad jet');
   }
 }
}
console.log(sizes);
```
