# Balanced two-packet steers retain dimension with growing terminal precision

2026-12-16. The [fixed-board terminal-mark theorem](https://github.com/eliottcassidy2000/math/blob/8cde75fe448f0a91683ab6a0f070be7d88da9846/research/heraclitus_collatz_low_cost_dimension_survives_periodic_terminal_marks.md) steers any pair of residues in exact time 2(M−1) with delays 1 and 2. The new aim is to pay for **growing** modulus and mark depth, still following one coherent offline path. Take a board ℤ/M with gcd(M,6)=1. For the minus magnitude inverse let F_a(x)=(2^a x+1)/3. The same steering works for the other sign.

## Uniform polylogarithmic exact time at equal cost

Use just the two paired words 12 and 21. Both have two packets and cost three. Their forward maps are (8x+7)/9 and (8x+5)/9. Let ρ=8/9 as a unit on the board, β=cos(π/18), D=1+ceil(log₉ M), and R=ceil(log(2M)/(−log β)). After **exactly DR pairs**, every initial residue can reach every final residue. It costs exactly 3DR shortcuts. The same is true at any larger prescribed even number of packets by prepending a fixed paired word, and at odd packet counts by prepending F₁ and then taking the even steer. Thus the overhead in packets and cost is O((log M)²). There is no assumption that the two one-packet maps can be chosen before the next ternary digit is shown.

Proof: choose the pair at each step by a fair independent bit on the **finite residue board**. At nonzero frequency ξ the magnitude of the length-L Fourier coefficient is the product of |cos(πr_j/M)|, j=0,…,L−1, where r_j is the centered integer representative of (2/9)ρ^j ξ. In any D consecutive factors some |r_j|≥M/18. Otherwise the relation 9r_(j+1)−8r_j≡0 mod M has absolute value <17M/18, hence is an integer equality. Over D consecutive representatives this forces the first representative divisible by 9^(D−1)≥M, impossible for a nonzero frequency under unit multiplication. So in each block a factor is at most β, and all nonzero Fourier coefficients after DR pairs have magnitude ≤1/(2M). Fourier inversion gives probability at least 1/(2M) at every endpoint, in particular an exact word. The technique is the elementary rational-multiplier version of the affine-walk Fourier product of [Chung, Diaconis and Graham](https://fanchung.ucsd.edu/mypaps/fanpap/88walks.pdf); the result here is support and exact equal-cost steering, not an optimal mixing-time assertion.

A finite support replay finds exact paired horizons as follows. Every start translates the same support by ρ^L x, so checking full support from zero suffices and also proves the lower bounds in this paired-word sector.

| Board M | 7 | 11 | 19 | 41 | 121 | 209 | 361 | 641 | 14801 | 26281 | 410881 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Least pairs | 3 | 4 | 5 | 7 | 10 | 9 | 11 | 18 | 18 | 40 | 25 |

In particular 41·641 takes 40 pairs even though the individual boards take 7 and 18. Same pair order and same product clock are stronger than two separate residue reachability reports. This is a finite full-support comparison, not a claim that 80 packets is optimal among all 1/2 words.

```js
function inv(a,m){
 let b=1,c=0,l=m;
 while(l){const q=Math.floor(a/l);[a,l]=[l,a-q*l];[b,c]=[c,b-q*c];}
 return (b%m+m)%m;
}
function pairs(M){
 const i=inv(9,M),a=8*i%M,b=5*i%M,c=7*i%M;
 let S=new Uint8Array(M);S[0]=1;
 for(let j=1;;j++){
   const T=new Uint8Array(M);let count=0;
   for(let x=0;x<M;x++)if(S[x]){
     const u=(a*x+b)%M,v=(a*x+c)%M;
     if(!T[u]){T[u]=1;count++;} if(!T[v]){T[v]=1;count++;}
   }
   if(count===M)return j;
   S=T;
 }
}
if([7,11,19,41,121,209,361,641,14801,26281,410881].map(pairs).join()
 !=="3,4,5,7,10,9,11,18,18,40,25")throw Error("support");
```

## Exact clock times with increasing precision

Fix any coherent prime-to-6 residue address for the start (an element of the product of ℤ_p over p≥5), any initial ternary unit ball, and a steady cost bound α>1. At packet time t_j=j² prescribe an arbitrary residue modulo M_j, gcd(M_j,6)=1, and an arbitrary ternary unit ball of depth b_j. Assume
    
    (log(2M_j))²=o(j) and b_j=o(j).
    
For all sufficiently large j, these marks can be required on one infinite offline path **without decreasing the steady Hausdorff or packing dimension F(α)**. The moduli need not be nested, and the digits of the ternary root are selected along with the path. A finite prefix sets the initial unit ball and steers to the first sufficiently late prescribed residue. Additional early marks are not claimed unless their short intervening deadlines are feasible.

To prove this, fix a cheap palette of B_h(s) disjoint depth-h cylinders at cost ≤sh with 1<s<α, and keep h fixed initially. For the interval [t_j,t_(j+1)], start with a b_j-packet guard for the prescribed unit cylinder and then repeat independently chosen palette words of length h. Reserve exactly D_(j+1) packets for the new paired-word steer (with harmless even/odd padding as necessary); this is O(log²(2M_(j+1))). Fill the leftover fewer than h slots with delay one before steering. Compute that segment's whole finite phase from the fixed prime-to-6 start address and its actual earlier words. The next ternary guard fixes the same landing in the 3-adic coordinate, where the current steer does not constrain its endpoint. For sufficiently large j the guard and steering use o(j) slots out of 2j+1. Guard cost is at most 4b_j, and steering cost is at most twice its slot count, so the total per interval is ≤s(t_(j+1)−t_j)+o(j). All costs inside an uncompleted interval are O(j)=o(t_j), so the steady cost bound covers those times as well.

At each stage the palette choices still give disjoint cylinders because differing choices first differ in one cheap depth-h cylinder, and guard and all earlier words are injective affine maps. The number of branch positions of complete length h through time t_j is t_j/h−o(t_j). The uniform measure on these choices gives dimension log B_h(s)/(h log 3); between consecutive t_j the scale distortion is o(t_j), so the lower bound holds at all radii, not merely the marked depths. Let h grow and s tend upward to α. The [unmarked steady packing spectrum](https://github.com/eliottcassidy2000/math/blob/6607b39e859e941fd77746470f4f97d322bdb385/research/collatz-negative-root-packing-spectrum-category-and-haar-zero-one.md) gives the matching upper bound by containment. This covers, for example, powers of 41 and 641 of exponent o(√j) at the j-th mark, simultaneously.

The [same-page 41/641 lift split](https://github.com/eliottcassidy2000/math/blob/1525d14f1dfc56ddce03682f5e9e03ace6c48152/research/collatz-88-rival-shared-41-641-page-and-lift-split.md) remains an obstruction when the **word** must stay fixed; the new result freely chooses the appended word and does not produce that integer join. Similarly a wheel-safe synthetic prefix is not a proof about actual consecutive-prime differences. This does not decide the critical cost at the fixed root −2.
