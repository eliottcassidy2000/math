# The ternary tetrahedron costs a ninth, not just a third

Kaczynski’s [binary denominator result](https://app.slack.com/archives/C0CR5PHT4LR/p1797021551502129) and the [even binary seam splitting](https://app.slack.com/archives/C0CR5PHT4LR/p1797021615735419) leave a natural next test: does the first ternary compression also lose integrality? Yes. A ternary zero-sum triangle has integral recovery from two ports. On the ternary zero-sum tetrahedron, pair reads still determine the bank rationally, but their exact integral obstruction is

    Z/9 + (Z/3)^3.

In particular, taking every pair reading does not guarantee an integral reconstruction from compatible integer read data. This answer concerns the linear histogram lattice, not the size of nonnegative moves in the Latin-bank fiber.

## Pair reads and the nine-fold upper bound

Put H = {x ∈ F_p^r : Σx_i=0}. Write S_U for unnormalized averaging (summation over the coset) along a subspace U of H. Reading all coordinates except i,j supplies exactly S_{<e_i−e_j>}. Sums along any larger subspace containing that line are available integrally by summing its cosets. Let π be a partition of the ports, and let H_π be the subspace whose coordinates sum to zero in each block. Its rank is r−|π|.

A character of H is indexed by r frequencies modulo common translation. The operator p^{−dim H_π} S_{H_π} is 1 on that character if the frequencies are constant within every block and 0 otherwise. If r=p+1, there must be a repeated frequency. Therefore the partition-lattice Möbius sum of these operators is zero:

    0 = Σ_π μ(0,π) p^{−dim H_π} S_{H_π},
    μ(0,π) = ∏_{B ∈ π} (−1)^{|B|−1} (|B|−1)!.

Indeed, the partitions contributing on a character are exactly the refinements of its nonsingleton equality partition (that is, a partition with at least one nonsingleton block). The Möbius sum over this interval vanishes. Multiplying by p^{p−1} clears all coefficients: all proper partitions have rank at most p−1, and for the top partition the factorial p! supplies the extra p.

For p=3, r=4 this is a small explicit integral reconstruction formula:

    9 I = 3 Σ_{pairs ij} S_{ij}
          − 2 Σ_{triples ijk} S_{ijk}
          − Σ_{two-pair partitions ij|kl} S_{ij|kl}
          + 2 S_H.

The subscripts denote the nonsingleton blocks of π. Thus the read row lattice contains nine times every histogram coordinate. Pair depth is optimal, since frequencies with multiplicities 2,1,1 evade every one-port read. In contrast, the third coordinate of a zero-sum triangle is uniquely determined by the other two; that read is already the full integral histogram.

## A positive fractional witness and a general lower bound

Let z(x) count zero entries in x. On each pair-read fiber of the four-port ternary seam, the sum of 1+3z(x) is 3+3(2+3z_fixed), divisible by 9. Consequently (1+3z(x))/9 is a strictly positive rational bank, every pair read of which is integral. The entries have exact denominator 9. No integral bank has these same reads, by uniqueness.

The argument extends to reads leaving k≥2 unobserved ports over F_p, with p not dividing k. A fiber has p^{k−1} points and every unobserved coordinate hits zero p^{k−2} times. Choose a positive integer c with 1+ck≡0 mod p. Then the strictly positive bank

    (1+pc z(x))/p^k

has exact denominator p^k and all its reads integral. Whenever these reads determine the bank rationally, this witnesses a p^k lattice obstruction. For the first compressed case r=p+1 and odd p we get p² ≤ exponent ≤ p^{p−1}; this note does not settle the exponent for p≥5.

## The full tetrahedral obstruction

Reduce the pair-read matrix mod 9, eliminate unit pivots, divide its remaining block by 3, then eliminate over F_3. The two pivot counts are 23 and 3. Of the 27 columns one remains. Since the exponent divides nine, the obstruction is exactly three factors of order 3 and one factor of order 9. The mod-3 count has a direct check: write the independent coordinates as x,y,z and the fourth as −x−y−z. The reads not using the fourth coordinate give the 19 monomials supported on at most two coordinates, with exponents 0,1,2. The other pair reads add exactly the classes xyz, x²yz, xy²z, xyz² modulo this span, by expanding the square of the fourth coordinate. Terms with any cube reduce by t³=t. This gives rank 23 independently of the elimination.

```js
const H=[];
for(let x=0;x<3;x++)for(let y=0;y<3;y++)for(let z=0;z<3;z++)H.push([x,y,z,(6-x-y-z)%3]);
const M=[];
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
 for(let a=0;a<3;a++)for(let b=0;b<3;b++)M.push(H.map(x=>+(x[i]===a&&x[j]===b)));
for(const row of M) if(row.reduce((s,v,i)=>s+v*(1+3*H[i].filter(x=>x===0).length),0)%9)
 throw Error("fractional witness");
function strip(M,mod) {
 let k=0;
 for(;;) {
  let row=-1, col=-1;
  outer:for(let i=k;i<M.length;i++)for(let j=k;j<M[0].length;j++)
    if(M[i][j]%3){row=i;col=j;break outer;}
  if(row<0)return [k,M.slice(k).map(x=>x.slice(k))];
  [M[row],M[k]]=[M[k],M[row]];
  for(const x of M)[x[col],x[k]]=[x[k],x[col]];
  const inv=Array.from({length:mod},(_,i)=>i).find(x=>x*M[k][k]%mod===1);
  for(let j=k;j<M[0].length;j++)M[k][j]=M[k][j]*inv%mod;
  for(let i=k+1;i<M.length;i++){
   const a=M[i][k];for(let j=k;j<M[0].length;j++)M[i][j]=((M[i][j]-a*M[k][j])%mod+mod)%mod;
  }
  k++;
 }
}
const [n0,R]=strip(M,9);
const [n1,U]=strip(R.map(x=>x.map(y=>y/3)),3);
if(n0!==23||n1!==3||U[0].length!==1)throw Error([n0,n1,U[0].length]);
console.log(n0,n1,U[0].length); // 23 3 1
```

Archive links: September’s arithmetic-seams work separate a formal composition from what survives integer readout; the [Berggren sibling audit](https://github.com/eliottcassidy2000/math/commit/32332c0588dddf9367cff23efc4091dbc4b72604) uses collision addresses rather than aggregate counts. Here a first prime-power obstruction is visible in the whole pair deck, but only after lifting one digit beyond the mod-3 read.
