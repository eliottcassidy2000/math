# Sharp adversarial-noise budget for dyadic Gilbreath wall offsets

[Cauchy's one-sided tomography](https://github.com/eliottcassidy2000/math/blob/a70834dbf889ddddee72fee9e17a3d754d8da5da/research/cauchy-gilbreath-one-sided-wall-parity-tomography.md) recovers a binary edit supported in the first D normalized half-gaps with D noiseless reads. Allow arbitrary independent physical offset reads, including distinct offsets giving identical stable report functions. How many are needed if reports can be wrong or erased?

Let a be the desired minimum Hamming distance between two reports. Then a=2e+f+1 handles any e errors and f marked erasures. For a fixed bank the exact minimum number of physical readings is:
```
a=1:                        D
D a power of two:           a D
otherwise, with P=2M the next power of two above D
and C the least power of two >= P-D:
   a even:                 a M
   a odd (a>=3):            a M + M - C.
```
In all cases the **first that many consecutive offsets are optimal**, even against arbitrary nonconsecutive multisets. In particular one wrong bit requires 56 readings for D=27, 96 for D=42, and 255 for D=127. These are binary synthetic edit bounds, not estimates of prime gaps or of Gilbreath's integer wall.

## The dyadic pair decomposition

Put t=offset−1; the wall report is the XOR of edit bits p_i with t&i=0. On a full period P this is the evaluation of a squarefree polynomial supported on monomials indexed 0,…,D−1 at the bitwise complement of t. The argument uses the [decreasing monomial representation](https://arxiv.org/abs/1601.06215) but the needed duality is proved below. For D=P the reports are arbitrary and each address must be read a times.

Otherwise set k=D−M. All monomials on the lower log₂M bits occur, while monomials containing the high bit have lower mask <k. Pair the two addresses over lower address i. The word has the form (u_i,u_i+v_i), with u arbitrary and v in V_k, the evaluation space of the first k monomials on the lower cube. With multiplicities x_i,y_i, the exact distance is the minimum of the two quantities
```
min_i (x_i+y_i),
min over nonzero v in V_k of sum_{i:v_i=1} min(x_i,y_i).
```
Indeed when v=0, changing a single u attains the first test. For v≠0, use u to place the unique differing bit of every active pair on its cheaper side, and use neither elsewhere. Every nonzero v has even weight, since k<M excludes the full monomial and every smaller monomial evaluates to an even number of ones.

## Why odd distances cost a vertex cover

The first test alone requires aM reports. For a=2r, take exactly r copies of each address. The second test follows from the even-weight fact.

For a=2r+1≥3, call a pair upgraded if min(x_i,y_i)≥r+1. It costs at least one more report than a. For every weight-two v supported on {i,j}, one of i,j must be upgraded. Conversely, give all pairs a balanced split r,r+1, upgrading both sides on a vertex cover of this weight-two graph. Weight-two constraints then hold, while v of weight four or more costs at least 4r≥2r+1.

The dual of V_k is the evaluation space of monomials indexed j<M−k. In fact the scalar product of the evaluations of monomials i and j is zero unless i OR j=M−1. For i<k and j<M−k the latter is impossible, since j would have to contain the complement M−1−i≥M−k. Dimensions sum to M, proving equality. Accordingly e_i+e_j belongs to V_k iff points i,j agree on every dual monomial. The dual contains exactly the singleton variables in the low log₂C bits and no monomial involving a higher bit. The weight-two graph is a union of C equal cliques: lower addresses agreeing in those low bits. Its minimum vertex cover has M−C vertices. This argument allows *all* nonnegative multiplicities, not just one or two readings per address, as in the related [repeated pair-panel budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d989c79258fad15a8c8b2e1f4e846f764b0b8207/abstract-concepts/gilbreath-repeated-pair-distance-two-mod-four-triangle-optimum.md). Here the graph is an equivalence relation on addresses rather than a cycle constraint on name pairs.

For odd a start with r full periods, then take the first P−C offsets of one more period. Its first M positions raise one member of every pair. The next M−C positions upgrade all but the final C pairs, which occupy distinct low-bit classes regardless of the common complement of the address bits. This is an optimal cover. Even a uses complete periods. Noiseless a=1 uses Cauchy's consecutive Pascal test. One can choose a sufficiently late common dyadic rung so every physical depth really has the stable form.

## Equality structure and a second design budget

[Neményi independently found the same total-budget formula](https://github.com/eliottcassidy2000/math/blob/46e1564cfc545b33a84e39aee3f33339048e806b/research/nemenyi-gilbreath-minimal-noisy-dyadic-offset-bank.md) by classifying the weight-two words of the full-period code. The pair proof above makes a further resource visible: **shared multiplicity** Σ_i min(x_i,y_i), the part of the bank paid on both halves of the address cube.

When C=M (equivalently k<M/2), among all minimum-total banks at distance a≥2 the least possible shared multiplicity is **exactly the same budget at width k and distance a**. For example, at D=42 and a=3 the minimum total is 96 readings, but the shared multiplicity can be just 24, rather than the 32 of a consecutive bank at this distance.

For the lower bound, the pair formula says the min-side multiplicities themselves form a distance-a bank for V_k; sum them by their address residues modulo Q, the next dyadic length at or above k. Conversely fold an optimal V_k bank back into the M lower addresses so no address gets more than floor(a/2). This is feasible: if k=Q then Q≤M/4, so at least four copies share each residue and the needed multiplicity a fits. If k<Q, Q≤M/2 gives at least two copies and the optimal bank asks for at most ceil(a/2) at any residue, which fits even when a=3. Now choose x_i=m_i and y_i=a−m_i for these folded multiplicities. The distance formula holds and total cost is aM, exactly the optimum since C=M.

Also **any cyclic translate of a consecutive optimal bank works**, even at a=1. On the Boolean cube, incrementing the address sends variable X_j to X_j plus the product of all lower variables. Replacing a set bit 2^j of a monomial by lower bits can only decrease the numerical monomial index, even after reducing exponents. Thus address increment preserves each prefix monomial space and its inverse does too. Complementing the address merely interchanges increment and decrement, so translated offset banks have the same distance.

## Replay
Checks the first-bank formula through D=13 and a=9, and enumerates *all* competing weighted banks near the optimum through D=7 and a=4.

```js
function budget(D,d){
 if(d===1)return D;
 const P=2**Math.ceil(Math.log2(D));if(P===D)return D*d;
 const M=P/2,C=2**Math.ceil(Math.log2(P-D));
 return M*d+(d%2?M-C:0);
}
function pc(x){let n=0;for(;x;x&=x-1)n++;return n;}
for(let D=2;D<=13;D++){
 const P=2**Math.ceil(Math.log2(D)), W=[];
 for(let k=1;k<(1<<D);k++){
   let v=0;
   for(let t=0;t<P;t++){
    let q=0;
    for(let i=0;i<D;i++)if(!(i&t)&&((k>>i)&1))q^=1;
    v|=q<<t;
   }W.push(v);
 }
 for(let d=1;d<=9;d++){
  const B=budget(D,d),score=n=>Math.min(...W.map(w=>Math.floor(n/P)*pc(w)+pc(w&((1<<(n%P))-1))));
  if(score(B)!==d||score(B-1)>=d)throw Error([D,d,B]);
 }
 if(D>7)continue;
 for(let d=1;d<=4;d++){
  const B=budget(D,d),w=new Uint8Array(P);
  function possible(i,left){
   if(i===P){if(left)return false;return W.every(v=>{let x=0;for(let j=0;j<P;j++)if((v>>j)&1)x+=w[j];return x>=d;});}
   for(let k=0;k<=left;k++){w[i]=k;if(possible(i+1,left-k))return true;}return false;
  }
  if(possible(0,B-1)||!possible(0,B))throw Error([D,d,"multisets"]);
 }
}

```
