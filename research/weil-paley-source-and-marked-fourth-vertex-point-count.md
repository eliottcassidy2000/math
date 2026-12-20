# A Paley triangle gives the first bit, and one marked edge gives the next

Let q≡3 mod 4 be an odd prime power. Use the quadratic character χ on F_q and orient u→v when χ(u−v)=1. For an unordered triple A={a,b,c} of distinct vertices put E_A:y²=(x−a)(x−b)(x−c). Let M(A) count the vertices that beat all three roots.

**Claim.** The exact point count is #E_A(F_q)=8M(A)+4 for a cyclic triple and 8M(A)+8 for a transitive triple. For a transitive triple let a be its source, choose either order of b,c, and choose the square h satisfying h²=(a−b)(a−c). Of the two roots h exactly one is square since χ(−1)=−1. Then 16 divides #E_A(F_q) if and only if the single edge a+h→b is present. In particular this edge reads the parity of M(A), which need not be determined by the three original edges.

## Proof

The two exact point-count identities are the common-neighbor specialization of [Fermat's marked K₄ dictionary](https://github.com/eliottcassidy2000/math/blob/3577ae1a1364037240a197178e0843b84de74acc/research/fermat-paley-marked-k4-elliptic-frobenius.md) (same neighborhoods, opposite edge convention). [Lagrange's even-cut work](https://github.com/eliottcassidy2000/math/blob/3577ae1a1364037240a197178e0843b84de74acc/05-knowledge/results/lagrange_paley_all_even_cut_point_count_mod8_mod16_20261212.md) uses the same triple identity in opposite orientation for the hyperelliptic fourth residue bit. The additions here are the explicit one-edge read at the field-labeled fourth vertex and its census.

Expand the product of the three (1+χ(x−a_i)) and sum outside A. The constant is q−3. The sum of the linear terms is zero by χ(−u)=−χ(u). For each pair the complete quadratic-character sum is −1 (count the solutions of y²=(x−a)(x−b) by completing the square), and one subtracts its value at the third root. These three subtracted values add to −3 in the cyclic case and +1 in the transitive case: a root with one outgoing edge gives −1, while a source or sink gives +1. The cubic term sums to #E_A−q−1. This proves the point-count identities without doubling formulas.

For the one-edge read, use [Bekker–Zarhin's square criterion and explicit halves](https://arxiv.org/abs/1702.02255): a split cubic point with x-coordinate x is in 2E precisely when all three x−a_i are squares (zero allowed). The unique nonzero element of E[2] in 2E is (a,0); it corresponds to the unique source. Thus the 2-primary group is C_(2^k) × C_2 with k≥2. It has order divisible by 16 iff some point of order four is itself a double. All points of order four halve (a,0); their two possible x-coordinates are a±h. Only a+h can be a double because x−a must be a square. At x=a+h the other two differences are nonzero and have equal character (their product times h is a square); so checking either edge is sufficient. The test uses field labels to name the fourth vertex, not just an unmarked isomorphism class.

## Exact census

Translate the source to zero and scale by the square a−b, giving roots (0,−1,−t²), with t the square square-root of (a−c)/(a−b). The marked edge becomes χ(1+t)=1. In any such field, the number of t with χ(t)=χ(1+t)=1 is (q−3)/4: expand (1+χ(t))(1+χ(1+t)) and account for t=0,−1. Remove t=1 when χ(2)=1 to avoid repeated roots. The number of unordered triples for which 16 divides the point count is therefore
```
q(q−1)/4 · ((q−3)/4 − 1[χ(2)=1]).
```
There are q choices for the source, (q−1)/2 ways to pick the first other root, and two orders per unordered triple. The one-edge criterion is independent of that order.

At q=11, the ordered triples (0,−1,−9) and (0,−1,−25) have identical directed edge marks, with point counts 16 and 8. Thus even equally oriented labeled triples need the placement of the extra vertex if the underlying field addresses are hidden. The even-extension signed lag census and the level-two Fricke quotient count concern different observables. This is exact local point counting on split cubics, not an implication for rational rank or a verification of the linked rank paper.

## Replay

Direct character-sum counts check all 68,501 unordered triples for primes q≡3 mod 4 below 60 and all 19,618 normalized transitive parameters for primes below 1,000.
```js
console.log((function(){
let checked=0,cases=0,first;
for(let p=3;p<1000;p+=4){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const sq=Array(p).fill(-1);sq[0]=0;
 for(let x=1;x<p;x++)sq[x*x%p]=1;
 const c=x=>sq[(x%p+p)%p],E=(a,b,d)=>1+Array.from({length:p},(_,x)=>1+c(x-a)*c(x-b)*c(x-d)).reduce((u,v)=>u+v);
 let hit=0;
 for(let t=2;t<p;t++)if(c(t)===1){
  const n=E(0,-1,-t*t),m=Array.from({length:p},(_,x)=>x).filter(x=>c(x)===1&&c(x+1)===1&&c(x+t*t)===1).length;
  if(n!==8*(m+1)||(n%16===0)!==(c(t+1)===1))throw Error([p,t,n,m]);
  if(n%16===0)hit++;
  checked++;
 }
 if(hit!==(p-3)/4-Number(p%8===7))throw Error([p,hit]);
 if(!first&&hit)for(let t=2;t<p;t++)if(c(t)===1){const a=E(0,-1,-t*t);if(a%16)continue;for(let u=2;u<p;u++)if(c(u)===1&&c(u*u-1)===c(t*t-1)){const b=E(0,-1,-u*u);if(b%16){first=[p,t,u,a,b];break;}}if(first)break;}
 if(p<60)for(let a=0;a<p;a++)for(let b=a+1;b<p;b++)for(let d=b+1;d<p;d++){
   let cyclic=c(a-b)===c(b-d)&&c(b-d)===c(d-a);
   let m=Array.from({length:p},(_,x)=>x).filter(x=>c(x-a)===1&&c(x-b)===1&&c(x-d)===1).length;
   if(E(a,b,d)!==8*m+(cyclic?4:8))throw Error([p,a,b,d]);
   cases++;
 }
}
return {checked,cases,first};
})());
```
