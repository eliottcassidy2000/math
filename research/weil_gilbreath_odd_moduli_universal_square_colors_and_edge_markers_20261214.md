# Odd-modulus colors that survive every fold order are exactly edge defects

This classifies what a fixed residue window forces **independently of every comparison sign**. It complements the genuine [monochromatic-prime-cluster exit markers](https://github.com/eliottcassidy2000/math/blob/921a5fe9e884083b81289596de193ae82ebcce6f/research/hardy_gilbreath_fixed_depth_transitions_from_monochromatic_prime_clusters_20261214.md) and the growing-depth [short-exit count](https://github.com/eliottcassidy2000/math/blob/3e0f634416394022dbafa289e83b42860107d96a/research/gilbreath_marker_count_exceptional_intervals_and_suffix_gcd_20261214.md). The classification allows arbitrary positive integer lifts of the top residues; it does not claim that each sign chamber has a consecutive-prime lift.

Write x_0,…,x_r for top residues modulo an odd modulus m, d_i=x_(i+1)−x_i for the r signed increments, and H for the rth absolute-difference apex on any positive integer lift. Every sign assignment at the elementary folds is feasible with the given top residues: construct strictly positive rows backwards by choosing the prescribed ± increments to obtain the next row, starting each parent row from a sufficiently large positive constant. This gives a strict integer chamber. Scale its top by a large multiple of m and add the desired residue representatives. Strict inequalities persist in this cone and the new top has exactly the desired residues. Thus we can range independently over the symbolic fold signs.

## Exact local and composite classification

1. **Always divisible:** H is zero modulo m for all lifts iff every d_i is zero mod m.
2. **Always the same square modulo a prime power:** for p^a||m let b=min(a,min_i v_p(d_i)). If 2b≥a the square is automatically zero modulo p^a. If 2b<a, H² is constant across all lifts modulo p^a iff, modulo p^(a−b), the increments vanish except at a single *extreme* index (first or last). The square is then the square of that extreme increment.
3. **Composite:** test the prime powers separately. If the common square is a unit modulo m, the outputs lie in a single *global* signed pair {c,−c} iff all prime powers select the same extreme index. If some select the first and the rest the last, the two signs can be chosen independently, giving exactly four residues with the same square.

The term extreme refers to the increment vector, so the top pattern is a constant residue string with at most one exceptional endpoint. For r=1 there is a single increment and the two extreme labels are the same index.

## Proof

At every number of remaining folds there exists a signed linear read whose coefficients are all units modulo a specified odd p. Start from the apex coefficient 1 and expand one row backwards. Independently sign the old nonzero coefficients; the new endpoints are signed copies of the old extreme coefficients and each new interior coefficient is a difference of two neighboring signed coefficients. Choose the signs from left to right, avoiding the at most one choice that makes the next difference zero modulo p. This proves the all-unit claim by induction.

Now hold every lower comparison choice fixed at such an all-unit read on the first row and vary the independent first-row signs. If H=0 on every lift mod p^a, changing one sign gives 2 times a unit times d_i, hence d_i=0 mod p^a. This proves part 1 by CRT.

First suppose b=0, so at least one increment is nonzero modulo p. If two are nonzero, look at the four choices of their signs. The mixed finite difference of the square of the linear read is 8 times the product of the two marked terms, nonzero modulo p. So the square is not constant. If the unique nonzero first-row increment is interior, fix the first-row signs; the next signed-difference row has two adjacent nonzero entries. Vary their new signs and apply the very same all-unit mixed difference test to the remaining folds. Therefore the unique nonzero increment must be extreme.

The common square is now a unit. Modulo p^a there are exactly two roots ±c (factor the difference of squares; at most one of the two factors is divisible by p). For any other first-row term, switching its sign does not affect the nonzero root modulo p, so a fixed-square hypothesis forces the same root mod p^a, not its opposite. Our all-unit read then forces that increment to vanish mod p^a. Conversely an extreme defect propagates along one edge, picks up only a sign, and gives a constant square. For b>0, the signed linear reads are divisible by p^b, so divide and apply the unit case at precision p^(a−2b). This yields exactly the modulus p^(a−b) for the original increments. At 2 the mixed difference argument does not apply, which is consistent with the usual sign-blind Rule 90 parity layer.

For part 3, when all nonzero components use the same extreme, the one physical chain supplies the same signed multiplier at each prime. When components use opposite extremes and r≥2, changing the first comparison at one extreme flips only the components carried there. The two effects are independent. An actual residue example is the four consecutive primes 503,509,521,523, with half-gaps (3,6,1) and increments (3,−5). Modulo 15 the mod-5 defect is left and the mod-3 defect right. The possible apex residues are 2,7,8,13, all square to 4, but they are not a single signed pair. This is an actual CRT distinction between an odd prime or prime power and an odd composite, not just two names for one color.

Thus monochromatic-prime exits provide exactly the unit-square sign-free shapes locally at each odd prime. They supply real distributional markers only when the required shape actually occurs among consecutive primes. They do not bound all gaps between such markers or the longest odd-divisibility run. Compare the [signed CRT meeting for the two Collatz tables](https://github.com/eliottcassidy2000/math/blob/4b298e647b79ce1acd0e408ebb9047b868904e8d/research/signed_affine_collatz_multifactor_crt_centralizer_20261214.md) and [our growing-wheel separation](https://github.com/eliottcassidy2000/math/blob/683219055a64f6ce553fade1c400b5b4d862eb81/research/weil_gilbreath_growing_wheel_cramer_gap_countermodel_20261214.md) for separate reasons why a common sign or common modulus matters.

## Replay

The verifier checks 19,010 residue increment vectors across moduli 3,5,9,15,27,45 and exhausts all symbolic signs on each. It also verifies the four CRT outcomes above.

```js
const mod=(x,m)=>(x%m+m)%m;
function all(d,m){
 if(d.length===0)throw Error("depth");
 const values=new Set();
 function f(a){
  for(let bits=0;bits<(1<<a.length);bits++){
   const z=a.map((v,i)=>mod(((bits>>i)&1)?v:-v,m));
   if(z.length===1)values.add(z[0]);else f(z.slice(1).map((v,i)=>mod(v-z[i],m)));
  }
 }
 f(d);return values;
}
function powers(m){
 const r=[];
 for(let p=3;p<=m;p+=2)if(m%p===0){
  let a=0;while(m%p===0){m/=p;a++;}r.push([p,a]);
 }return r;
}
function criterion(d,m){
 for(const [p,a] of powers(m)){
  let b=0;
  while(b<a&&d.every(x=>x%(p**(b+1))===0))b++;
  if(2*b>=a)continue;
  const J=d.map((v,i)=>i).filter(i=>d[i]%(p**(a-b))!==0);
  if(J.length!==1||(J[0]!==0&&J[0]!==d.length-1))return false;
 }
 return true;
}
function audit(){
 let n=0;
 for(const [m,len,N] of [[3,4,81],[5,4,625],[9,4,6561],[15,4,3000],[27,4,3500],[45,3,5000],[3,5,243]]){
  for(let s=0;s<N;s++){
   let z=N===m**len?s:(s*15485863+59)%(m**len);const d=[];
   for(let i=0;i<len;i++){d.push(z%m);z=Math.floor(z/m);}
   const A=all(d,m),C=new Set([...A].map(x=>x*x%m));
   if((C.size===1)!==criterion(d,m))throw Error([m,d,[...A]]);
   if((A.size===1&&A.has(0))!==d.every(x=>x===0))throw Error("zero case");
   n++;
  }
 }
 return n;
}

if(audit()!==19010||String([...all([3,-5],15)].sort((x,y)=>x-y))!=="2,7,8,13")throw Error("replay");
const actual=[];for(let i=503;i<=523;i++)if(Array.from({length:Math.floor(Math.sqrt(i))-1},(_,j)=>j+2).every(q=>i%q!==0))actual.push(i);
if(String(actual)!=="503,509,521,523")throw Error("consecutiveness");
```
