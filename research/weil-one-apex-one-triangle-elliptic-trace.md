# The apex makes one triangle count linear in the elliptic trace

Take the asymmetric version of [the two-shore chart](https://github.com/eliottcassidy2000/abstract-structures/blob/5058ea0eaeb029fbcdc1fece4ef15f74d267b99d/abstract-concepts/elliptic-two-shore-triangle-trace-all-odd-primes.md): switch only the rows and keep the matching arcs fixed. Add one apex. Its triangles cancel the quadratic imbalance from the two shores exactly. This improves [the two-count local read](https://github.com/eliottcassidy2000/math/blob/fbb913b5ce134ed24904d864e46c1911c86c30ee/research/gauss-elliptic-two-triangle-counts-no-root.md); it requires no second count, no named sign as decoder side information, and no rational root.

Let q be any odd finite-field order and C_xy=chi(y-x), with zero diagonal. Take two regular tournament shores of order q and a binary sign word s with sum S and m positive entries. Orient the cross arcs with B=diag(s) C + I (positive means left-to-right). The apex beats precisely the positive left vertices, loses to the others and loses to all right vertices. Write T for the number of cyclic directed triangles. Then exactly

    T = L + k m,  L=q(q^2-1)/3,  k=(q+1)/2.

For y^2=f(x) monic cubic with good reduction, assign +1 at the r finite roots to turn chi(f) into s. Recover the trace as a_q=q+r-2(T-L)/k. Over F5 the two twists of y^2=x^3+x+1 (use one nonsquare scalar to obtain the other equation) give T=52 and T=43, hence traces -3 and +3. If the root count should not be side information either, build two copies of the gadget with +1 and -1 at roots respectively. Join them with all inter-copy arcs pointing in one direction. Cross triangles cannot cycle, and the single total T* equals 2L+k(q-a_q). The sizes of these versions are 2q+1 and 4q+2; neither is claimed minimal.

## Cancellation proof

Both C1=0 and C^T1=0. For distinct y,z the quadratic-character product over x sums to -1: the substitution (x-y)/(x-z) for x!=z covers the field except 1, and the square denominator has character 1. For equal columns the sum is q-1. Thus CC^T=qI-J.

The pre-apex signed score vectors on the two shores are 1 and -(C^Ts+1); the squared score norm is q^2-S^2+2q. In a tournament of n vertices the cyclic triangle count is n(n^2-1)/24 minus one eighth of its squared signed score norm, by counting triples with a unique source. Therefore the two-shore triangle count is (2q)((2q)^2-1)/24-(q^2-S^2+2q)/8.

The triangles using the apex and two left vertices count exactly m(q-m)/2: regularity gives equal cut flow in each direction. No right-right apex triangle cycles. For each positive left vertex the mixed apex triangles number k, since its cross-row sum is one and hence exactly k arcs go to the right. Adding m(q-m)/2=(q^2-S^2)/8 cancels the square; the remaining constant is L.

## Native named wall is still lost, even with phase

* [Tagged divisor shores](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-floor-carry-to-tagged-divisor-shores.md) separate cancellation of a uniform nuisance from erasing the local witness: here row regularity isolates the constant and the newly marked apex selects which rows contribute.
* [Circular-run contraction](https://github.com/eliottcassidy2000/abstract-structures/blob/34ec11740affb68b230cc629a5d9a6d294a8be17/abstract-concepts/circular-run-contraction-and-boundary-budget.md) warns that a scalar membership count is not a boundary read. The apex keeps the total, not the rank labels.
* The [named Gilbreath dyadic first-mismatch card](https://github.com/eliottcassidy2000/abstract-structures/blob/1c742eda66fcd91759c2c600b1e818e1452ed1a5/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md) has a concrete actual-prime counterexample to the scalar substitution. Feed in chi_4(p) on five consecutive odd primes: (7,11,13,17,19) and (43,47,53,59,61) both have S=-1, T=46, and start at indices 2 and 12 (zero-based among odd primes), the same mod-five phase. The depth-four XOR of color differences in the prime-color word itself is the endpoint XOR, by (1+X)^4=1+X^4 over F2. It is zero on the first window and one on the second. Equivalently these are different depth-three wall parities on the four corresponding half-gaps. So even the triangle trace plus this rank phase cannot decide a named dyadic read. This is a finite actual-prime obstruction, not a positive or negative result on all of Gilbreath.

## Replay

The following exhausts 10,408 input words at q=3,5,7,11,13 by direct triangle enumeration as well as outdegree counting.

```js
const mod=(x,q)=>((x%q)+q)%q;
function gadget(q,w,brute=false){
  const N=2*q+1, d=Array(N).fill(0);
  const arc=Array.from({length:N},()=>Array(N).fill(false));
  const rs=new Set(Array.from({length:(q-1)/2},(_,i)=>mod((i+1)**2,q)));
  function add(a,b){arc[a][b]=true;d[a]++}
  for(let i=0;i<q;i++)for(let j=i+1;j<q;j++){
    for(const o of [0,q]) if(j-i<=(q-1)/2)add(o+i,o+j);else add(o+j,o+i);
  }
  for(let i=0;i<q;i++)for(let j=0;j<q;j++){
    const s=i===j?1:w[i]*(rs.has(mod(j-i,q))?1:-1);
    if(s===1)add(i,q+j);else add(q+j,i);
  }
  for(let i=0;i<q;i++){
    if(w[i]===1)add(2*q,i);else add(i,2*q);
    add(q+i,2*q);
  }
  const count=N*(N-1)*(N-2)/6-d.reduce((t,z)=>t+z*(z-1)/2,0);
  if(brute){
    let c=0;
    for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)
      c+=+(arc[i][j]&&arc[j][k]&&arc[k][i]||arc[i][k]&&arc[k][j]&&arc[j][i]);
    if(count!==c) throw Error("direct triangle count");
  }
  return count;
}
let all=0;
for(const q of [3,5,7,11,13])for(let x=0;x<1<<q;x++){
  const w=Array.from({length:q},(_,i)=>2*((x>>i)&1)-1),m=w.filter(u=>u===1).length;
  const L=q*(q*q-1)/3, k=(q+1)/2;
  if(gadget(q,w,true)!==L+k*m)throw Error("gadget formula");
  all++;
}
if(all!==10408)throw Error(all);
if(gadget(5,[1,-1,1,1,1],true)!==52||gadget(5,[-1,1,-1,-1,-1],true)!==43)throw Error("twist witness");
```
