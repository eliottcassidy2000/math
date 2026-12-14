# An integral Eisenstein diagnostic has an exact mixed-clock read budget

The [period-three diagnostic over F4](https://github.com/eliottcassidy2000/math/blob/ad6a2e4657c8a9018da259815e1c6b1ed7a3c580/research/gilbreath_all_precision_optimal_adaptive_sign_reads_period_three_diagnostics_20261214.md) is the reduction of an **integral** pair. This pair works without changing any of its source coefficients across odd, even, split or ramified clocks. It prices adaptive reads even where the [carry criterion](https://github.com/eliottcassidy2000/math/blob/5592085fef66f74c498ba4f6e7018df78adc7cc2/research/gilbreath_pascal_bridge_exact_carry_budget_and_primewise_gluing_20261214.md) for valuation-stable bridges fails. The tasks differ: here two extra outputs are requested.

## Integral source pair

In the free rank-two ring A=Z[ζ] with ζ²+ζ+1=0, place ζ^i at source index i. Its two integer coordinate tapes are the repetition of the pairs (1,0), (0,1), (−1,−1). At a flat gate (a,j) the sourced suffix is
```
     ζ^j (1+ζ)^(N−a).
```
Both ζ and 1+ζ=−ζ² are integral units, so this vector is primitive at every prime. Equivalently multiplication by 1+ζ in the basis (1,ζ) has matrix [[1,−1],[1,0]] and determinant 1. No choice of eigenline occurs, and this remains a unit over the ramified reduction at 3. If each unknown gate weight is 1−M m_g, then for every prime dividing M the signed/weighted suffix after reduction at that place is the same flat unit, for every possible board. For modulus Q the claim below assumes every prime divisor of Q divides M. The actual sign model is M=2 and m_g∈{0,1}; at odd places the marks are different local weights, not actual prime-gap signs.

## One simultaneous sweep, exact per-gate cost

Let all requested sources be multiples of a positive integer S, including the two diagnostics scaled by S. Put R=Q/gcd(Q,S). Let P_g be the weighted integer prefix at g, not including g's own weight. The exact necessary and sufficient residue of m_g at this board is
```
           m_g mod H_g,     H_g = Q / gcd(Q,S M P_g).
```
Here “necessary” can mean one whole-mark read whenever H_g>1, or exactly the low prime-power digits below when the coordinates of m_g are independently queryable. It is not a lower bound for arbitrary linear combinations of gates.

**Upper bound.** Sweep from the apex towards the sources, propagating prefixes modulo R. Before reading m_g its prefix is available. Replacing m_g by any value with the same residue mod H_g changes the outgoing prefix by a multiple of R, as H_g=R/gcd(R,M P_g). Hence the sweep uses only those residues and returns the complete weighted output for all requested source vectors. Prime-wise propagation and CRT agree with a single sweep mod R.

**Lower bound.** Changing just m_g by Δ changes the two diagnostic outputs jointly by −S M P_g Δ times the normalized integral suffix with the gate excluded. At each prime dividing Q that suffix has at least one unit coordinate. So the diagnostics are unchanged mod Q **exactly** when H_g divides Δ. In a model allowing all mark residues mod Q, a whole-mark query is compulsory iff H_g>1, and the same conclusion for Boolean marks follows already from Δ=1. Thus the joint gate set is exactly the union of the compulsory sets at the individual primes, with no extra read to glue the local outputs. This proves optimality at each board, rather than an average over boards.

For a finer query model, write Q=∏p^b and let the input digits of the CRT components m_g mod p^b vary independently. At g, the necessary digits are precisely the lowest max(0,b−v_p(S M P_g)) digits in each component. If an algorithm skips one of them, change just that digit while holding every other digit fixed; the diagnostic at p changes. The root-to-source sweep realizes this exact summed digit count on every board. The prime-digit claim assumes full independent CRT residues and is not asserted for the Boolean-restricted model.

For M=180 and Q=2^4·3^3·5² with S=1, the exact requested mark at a gate is mod 60/gcd(60,P_g). On the included depth-11 test board the local gate counts are 50, 42 and 48, whereas the joint count is **64 of 66**, not their sum. Below the stable bridge threshold the algorithm remains valid: it uses the computed pinned prefix, never a flat valuation proxy. When every root-to-gate span (including the apex in the bank) is stable, one can precompute the read sets from flat prefix valuations instead.

## Structural scope

This implements one rank-two integral carrier with compatible reductions and a common visibility witness, not Frobenius descent for an absolute shtuka. It is a diagnostic theorem for an augmented weighted model, not a claim that consecutive-prime signs can realize the CRT inputs. For the original scalar, mixed interactions may still dominate: see the [all-order valuation-path oracle](https://github.com/eliottcassidy2000/math/blob/51a459b2d0b8e84044f789ba3e3175e8ba0197e8/research/ramanujan_gilbreath_all_order_valuation_path_certificate_oracle.md). The original 2-adic gate budgets can have independent [Steinhaus holes](https://github.com/eliottcassidy2000/math/blob/0ffc30452cf0539cdedca0c37efe140a7aae4b73/research/gilbreath_mod16_diagnostic_read_budget_independent_steinhaus_holes_20261214.md); the present result does not import those distributions to odd primes.

## Replay

560 deterministic boards, 22,800 single-mark changes, 12,870 individual prime-digit changes, and a joint-versus-local gate count check.

```js
const G=(a,b)=>b?G(b,a%b):a;
const mod=(x,q)=>(x%q+q)%q;
const w=[[1,0],[0,1],[-1,-1]];
function run(D,Q,S,M,marks,adapt){
 const R=Q/G(Q,S),T=R/G(R,M),rd=[];
 let c=[1%R];
 for(let a=0;a<D;a++){
  const u=Array(a+2).fill(0);
  for(let j=0;j<=a;j++){
   const g=a*(a+1)/2+j,H=T/G(T,c[j]);rd.push(H);
   const m=adapt?marks[g]%H:marks[g],z=mod(c[j]*mod(1-M*m,R),R);
   u[j]+=z;u[j+1]+=z;
  }
  c=u.map(x=>mod(x,R));
 }
 return {rd,c,out:[0,1].map(k=>mod(c.reduce((z,x,i)=>z+x*w[i%3][k],0)*S,Q))};
}
let all=0,flip=0,dig=0,seed=7711;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
for(const [Q,S,M,p,b] of [
 [16,2,2,2,4],[128,1,8,2,7],[2187,3,9,3,7],[729,1,3,3,6],
 [3125,5,5,5,5],[2401,1,7,7,4],[10800,1,180,0,0],[10800,6,30,0,0]
])for(let x=0;x<70;x++){
 const N=2+x%13,K=N*(N+1)/2,m=Array.from({length:K},()=>rnd(Q));
 const t=run(N,Q,S,M,m,false),a=run(N,Q,S,M,m,true);
 if(String(t.c)!==String(a.c)||String(t.rd)!==String(a.rd))throw Error("adaptive sweep");
 if(p===0&&Q===10800&&S===1&&x===9){
  const sep=[16,27,25].map(q=>run(N,q,S,M,m,true).rd.map(z=>z>1));
  if(t.rd.some((z,i)=>(z>1)!==sep.some(c=>c[i])))throw Error("joint query count");
  console.log({depth:N,prefixes:K,local:sep.map(c=>c.filter(Boolean).length),joint:t.rd.filter(z=>z>1).length});
 }
 for(let j=0;j<K;j++){
  const old=m[j];m[j]=(old+1)%Q;
  const zz=run(N,Q,S,M,m,false);
  if((String(zz.out)!==String(t.out))!==(t.rd[j]>1))throw Error("Boolean neighbor");flip++;
  if(p&&x%7===0)for(let z=1,l=0;l<b;z*=p,l++){
   const v=Math.floor(old/z)%p;m[j]=old+((v+1)%p-v)*z;
   const q=run(N,Q,S,M,m,false);
   if((String(q.out)!==String(t.out))!==(t.rd[j]>z))throw Error("digit neighbor");dig++;
  }
  m[j]=old;
 }
 all++;
}
console.log({all,flip,dig});
```
