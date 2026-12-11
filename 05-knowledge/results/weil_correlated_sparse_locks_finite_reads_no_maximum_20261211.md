# Correlated sparse locks hide every single prime but keep an exact paired read

2026-12-11. [Bounded noise](https://github.com/eliottcassidy2000/math/commit/6a1f4ce5fa4f9539636df6732b4a23efea4f2e0c) and [unequal independent noise](https://github.com/eliottcassidy2000/math/commit/3ac4c2d1becb59f402f001d10531bad40a764b57) leave a precise coordinate read budget. Here the noise is correlated. Every one-coordinate projection is full, yet some pairs recover all digits in the limit. This also gives an explicit arithmetic-free construction of the character-evaluation ideals used in [Euclid's concurrent rank law](https://github.com/eliottcassidy2000/math/commit/9f257b937b87c9c5f2c742ea51b0962d8306800a), without selecting roots of the transport.

## Paired lock

Let \(A=\prod_{j\ge1}(C_{p^{u_j}}\times C_{p^{v_j}})\), \(1\le u_j\le v_j\), with \(u_j\to\infty\). Write \(\delta\) for the transport equal to 1 in every coordinate. For \(s\ge1\) define the surjection
\[
 q_s:A\to\prod_j C_{p^{u_j}},\qquad
 q_s(x,y)_j=x_j-(1-p^s)y_j\pmod {p^{u_j}}.
\]
Let \(D_s=q_s^{-1}(\Delta)\), where \(\Delta\cong\mathbb Z_p\) consists of compatible residues of one \(w\in\mathbb Z_p\). This is a closed subgroup containing the transport with \(w(\delta)=p^s\). The kernel of \(w:D_s\to\mathbb Z_p\) is a product of finite groups (one free choice of \(y_j\) per pair), hence has dense torsion. Every continuous additive character to \(\mathbb Z_p\) kills that kernel and is multiplication by a scalar on \(w\). Thus the ideal of possible values at \(\delta\) is exactly \(p^s\mathbb Z_p\). The actual exponent \(\delta\mapsto1\) cannot be recovered by a continuous additive character, though each finite coordinate of \(D_s\) individually contains every possible value. The restriction to a single pair is also surjective as a set, because \(w\) may vary.

For any finite read bank, let \(M\) be the largest \(u_j\) among *complete pairs* read (zero if none). Two reads have the same data with \(w\)-values exactly in one residue class modulo \(p^M\). A complete pair pins its residue. A partial pair imposes no condition on \(w\): when \(x_j\) is known, \(1-p^s\) is a unit and one can choose \(y_j\); when \(y_j\) is known just choose \(x_j\). Unseen pairs are free. This proves necessity as well as sufficiency, and captures a situation where independent-coordinate precision would predict no read at all.

## Matching a unit instead of recovering its exponent

For odd \(p\), let \(b=-2\), and put \(\beta=v_p(\log\langle b\rangle)=v_p(b^{p-1}-1)\), where angular brackets here mean the principal-unit component. There is a continuous principal-unit character assigning \(\langle b\rangle\) to \(\delta\) iff \(s\le\beta\): after the logarithm the unique possible coefficient is \(\log\langle b\rangle/p^s\). If it exists, the character is readable modulo \(p^a\) iff \(M\ge\max(0,a-\beta+s)\). At \(p=3\), \(s=1\) works, although a character returning the true exponent cannot exist; matching the unit costs one more digit of paired precision than for a primitive exponent lock.

This model can be placed on any existing sparse prime bank with primes of exact transport order \(p^j\): pair depths \(2j,2j+1\), using the exponents in their existing cyclic transport subgroups, and leave the other prime decks unrestricted. The coordinate at the prime \(p\) supplies the prime-to-\(p\) Teichmüller factor. The full character then supplies the rank-one quotient by the same compatible finite-value integration as in the bounded-noise construction. There is no positive-valuation Frobenius action in this argument.

## No maximal admissible repair

More generally let \(A\) be an abelian profinite group with dense torsion, and \(D\le A\) closed containing \(\delta\). Suppose some continuous additive character on \(D\) is nonzero at \(\delta\). If \(F\) is any finite subgroup of \(A\), **every** additive character on \(D\) extends uniquely to \(D+F\), by making it zero on \(F\): the intersection is torsion and the sum is a compact quotient of \(D\times F\). Thus restoring finitely many torsion generators does not change the entire evaluation ideal, not just its nonvanishing. There is no maximal admissible closed repair, since any proper closed \(D\) omits some torsion point; yet the closure after adding every torsion point is all of \(A\), where no such character survives.

There need not even be a common admissible upper bound for two primitive locks. In \(\prod_{j}C_{p^j}\) impose diagonal coherence only on odd indices for the first lock, and only on even indices for the second. Both return the exponent (on their own index parity), but their sum is the whole product: the first contains all even-supported points, the second all odd-supported points. Hence a single strongest noise restoration does not exist even if both banks give the same unit and the same exact character ideal.

## Archive tests

1. [MRB occupation readouts](https://github.com/eliottcassidy2000/math/commit/1372d5f9b8eb6a05d82031af2c624cdb460df763) separate candidate readings of one peak. Here the concrete separation is unit versus exponent: \(s=1\) at \(p=3\) preserves the first but destroys the second.
2. [Shifted Fermat CRT windows](https://github.com/eliottcassidy2000/math/commit/ad5a75b24125d379633c2f393be462634d03b1f9) give independent finite local patterns. Reversing the test here, every partial pair remains freely completable, and the largest completed pair alone determines the precision.
3. [The toric Fermat-period obstruction](https://github.com/eliottcassidy2000/math/commit/42197a5fc10f5b9628920390e9e334a76c1268b1) suggested checking what changing the entire carrier does to a surviving periodic read. Every finite enlargement by torsion preserves the evaluation ideal, but the closure of all such enlargements kills it, an exact distinction from finite robustness.

The parallel nonlinear local-unit norm rank, Jacobian conjecture, sixth Fermat prime, and absolute shtuka are not decided by this finite-read model.

## Replay

Enumerate projected paired data directly, including partial masks, and compare all fibers and truncated unit reads to the largest-complete-pair test. The truncated unit test caps the target precision by the maximum exponent precision of the finite sample. Also test finite scalar solvability. There are 2,496 comparisons.

```javascript
const assert=x=>{if(!x)throw Error("bad read")};
const mod=(x,n)=>(x%n+n)%n;
let count=0;
for(const p of [3,5])for(const s of [1,2,3])for(const beta of [1,2,3])
for(const [j,k] of (p===3?[[1,1],[1,2],[2,1]]:[[1,1]]))for(let mask=0;mask<16;mask++){
  const J=Math.max(j,k),N=p**J;
  function pairs(v,d){
    const q=p**d,out=[];
    for(let y=0;y<p*q;y++)out.push([mod(v+(1-p**s)*y,q),y]);
    return out;
  }
  const obs=new Map();
  for(let v=0;v<N;v++)for(const A of pairs(v,j))for(const B of pairs(v,k)){
    const regs=A.concat(B),key=regs.filter((_,i)=>(mask>>i)&1).join(",");
    if(!obs.has(key))obs.set(key,new Set());obs.get(key).add(v);
  }
  const h=Math.max((mask&3)===3?j:0,(mask&12)===12?k:0);
  assert([...obs.values()].every(S=>S.size===p**(J-h)));
  for(let a=1;a<=5;a++)if(s<=beta){
    const ok=[...obs.values()].every(S=>new Set([...S].map(v=>mod(v*p**(beta-s),p**a))).size===1);
    assert(ok===(h>=Math.min(J,Math.max(0,a-beta+s))));
    count++;
  }
  const z=p**(J+s+1);
  assert(Array.from({length:z},(_,q)=>q).some(q=>mod(p**s*q-p**beta,z)===0)===(s<=beta));
  count++;
}
assert(count===2496);
```
