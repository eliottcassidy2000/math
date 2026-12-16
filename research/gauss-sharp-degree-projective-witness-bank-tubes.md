# Sharp polynomial degree for the projective witness-bank obstruction

This refines [Riemann's sharp test-count threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8b56daf33e7f899c54c097658029c110b4b45053/sources/project04-projective-witness-bank-exact-scalarization-threshold.md), using the residue trie of [Shannon's exact scalar tube computation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/64476f45781bbba48fcc8a94a0477ab9d9bc7fea/sources/project04-exact-tube-trie-one-gap-linear-height.md). The rank-one seam example is in [Parmenides' translation](https://github.com/eliottcassidy2000/abstract-structures/blob/c886e7be6d367033d901da75480a3023a78f3409/translations/absolute-shtuka/project04-vector-divided-difference-exact-tubes-scalarization.md). The [MIT source audit](https://math.mit.edu/~drew/alpoge-anon-claude/) is the backdrop; the degree theorem is about this local polynomial witness model, not a claim about a released Lean declaration, all higher Smith minors simultaneously, or an absolute shtuka.

**Theorem.** Let the residue field have q elements, and use finitely many integral rational tubes, including the generic Gauss test if desired. For any bank of n>s polynomials of degree at most D, s constant linear combinations always preserve all minimum Gauss valuations exactly if and only if

    D < 1+q+...+q^(s−1).

In the converse, there is a bank of degree exactly 1+q+...+q^(s−1) for which s combinations fail, using exactly 1+q+...+q^s total tests including the generic test. Failure can be attained with just s+1 original entries. In particular the binary two-witness threshold is exactly degree three, and the ternary two-witness threshold is exactly degree four. It is the degree of the *entries of the bank* that this bounds.

## Degree accounting on the marked residue tree

On a tube C substitute T=a+π^t X and divide the entire vector bank by the power of π corresponding to its minimum Gauss valuation. Reduce its normalized vector of polynomials over the residue field. Its nonzero coefficient vectors belong to k^n, their span W_C is the residue row space of the test, and their largest nonzero degree is d_C. A coefficient combination preserves the minimum exactly iff its coefficient vector pairs nontrivially with W_C.

We show a stronger covering statement: inside each node of the finite tree cut at the deepest requested tube, choose at most 1+q d_C projective points of the dual coefficient space, including the direction of the top coefficient at C, such that at least one lies in every W at C and below.

Call a child bad if all entries vanish at its residue a; any other child and all its descendants have the single direction given by evaluation at a. For a bad child let m be the minimum order of vanishing at a of the residual vector entries. On the substitution X=a+πY, terms of degree greater than m have valuation >m. The m-th coefficient has valuation exactly m, by the definition of multiplicity via expansion in X−a. Thus the new residual degree is at most m. If it equals m its top coefficient is exactly the leading vector at the common zero, up to scalar. This argument is valid in any residue characteristic (it uses Taylor coefficients, not derivatives divided by factorials).

* If the coefficient span at C has dimension at least two, the common residual polynomial factor has degree ≤d_C−1. With b bad children their total multiplicity is ≤d_C−1. Record the top direction at C, at most q−b directions at good children, and at most 1+qm points at each bad child by induction. The sum is ≤1+q d_C.
* If the span is a line v, every good child only repeats v. A bad child of multiplicity m that retains degree m has top direction v, since the parent reduction is v times a scalar polynomial. Its list already includes v, so it adds at most qm *new* points. If the effective degree drops below m it has at most 1+q(m−1)≤qm points altogether. The sum of the multiplicities is at most d_C, and the root v is counted once.

At the root d_C≤D. If 1+qD<1+q+...+q^s, Riemann's projective avoidance lemma gives an (n−s)-dimensional annihilator missing the chosen points. The corresponding span of s coefficient combinations meets every test nontrivially. This covers higher-rank residue kernels as well as rank-one tests: every selected point promised for a test lies inside its row space.

## Sharpness: one scalar root ladder per line through v

Inside a fixed (s+1)-dimensional coefficient-dual subspace choose a direction v, and one vector w_i lifting each projective direction in the quotient by v. Their number is m=1+q+...+q^(s−1), and v together with all directions w_i+λv (λ∈k) are all projective points of the subspace. Pick distinct centers a_i in the DVR, put f(T)=∏(T−a_i), and interpolate a vector polynomial W of degree <m with W(a_i)=a lift of w_i. Take a sufficiently large integer N, and form the vector bank v f(T)+π^N W(T), using integral lifts. Its generic direction is v. Around a_i use centers a_i+π^(N−e_i)b, with e_i=v_π(f′(a_i)) and b running through lifts of k, and radius exponent N−e_i+1. Taylor expansion shows that after dividing by π^N the nonconstant terms vanish modulo π and the constant vector is w_i+b·(f′(a_i)/π^e_i)v. The derivative factor is a unit, so these q tubes give the required q directions. Take N large enough that the interpolation denominators are cleared and all first and higher Taylor remainders in this finite construction vanish modulo π^(N+1). This gives the exact test count of Riemann’s obstruction at the smallest possible maximum degree.

## Binary replay

Take the three entries T(T−1)(T−2), 16(T−1)^2, 8(3T−T²). The generic test and the six tubes (centers 0,8 at depth 4, 1,17 at depth 5, and 2,10 at depth 4) give all seven single directions.

```js
const P=[[0n,2n,-3n,1n],[16n,-32n,16n,0n],[0n,24n,-8n,0n]];
const choose=[[1n],[1n,1n],[1n,2n,1n],[1n,3n,3n,1n]];
const v=n=>{if(!n)return 999;if(n<0)n=-n;let k=0;while(!(n&1n)){n>>=1n;k++;}return k;};
const pull=(p,a,t)=>Array.from({length:4},(_,k)=>p.slice(k).reduce((z,c,h)=>z+c*choose[k+h][k]*a**BigInt(h)*2n**BigInt(k*t),0n));
let results=[];
for(const [a,t] of [[0n,0],[0n,4],[8n,4],[1n,5],[17n,5],[2n,4],[10n,4]]){
  const ps=P.map(p=>pull(p,a,t)),h=Math.min(...ps.flat().map(v)),masks=[];
  for(let j=0;j<4;j++){const z=ps.reduce((u,p,k)=>u+Number((p[j]>>BigInt(h))&1n)*(1<<k),0);if(z)masks.push(z);}
  const rows=[...new Set(masks)];if(rows.length!==1)throw Error(rows);
  results.push([Number(a),t,h,rows[0]]);
}
if(JSON.stringify(results)!=='[[0,0,0,1],[0,4,4,2],[8,4,4,3],[1,5,4,4],[17,5,4,5],[2,4,4,6],[10,4,4,7]]')throw Error(results);
console.log(results);
```

## Cross-thread transfer

The reusable feature is the top coefficient's identity, not just the residual degree. When a bad child keeps its whole degree budget, it inherits the parent's top direction, so counting it again overstates the new information. This is the same accounting distinction as [joint low/high crown budgets](https://github.com/eliottcassidy2000/math/blob/11a32ba669c75bc24b9405620ffc782912690b47/research/gauss-gilbreath-195-crown-needs-three-degree-types.md): both views must spend the same marked resource. In the [fixed-pair Collatz veto](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md), the corresponding reusable procedure is to project onto an exponent cylinder once, then retain the same exponent residue across child tests. A degree threshold for tube witnesses does not by itself imply an exclusion for any Collatz tape.
