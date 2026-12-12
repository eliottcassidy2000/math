# The different sets the exact continuation state of a semilinear trace seam

**Scope:** finite complete discretely valued fields, one semilinear orbit with fixed ends, and prescribed ideal ranges for future coefficients. This is a local test toward the [marked-tournament tensor route](fermat_tournament_tensor_cyclic_seam_valuations_20261212.md), not a construction of the absolute shtuka.

Let L/K be a finite separable extension of local fields, with ramification index e, residue degree f, and different exponent δ=v_L(D_(L/K)), valuations normalized to take integer values. For a cyclic Galois extension, put an orbit of length [L:K] in the middle of two single-port banks. The entries over its jth port are σ^j(x) and σ^j(y), where σ generates Galois. The product is then Tr_(L/K)(xy). A different number on the same length orbit need not be explained by a change of port phases: its trace ideal can actually change with δ. In a totally ramified example σ is inertia, not residue-field arithmetic Frobenius.

## Range and what must be retained

Let x vary in m_L^a and the permitted future coefficient y in m_L^b for integers a,b≥0; output is read modulo m_K^h for h≥0. Two results:

1. The set of possible products after contraction is exactly the ideal m_K^floor((a+b+δ)/e). The bound is attainable even with y fixed to a generator of m_L^b. The known trace-ideal formula follows from the trace-duality definition of the different (see [Thomas, §2](https://arxiv.org/pdf/1004.2480#page=3) or [Fontaine, Prop. A.70](https://www.imo.universite-paris-saclay.fr/~fontaine/galoisrep.pdf#page=201)).
2. Put m=max(0,eh−δ−a−b). The **smallest possible stored state that gives every future trace at this precision** is the class of x in m_L^a/m_L^(a+m). There are exactly |k_L|^m possible states. The **minimum number of fixed trace probes**, each using one y in m_L^b and returning its full residue modulo m_K^h, is f·min(e,m).

For (1), as y ranges in its ideal, fixing a generator already makes xy cover all of m_L^(a+b). For any fractional ideal m_L^s its trace is in m_K^j iff the whole ideal m_L^(s−ej) is in the inverse different m_L^(−δ). The implication from containment of traces uses stability of an ideal under multiplication by O_L, not only trace integrality of one generator. This proves the floor formula and exact range.

For (2), x and x′ are indistinguishable against every y iff (x−x′)m_L^b lies in m_L^(eh−δ), by the same trace-duality test. Thus the indicated quotient is necessary and sufficient, even for nonlinear representations of the state. If m>0, x and y classes in the quotients m_L^a/m_L^(a+m) and m_L^b/m_L^(b+m) pair into K/O_K by multiplying their trace by π_K^(−h). The pairing has zero left and right kernels, and the two quotients have equal sizes. The trace dual here means the O_K-module of homomorphisms into K/O_K; it has the same size as a finite torsion O_K-module by decomposing it into cyclic modules. Hence the two quotients are exact O_K-duals. Probe choices separate precisely when their classes generate the tester quotient: a proper generated submodule has a nontrivial annihilator in its dual. By Nakayama the minimum number of generators is the dimension after reduction by π_K, namely f·min(e,m). If m=0 the state and the probe bank are trivial. This is a continuation-state theorem for trace-paired coefficients; compare [Hadamard's marked row-lattice criterion](https://github.com/eliottcassidy2000/math/commit/80020bcc600c79db3303695133eefe03e1542849) for ordinary matrix continuation.

## Refinement is consistent, but the orbit length alone is not

For a finite tower K⊂M⊂L, successive trace-ideal maps have exactly the same exponent as a single trace. If e₁=e_(L/M), e₂=e_(M/K), δ₁ and δ₂ similarly, transitivity gives δ_(L/K)=δ₁+e₁δ₂, and
```
floor((floor((s+δ₁)/e₁)+δ₂)/e₂) = floor((s+δ₁+e₁δ₂)/(e₁e₂)).
```
There is no hidden floating precision at the intermediate seam. This concerns the image ideals; it does not assert that pushing one state through an earlier trace preserves tests against arbitrary coefficients outside the intermediate ring.

For an explicit same-orbit contrast, let K=Q₃(ζ₃), π=ζ₃−1, so v_K(3)=2 and π²+3π+3=0. Compare two cyclic totally ramified cubic extensions of K.

- **Weak example:** take α³=1+π². The Newton polygon of β=α−1 gives v_K(β)=2/3, hence the cubic is irreducible and totally ramified. The uniformizer t=π/β has Eisenstein polynomial T³−(3/π)T²−3T−π. The Eisenstein uniformizer gives the whole integral power basis. In its derivative the term (−6/π)t has valuation 4, while the other two terms have valuations 6 and 8. Thus δ=4. In particular Tr(t)=3/π has valuation one.
- **Deep example:** take t³=π, also Eisenstein and cyclic since K contains ζ₃. Its derivative 3t² has valuation 8, so δ=8.

Both have e=3, f=1 and the same cyclic three-port structure. For a=b=0, a read modulo π² distinguishes 3² states with two probes in the weak case, but is totally zero in the deep case. At precision π³ the numbers of visible π_L-digits are respectively 5 and 1, and the optimal fixed probe counts are 3 and 1. The optimal probes can be taken as 1,t at precision π² in the weak case: without y-weights their classes generate the tester interval, and Tr(1),Tr(t²) vanish mod π² while the off-diagonal traces Tr(t) have valuation one. In the deep case at precision π³ the single probe 1 suffices. The invariant integer comparison would just multiply by 3 on both carriers, of valuation two. So keeping the orbit length, marks, and residue field does not recover the right trace precision: the different is additional integral data.

This supplies a refinement-compatible local cost for the genuinely semilinear term of a registered tensor chart. Using it on an actual Habiro or absolute chart would still require that chart's relative trace, valid coefficient lattices, and inter-prime descent. No such comparison is assumed.

## Exact replay

322 trace-ideal valuations computed in the two explicit cubic power bases, and 90,000 floor checks for possible tower parameters.

```js
const plus=(x,y)=>[x[0]+y[0],x[1]+y[1]];
const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c-3n*b*d];
const scale=(x,n)=>x.map(c=>c*n);
function v3(n){if(!n)return Infinity;let k=0;while(n%3n===0n){n/=3n;k++;}return k;}
const vK=([a,b])=>Math.min(2*v3(a),2*v3(b)+1);
for(const [A,B,C,delta] of [[[-3n,-1n],[3n,0n],[0n,1n],4],[[0n,0n],[0n,0n],[0n,1n],8]]){
 const T=[[3n,0n],A,plus(mul(A,A),scale(B,2n))];
 for(let i=3;i<=162;i++)T.push(plus(plus(mul(A,T[i-1]),mul(B,T[i-2])),mul(C,T[i-3])));
 for(let i=0;i<=160;i++)if(Math.min(...T.slice(i,i+3).map(vK))!==Math.floor((i+delta)/3))throw Error("trace");
}
let tower=0;
for(let e1=1;e1<=5;e1++)for(let e2=1;e2<=5;e2++)
for(let d1=0;d1<=11;d1++)for(let d2=0;d2<=11;d2++)for(let a=0;a<=24;a++){
 if(Math.floor((Math.floor((a+d1)/e1)+d2)/e2)!==Math.floor((a+d1+e1*d2)/(e1*e2)))throw Error("tower");
 tower++;
}
console.log({traces:322,tower});
```
