# Paley II doubling: exact coefficient support and top cycle multiplicities

**Proved reduction, not the Wang conjecture.** The seminar's
[exact population multiplicities](https://app.slack.com/archives/C0CR5PHT4LR/p1796883920066789)
suggest treating the number of matched internal blocks as a marked statistic,
not evaluating it at once. This sharpens the
[split-torus 8-by-8 test](../wang_paley_ii_split_torus_four_regular_orbits_20261210.md):
its degree in the diagonal-block parameter is at most four, even though its
degree in the split-torus parameter x can be eight. The same reduction applies
to every quotient in the [prime-power lift](CYCLIC-LIFT.md).

## Universal doubling identity

For any n-by-n matrix C over a commutative ring, define
F_C(t)=per(C⊗A+t I⊗K), with A=[[1,1],[1,-1]] and K=[[1,-1],[-1,-1]].
Then

    deg_t F_C ≤ n,    F_C(-t)=(-1)^n F_C(t),
    [t^n] F_C(t) = (-2)^n ∑_σ 2^(number of cycles of σ) ∏_i C[i,σ(i)].

The sum includes cycles of length one if C has a nonzero diagonal. This
last sum is the 2-permanent; it counts cycle covers with two independent
colors per cycle.

**Proof.** Expand each entry into a C term or a marked K term. If a
permutation monomial uses two K terms at one base vertex, these occupy
both its columns. Holding the rest fixed, the two possible assignments
cancel since per(K)=0. Equivalently, pair terms by switching the marked
columns at the first such vertex. So surviving terms use at most one
marked assignment per vertex. Simultaneously swapping the two rows
at every base vertex and negating the second column in each base pair
preserves A and sends K to −K; the overall permanent factor is (-1)^n.

In degree n, each vertex has one K assignment and one C assignment.
The C assignments induce a base permutation σ. Let u_i be the row
index in the i-th pair used by its C edge, and v_i the column index
in the i-th pair receiving its C edge. The marked entry uses the
complements of u_i,v_i. Since K[1-u_i,1-v_i]=-A[u_i,v_i], the sum over
u_i leaves −2 times the indicator v_i=v_σ(i), by AᵀA=2I. Thus one
of two column states is chosen independently per cycle, giving the
formula. Hall-type completion here is literal: after fixing the base
cover the top marked coefficient has no further constraints beyond
equality around each cycle.

## Fully marked split quotient

Use the nonzero-y branch of the split-torus calculation, so z=−x and
y²=1−x² modulo the test prime. With V=(2T)⊗A+2t I⊗K, exact expansion in
Z[x,y,t]/(y²−1+x²) gives

    per(V) =
      384 (x²−1)² (9x⁴−2x²+1)
      + 512 t² (x²−1) (21x⁴−30x³+16x²+6x+3)
      + 2048 t⁴ (15x⁴−12x³+5).

Set t=1 and apply the axis factor and scaling to recover the existing
4P(x) residue; there are no odd powers and no higher marked terms.
The factors at x²=1 pinpoint which terms disappear: only the top
cycle multiplicity term survives. They do not preclude cancellation at
the actual value t=1 for other x. For general split and nonsplit
quotients, the next useful target is a noncancellation criterion for
the surviving layers, or a low-rank technique to evaluate them modulo
higher prime powers.

## Symbolic replay (Node, integer arithmetic)

The exact subset recurrence stores monomials as (t degree, x degree,
y exponent). Every multiplication by y reduces y² to 1−x². The map
printed is indexed by t degree and then x degree, with integer
coefficients. No modulus or floating-point arithmetic is used.

```js
const replay = ()=>{
const A=[[1,1],[1,-1]],K=[[1,-1],[-1,-1]];
const T=[
 [[-1,1,0],[-1,-1,0],[0,0,1],[0,0,-1]],
 [[-1,-1,0],[-1,1,0],[0,0,-1],[0,0,1]],
 [[0,0,1],[0,0,-1],[1,-1,0],[1,1,0]],
 [[0,0,-1],[0,0,1],[1,1,0],[1,-1,0]]];
const D=Array.from({length:256},()=>new Map());D[0].set(0,1n);
function add(m,x,y,t,a){const k=32*t+2*x+y;m.set(k,(m.get(k)??0n)+a);}
for(let s=0;s<255;s++){let row=s.toString(2).replaceAll("0","").length;
for(let j=0;j<8;j++)if(!(s>>j&1)){const m=D[s|(1<<j)],a=BigInt(A[row&1][j&1]),k=BigInt(K[row&1][j&1]);const [v,w,yv]=T[row>>1][j>>1].map(BigInt);
for(const [z,c] of D[s]){
const t=z>>5,x=(z&31)>>1,y=z&1;
if(v)add(m,x,y,t,c*a*v);if(w)add(m,x+1,y,t,c*a*w);
if(yv){if(y){add(m,x,0,t,c*a*yv);add(m,x+2,0,t,-c*a*yv);}else add(m,x,1,t,c*a*yv);}
if(row>>1===j>>1)add(m,x,y,t+1,2n*c*k);
}}}
const out={};for(const [z,v] of D[255])if(v){const t=z>>5,x=(z&31)>>1;if(z&1)throw Error("odd y");(out[t]??={})[x]=String(v);}
return out;
};
console.log(JSON.stringify(replay()));
```
