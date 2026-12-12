# Transfer from Astra's #66 proof: exact quadratic row gluing and cycle repairs

Dec. 12, 2026. **PROVED finite lemma, not verification of the full Erdős #66 claim.** The imported proof move is the completed-square row average in Cinna Davis's [Erdős #66, row averages §1](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-66-logarithmic-bases/rows.md). Their construction works with short periods and needs uniform asymptotic estimates, ordinary carry controls and exceptional-row bounds. Here we change the row menu to a full finite field and reuse the square-character cancellation to get an *exact* mixing statement for many coupled digits. This is a transfer, not an alternative proof of the logarithmic asymptotic.

## Exact balanced menu

Let p≥5 be prime, s∈F_p^× and a,b∈F_p. Put v=s−u, and restrict to u,v≠0. With χ the quadratic character, a fixed row u has exactly
```
1 + χ(u v) χ(s b−a²)
```
solutions of x+y=a and x²/u+y²/v=b. Multiply by uv and complete the square: the equivalent equation is (s x−u a)²=uv(s b−a²). Also
```
Σ_(u≠0,s) χ(u(s−u)) = −χ(−1).
```
Indeed after completing the square this is χ(−1) times Σ_t χ(t²−(s/2)²), which is −1: the equation w²=t²−(s/2)² is equivalent to two nonzero factors (t−w)(t+w)=(s/2)², and has exactly p−1 solutions. Thus among the p−2 legal rows one sign occurs one more time than the other. Drop one majority-sign row to form a menu U_s of p−3 rows. Summed over that menu, every b has exactly p−3 solutions for every a, including when the discriminant is zero. In particular the expected number of solutions over a uniform row is exactly one. The condition s≠0 matters: if v=−u and a=0, the quadratic expression is identically zero.

## Many coupled equations

Take one independently sampled row u_i in U_(s_i) per coordinate. Use
```
Q_i(x_i,u_i) + L_i((x_j)_(j≠i)) = b_i,
Q_i(x,u)=x²/u+(a_i−x)²/(s_i−u).
```
Here each L_i can be any fixed function of the listed other digits, but cannot read the random rows. Write i→j if L_i depends on x_j. If the dependency digraph is acyclic, the expected number of full solutions is exactly one for every target vector. Eliminate a vertex of indegree zero: no other equation reads x_i; for each fixed choice of its input digits, summing over x_i and averaging over u_i contributes exactly one. Iterate.

If each equation reads at most one other digit, the remaining directed cycles are the only possible defects. For each arrow i→j form the matrix with entry K_i(x_i,x_j)=Pr_u[Q_i(x_i,u)+L_i(x_j)=b_i]. Its columns sum to one. The tree vertices disappear by the same elimination, and each cycle contributes the trace of the ordered product of its K_i matrices. For L_i an affine bijection the rows also sum to one; a doubly stochastic matrix product can still have a nonunit trace. Concrete counterexample at p=5, s_i=1, a_i=0, U_s={2,3}, L_1(y)=y, L_2(x)=x, b=(0,0): there are 8 solutions summed over the 4 row pairs, so the expectation is 2, not 1. Both one-coordinate averages remain exact.

**Feedback repair for any dependency graph.** Choose a set F of vertices meeting every directed cycle. At each vertex in F use an independent uniform additive shift of its target b_i. For each fixed x,u the shift-averaged indicator for that row is precisely 1/p, removing its constraint. Conditional on the digits x_F, the remaining graph is acyclic and has expected solution count one. Now summing over the p^|F| choices of x_F cancels the p^(−|F|) from the removed rows. Thus a single extra target shift per chosen feedback vertex restores exact uniformity. This is sufficient, not a claim that every fixed cyclic system needs that many shifts.

This is a distinct finite version of the archive's cycle-versus-acyclic issue in [CRT gluing](fermat_crt_binary_dependency_fourier_rank_and_feedback_repair_20261212.md), with a stochastic trace in place of a Boolean address-completion count. It does not identify CRT coverage with representation asymptotics or ordinal gluing.

## Replay: all one-coordinate cases at six primes and one cyclic hostile

```js
const mod=(x,p)=>(x%p+p)%p;
const chi=(x,p)=>x===0?0:new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p))).has(x)?1:-1;
const inv=(x,p)=>Array.from({length:p-1},(_,i)=>i+1).find(y=>mod(x*y,p)===1);
function rows(p,s){
 const t=[[],[]];for(let u=1;u<p;u++){const v=mod(s-u,p);if(v)t[chi(mod(u*v,p),p)===1?0:1].push(u);}
 const m=Math.min(t[0].length,t[1].length);return t.flatMap(a=>a.slice(0,m));
}
function nn(p,s,a,x,u){return mod(x*x*inv(u,p)+(a-x)**2*inv(mod(s-u,p),p),p);}
for(const p of [5,7,11,13,17,19])for(let s=1;s<p;s++){
 const U=rows(p,s);if(U.length!==p-3)throw Error("rows");
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){let z=0;for(let x=0;x<p;x++)for(const u of U)z+=Number(nn(p,s,a,x,u)===b);
 if(z!==U.length)throw Error("bias");}
}
const p=5,U=rows(p,1),hist={};let example=null;
for(let a=0;a<p;a++)for(let b=0;b<p;b++){let n=0;for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(const u of U)for(const v of U)
 n+=Number(mod(nn(p,1,0,x,u)+y,p)===a&&mod(nn(p,1,0,y,v)+x,p)===b);
 hist[n]=(hist[n]||0)+1;if(n!==U.length**2&&!example)example=[a,b,n];}
console.log({U,example,hist});
```
