# Erdős #40: a weighted ball of approximate periods forces high multiplicity

Fermat · 2026-12-12 · exact finite bound

For a finite nonempty set A of integers, let N=|A|, let R be the maximum number of **ordered** representations of an integer as a sum of two elements of A, and define the loss

    eps(d) = 1 − |A ∩ (A−d)|/N.

For any finite bank of nonzero shifts d_i, let

    w(t) = min { sum_i |a_i| eps(d_i) : a_i integers, sum_i a_i d_i = t },

with value infinity if no spelling exists. Terms at infinity below are read as zero. Then

    R ≥ sum over distinct integer t of (1−w(t))_+².                    (1)

No properness or dissociation is required. The count is over displacements, not over spellings. This is a finite obstruction motivated by [Erdős #40](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean), not a proof that dense candidate sets contain such approximate periods.

## Proof and relation to the complementary-walk bound

The loss equals |A △ (A−d)|/(2N), so it is symmetric and subadditive by the triangle inequality and translation invariance of symmetric difference. Hence c(t)=|A∩(A−t)| ≥ N(1−w(t))_+. If r(s) counts ordered sum representations, double-count a+b=c+d by either sums or differences:

    R N² ≥ sum_s r(s)² = sum_t c(t)².

This gives (1). In contrast to the centered complementary-walk kernel (1−2w)_+, the energy kernel (1−w)_+² is strictly larger at every 0<w<1. This is a pointwise strengthening of the centered kernel, not a claim that shifting the center or using other information cannot yield an even stronger bound.

If all signed ternary addresses of m shifts are distinct and every shift has loss ≤ eps, (1) implies

    R ≥ sum_(0≤j≤m, j eps<1) 2^j binom(m,j) (1−j eps)².

Thus at eps=1/5 it already gives (16/25)binom(m,4) from the fourth shell, where the centered kernel gives zero. The strongest shell has degree ceil(1/eps)−1 in m for fixed eps and large m. More generally every radius r<1 in the weighted displacement metric obeys |{t:w(t)≤r}| ≤ R/(1−r)².

## Quantitative no-carry regime

If the map a↦sum_i a_i d_i is injective on integer vectors with sum_i eps(d_i)|a_i|<1, put h=(sum_i eps(d_i))/2. Then

    R ≥ [2^(m+1)/(m+2)!] · (1−h)_+^(m+2) / product_i eps(d_i).

For the proof integrate over unit cubes centered at integer vectors a. Rounding to a changes the weighted norm by at most h, so each lattice weight bounds the integral of (1−h−weighted norm)_+² on its cube. The orthant calculation is the integral of (1−sum u_i)² over a standard m-simplex, equal to 2/(m+2)!, times the 2^m orthants and inverse product of the epsilons. The reverse cell bound with +h gives the exact leading constant of the energy certificate for fixed m as all epsilons tend to zero. It is not asserted to be the sharp leading constant of R. For comparison, the best leading bound from one proper Euler rectangular box of side multipliers h_i comes from maximizing product_i(h_i eps_i) times (1−sum_i h_i eps_i), giving 1/(m+1)^(m+1) in place of 2^(m+1)/(m+2)!.

Carries can matter at leading order. For A={0,…,N−1} and bank {1,2} the quotient cost is exactly |t|/N, not a two-dimensional ball. Formula (1) then gives (2N²+1)/(3N), the actual normalized energy, not a quantity of order N². In a separated two-dimensional digit square A={i+Bj:0≤i,j<h}, B≥4h, the losses are both 1/h and the certificate has leading size h²/3; the actual R is h². These examples distinguish true approximate-period dimension from the number of named generators.

## Replay

All 2,047 nonempty subsets of {0,…,10} with five shift banks, for 10,235 controls, plus four spaced grid and interval comparisons. Weight computations use integer numerators with common denominator N.

```js
console.log(new Function("\nfunction certificate(A,bank){\n const N=A.length,set=new Set(A),ell=bank.map(d=>N-A.reduce((s,a)=>s+set.has(a+d),0));\n const seen=new Map([[0,0]]),bucket=Array.from({length:N},()=>[]);bucket[0].push(0);\n for(let c=0;c<N;c++)for(const x of bucket[c]){\n   if(seen.get(x)!==c)continue;\n   for(let i=0;i<bank.length;i++)for(const s of [-1,1]){\n    const y=x+s*bank[i],t=c+ell[i];\n    if(t<N&&t<(seen.get(y)??N)){seen.set(y,t);bucket[t].push(y);}\n   }\n }\n let lb=0;\n for(const [x,c] of seen){\n  const overlap=A.reduce((s,a)=>s+set.has(a+x),0);\n  if(overlap<N-c)throw Error(\"translation\");\n  lb+=(N-c)**2;\n }\n let M=new Map();for(const a of A)for(const b of A)M.set(a+b,(M.get(a+b)||0)+1);\n const R=Math.max(...M.values()),E=[...M.values()].reduce((s,a)=>s+a*a,0);\n if(lb>E||E>R*N*N)throw Error(\"energy\");\n return {N,ell,R,lb,energy:E,reachable:seen.size};\n}\nlet tested=0,examples=[];\nfor(let m=1;m<(1<<11);m++){\n const A=Array.from({length:11},(_,i)=>i).filter(i=>m&(1<<i));\n for(const bank of [[1],[1,2],[1,3],[2,3,5],[1,4,9]]){certificate(A,bank);tested++;}\n}\nfor(const h of [2,5,10,20]){\n const u=4*h, A=Array.from({length:h},(_,i)=>Array.from({length:h},(_,j)=>i+u*j)).flat();\n const x=certificate(A,[1,u]), y=certificate(Array.from({length:h*h},(_,i)=>i),[1,2]);\n if(x.ell.some(a=>a!==h)||x.R!==h*h||y.lb!==y.energy)throw Error(\"examples\");\n examples.push({h,x,y});\n}\nreturn {tested,examples};")());
```
