# Fibonacci budgets for the integer lift of Rule 90

The [moving-spike slope theorem](https://github.com/eliottcassidy2000/math/blob/main/research/hardy_gilbreath_rule90_moving_spikes_and_sevenfold_trace_20261214.md) used 2^d times the background size to guarantee an affine height chart through depth d. Keeping the sign of the intercept gives a smaller universal threshold, and each actual cone has an exact chart threshold.

Let b be any finite real background on the top interval, u a marked binary word, and D the absolute neighbor difference. Write R=max(b)−min(b), F₁=F₂=1. For each t with 1≤t≤d and every cell in the triangular cone, if

    H ≥ R(F_(d+2)−1),

the value at that cell of D^t(b+Hu) is affine in H with slope ((1+S)^t u)_i, with the slope calculation over F₂. Equality at the threshold is allowed. The proof applies to real or integer heights. It does not require any primality model.

## The two budgets

Translate the background by subtracting its minimum; after the first difference a constant offset has no effect. For an affine cell with slope zero, write its intercept in [0,A_t]. For a slope-one cell write its intercept in [−B_t,R]. Initialize A₀=R, B₀=0. In the symbolic recursion:

* Equal slopes use the absolute difference of the intercepts. The new intercept is in [0,max(A_t,B_t+R)].
* Different slopes subtract the flat intercept from the slope-one intercept, yielding a coefficient in [−B_t−A_t,R] and slope one.

Set A_(t+1)=max(A_t,B_t+R), B_(t+1)=B_t+A_t. Then A_t=R F_(t+1), B_t=R(F_(t+2)−1), with F₀=0. Each proposed slope-one value is nonnegative if H≥B_d; it is then the actual absolute difference. Inducting over the rows proves the assertion. The new bound uses the *one-sided* cost of crossing a mixed comparison, not a symmetric absolute-error bound. A flat cell of large intercept never increases the upper intercept R of a slope-one child.

Here the local XOR is the four-vertex marked comparison: the slope output merges 00 with 11, but those two input states price their intercept from different ranges. Keeping that distinction while composing yields Fibonacci rather than doubling. Compare the [four-tournament contact atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/0c59c9e61adfce42316ed7e0636cd5f4bceefa4e) and the [guarded Fibonacci address analysis](https://github.com/eliottcassidy2000/abstract-structures/commit/291a66fa7208230e15f432bef683777c87b351a2).

## Exact reusable chart threshold

Run the same symbolic recursion and let K be the maximum of 0 and the negated intercepts of all *output* slope-one cells in the cone. Then [K,∞) is exactly the range H≥0 on which every cell from depths 1 through d agrees with its assigned affine chart. Sufficiency is the induction above. If H<K, at least one of the proposed affine values is negative, whereas the actual absolute difference is nonnegative. This prices full-cone compatibility; the apex alone can stabilize earlier because internal deviations can cancel.

An exhaustive JavaScript replay on 349,520 pairs of binary top rows of lengths 2 through 9 compares every assigned cell against true differencing at the bound and one unit above:

```js
const f=[0,1]; for(let d=2;d<=10;d++)f.push(f.at(-1)+f.at(-2));
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
let cases=0;
for(let d=1;d<=8;d++)for(let u=0;u<1<<(d+1);u++)for(let b=0;b<1<<(d+1);b++){
 const H=f[d+2]-1;
 let a=Array.from({length:d+1},(_,i)=>[(u>>i)&1,(b>>i)&1]);
 let x=a.map(([s,t])=>s*H+t), y=a.map(([s,t])=>s*(H+1)+t);
 for(let k=1;k<=d;k++){
   a=a.slice(1).map(([s,y],i)=>{const [r,x]=a[i];
     return r===s?[0,Math.abs(x-y)]:[1,r?x-y:y-x];});
   x=step(x); y=step(y);
   if(a.some(([s,t],i)=>x[i]!==s*H+t||y[i]!==s*(H+1)+t))throw Error("height chart");
 }
 cases++;
}
console.log(cases);
```

This is a bound for the perturbation needed to read the integer lift, not a bound on unperturbed prime-gap heights. The obstruction for any fixed residue palette remains: choose the permitted spike multiple past the exact K. Gilbreath remains open.
