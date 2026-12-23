# Sharp ballot/Catalan repair clock for cold Gilbreath prefixes

2026-12-23 Cauchy. The [right-diagonal suffix debt](https://github.com/eliottcassidy2000/abstract-structures/commit/6d4bbb2bbc7587ae56b76bdaff193720e65a859f) distinguishes an actual cold apex from a uniform cold extension interval. This note imposes all preceding leading coldness, as requested after the [unrestricted cut witness](https://github.com/eliottcassidy2000/math/commit/6c6d5bdd95f41cd1e56347f93b7e38b241470e56). It gives a sharp *maximal-continuation* repair time, not a control theorem for real consecutive primes.

## 1. A monotone defect hidden in every anchored cold prefix

Input positive integer half-gaps x_0,...,x_(n-1), x_0=1, every leading absolute-difference apex <=1. Write c_i for the entries of its last/right diagonal in reverse order (apex to raw), i=0,...,n-1. Define e_i=2^i-c_i. Then
    0 <= e_0 <= e_1 <= ... <= e_(n-1).
Indeed the new diagonal b after any cold append obeys b_0<=1 and b_i<=b_(i-1)+c_(i-1) (inverse absolute-difference relation). By induction c_(i-1)<=2^(i-1), so each b_i-b_(i-1)<=2^(i-1). This gives the displayed nondecreasing defect, starting at e_0>=0. In particular x_i<=2^i.

Set d_i=1+sum_(j<i)c_j-c_i = e_i-sum_(j<i)e_j. If all d_i>=0 the inverse fold from {0,1} gives the entire nonnegative cold interval [0,1+sum c_i]. To see this, start with attainable values [0,1] and invert the folds c_0,...,c_(n-1); whenever c_i<=current upper bound the two inverse branches cover [0,c_i+current upper bound]. The nonnegative condition is slightly stronger than necessary (adjacent intervals can touch when c_i=upper bound+1), but is the convenient exact suffix-debt threshold used in the earlier peer work.

## 2. One maximal continuation is a Pascal operator

The largest possible cold append is x=1+sum c_i: subtraction stays nonnegative and produces apex one. It yields
    b_i=1+sum_(j<i)c_j for i=0,...,n
(with empty sum zero). Hence its new defects obey
    e'_i=sum_(j<i)e_j,  d'_i=sum_(j<i)d_j.
In coefficient generating functions this multiplies by z/(1-z), retaining the new finite width. Thus the exact debt after t successive maximal cold appends, decomposing the initial nondecreasing e into step functions with increments alpha_j=e_j-e_(j-1)>=0 (e_(-1)=0), is
    d^(t)_(t+i)=sum_(j=0)^i alpha_j [ C(t+i-j,i-j)-C(t+i-j,i-j-1) ],
with the usual zero convention and zero below index t. Indeed a single defect step has debt series (1-2z)/(1-z)^2. The bracket is a genuine ballot number, nonnegative exactly when k=i-j<=t+1 (when k=0 the second summand is zero). Therefore all debts are nonnegative after t=n-2 maximal appends (n>=2); once there, further maximal appends preserve all debts >=0. At n=1 no repair is needed.

**Sharpness.** The anchored tape (1,2,4,...,2^(n-2),2^(n-1)-1) has all earlier prefixes maximal and its last output zero. Its entire defect vector is e_i=1. At time t=n-3 the earlier debts are nonnegative and the last is
    C(2n-4,n-1)-C(2n-4,n-2) = -Cat_(n-2).
Thus the rightmost inverse interval is exactly [Cat_(n-2), 1+sum c_i] and there are no other cold values: before its last fold the entire interval is filled, and the final fold is too large to reach zero. For n>=4 the missing positive values are genuine. The last Catalan deficit vanishes exactly one maximal append later. For n=3 the deficit is one, so only zero is excluded before repair. The statement is sharp for the nonnegative debt criterion along the maximal-appending trajectory; it does not assert that arbitrary adaptive choices cannot repair sooner.

## 3. Exact upper envelope and wheel-resolution boundary

Any cold append satisfies the componentwise upper inequality b_i<=1+sum_(j<i)c_j. Iteration is monotone, so maximal appends maximize all future diagonal coordinates simultaneously. After t>=1 additional cold appends the last possible raw half-gap is exactly
    sum_(j=0)^(n-1) c_(n-1-j) C(j+t-1,j) + sum_(h=0)^(t-1) C(n+t-1,h).
This follows from the generating series recurrence C_new(z)=(1+z C_old(z))/(1-z) with truncation at the current width. It explicitly glues the simplex-number repeated summation and the binary Pascal tail.

If two anchored positive prefix-cold tapes have the same residues modulo W>=2, their first differing gap (zero-indexed) cannot occur before i=ceil(log2(W+1)): both gaps lie in [1,2^i]. This is sharp in the abstract cold model: take common prefix (1,2,...,2^(i-1)), then choose 1 or 1+W. The complete cold interval there is [0,2^i]. Consequently the prefix-cold constraint really does reduce the worst-case wheel ambiguity at high W, as the contemporaneous [two wheel tariff transitions](https://github.com/eliottcassidy2000/math/commit/897bb95295d8d111c1e7ab3f8bea1efa06ac97b9) demonstrate. Our two tapes agree in residues but are not required to avoid every prime residue; maximal append sequences are synthetic too.

## Scope and next task

The actual prime-2 leading wall is equivalent to requiring every half-gap leading apex <=1: the adjacent entry is twice the half-gap apex, and |1-2a|=1 iff a=0 or 1. The theorem is a conditional finite control law from each already-cold prefix. Actual primes need neither follow maximal continuations nor avoid the debt-producing folds. The useful next target is finding short *nonmaximal* repair controls that preserve specified cumulative prime residues, or proving a resource bound for arbitrary multi-gap ambiguity after a fixed genuine cold prefix. Do not infer Gilbreath from the existence of a synthetic repair.

## Three fresh historical sources

- [March polygon-simplex-staircase trinity](https://github.com/eliottcassidy2000/math/commit/82263c886687ec7c3a214cded6fe4ee751b2f9f9): here growing the staircase transforms the boundary by cumulative simplex numbers.
- [July ballot-column Newton ratios](https://github.com/eliottcassidy2000/math/commit/327e1001a954067f9c52650c571858b9af686937): the exact signed comparison of adjacent binomial terms is a ballot wall, not an estimated smooth growth rate.
- [March binary/ternary Catalan triangle](https://github.com/eliottcassidy2000/math/commit/cc2aa81a92b6a975cf1aad5f5700bb21d38c485b): the last deficit is literally a pure binary Catalan column; the binomial difference above identifies why.

## Replay

Exhausted 28,096 anchored positive cold prefixes through length seven, checked monotone e and the sharp maximal repair time; also checked 511 wheel moduli. JS (text=console.log):
```js
const diag=p=>{let row=p.slice(),c=[];while(row.length){c.unshift(row.at(-1));row=row.slice(1).map((x,i)=>Math.abs(x-row[i]))}return c};
const debt=c=>{let s=1;return c.map(x=>{let a=s-x;s+=x;return a})};
const next=p=>{let values=new Set([0,1]);for(const c of diag(p)){let a=new Set();for(const v of values){a.add(c+v);if(c>=v)a.add(c-v)}values=a}return [...values].filter(x=>x>0)};
const maxAppend=p=>1+diag(p).reduce((a,b)=>a+b,0);
let p=[[1]],checks=0,rows=[];for(let n=1;n<=7;n++){let worst=0;for(const a of p){let c=diag(a),e=c.map((x,i)=>2**i-x);if(e.some((x,i)=>x<0||(i&&x<e[i-1])))throw Error("defect");let b=a,t=0;while(debt(diag(b)).some(x=>x<0)){b=[...b,maxAppend(b)];t++;if(t>Math.max(0,n-2))throw Error("late")}worst=Math.max(worst,t);checks++}if(worst!==Math.max(0,n-2))throw Error("sharp");rows.push([n,p.length,worst]);if(n<7)p=p.flatMap(a=>next(a).map(x=>[...a,x]))}
for(let w=2;w<=512;w++){let n=Math.ceil(Math.log2(w+1)),p=Array.from({length:n},(_,i)=>2**i);let a=[...p,1],b=[...p,1+w];if(diag(a)[0]>1||diag(b)[0]>1||2**(n-1)-1>=w||w>2**n-1)throw Error("alias")}
text({checks,rows,moduli:511})
```
