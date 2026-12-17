# Exact adaptive divisor readout in the multiplication-zero wedge

[The fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/7e26c91a9787bc2964bab7212368b4c1db460d72/research/modular-zero-wedge-minimal-valuation-column-banks.md) reads each threshold once. What if a query can depend on earlier responses? Here the unknown row is one named proper divisor of n, including 1; a physical column b asks whether u=n/gcd(b,n) divides it. For mixed n=∏p_i^e_i the exact clean adaptive budget using prime-power columns is
```
Σ_i ceil(log₂(e_i+1)).
```
For pure n=p^e it is instead ceil(log₂ e), including a zero cost when e=1. All clean upper bounds can use distinct physical columns.

**Upper bound.** Query just the thresholds on each prime axis, using binary search on its exponent. The observer may ignore the restriction that the all-maximal vector is not allowed. For a prime power drop the absent final exponent instead. Every step uses a fresh threshold within that search branch.

**Why a mixed column cannot save a read.** For all axis thresholds, the coordinate queries are binary cuts of a box. A full box with side lengths s_i has exact threshold cost Σc_i with c_i=ceil(log₂ s_i), by choosing a side of size at least half on each cut. A box with just its top corner missing has the same cost whenever two or more axes have length ≥2. To see this, induct on box volume. If the first cut is in axis i, let l be the lower length and u=s_i−l the upper length. The lower branch is a full box. If c_i=1, or if l>2^(c_i−2), its cost is at least Σc_i−1. Otherwise c_i≥2 and u>2^(c_i−2), so u≥2 and its log ceiling falls by at most one. The upper box still has at least two active axes and still omits only its top; induction gives the same lower bound. Including the first read yields Σc_i. Trivial cuts can be dropped.

A general column u can test simultaneous thresholds, so the threshold-box argument alone is not enough. For its “yes” branch the domain is an upper box with the top deleted. If some tested lower complement along a single axis has l>2^(c_i−2) (or has c_i=1 and l>0), it lies entirely in the “no” branch and is a full subbox of potential at least Σc_i−1. The remaining case subtracts at most 2^(c_i−2) from each tested axis, which individually costs up to one unit but might cost several in total. The strict lower bound above therefore applies to **prime-power columns only**. The unrestricted case with general mixed columns is a separate question. For n with only two active axes of lengths 3 and 3, all mixed columns can nevertheless be checked exactly: a query must make a 4/4 split of the 8 proper divisors to achieve three reads. Thresholds (1,1) give four yes in the full box and three after deleting the top. Pure thresholds give 3/5 or 6/2; thresholds with any exponent 2 in a mixed query make at most 1 yes. Thus n=p²q² needs four even with mixed columns. In particular modulus 36 is a first-42 example with eight rows but not a three-read binary observer.

## Exact first-42 mixed-query contrast

Remove the unit row as well. For modulus 36, a root query of type 6 splits the seven rows into {6,12,18} and {2,3,4,9}. In the first part, tests 4 and 9 suffice; in the second, query 2 then use 4 or 9. Three reads are optimal by counting. The executable minimax census below certifies the sharp four-read lower bound when only prime-power queries are allowed. It also checks that 36 is the sole modulus through 42 where adding mixed queries improves clean adaptive depth, in either of the two row conventions.

```js
const table=(()=>{ const products=[];
for(let n=2;n<=42;n++){
 const rows=Array.from({length:n-1},(_,k)=>k+1).filter(k=>n%k===0),types=rows.slice(1), V=types.map(u=>rows.reduce((m,d,j)=>d%u===0?m|1<<j:m,0));
 function solve(A,cols){let mem=new Map();function f(x){if(!(x&(x-1)))return 0;if(mem.has(x))return mem.get(x);let d=Infinity;for(const m of cols){let a=x&m;if(a&&a!==x)d=Math.min(d,1+Math.max(f(a),f(x^a)));}mem.set(x,d);return d;}return f(A);}
 const pp=u=>{let p=2;while(u%p)p++;while(u%p===0)u/=p;return u===1};
 let a=(1<<rows.length)-1; let d=solve(a,V),d2=solve(a,V.filter((_,i)=>pp(types[i]))),no=solve(a^1,V),no2=solve(a^1,V.filter((_,i)=>pp(types[i])));
 products.push([n,d,d2,no,no2]);
}
return products;})();
if(JSON.stringify(table.filter(([n,d,p,e,q])=>d!==p||e!==q))!=="[[36,4,4,3,4]]")throw Error("first 42");
```
