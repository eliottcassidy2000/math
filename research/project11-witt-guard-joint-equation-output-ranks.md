# Exact joint equation and output ranks of a Witt precision trace

This sharpens [Hardy's characterization of traces](https://github.com/eliottcassidy2000/absolute-shtuka/blob/242699b16c34ce6b7eef41e6234e2afc2c20e53d/sources/all-marked-output-witt-precision-profiles.md) and [Weil's minimal equation rank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/fda16377a58c1198dc070f2c9e577f1b728997b7/notes/weil-sharp-smith-rank-of-witt-guard-profile.md). A guard trace d(h) is the sharp number of extra input digits to guarantee a genuine output modulo p^h for a fixed integral linear system and marked output, measuring against the **actual** output image of the exact kernel. It is nonnegative, eventually constant, and can drop by at most one per step. Put d(0)=0.

## Two exact resources, attained simultaneously

The least independent equation rank is the number of strict rises (including a positive start). The least number of marked output coordinates is
```
the number of maximal consecutive runs of strict drops
+ 1 if the eventual guard is positive.
```
These two minima can be attained in the same presentation. In particular a fixed scalar output has a much stronger condition than the generic one-step inequality: the guard is nondecreasing until its one torsion cap and then decreases by exactly one per step to zero if positive there. With no torsion cap it is nondecreasing and eventually constant. The zero trace can be represented by the zero output, or by a single trivial read if the scalar port is part of the specification.

## Lower bound on output coordinates

In the local Smith form of the output quotient, each coordinate has one cap b (b=∞ for a free coordinate). A constrained equation direction of exponent e with output valuation v activates at h=v+1, has guard e−v up to h=b, and then guard max(0,e−v−(h−b)). Contributions with v≥b are zero. Thus one output coordinate has a nondecreasing guard up to b, and afterward falls by one per step until zero: all its terms activate no later than b. The global guard is their maximum. At the start of a strict-drop run, some coordinate attaining the old guard must already be in its descending phase; that coordinate has fixed value h+d(h) as long as its guard is positive afterward. Distinct strict-drop runs have distinct such plateau values, because h+d(h) increases between runs. A free coordinate alone can give a positive eventual guard. This proves the stated output lower bound. The equation lower bound is Weil's: each Smith direction can rise only once, when it first becomes visible.

## Construction meeting both lower bounds

For each strict rise q use a single constrained input x_q and one equation p^{e_q} x_q=0, e_q=q−1+d(q). Partition the graph into nondecreasing blocks separated by descending runs. A block ends at the index b just before the next descent and starts at the last index s of the previous descent (or 1 at the beginning). Use exactly one output coordinate for each block ending at a downward run, and one free coordinate for the final block if its eventual guard is positive. For finite b insert an unconstrained input y_b with output coefficient p^b, so the genuine output image in that coordinate is p^b O. There is no such term for a free coordinate.

For each rise q inside that block after its start, put coefficient p^{q−1} on x_q in that coordinate. The term gives guard d(q) starting at q, maintains it to b, and drops after b, never exceeding the trace. To read a positive starting value d(s) inherited from an earlier descent, use the most recent rise q≤s and coefficient p^{e_q−d(s)}. Its activation is at q+d(q)−d(s)≤s by the unit-drop bound. No intervening rise occurred between q and s, so this earlier activation never exceeds the trace there. For s itself a rise the same formula gives p^{s−1}. Every selected valuation is strictly below its finite cap. The prepared coordinate reads the whole nondecreasing block. At its right endpoint it also reads every subsequent depth in the descending run, because the recorded decline is exactly one per step; later it never overshoots. Coordinates of the different blocks may reuse the same x_q, but have separate y_b. Thus the true output quotient is precisely the coordinatewise collection of the prescribed caps, and the two capacities are simultaneously sharp. All coefficients are ordinary integers.

Example: 3,3,2,2,4,3,2,2,… needs two equations and three output coordinates (two descending runs plus one continuing free read). The number of slots needed for a single terminal scalar must not be inferred from the flexibility of larger output tuples. Conversely a recorded profile with two descent runs refutes a fixed scalar read without refuting a larger marked output. In the released proof the point-coordinate precision and the single final residue read are different; this test applies only if one actually compares the same scalar row at varying depths.

Replay: all 25,213 eight-term bounded traces satisfying the drop rule, continued constantly, agree with the simultaneous construction.
```js
function check(vals){
 const d=[0,...vals], n=vals.length, rises=[], E=[], B=[];
 for(let h=1;h<=n;h++)if(d[h]>d[h-1]){rises.push(h);E.push(h-1+d[h]);}
 for(let s=1;s<=n;){
  let b=s;while(b<n&&d[b+1]>=d[b])b++;
  if(d[b]>0){
   let R=new Map;
   if(d[s]>d[s-1] || d[s]>0){
    if(d[s]===0){}else{
     let j=rises.findLastIndex(q=>q<=s);R.set(j,E[j]-d[s]);
    }
   }
   rises.forEach((q,j)=>{if(q>s&&q<=b)R.set(j,q-1);});
   B.push([b==n?Infinity:b,R]);
  }
  if(b===n)break;
  s=b+1;while(s<n&&d[s+1]<d[s])s++;
 }
 for(let h=1;h<=n+8;h++){
  let v=0;
  for(let [b,R] of B)for(let [j,w] of R) {
   if(w>=b)throw Error('cap');
   if(w<Math.min(h,b)) v=Math.max(v,E[j]-w-Math.max(0,h-b));
  }
  if(v!==d[Math.min(h,n)])throw Error([vals,h,v,B]);
 }
 let drops=0;
 for(let h=1;h<n;h++)if(d[h+1]<d[h] && (h===1||d[h]>=d[h-1]))drops++;
 if(B.length!==drops+ +(d[n]>0))throw Error('output count');
}
let checks=0;
function enumr(x){if(x.length===8){check(x);checks++;return;}
 for(let a=0;a<=4;a++)if(!x.length||a>=x.at(-1)-1)enumr([...x,a]);}
enumr([]);console.log(checks);
```
