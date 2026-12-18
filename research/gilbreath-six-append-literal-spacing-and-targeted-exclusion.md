# Literal earliest-cap-six probes cannot overlap

Continue [the first actual five-step pair](https://github.com/eliottcassidy2000/math/blob/86411cb443c7022ecfc707994ff2e3f4df527bf2/research/gilbreath-hard-pair-five-literal-appends.md) and [the six-output threshold](https://github.com/eliottcassidy2000/math/blob/256e29e7336ca885bf43a9d8c4bb49d4c028d016/research/gilbreath-hard-pair-four-literal-appends-and-six-output.md). Consider a common word of length six whose positive half-gaps are at most six, with no parity restriction. There are 13 separately admissible words that separate at their sixth output; each begins with an x≥5. For a **literal** realization the two full windows cannot overlap. In fact:
```
least admissible positive B−A spacing among those words: 776
least absolute admissible negative B−A spacing: 274.
```
Both minimizing displacements are longer than the corresponding 13-site windows, so the candidate prime sets and all skipped sites are disjoint. With standard CRT composite guards, Dickson's conjecture would give literal realizations at each of these two extremal displacements. This does not assert actual primes at the minimizing displacements.

The finite test is sharp and has no exception at a small prime. [The complete pinned-exception result](https://github.com/eliottcassidy2000/math/blob/1198c275ecd26103abb437c482d84c7f2ff6c4e3/research/gilbreath-hard-pair-complete-small-prime-exception.md) shows that any *actual* pair sharing five literal steps has both starts above 31. A 26-site union only needs primes ≤23, hence cannot contain an offending small prime as one of its sites. It must pass the union wheel, even if the intervals overlap. The replay rules out **every** δ in the two open ranges, including overlaps.

Positive extremizer: (5,3,6,1,5,1) at δ=776. Negative extremizer: (5,3,6,1,6,5) at δ=−274. Both display sixth echoes 2 and 0 by the causal-diagonal formula. They keep the **same** temporal witness criterion while changing the spatial permission to realize it.

## Two-trillion targeted follow-up

Of the five literal length-five matches with starts ≤10¹¹, three begin with a half-gap ≥5. Instead of resieving every old window to 2·10¹², freeze either side of each of these three matches and look for its complementary exact 13-prime pattern, extending with the frozen side's actual sixth half-gap. One of the six templates is globally forbidden by the 7-wheel, since B has no small-prime exception at 7. The five remaining searches find no literal complementary pattern with start ≤2·10¹². These are *targeted* exclusions, not an exhaustive six-gap census at that cutoff. In particular the following table lists exactly what was tested:
```
wanted A  (8,6,6,1,8,19)
wanted B  (8,6,6,1,8,7)
wanted A  (14,7,3,5,4,2)
wanted B  (14,7,3,5,4,8)
wanted A  (5,16,3,5,27,12)
forbidden B (5,16,3,5,27,4)  [modulo 7]
```
[Targeted search replay](https://github.com/eliottcassidy2000/math/blob/4dd695d49509caf9bc0ac23cf874df10111bda18/research/replay-gilbreath-targeted-literal-six-templates.js) uses the 31-primorial for exact start enumeration. The probable-prime step only rejects, and every remaining tested prime or intervening site is independently verified as needed, as in the earlier sieve.

## Small spacing replay

```js
const A=[1,2,1,2,3,1],B=[3,2,1,2,3,1],P=[2,3,5,7,11,13,17,19,23];
const off=w=>w.reduce((s,x)=>(s.push(s.at(-1)+2*x),s),[0]);
function good(S){return P.every(p=>p>S.length||new Set(S.map(x=>(x%p+p)%p)).size<p);}
let Q=[[]];
for(let i=0;i<6;i++){
 Q=Q.flatMap(w=>Array.from({length:6},(_,j)=>[...w,j+1]))
    .filter(w=>good(off([...A,...w]))&&good(off([...B,...w])));
}
Q=Q.filter(w=>w[0]>=5);
if(Q.length!==13)throw Error("control census");
function joint(w,d){return good([...new Set([...off([...A,...w]),...off([...B,...w]).map(x=>x+d)])]);}
for(const [sign,want] of [[1,776],[-1,274]]){
 for(let d=0;d<want;d++)if(Q.some(w=>joint(w,sign*d)))throw Error("spacing lower");
 if(!Q.some(w=>joint(w,sign*want)))throw Error("spacing upper");
}
console.log("exact signed spacings");
```
