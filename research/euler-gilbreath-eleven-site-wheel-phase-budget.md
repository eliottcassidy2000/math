# Eleven-site seam charts: exact phase-budget frontier

Following [Gauss's common-phase interval law](https://github.com/eliottcassidy2000/math/blob/012404fc072e139006b5a4194d18f3d525fed9ee/research/gauss-gilbreath-all-seams-common-phase-exact-wheel.md), trade one slope against a bank of starting phases. Keep all twenty signed charts even when opposite signs give the same depth-three output.

For j=1,3,5,7,9 and u=0,1, let b_i=i mod 2 before j, b_j=u, and b_i=1-(i mod 2) after j. Each sign e=−1,+1 gives eleven prime offsets 2(si+e b_i), 0≤i≤10. A phase covers a chart if none of its sites vanishes at any prime ≤19; larger primes cannot obstruct eleven distinct forms. Use an odd start and CRT for the remaining primes. Exact frontier (minimum slope s≥2):

| Phase budget | Minimum slope |
|---|---:|
| 1 | Impossible |
| 2 | 6930 |
| 3 | 1365 |
| 4 or more | 15 |

Explicit odd phases modulo 9,699,690 for the three-phase optimum: 5,091,451; 2,536,169; 6,631,169. For the four-phase optimum: 5,374,069; 5,764,579; 3,232,259; 2,727,239.

## Exhaustive lower bounds and replay

Modulo 3, the two signs always require different phases: if 3 divides s, the respective safe nonzero residues are opposite; if not, an entire mod-3 color class on the long arm of an extreme seam rules out the slope even for that individual chart. In the latter assertion check the sites i=2,4,6 for j=1; all have the same b_i. Thus at most three phases requires at least one orientation to fit into a single phase. The finite test below computes the first slope supporting each orientation in one phase, and the first supporting all charts individually. The displayed phase banks attain those lower bounds. For two phases each orientation must fit in one; at 6930 both do and CRT supplies odd phases separately.

```js
const P=[3,5,7,11,13,17,19], C=[];
for(const e of [-1,1]) for(let j=1;j<=9;j+=2) for(const u of [0,1]){
 const b=Array.from({length:11},(_,i)=>i<j?i%2:i>j?1-i%2:u);
 C.push({e,b});
}
const ok=(c,p,r,s)=>c.b.every((v,i)=>(r+2*(s*i+c.e*v))%p!==0);
const exists=(p,f)=>Array.from({length:p},(_,r)=>r).some(f);
const first=f=>{for(let s=3;s<=6930;s+=3)if(f(s))return s;};
const one=(e,s)=>P.every(p=>exists(p,r=>C.filter(c=>c.e===e).every(c=>ok(c,p,r,s))));
if(first(s=>one(-1,s))!==1365 || first(s=>one(1,s))!==6930) throw Error('one sign');
if(!one(-1,6930))throw Error('two-phase upper');
if(first(s=>C.every(c=>P.every(p=>exists(p,r=>ok(c,p,r,s)))))!==15)throw Error('individual');
for(const [s,bank] of [[15,[5374069,5764579,3232259,2727239]],[1365,[5091451,2536169,6631169]]]){
 if(!C.every(c=>bank.some(r=>[2,...P].every(p=>ok(c,p,r,s)))))throw Error('bank');
}
```

This reduces the common slope by a factor 462 if four wheel classes are allowed instead of two. It is a local admissibility frontier, not a report of eleven consecutive primes. Given Dickson, CRT guards above the span on the omitted sites give consecutive-prime realizations chart by chart while preserving their assigned wheel phases.
