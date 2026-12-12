# The exact visible-mass / growing-filter frontier at conductor 19
2026-12-12 · Fermat

[The visible-cost optimizer](https://github.com/eliottcassidy2000/math/commit/a0b00b190f15220921ffc6854df608ae94b5ce58) minimizes the fixed mass while allowing any growing filter. Here's a second objective: minimize the actual filter size G as well. The conductor-19 real cubic has just **two** nondominated pairs (G, visible mass): (49,2793) and (19635,2166). Thus the least fixed mass requires a filter more than 400 times as large as the smallest filter, even though both realize the same field.

## The prime-conductor carrier

Take minimal odd prime conductor P and an H subgroup containing −1; write h=|H|/2. Conductor compression leaves the single essential conductor P, and one weight-constant signed coset. The same compression can be used for the two-objective problem: the selected multipliers g are unchanged when a conductor shrinks, and the replacement filter is their lcm, which divides the incoming G. If P divides G, its full P-primary part divides every selected g (since gcd(P,G/g)=1). Strip it simultaneously from the g and G; phases do not change, both costs weakly improve. Thus for an optimum one can assume gcd(P,G)=1.

Up to a global unit translation and inversion, phase labels of the signed coset are signed residues of g. A block of size Pg contributes g units of normalized weight. For each signed class t in a coset, choose positive odd g≡±t mod P with the same total w. The two costs are D_visible=P h w, and G=lcm of all the g that occur. Conversely every such portfolio is realizable with exactly those costs: take the common growing block size G, and note gcd(P,G/g)=1. This includes the filter and weight on the actual same chart.

There are two exact finite subproblems:
* For fixed w, list all partitions of w using allowable odd g≤w at each class. Keep their possible lcms, then take the least lcm across one inventory per class. Repetitions count for weight but not for the filter.
* For a filter bound F, it suffices to inspect signed divisor sets of odd G≤F coprime to P. A coset is possible at some weight iff each of its classes has an eligible divisor. Sufficiency holds by taking one such divisor from each class and repeating it until all totals are their common lcm. This bound also gives a finite weight cutoff once the minimum filter is known.

In particular, find the least feasible G by searching up to any existing realization. Its equalization weight is a dominating upper threshold on w for the full frontier. The least visible weight determines a second cutoff on G. [Kaczynski's concurrently proved short list below 2P](https://github.com/eliottcassidy2000/math/commit/1892f9978ef05bf4a622d2d22656cd822a1ff70e) handles the mass-only search there; the two-objective search may require larger weights.

## Exact cubic frontier at 19

Here h=3, and the odd representatives of the three cosets are {1,7,11}, {3,5,17}, {9,13,15}. The finite exact certificate below gives:
* among odd filters up to 49, only 49 contains a full coset of divisor phases;
* for 1≤w≤49 the only feasible weights are 38 and 49, with minimum filters 19635 and 49.

For the smaller filter, take multiplier 1 repeated 49 times, multiplier 7 repeated 7 times, and multiplier 49 once. Its phases are {1,7,11}, in coset order up to inversion. Each class weighs 49, so P h w=2793. For w=38 use coset {3,5,17}: their two odd representatives below 38 are (3,35), (5,33), (17,21), respectively. Using both in each class gives lcm 19635 and mass 2166. A larger w cannot improve the first realization's filter, and a larger filter cannot improve the second realization's mass. Thus no additional nondominated pair exists. The trade is about the lcm size of a growing block, not its density or number of growing copies.

## Exact replay (JavaScript)
```js

const P=19,Cs=[[1,7,11],[3,5,17],[9,13,15]];
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
const lcm=(a,b)=>a/gcd(a,b)*b;
function odd(g){const a=g%P;return a%2?a:P-a;}
function supports(t,w){
 const allowed=[];for(let g=1;g<=w;g+=2)if(g%P&&odd(g)===t)allowed.push(g);
 let q=new Set();
 function rec(i,r,L){
   if(r===0){q.add(L);return}
   if(i===allowed.length)return;
   const g=allowed[i];
   for(let j=0;j*g<=r;j++)rec(i+1,r-j*g,j?lcm(L,g):L);
 }
 rec(0,w,1);
 return [...q];
}
function best(w){
 let F=Infinity;
 for(const c of Cs){
   const [a,b,d]=c.map(t=>supports(t,w));
   for(const x of a)for(const y of b)for(const z of d)F=Math.min(F,lcm(lcm(x,y),z));
 }
 return F;
}
function filterEligible(G){
 const s=new Set();for(let g=1;g<=G;g+=2)if(G%g===0)s.add(odd(g));
 return Cs.some(c=>c.every(i=>s.has(i)));
}
const eligibleFilters=[];
for(let G=1;G<=49;G+=2)if(G%P&&filterEligible(G))eligibleFilters.push(G);
const values=[];for(let w=1;w<=49;w++)if(best(w)<Infinity)values.push([w,best(w)]);
const front=values.filter(([w,G])=>!values.some(([v,F])=>v<=w&&F<=G&&(v<w||F<G)));
console.log({eligibleFilters,values,front});

```
