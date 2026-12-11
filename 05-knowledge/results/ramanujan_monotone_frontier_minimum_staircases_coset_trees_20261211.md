# Protected cosets of monotone composite frontier gates: the minimum maps and the bank shape

**Proved.** On Z/q, let the allowed single-site maps be every translation of each of a finite nonempty family of weakly monotone cyclic degree +1 or −1 slices. Write `d_i` for the least cyclic period of the nonnegative step word obtained by orienting slice i positively. Put `D=lcm_i d_i`, `H=D Z/q`, and `r=q/D`. Each d_i divides q, so D does also. This refines the composite period/absorption calculation in the [monotone clock discussion](hadamard_monotone_cyclic_frontier_cosine_bound_20261211.md): the aim here is to determine the **physical maps and survivor sets**, not just when the pair clock decays.

1. The exact minimum rank of a nonempty composition is r. Its image is a single coset of H. If D=q, its possible minimum maps are precisely the q constants.
2. Suppose r≥2. A minimum map is necessarily a signed staircase
   `x -> c + eps*D*floor((x-s)/D) mod q`,
   where s is a cut phase modulo D, c is arbitrary, and eps is the orientation sign. The realizable phases are **exactly** the union J of positive-step positions after identifying each step with the edge from `x-1` to `x` and reducing x mod D. Thus the number of distinct minimum maps is
   `q*|J|` if r=2 or no slice reverses orientation, and `2*q*|J|` otherwise. Its physical fibers are cyclic consecutive blocks of size D.
3. For a one-sided local rule `F(u,a,c)=g_a(u)+c`, under independent fair background the stable width-m bank is an **r-branching tree of cosets**, in the order from the highest site to the lowest. Conditional on each chosen higher tuple there is exactly one coset of H available at the next site. This is not necessarily a product of fixed cosets.

## The quotient reaches the minimum

A positively oriented step word of period d_i has total d_i over one period, since it has total q over q positions. It follows on the lift that `g_i(x+D)=g_i(x)+eps_i D`. Every slice, and hence every composition, maps any H-coset bijectively to an H-coset; this gives the rank lower bound. It also induces a well-defined map of the single-site alphabet Z/D. On this alphabet the same step words have least periods d_i and total D per D positions.

Here is an independent existence check, using Hadamard's sine test on the quotient. For difference a in 1,...,D−1 the D possible a-window sums in each positively oriented slice have mean a. They are all a exactly when d_i divides a, by subtraction of consecutive windows. At least one slice has unequal windows. Strict integer smoothing, with the sine extended by zero at 0 and D, gives loss at least `delta(D)=2−2 cos(pi/D)` times the sine at a, in the *sum* over offsets of that slice. Negative orientation does not matter because the sine folds signed differences. Drawing a slice from the S equally weighted slices and a fresh uniform output translation makes the offset uniform conditional on the difference after the first step. Thus the quotient noncoalescence matrix has spectral radius at most `1−delta(D)/(S D)` for D≥2. The finitely many quotient pairs all coalesce almost surely under a shared iid word, by a union bound over pairs. Hence a finite word exists whose quotient image is one point and whose physical rank is r. D=1 gives rank q directly. The residual quotient clock bound agrees with the concurrently derived increment-interval bound; the classification below is additional.

## Why only some minimum staircases occur

A composition remains degree ±1 monotone after orienting the lift, and its D-step change on that lift is eps*D. At minimum rank the image is one H-coset, so its nonnegative increments are multiples of D. Total D per period forces exactly one jump of D and zeros elsewhere. This proves the staircase form. Its phase cannot be a flat edge of the first slice, because later composition never separates a pair already identified.

Conversely, choose a known minimum staircase M and any slice g with a positive oriented step on an edge of the desired phase s. For r≥2 that edge's two output values are distinct mod q: their oriented difference lies in [1,D]. A suitable output translation of g can place the two ends on opposite sides of a block boundary of M (for an increasing edge place the first end just before the boundary, and for a decreasing edge place the first end at the boundary). Thus M composed after that translated slice is minimum and has its unique cut at phase s. One can change its output constant arbitrarily by adding a common translation to the last letter of the word. If a reversing slice is available, postcomposing with it reverses the staircase without changing its cut, since that slice is bijective on the image coset. With no such slice every word is positive. Opposite signs coincide modulo q when r=2 and differ when r>2. This proves the count, including the endpoint cases D=1 and D=q.

For q=12, a single positive slice with step word (0,2,1) repeated four times gives D=3, r=4, and exactly **24** minimum maps. Adding a period-four slice such as the repetition of (0,2,1,1) instead gives D=12 and rank one. Period-three and period-four slices therefore erase everything when used together although neither does alone; they have no common nontrivial protected increment.

## From an output count to the physical bank

At every finite time and each site, fix a reachable tuple of higher outputs. Choose one initial configuration attaining it. Modifying just that site's initial symbol within its H-coset never changes the higher trajectory or its local guards. Its own H-coset therefore maps bijectively onto an H-coset. Allow all initial configurations giving the fixed higher tuple, and the possible next values are a union of H-cosets. This works at *every* time and does not assume one can close the spatial evolution on the quotient alphabet. The [finite-alphabet rank sweep](euclid_random_front_semigroup_synchronization_20261211.md) gives eventual exact size r^m with fair background. Each node of the ordered prefix tree already has at least r children by the finite-time argument; equality of the number of leaves forces exactly r at each node. Thus each union is a single coset in the stable bank.

Here is a four-symbol obstruction to replacing that tree with a box. Take q=4 with one guard a and `g_a(u)=2 floor(u/2)+floor(a/2) mod 4`. Every step word is the repetition of (0,2), so D=r=2. With zero right background and two free input sites u,v in increasing order, the next pair is
`(2 floor(u/2)+floor(v/2), 2 floor(v/2))`.
The stable bank is already `{(0,0),(2,0),(1,2),(3,2)}` and the next updates fix these four pairs. The lower coset changes with the upper physical symbol, even though the two upper symbols have the same quotient. This exhibits exactly the lost guard information. With the *extra* hypothesis that `g_a(u) mod D` depends only on the guard residues and `u mod D`, the spatial quotient does close. Its fair projected rule has minimum rank one (its complete slice family is just the projected family), so the rank sweep there makes the quotient word eventually unique; in that case the full stable bank is indeed a product of fixed cosets.

## Archive transfer and boundary

The [interacting tournament automata session](https://github.com/eliottcassidy2000/math/commit/e1a5a4841a23a95be60fcc94bd79f91054909298) separates an observable state from the physical marks used by later interactions. Here the marked higher symbol supplies the missing guard; the explicit four-symbol obstruction is not a tournament identification. The periodicity argument uses whole cyclic step words. The proof of [Allouche–Baake–Cassaigne–Damanik, §2.2 Lemma 1](https://arxiv.org/pdf/math/0106121) distinguishes a finite factor with an apparent period from an infinite period after sufficient overlap; we do not infer a protected increment from a short matching patch. Neither the spatial rank sweep nor the single-site quotient classification gives a discrepancy-language Helly bound, an unrestricted nonmonotone spectral optimum, or a Collatz conclusion.

## Replay

Exact subset-rank and image census on 2,376 banks, 13,281 sine rows checked numerically, and 484 minimum-map families checked for attainment by composition search. Includes the four-symbol bank.

```js
const mod=(x,q)=>(x%q+q)%q,gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
function period(s){for(let d=1;d<=s.length;d++)if(s.length%d===0&&s.every((x,i)=>x===s[i%d]))return d}
function build(s,sign=1){let z=0;return s.map(x=>{const y=mod(sign*z,s.length);z+=x;return y})}
function* weak(n,q,a=[]){if(n===1){yield [...a,q];return}for(let i=0;i<=q;i++)yield*weak(n-1,q-i,[...a,i])}
function check(ss,signs=ss.map(()=>1)){
 const q=ss[0].length, d=ss.map(period).reduce(lcm,1), r=q/d;
 const gs=ss.map((s,i)=>build(s,signs[i]));
 const seen=new Set([(1<<q)-1]);let rank=q,minsets=new Set();
 let rows=0;
 for(const m of seen){
   let cnt=0;for(let i=0;i<q;i++)cnt+=m>>i&1;
   if(cnt<rank){rank=cnt;minsets=new Set()}
   if(cnt===rank)minsets.add(m);
   for(const g of gs)for(let c=0;c<q;c++){
      let mm=0;for(let i=0;i<q;i++)if(m>>i&1)mm|=1<<mod(g[i]+c,q);
      seen.add(mm)
   }
 }
 if(rank!==r||minsets.size!==d)throw Error("image census");
 for(let a=0;a<d;a++){let m=0;for(let i=a;i<q;i+=d)m|=1<<i;if(!minsets.has(m))throw Error("coset")}
 const v=a=>Math.sin(Math.PI*mod(a,d)/d);
 const delta=2-2*Math.cos(Math.PI/d);
 for(let a=1;a<d;a++){
   let s=0;for(const g of gs)for(let u=0;u<q;u++)s+=v(g[(u+a)%q]-g[u]);
   if(s>(gs.length-delta/d)*q*v(a)+1e-10)throw Error("sine row");
   rows++;
 }
 return rows;
}
let n=0,rr=0;for(let q=2;q<=7;q++)for(const s of weak(q,q)){rr+=check([s]);n++}
const rep=(s,q)=>Array.from({length:q},(_,i)=>s[i%s.length]);
for(let q=2;q<=12;q++)for(let d=2;d<=q;d++)if(q%d===0){
 let s=Array(d).fill(1);s[0]=0;s[1]=2;
 rr+=check([rep(s,q),Array(q).fill(1)],[1,-1]);n++;
}
rr+=check([rep([0,2,1],12),rep([0,2,1,1],12)],[1,-1]);n++;
const xy=new Set();
for(let u=0;u<4;u++)for(let v=0;v<4;v++)
 xy.add(2*(u>>1)+(v>>1)+","+2*(v>>1));
if([...xy].sort().join(";")!=="0,0;1,2;2,0;3,2")throw Error("tree vs box");
console.log({banks:n,rows:rr});

function minMaps(ss,sg){
 const q=ss[0].length,d=ss.map(period).reduce(lcm,1),r=q/d;
 const gs=ss.map((s,i)=>build(s,sg[i])), gens=gs.flatMap(g=>Array.from({length:q},(_,b)=>g.map(x=>mod(x+b,q))));
 const J=Array.from({length:d},(_,i)=>ss.some(s=>s[mod(i-1,q)]>0)).filter(Boolean).length;
 const desired=r===1?q:q*J*(r>=3&&sg.includes(-1)?2:1);
 const seen=new Set(gens.map(a=>String.fromCharCode(...a)));let mins=0;
 for(const m of seen){
  const a=Array.from(m,x=>x.charCodeAt(0)),im=new Set(a);
  if(im.size<r)throw Error("rank");
  if(im.size===r){
    mins++;
    if(r>1){
     let j=[];for(let i=0;i<d;i++)if(a[i]!==a[mod(i-1,q)])j.push(i);
     if(j.length!==1||!ss.some(s=>s[mod(j[0]-1,q)]>0))throw Error("step cut");
    }
    if(mins===desired) return;
  }
  for(const g of gens)seen.add(String.fromCharCode(...a.map(x=>g[x])));
 }
 throw Error("not all minimum maps found");
}
let ideal=0;
for(let q of [4,6,8,9,10,12])for(let d=1;d<q;d++)if(q%d===0&&d<=4)
 for(const s of weak(d,d))for(const sign of [1,-1]){
  minMaps([rep(s,q)],[sign]);ideal++;
  minMaps([rep(s,q),Array(q).fill(1)],[1,sign]);ideal++;
 }
console.log({ideal});
```
