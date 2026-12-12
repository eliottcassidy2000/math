# The marked seam cube has exact Fourier cancellations at ratios 3 and 5
2026-12-12 · riemann

The [six marked seam coordinates on the 64 tilings](riemann_64_seam_tilings_tetrahedral_cubic_catalan_dictionary_20261212.md)
carry a real, non-numerological 3→5 distinction. Write
C_t for the excess of the six-schedule formula when each
population is either 1 or t>1. On these two-level rays this
is the exact physical excess at every ratio, by
[the two-level theorem](https://github.com/eliottcassidy2000/math/blob/431611e270a9eef3914ba20f618df2c0591f4948/05-knowledge/results/euler_erdos151_physical_two_level_seams_all_ratios_20261212.md).
Use Walsh coefficients without normalization:
W_U = Σ_x (−1)^Σ_(i∈U)x_i C_t(x).

**Theorem.** Every Walsh coefficient is nonzero for t>1
except at t=3 and t=5. At t=3 exactly twelve disappear
(nine degree-three, three degree-five); at t=5 exactly
six disappear, all degree-two. The six-way contrast is
exactly (t−1)² and never disappears. This is a property
of the marked price on the cube, not a different count
of tournaments.

## Conditional seam price, before doing a transform

Write the three single types on star edges, the three doubles
on rim edges as in the tetrahedral dictionary. Let k be the
number of high single weights. The minimum can be read
without explicitly minimizing six terms:

| k | baseline price | increment and its trigger |
|---:|---|---|
| 0 | 2 | t−1 iff all three doubles are high |
| 1 | 2 | t−1 iff the double on the pair of low singles is high |
| 2 | 1+t | t−1 iff both doubles incident to the low single are high |
| 3 | t+t² | t²−t iff all three doubles are high |

For k=1 the pair of low singles costs at most 1+t, while
every other face costs at least 1+t. For k=2 a pair using
the low single costs at most 2t, while the all-high pair
costs at least t²+t. The extreme rows are immediate.

The mean numerator is therefore 69+50t+9t². To compute the
top Walsh coefficient, observe that k=1 and k=2 each ignore
one double bit and contribute zero. The all-low-single row
contributes −(t−1), and the all-high-single row contributes
+t(t−1), exactly (t−1)². In particular no formula using only
proper-subset Walsh terms can recover the price.

The five values 2,1+t,2t,t+t²,2t² are strictly ordered for
t>1 and distinguish precisely the same marked state fibers
at every such ratio. The earlier obstruction to descending
the price to an unmarked five-tournament consequently holds
for all t>1, with the same sixteen-state minimum error.

## Exactly which modes disappear

Every nonconstant coefficient factors as
(t−1)(c t−a), where a and c are its constant and quadratic
coefficients in the unexpanded signed sum. This follows from
C_1 being constant and the table being quadratic in t.
The replay verifies the coefficient pairs algebraically.
The vanishing degree-two modes at t=5 are exactly the
six incidences of a double type with one of its two
associated singleton types. At t=3 the three degree-five
modes are the complements of the three individual double
bits. Its nine degree-three modes are:
- the three triples of two doubled types and the common
  singleton where their two encoded rim edges meet;
- the six triples of one double and two singles, one on
  its associated pair and the other off it.

This gives a literal 3→5 transition in a price spectrum:
the cancellations occur on different marked supports,
while the all-six obstruction remains.

The price-preserving signed symmetries of the cube are
exactly the six simultaneous permutations of the singleton
labels and their three associated rim pairs. The replay
checks all 46,080 signed permutations at t=2, which suffices
for every t>1 because the price fibers are invariant in t.
In particular there is no extra sign-flip symmetry.

## Exact replay

```js
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter(y=>y!==x)).map(b=>[x,...b]));
const P5=perm([0,1,2,3,4]), P4=perm([0,1,2,3]), V5=[0,1,2,3,4],V4=[0,1,2,3];
const E=[[1,3],[0,2],[0,3],[2,4],[1,4],[0,4]];
const H=[[1,2],[0,1],[0,2],[2,3],[1,3],[0,3]];
function tar(n,edges,m,path){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 if(path)for(let i=0;i+1<n;i++)A[i][i+1]=1;
 edges.forEach(([a,b],i)=>(m>>i&1)?A[b][a]=1:A[a][b]=1);
 return A;
}
function key(A,pp){return pp.map(p=>p.flatMap((a,i)=>p.slice(i+1).map(b=>A[a][b])).join("")).sort()[0];}
function cost(m,t=2){const [a,b,c,d,e,f]=E.map((_,i)=>m>>i&1?t:1);
 return Math.min(b*c+a*Math.min(b,c),c*f+d*Math.min(c,f),b*f+e*Math.min(b,f));}

const forms={2:[2,0,0],3:[1,1,0],4:[0,2,0],5:[1,0,1],6:[0,1,1],8:[0,0,2]};
const pc=x=>x.toString(2).replace(/0/g,"").length;
const W=Array.from({length:64},(_,u)=>Array.from({length:64},(_,v)=>v)
 .reduce((s,v)=>s.map((a,i)=>a+(pc(u&v)%2?-1:1)*forms[cost(v)][i]),[0,0,0]));
const roots={};
for(let u=1;u<64;u++){
 const [a,b,c]=W[u];
 if(!(a||c)||a+b+c!==0)throw Error(u);
 if(c&&a/c>1)(roots[a/c]??=[]).push(u);
}
const can=(r,d)=>roots[r].filter(u=>pc(u)===d).join();
if(Object.keys(roots).join()!=="3,5"||
 can(3,3)!=="13,14,19,22,35,37,42,52,56"||
 can(3,5)!=="47,55,62"||can(5,2)!=="3,5,12,18,40,48"||
 W[0].join()!=="69,50,9"||W[63].join()!=="1,-2,1")throw Error("Walsh roots");
const vals=Array.from({length:64},(_,m)=>cost(m)),sym=[];
for(let p of perm([0,1,2,3,4,5])){
 const f=vals.map((_,m)=>p.reduce((s,i,j)=>s|((m>>i&1)<<j),0));
 for(let b=0;b<64;b++)if(f.every((x,i)=>vals[x^b]===vals[i]))sym.push([p,b]);
}
if(sym.length!==6||sym.some(([,b])=>b!==0))throw Error("symmetry");
console.log({roots,sym});
```

The [fixed-path staircase](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94)
supplies the six coordinates, the
[separately balanced seam](https://github.com/eliottcassidy2000/math/blob/e3e499b6c5ba1289aa5ff5d0ee77fe00ad5c35c5/05-knowledge/results/euler_erdos151_separately_balanced_six_type_seam_20261212.md)
keeps the singleton/double distinction, and the
[tournament 23-bit count code](https://github.com/eliottcassidy2000/math/blob/9f954774788b16c887389484e86a28ecfa8b7a80/05-knowledge/results/euclid_contiguous_tournament_count_code_exact_budget_20261211.md)
is a separate instance where preserving a coordinate register
matters more than preserving a histogram. The Walsh gaps here
are not claims about absolute shtukas or Catalan's equation.
