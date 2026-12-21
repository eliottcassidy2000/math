# Cubic five-omission tables: the unique height-five extremizer is a pentagon

A *pure* five-omission height table h assigns each subset of five omitted labels a nonnegative integer. Every proper subset has height 0 or 1; the full subset has height H>=2. The integer multilinear degree is at least 3, since the multilinear reduction of h(h−1) is H(H−1) times the five-bit AND. This is an abstract Boolean-cube model, not an assertion that every admissible table can be realized by prime omissions.

**Theorem.** In degree 3, H<=5. Equality determines a unique table up to relabeling. Its 2-subset values are the edges of a five-cycle:
```
rank of subset  0   1     2       3   4   5
height          0   1   C5 edge   0   1   5
```
Thus the pentagon is forced by the integer degree condition, not by the name of the five-label carrier. The full census of cubic tables is:

| Full height H | Labeled tables | Up to permutation |
|---:|---:|---:|
| 2 | 187,820 | 1,805 |
| 3 | 36,560 | 397 |
| 4 | 2,210 | 36 |
| 5 | 12 | 1 |

## Why a cycle appears

Symmetrize h by averaging over all label permutations. The resulting p(t), as a function of Hamming weight t, is a univariate polynomial of degree at most three: the average of a degree-j monomial is choose(t,j)/choose(5,j). Interpolation at t=0,1,3,4 gives
```
p(5) = -2 p(0)/3 + 5 p(1)/3 - 10 p(3)/3 + 10 p(4)/3 <= 5.
```
Equality requires p(0)=p(3)=0 and p(1)=p(4)=1. The pointwise binary condition forces those four entire ranks to be constant. Interpolating at t=2 then gives p(2)=1/2, so the graph of rank-two ones has five edges. For each four-set S, the degree-four coefficient is |E(S)|−3, hence each four-set induces exactly three edges. Deleting any vertex therefore removes exactly two edges. The graph is 2-regular on five vertices and must be C5. Conversely that table has all degree-four coefficients zero, and its degree-five coefficient is H−5=0. Its degree is exactly three by the general lower bound. The number of labeled cycles is 5!/10=12.

## Exact census and scope

For a Boolean subset table, each forbidden coefficient is an alternating sum over submasks. For the five 4-subsets and the full set, form the six linear constraints. Under any permutation of the five labels, a fixed table is constant on each orbit of proper subsets. Sum the corresponding six coefficient columns within each orbit and split those orbit bits in half. A meet-in-the-middle exact integer sum counts all fixed tables; Burnside's lemma gives the quotient counts. No canonical representatives or numerical optimizers are required.

The [two zero-fifth-coefficient prime witnesses](https://github.com/eliottcassidy2000/math/blob/bca7421e01eb63ad630baf2c0005219c31a4fa86/research/hadamard-gilbreath-pure-fifth-order-five-clean-appends.md) have actual degree 4, not 3. An additional finite scan at the first 64 actual odd-prime prefixes, choosing five omissions among the next 15 prime sites and observing 16 sites, found 233 pure delayed failures (the first failure must follow all omissions, and every proper subset must stay binary through the 16-site horizon). Of 192,192 omission masks tested, the pure failures have degree 4 in 47 cases and degree 5 in 186. This does not exclude eventual prime realizations of the cubic patterns. None of these omission tapes is a counterexample on the actual consecutive primes.

## Census replay

```js
const rows=[15,23,27,29,30,31];
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const C=Array.from({length:31},(_,m)=>rows.map(r=>(m&r)===m?(pop(r^m)&1?-1:1):0));
const perms=[
 [[0,1,2,3,4],1],[[1,0,2,3,4],10],[[1,0,3,2,4],15],
 [[1,2,0,3,4],20],[[1,2,0,4,3],20],[[1,2,3,0,4],30],[[1,2,3,4,0],24]
];
function fixed(p){
 const O=[],seen=new Set();
 const move=m=>p.reduce((s,x,i)=>s+((m>>i&1)<<x),0);
 for(let m=0;m<31;m++)if(!seen.has(m)){let q=m,a=Array(6).fill(0);
  do{seen.add(q);a=a.map((x,i)=>x+C[q][i]);q=move(q)}while(q!==m);
  O.push(a);
 }
 function sums(i,j){let h=new Map();
  function go(k,a){if(k===j){const s=a.join();h.set(s,1+(h.get(s)||0));return}
   go(k+1,a);go(k+1,a.map((v,l)=>v+O[k][l]));
  }go(i,Array(6).fill(0));return h;
 }
 const mid=O.length>>1,A=sums(0,mid),B=sums(mid,O.length),ans=[];
 for(let H=2;H<=5;H++){let n=0;
  for(const [x,c]of A){const r=x.split(",").map(y=>-Number(y));r[5]-=H;n+=c*(B.get(r.join())||0)}
  ans.push(n);
 }
 return ans;
}
const T=perms.map(([p,n])=>fixed(p));
if(T[0].join()!=="187820,36560,2210,12")throw Error("labels");
const N=T[0].map((_,i)=>T.reduce((s,r,j)=>s+r[i]*perms[j][1],0)/120);
if(N.join()!=="1805,397,36,1")throw Error("orbits");
```
