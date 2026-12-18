# The six-port minimum clock hides a projective plane and a triple signal

At the [sharp six-port singleton horizon](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f0592e8177040372995a438586f06f5e5e7cfa70/sources/artin-finite-character-port-budget.md), Nv=3π. Exact singleton notches force each state to have precisely three π ports and three zero ports, and each singleton is occupied with probability 1/2. The optimal pair leakage is 1/5, which forces E(s_i s_j)=−1/5 on every marked pair for signs s_j=exp(iu_j). How many distinct states realize these marks, and how much does a named triple see?

**Ten states suffice and are necessary for the pair optimum. There are exactly twelve labeled ten-state solutions, each uniform, each with the abstract triangular faces of a six-vertex projective plane. But any omission from the twenty available states forces worst triple leakage at least 2/5. To match the pair leakage on every proper subset, all twenty states are necessary.** These are fixed-horizon, fixed-frequency results, not bounds for Artin zeros.

## The ten complementary pairs each need their own ticket

Let A and its complement be one group, with total probability w_A and sign vector s_A oriented arbitrarily. Use u_A=s_A/√6. Their ten projectors u_Au_Aᵀ are linearly independent: the Gram matrix under trace has diagonal 1 and off-diagonal 1/9, since any two different groups have |s_A·s_B|=2. It is (8I+J)/9, positive definite. The pair data with the known diagonal thus determine every group total. The uniform law on all twenty three-subsets shows the group totals are all exactly 1/10. This gives a lower bound of ten states, valid for arbitrary real probability weights.

Choosing only one side in each group forces every weight to be 1/10. The singleton and pair requirements are then exactly that each vertex occurs in five of the chosen triples and each pair in two. In bitmask notation (vertex j has bit 2ʲ, labels 0 to 5), one solution is

    7, 11, 50, 44, 21, 38, 28, 26, 41, 49.

The complete replay tries the 2¹⁰ orientations and checks that exactly twelve choices work. It also verifies that permuting the six labels of the displayed solution gives all twelve. The chosen triples form a closed triangular surface: every edge has two incident faces, and every vertex link is a simple 2-regular graph on five vertices, hence a 5-cycle. Its 1-skeleton is complete, hence connected, and its Euler characteristic is 6−15+10=1, identifying it as the real projective plane by surface classification. Here the triangulation is the actual support, not merely another occurrence of ten. The two-port matching views at four ports already needed a named edge; in six ports, the ten projectors recover complement **groups** but do not recover their orientations.

## A triple reads exactly its own group's hidden orientation

For a named three-subset C, on each state with occupied set B,

    ∏_(i∈C) s_i + Σ_(i∈C) s_i = 4·(1[B=Cᶜ]−1[B=C]).

Indeed the left side is zero at overlap size 1 or 2 and is +4 or −4 at overlap size 0 or 3. Taking expectations, the singleton conditions erase the sum. Thus the triple read is four times the within-group imbalance, and each complementary group has its own perfectly localized triple read. At pair optimality the omitted side of any group leaves imbalance of magnitude 1/10, so that named triple has magnitude 2/5. No triple exceeds 2/5 at pair optimality, and every ten-state orientation has that magnitude on every triple.

Conversely leakage at most 1/5 on every triple demands within-group imbalance at most 1/20, forcing both states in every group to carry probability at least 1/40. Uniform weights on all twenty realize 0 on every triple and magnitude 1/5 on every marked pair. Complementation relates orders four and five to orders two and one, so this also solves the cost of attaining the optimal worst leakage over all nonempty proper subsets at the singleton horizon. With support capped anywhere from ten through nineteen, the best worst-subset leakage **among pair-optimal laws** is exactly 2/5; no claim is made about the optimum under that support cap if pair optimality is dropped.

This is a finite instance of the [marked root perspective](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) distinction: forgetting names, or forgetting the orientation within a complement pair, can hide an entire signal even with optimal lower-order readings. It is a pointwise statement, distinct from the [integrated feasible region](https://github.com/eliottcassidy2000/math/blob/8e47d38e527a5759022d2cad7f0c023ce6a0382a/research/positive-artin-clock-three-port-sharp-log-budget.md).

## Exact replay

```js
const V=[0,1,2,3,4,5], pc=x=>x.toString(2).replace(/0/g,'').length;
const B=Array.from({length:64},(_,x)=>x).filter(x=>pc(x)===3);
const P=Array.from({length:64},(_,x)=>x).filter(x=>pc(x)===2);
const reps=B.filter(x=>x&1);
const signs=(b,x)=>pc(b&x)%2?-1:1;
const good=[];
for(let m=0;m<1024;m++){
 const D=reps.map((b,i)=>m>>i&1?63^b:b);
 if(V.some(i=>D.filter(b=>b>>i&1).length!==5))continue;
 if(P.some(p=>D.filter(b=>(b&p)===p).length!==2))continue;
 good.push({D,triples:B.map(t=>D.reduce((s,b)=>s+signs(t,b),0))});
}
if(good.length!==12)throw Error('labelled census');
if(good.some(({triples})=>triples.some(x=>Math.abs(x)!==4)))throw Error('triple signs');
function* perm(a){
 if(!a.length){ yield [];return; }
 for(let i=0;i<a.length;i++)
  for(const rest of perm(a.filter((_,j)=>i!==j)))yield [a[i],...rest];
}
const key=D=>D.slice().sort((a,b)=>a-b).join(',');
const orbit=new Set([...perm(V)].map(p=>key(good[0].D.map(b=>V.reduce((s,i)=>s+((b>>i&1)<<p[i]),0)))));
if(orbit.size!==12||good.some(({D})=>!orbit.has(key(D))))throw Error('isomorphism');
```
