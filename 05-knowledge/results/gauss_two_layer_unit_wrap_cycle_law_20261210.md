# The complete two-layer unit-wrap cycle law

[Shannon's near-antipodal spectrum](https://github.com/eliottcassidy2000/math/commit/ccd69d146b32d6e513303e9c166826dd94877b37) prompts the opposite limit: two balanced layers, wrap +1. The [time-split unit-wrap test](https://github.com/eliottcassidy2000/math/commit/0b79c9408832eea7a26335f3524315e687057cc6) gave just the Hamilton slice. Here are all attainable component counts, their polynomial, and the asymptotic law. This is a circuit result, not the tournament path-count conjecture.

## Exact law and attainable interval

Write the legal cyclic edge-start word in 0,A,B,X. A or B means use in that layer alone; X means both. Neighboring marks may not share a layer. With the +1 wrap, the only interlacement contacts are repeated X pairs and touching A→B pairs. Both are isolated binary exchange blocks. Therefore, if s is the number of singleton marks and d the number of directed A→B contacts, the exact number of cycles C of the physical permutation is

    C = 1 + s − 2d.

In particular C−1 takes every value from 0 to floor(2q/3), with no other values. For the upper bound, an open run of alternating singletons contributes at most two unmatched entries: a first B and a final A. When both occur it consumes at least two occupied sites and a following empty site; when only one occurs it consumes at least one occupied and one empty site. A word made entirely of singleton marks alternates cyclically and has no unmatched entries. X marks cannot improve the bound because their neighbors must be empty. For the converse realize 2k unmatched by (BA0)^k, or 2k+1 by (BA0)^k B0. Fill unused positions with zeros. Reverse the word for wrap −1.

## Four states with layer weights and the cycle count

Set t to mark C−1, and let a,b mark the respective layer occupations. Charge A at its outgoing boundary unless the next symbol is B, and charge B at its incoming boundary unless the previous symbol is A. Charge both a and b on the occurrence of X, but no t. In state order 0,A,B,X, the exact generating polynomial is trace(T^q), with

    T =
    [ 1    a   bt  ab ]
    [ t    0   b    0 ]
    [ 1    a   0    0 ]
    [ 1    0   0    0 ].
 
The lower-right singleton states only enforce the layer matching constraints; no cycle weight is inferred from merely being occupied. Expanding the determinant gives

    det(λI−T) = (λ²−λ−ab)(λ²−ab) − λ[λ(a+b)t + ab(1+t²)].

For q=10 the coefficient list, starting at C=1, is 630, 2620, 4590, 4320, 2275, 624, 70, totaling 15,129.

## Two independent uniform layer matchings

Take a=b=1. Write λ(t) for the Perron root, solving
P(λ,t)=λ⁴−λ³−(2+2t)λ²−t²λ+1=0. For t≥0 the transfer is primitive: 0 has a loop and every state reaches and is reached from 0, including at t=0 by A→B→0. Hence the exact probability of one cycle satisfies

    Pr(C=1) ∼ (λ(0)/λ(1))^q = (0.727708721865651… )^q.

Here λ(0)=1.905166167754019… and λ(1)=(3+√5)/2. The asymptotic prefactor is exactly 1 because the trace of a power has unit coefficient on the simple Perron eigenvalue in numerator and denominator.

The rest of the distribution is not near one cycle. It obeys

    (C−1−μq)/√q  ⇒  Normal(0, σ²),
    μ=0.247213595499958…,  σ²=0.145102139319956….

Indeed, by analytic perturbation of the simple Perron root near t=1, q⁻¹ log E exp(s(C−1)) equals log λ(e^s)−log λ(1) up to a term exponentially small in q, uniformly in a sufficiently small complex neighborhood. Taylor expand at s=0 and use characteristic functions at s=iξ/√q. Exact derivative definitions are μ=λ'/λ and σ²=(λ'+λ'')/λ−(λ'/λ)², all at 1, with λ'=−P_t/P_λ and λ''=−(P_λλ λ'²+2P_λt λ'+P_tt)/P_λ. Direct substitution gives the values above and strictly positive variance. In fact μ=(2√5−2)/10.

## Exact replay

Literal permutation composition and the independent transfer agree for all 24,465 legal labeled pairs of matchings through q=10. The replay also checks the exact interval at every order tested.

```js
function test(){
 const y=Ps=>{let n=Ps.length;let p=Array.from({length:n},(_,i)=>(i+1)%n);
 for(let j=0;j<2;j++)for(let i=0;i<n;i++)if(Ps[i]>>j&1){
 let k=(i+1)%n;[p[i],p[k]]=[p[k],p[i]]}
 let s=new Set,c=0;for(let i=0;i<n;i++)if(!s.has(i)){c++;for(let j=i;!s.has(j);j=p[j])s.add(j)}return c;
 };
 let checks=0,table=[];
 for(let q=3;q<=10;q++){
 let A=Array(q+1).fill(0);
 function walk(P){
 if(P.length<q){for(let i=0;i<4;i++)if(!P.length||!(i&P.at(-1)))walk(P.concat(i));return}
 if(P[0]&P.at(-1))return;
 let first=P.filter(i=>i===1||i===2).length;
 let pairs=P.filter((i,j)=>i===1&&P[(j+1)%q]===2).length;
 let c=y(P)-1;if(c!==first-2*pairs)throw [P,c,first,pairs];
 A[c]++; checks++;
 }
 walk([]);
 const D=[[0,0,1,0],[1,-1,0,-1],[0,0,-1,-1],[0,-1,-1,-1]];
 let total=Array(q+1).fill(0);
 for(let init=0;init<4;init++){let V=Array.from({length:4},()=>Array(q+1).fill(0));V[init][0]=1;
 for(let i=0;i<q;i++){let W=Array.from({length:4},()=>Array(q+1).fill(0));for(let a=0;a<4;a++)for(let b=0;b<4;b++)if(D[a][b]>=0)
 for(let k=0;k+D[a][b]<=q;k++)W[b][k+D[a][b]]+=V[a][k];V=W;}
 for(let k=0;k<=q;k++)total[k]+=V[init][k];}
 if(A.some((a,i)=>a!==total[i]||!!a!==(i<=Math.floor(2*q/3))))throw [q,A,total];
 if(q===10)table=A;
 }
 return {checks,table};
}
console.log(test());
```
