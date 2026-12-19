# A single algebraic-integer Petersen charge works at every finite prime

The [degree-four primitive polynomial charge](https://github.com/eliottcassidy2000/math/blob/48af12bd8af003eb052e4a142e7bd089d2bed2a4/research/petersen-universal-binary-polynomial-charge-primitive-bonds.md) leaves open whether one can choose a fixed algebraic parameter with no bad finite prime. The following construction gives such a charge over the integers of a number field of degree **at most 163**. It uses a different degree-four column. It does not require irreducibility of the polynomial used to select the parameter.

## A signed matching makes monic bond polynomials

Use the same Petersen numbering. At the five ordered pairs
```
(0,2), (8,1), (6,4), (5,9), (3,7)
```
put charges (+t^j,-t^j) for j=0,...,4. These are coordinate pairs, not edges required in the underlying graph. Every bond splits at least one pair. Thus, up to sign, every bond sum g_S(t) is a nonconstant or constant **monic** integer polynomial: its coefficients are in {-1,0,1} and the leading nonzero coefficient is ±1. The no-union check uses just the 30 nonempty proper pair unions (15 up to complement), or equivalently the 191 bond shores. An arbitrary matching would not work: the five actual spokes contract to K5, whose bonds lift to shores that are unions of pairs.

There is a monic common multiple P of all the signed monic bond polynomials of degree 163. Its factor list is encoded in the verifier, which tests divisibility by every bond polynomial over Z. The argument does not require this common multiple to be degree-optimal.

## One specialization, not one choice per prime

Choose any root α of P(t)-1 and put K=Q(α). This equation is monic, so α is integral, and every g_S(α) divides P(α)=1 in the ring of integers of K. Thus **every bond sum is a unit**, simultaneously. This is stronger than coefficient primitivity, which only says that no full polynomial vanishes identically on a prime fiber. The elementary specialization works for any finite family of monic integer polynomials: take a monic common multiple and force its value to be 1.

There is a real choice α∈(1,2): P(1)=0 and P(2)>1. To see the latter directly, all listed factors have positive integer values at 2 and the t^4 factor alone is 16. If a large positive parameter is preferred, (t−3)P(t)−1 has a real root >3 and gives the same unit certificate with degree bound 164. This is rank compatibility, not a claim that all vertex charges are positive in a real embedding.

For any disconnected spanning support, contract its components and take a leaf of a spanning tree of the resulting connected graph. The corresponding component is a bond shore of the original graph, so its component charge is a unit. Therefore the marked column splits off one free summand of the component incidence quotient over O_K. This splitting and the resulting rank increment persist modulo every prime of O_K; for a connected spanning support the total-zero mark adds no rank.

The [binary exclusion](https://github.com/eliottcassidy2000/math/blob/cce2436c6c17dd385236231479519d49e923d661/research/petersen-charge-five-state-two-cycle-certificate.md) gives a general lower bound: the residue degree at **every** prime above 2 must be at least 5, since a scalar residue-field charge in degree f gives f binary coordinates. Hence [K:Q]>=5 in this specialization problem. Finding the optimal field degree remains open here. This is a charge with no bad reduction; the field extension itself need not be unramified. It is not a Frobenius descent datum, height comparison, or construction of an absolute shtuka.

## Exact verifier

```js
const pairs=[[0,2],[8,1],[6,4],[5,9],[3,7]];
const F=[[[0,1],4],[[-1,1],2],[[1,1],2],[[1,0,1],1],[[-1,-1,0,0,1],1],[[1,1,1],1],[[-1,1,1],1],[[1,0,-1,0,1],1],[[-1,0,1,1],1],[[-1,0,-1,0,1],1],[[-1,0,-1,1],1],[[-1,-1,0,1],1],[[1,-1,1],1],[[1,-1,0,1],1],[[1,0,-1,1],1],[[-1,-1,1],1],[[1,-1,-1,1,1],1],[[1,2,1,1],1],[[-1,1,0,1],1],[[1,-1,0,0,1],1],[[1,-1,1,1],1],[[1,0,0,0,1],1],[[1,1,0,0,1],1],[[1,1,0,1],1],[[-1,0,0,-1,1],1],[[1,0,0,-1,1],1],[[1,1,0,-1,1],1],[[-1,1,1,-1,1],1],[[1,1,-1,1],1],[[-1,1,-1,-1,1],1],[[1,1,-1,-1,1],1],[[-1,1,0,0,1],1],[[1,0,1,1],1],[[1,0,0,1,1],1],[[-1,0,0,1,1],1],[[1,1,-1,1,1],1],[[-1,1,-1,1,1],1],[[-1,2,-1,1],1],[[-1,0,1,0,1],1],[[1,1,1,1,1],1],[[1,0,1,1,1],1],[[-1,1,1,1,1],1],[[-1,-1,1,-1,1],1],[[-1,-1,-1,1],1],[[-1,-1,-1,-1,1],1],[[-1,1,-2,1],1],[[1,-1,-1,-1,1],1],[[-1,1,1,1],1]];
const mul=(a,b)=>{let c=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
 return c
};
let P=[1n];for(const [p,m] of F)for(let i=0;i<m;i++)P=mul(P,p.map(BigInt));
if(P.length!==164||P.at(-1)!==1n)throw Error('degree');
const ev=(p,x)=>p.reduceRight((a,b)=>a*x+b,0n);
if(ev(P,1n)!==0n||ev(P,2n)<=1n)throw Error('real root interval');
const E=Array(10).fill(0);
function edge(i,j){E[i]|=1<<j;E[j]|=1<<i}
for(let i=0;i<5;i++){edge(i,(i+1)%5);edge(i+5,5+(i+2)%5);edge(i,i+5)}
function conn(m){let a=m&-m,t=a;while(t){let b=t&-t;t^=b;
 let n=E[31-Math.clz32(b)]&m&~a;a|=n;t|=n}return a===m}
let count=0;
for(let m=1;m<512;m++)if(conn(m)&&conn(1023^m)){
 let g=pairs.map(([a,b])=>BigInt((m>>a&1)-(m>>b&1)));
 while(g.length&&g.at(-1)===0n)g.pop();
 if(!g.length)throw Error('unsplit bond');
 if(g.at(-1)<0n)g=g.map(x=>-x);
 const v=P.slice();
 for(let k=v.length-g.length;k>=0;k--){
  const z=v[k+g.length-1];for(let j=0;j<g.length;j++)v[k+j]-=z*g[j];
 }
 if(v.some(x=>x!==0n))throw Error('missing divisor at '+m);count++;
}
if(count!==191)throw Error('bond count');
```
