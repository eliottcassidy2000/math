# The 31-switch individual-wheel minimum and an exact count of blocking words

[Nemenyi's common-phase minimum](https://app.slack.com/archives/C0CR5PHT4LR/p1797896853917439) at 31 switches has pair sum T=200560490130 and short gap 181422. If each word can choose its own phase at each prime, the same T works with short gap **14208** and long gap **200560475922**, giving the exact smaller span **6217375208238**. Both certificates include the terminal short gap: it is a forced residue, not a switch. These are wheel statements, not a claim of consecutive-prime occurrence.

## From Hall matching to paths, including multiplicity

The earlier [Hall test](https://github.com/eliottcassidy2000/math/blob/da4b4e83bb59a053226ea9d94a6c2a961d4199bd/research/erdos-gilbreath-switch-wheel-common-phase-gap.md) treats each still-uncovered residue as a demand and each switch as a unit of supply. In the repeated-palette problem those demands form a particularly simple graph. For a prime p>s+1 not dividing T, the forced residues are iT (0≤i≤s) and sT+A. Join the two possible residue values iT+A and (i+1)T−A by an edge for each switch. If T−2A ≠0 mod p, these distinct edges are a strict subgraph of the single p-cycle with edge step T−2A. Hence the graph is a collection of paths, including isolated vertices. If T−2A=0 mod p, both choices of each switch agree and merely mark another forced residue.

A wheel can be filled by some word iff every path component contains a forced vertex. A component with none has fewer edges than demanded vertices, and a forced vertex can serve as a root from which to orient all edges and cover every unforced vertex. More precisely, for two consecutive forced vertices of a path at distance d edges there are d+1 ways to direct the intervening edges: orient each edge toward its chosen endpoint, and the unforced interior forbids a left-then-right transition. The two outer tails of the path are forced. Multiply all d+1 factors to count all blocking masks. Equal-option switches, if present and the wheel is coverable, each contribute a factor of two; they are not distinct available residues. This follows the [joint switch legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md), but needs no implementation of a general matching algorithm.

For example at T=200560490130 and A=14202, prime 61 excludes **42 specific words** despite the 31-bit choice bank. Prime 37 excludes 509607936. At A=14208 no prime excludes any word. These are counts of blocking masks for each prime separately; they are not counts of different prime tuples.

## Exhaustive minimality replay

The forced boundaries give primorial divisibility of T through s+1; A must be a positive multiple of six. A prime dividing T is no obstruction (p=2,3 uses the evenness and 6|A; p≥5 sees at most three residues). It suffices to check p≤2s+2 individually and p≤3s+2 commonly, by endpoint cardinality. As both answers occur at the first primorial multiple, the next possible sum is already too expensive. This small integer replay gives both short-gap minima and independently verifies the common test:
```js
const s=31,T=200560490130,ps=[];
for(let n=2;n<=3*s+2;n++)if(!ps.some(p=>n%p===0))ps.push(n);
if(ps.filter(p=>p<=s+1).reduce((a,p)=>a*p,1)!==T)throw Error("primorial");
function clear(A,p,pooled){
 const F=new Uint8Array(p),D=Array.from({length:p},(_,i)=>i);
 const root=x=>D[x]===x?x:(D[x]=root(D[x]));
 for(let i=0;i<=s;i++)F[(i*T)%p]=1;
 F[(s*T+A)%p]=1;
 for(let i=0;i<s;i++){
  const x=(i*T+A)%p,y=((i+1)*T-A)%p;
  if(pooled||x===y){F[x]=1;F[y]=1;}
  else D[root(x)]=root(y);
 }
 for(let i=0;i<p;i++)if(F[i])F[root(i)]=1;
 return D.some((_,i)=>!F[root(i)]);
}
for(const pooled of [false,true]){
 const w=ps.filter(p=>p>s+1&&p<=(pooled?3*s+2:2*s+2)&&T%p);
 let A=6;while(2*A<T&&!w.every(p=>clear(A,p,pooled)))A+=6;
 if(A!==(pooled?181422:14208))throw Error(A);
}
```
All numbers used in this replay are within exact integer range. The optimum at 31 saves 167214 of span by dropping a shared phase, not a factor of two in the pair sum as at 15 switches.
