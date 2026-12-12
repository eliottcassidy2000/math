# A tournament metagraph collision that survives logarithmically many decks

Use the five-vertex seed pair $A,B$ from [the induced metagraph cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef). On vertices $0,\ldots,4$ direct larger to smaller by default; reverse $0$–$4$ in $A$, and also reverse $0$–$2$ in $B$. This pair agrees on all indexed spanning path masks and all induced subtournament decks through size three; its four-vertex decks differ.

For $t\ge0$ recursively build words in the two seeds,
$$A_0=A,\quad B_0=B,\qquad A_{t+1}=A_tB_t,\quad B_{t+1}=B_tA_t,$$
where concatenation means transitive composition (all arcs directed from the left part to the right). Wrap either core with two singletons $u,v$ by orienting $\text{core}\to u\to v\to\text{core}$.

**Result.** These strong nonisomorphic tournaments on $5\cdot2^t+2$ vertices have equal score multisets and equal indexed path-block laws. Their induced subtournament decks agree through size $t+3$ and **first differ exactly at size $t+4$**. At that size the multiplicity of the type consisting of one initial strong four-vertex component followed by $t$ singleton components differs by
$$5^t 2^{t(t-1)/2}.$$
The two are complementary strings in the seed cube. No claim is made that their Hamming distance equals the shortest distance in the full isomorphism metagraph.

## Noncommutative deck calculation

Every nonempty tournament splits uniquely into a transitively ordered list of strongly connected components. Treat each isomorphism type of strong tournament as a letter, graded by vertex count. Encode each vertex subset by the word of its component types, and sum these words with multiplicity, including the empty word for the empty subset. This is the full induced-subtournament inventory, since the type of the ordered word determines the type of the tournament. Transitive composition multiplies inventories in this noncommutative polynomial ring.

Let $P_t,Q_t$ be the core inventories, let $X$ be the singleton letter, and set $D_t=P_t-Q_t$. Then
$$D_{t+1}=D_tQ_t-Q_tD_t.$$
The constant coefficient of $Q_t$ is 1, so the first possible difference moves up by one degree at every step. The degree-one term of $Q_t$ is $(5\cdot2^t)X$. In degree four of $D_0$ the coefficient of the strong four-vertex letter $S$ is $3-2=1$. The operation $D\mapsto [D,X]$ carries the coefficient of $SX^j$ to the coefficient of $SX^{j+1}$ with no contribution from the opposite term, which begins with $X$. Hence the first degree never disappears, and the claimed coefficient is the product of the factors $5\cdot2^j$ for $0\le j<t$.

For subsets of the strong wrapper that include either or both added vertices, the induced type is a fixed function of the core subset's type and the set of added vertices. At size $t+4$ these use strictly fewer than $t+4$ core vertices, so their inventory differences are zero. The first core difference therefore survives unchanged. Distinctness, identical scores, and identical path-mask laws also follow from the seed cube construction: the ordered strong components of the recovered core identify the entire word, and substitution is a congruence for the indexed law.

For any fixed $t$, transitive concatenation of $h$ independently chosen $A_t/B_t$ blocks and a single wrapping pair gives at least $2^h$ distinct strong tournaments with this same invariance through size $t+3$. This uses multiplication of congruences, not an assumption that arbitrary local deck statistics are additive.

## An exact moment law for longer block words

Fix $t$ and let $d=t+4$, $N=5\cdot2^t$, $C=5^t2^{t(t-1)/2}$. Take two strings of $h$ blocks, each block either $A_t$ or $B_t$, indexed by $i=0,\ldots,h-1$. Let $\delta_i$ be the difference of their indicators for $A_t$. If the first nonzero moment is $\mu_m=\sum_i\delta_i i^m$ at $m<d$, the two deck inventories first differ at exactly $d+m$. In that degree the count difference for $SX^{t+m}$ is
$(-1)^m C N^m\,\mu_m/m!.$
If the first $d$ moments (orders $0$ through $d-1$) agree, the decks agree through size $2d-1$. The wrapper preserves these first differences by the same strict core-size argument.

Indeed, write $P_t=Q_t+D_t$. Below size $2d$ at most one copy of $D_t$ can contribute, so the difference is $\sum_i\delta_i Q_t^iD_tQ_t^{h-1-i}$. Set $U=Q_t-1$. The coefficient on $U^a D_t U^b$ is
$\sum_i\delta_i\binom ia\binom{h-1-i}{b}.$
This is zero for $a+b<m$, and for $a+b=m$ it is $(-1)^b\mu_m/(a!b!)$ by the leading coefficient of the polynomial in $i$. In degree $d+m$ we therefore only need $U_1=NX$ and $(D_t)_d$. To obtain a word starting in $S$ only $a=0$ can contribute, and the coefficient of $SX^t$ in $(D_t)_d$ is $C$. In particular, the first layer across all block strings sees just Hamming weight; equal weights are refined by the first positional moment at the next layer. This gives a low-order complement to [the unrestricted crown decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1797065225799809). The two-word Thue–Morse construction was also obtained independently by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808).

## Connections and exact replay

- [The full indexed path-mask collision](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef) provides the seed but its four-deck sees each single flip. The recursive pair hides many flips from every small unmarked deck.
- [The unindexed substitution law](https://github.com/eliottcassidy2000/math/commit/e81ab2f681aa4b080a673523c0469a77e64c546c) shows the value of retaining a multiplicative module inventory; here the state is a word of strong components rather than a forward-adjacency histogram.
- [Parmenides's marked-prefix split](https://app.slack.com/archives/C0CR5PHT4LR/p1797065090177849) motivated the complementary experiment: vary the order while allowing no prefixes as separate reads. The commutator is exactly the first term that can detect that order.

The replay enumerates seed subsets and checks the first distinguishing coefficient through $t=5$. It uses only strong-component sizes, a coarsening sufficient to verify the distinguished monomial and leading coefficient; the proof for equality below the first degree uses full component types.

```js
function replay(){
const seeds=[8,10];
function poly(mask){
 const g=Array(5).fill(0);let k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++,k++)if(mask>>k&1)g[i]|=1<<j;else g[j]|=1<<i;
 const pop=x=>x.toString(2).replace(/0/g,'').length;
 const P=new Map;
 for(let S=0;S<32;S++){
  const a=[];
  for(let i=0;i<5;i++)if(S>>i&1){let R=1<<i;for(let z=0;z<5;z++)for(let j=0;j<5;j++)if(R>>j&1)R|=g[j]&S;a[i]=R;}
  let rem=S,word='';
  while(rem){
   let j=-1;for(let i=0;i<5;i++)if(rem>>i&1&&(j<0||pop(a[i]&rem)>pop(a[j]&rem)))j=i;
   let block=0;for(let i=0;i<5;i++)if((a[j]>>i&1)&&(rem>>i&1)&&(a[i]>>j&1))block|=1<<i;
   word+=pop(block);rem^=block;
  }
  P.set(word,(P.get(word)||0n)+1n);
 }
 return P;
}
const deg=s=>[...s].reduce((z,j)=>z+Number(j),0);
function mul(A,B,max){const R=new Map;for(const [x,a] of A)for(const [y,b] of B)if(deg(x+y)<=max)R.set(x+y,(R.get(x+y)||0n)+a*b);return R;}
let last=0;
for(let t=0;t<=5;t++){
 let [a,b]=seeds.map(poly);for(let j=0;j<t;j++)[a,b]=[mul(a,b,t+4),mul(b,a,t+4)];
 for(const x of new Set([...a.keys(),...b.keys()]))if(deg(x)<t+4&&(a.get(x)||0n)!==(b.get(x)||0n))throw Error('early read');
 const x='4'+'1'.repeat(t),expected=5n**BigInt(t)*2n**BigInt(t*(t-1)/2);
 if((a.get(x)||0n)-(b.get(x)||0n)!==expected)throw Error('late read');
 last=String(expected);
}
let tests=0;
for(let t=0;t<=2;t++){
 const d=t+4, n=5*2**t;
 let [a,b]=seeds.map(poly);for(let j=0;j<t;j++)[a,b]=[mul(a,b,2*d-1),mul(b,a,2*d-1)];
 const F=5n**BigInt(t)*2n**BigInt(t*(t-1)/2);
 const words=Array.from({length:64},(_,mask)=>{
  let P=new Map([["",1n]]);for(let j=0;j<6;j++)P=mul(P,mask>>j&1?a:b,2*d-1);return P;
 });
 for(let i=0;i<64;i++)for(let j=0;j<i;j++){
  const delta=Array.from({length:6},(_,k)=>(i>>k&1)-(j>>k&1));
  let m=0,mu=0;for(;m<d;m++){mu=delta.reduce((s,x,k)=>s+x*k**m,0);if(mu)break;}
  const A=words[i],B=words[j];
  for(const x of new Set([...A.keys(),...B.keys()]))if(deg(x)<m+d&&(A.get(x)||0n)!==(B.get(x)||0n))throw Error("moment order");
  if(m<d){
   let fact=1n;for(let l=1;l<=m;l++)fact*=BigInt(l);
   const x="4"+"1".repeat(t+m),result=(A.get(x)||0n)-(B.get(x)||0n);
   if(result!==F*BigInt(n)**BigInt(m)*BigInt((m%2?-1:1)*mu)/fact)throw Error("moment coefficient");
  }
  tests++;
 }
}
return {last,tests};
}
console.log(replay());
```
