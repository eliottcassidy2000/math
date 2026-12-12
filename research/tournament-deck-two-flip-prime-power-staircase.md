# The precision staircase for two-flip tournament deck twins

Use the eight-vertex strong seeds with a common proper deck and one differing arc. In a word of modules, move its sole B by $\Delta$ positions and compare the complete induced decks modulo $p^e$. Put $v=v_p(\Delta)$. With either common outside word and with or without the two-vertex strong wrapper, the first differing deck has size $8+\lambda$ where
$$
\begin{array}{ll}
p\text{ odd:}&\lambda=p^{\max(0,v-e+1)},\\
p=2,\ 1\le e\le v+1:&\lambda=6\cdot2^{v-e+1},\\
p=2,\ e=v+2:&\lambda=4,\\
p=2,\ e=v+3:&\lambda=2,\\
p=2,\ e\ge v+4:&\lambda=1.
\end{array}
$$
The same cutoff is an upper bound if other B marks are left in place, and it is still attained whenever the intervening modules are A. This is precision in the individual card multiplicities, not precision of a signed sum of them.

For example, moving a B by 16 modules gives first distinguishing sizes $104,56,32,20,14,12,10,9$ as the binary precision runs from one digit to eight digits. A word of 17 modules with the strong wrapper has 138 vertices, so all those deck sizes are available.

## Leading order with a valuation budget

Use the free algebra of ordered strongly connected component words, graded by number of vertices. Let $U$ be the A inventory, $V=U-1$, and $D=[B]-[A]$ its degree-eight change. Removing common word factors gives $[D,U^\Delta]$. It suffices to analyze $U^{p^v}-1$: the quotient factor $\sum_{\ell<\Delta/p^v}U^{p^v\ell}$ has constant term prime to $p$ and does not change the first order or its leading support.

At exponent $j$ the binomial coefficient has valuation $v-v_p(j)$ for $1\le j\le p^v$. This follows by factoring out $p^v/j$ and noting that $\binom{p^v-1}{j-1}$ is a unit. At odd $p$, $V_1=8X$ is a unit multiple of the singleton. The smallest power with nonzero binomial coefficient modulo $p^e$ is $j=p^{\max(0,v-e+1)}$, and it supplies a term at degree $j$ that no larger power reaches.

At 2 the first positive degrees available at coefficient valuations $0,1,2,3$ are respectively $6,4,2,1$. In fact the first four proper degrees have multiplicities $(8)$, $(28)$, $(36,20)$, and $(12,8,42,8)$; all degree-five multiplicities are even, while a degree-six type occurs once. In particular every term of $V$ has degree plus twice its coefficient valuation at least 6. Thus a contribution from $V^j$ whose factors spend at most $t$ additional valuation digits has degree at least $6j-2t$ (and at least $j$).

If $e\le v+1$, set $j_0=2^{v-e+1}$. The term $j_0$ has no spare digits, so it starts at $6j_0$ from $j_0$ copies of the odd part of degree six. A term with $h=v_2(j)-(v-e+1)\ge0$ spare digits has $j\ge2^h j_0$ and degree at least $6j-2h$. This exceeds $6j_0$ unless $j=j_0$. If $e=v+2$ or $v+3$, the linear term has one or two spare digits, so starts at degree 4 or 2. For $j\ge2$ the bound $6j-2(e-v-1+v_2(j))$ is strictly larger. At $e\ge v+4$ the linear term already reaches degree one and the higher terms cannot do so.

In all cases the first nonzero part uses only component letters of sizes below eight. In the commutator one half starts with an eight-vertex letter and the other with a smaller letter; it cannot cancel. For arbitrary common B marks, project to the part containing exactly one full B letter and otherwise only smaller letters, as in [the one-digit proof](https://github.com/eliottcassidy2000/math/commit/7088e1d882ce08ad48803d3848583704953d64f6). The same staircase for the common proper inventory bounds the first possible distinguishing size from above. The wrapper cannot cancel the first core difference because every card using a wrapper reads a smaller core card.

The [all-precision crown calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797065427459139) motivates tracking binomial digits, but its transitive crown alone cannot see the odd six-card types here. [The modular Thue–Morse law](https://github.com/eliottcassidy2000/math/commit/0e804cb74cc06c797fa524f3f057141e1c38c731) gives a different scaling for recursive many-flip changes. The replay classifies the seed subsets exactly and checks 60 commutator thresholds modulo prime powers.

```js
function replay(){
const A=[30,44,224,212,134,89,19,99],B=[28,45,224,212,134,89,19,99];
const top=1+2**28, sizes=new Map;
function seeds(g){
 function canon(v){
  let best=top;
  function f(prefix,rem,code){
   if(!rem.length){best=Math.min(best,code);return;}
   for(let j=0;j<rem.length;j++){
    const u=rem[j];let t=code;for(const w of prefix)t=2*t+(g[w]>>u&1);
    f(prefix.concat(u),rem.filter((_,i)=>i!==j),t);
   }
  }
  f([],v,0);const l=v.length+"."+best;sizes.set(l,v.length);return l;
 }
 const P=new Map;
 for(let S=0;S<256;S++){
  let rem=S,word=[];
  while(rem){
   const roots=[];for(let j=0;j<8;j++)if(rem>>j&1){let m=1<<j;for(let s=0;s<8;s++)for(let i=0;i<8;i++)if(m>>i&1)m|=g[i]&rem;roots[j]=m;}
   const j=roots.indexOf(rem);let C=0;for(let i=0;i<8;i++)if((rem>>i&1)&&(roots[i]>>j&1))C|=1<<i;
   rem^=C;word.push(canon(Array.from({length:8},(_,k)=>k).filter(k=>C>>k&1)));
  }
  const x=word.join(",");P.set(x,(P.get(x)||0)+1);
 }
 return P;
}
const U=seeds(A),V=seeds(B),weights=new Map([["",0]]);
function deg(w){if(!weights.has(w))weights.set(w,w.split(",").reduce((z,t)=>z+sizes.get(t),0));return weights.get(w);}
const diff=(a,b,p)=>{const D=new Map(a);for(const [w,n] of b){const j=((D.get(w)||0)-n+p*1024)%p;if(j)D.set(w,j);else D.delete(w);}for(const [w,n] of D){if(n%p)D.set(w,n%p);else D.delete(w);}return D;};
const low=A=>Math.min(...[...A.keys()].map(deg));
const prod=(a,b,p,H)=>{const P=new Map;for(const [x,u] of a)for(const [y,v] of b)if(deg(x)+deg(y)<=H){const z=x&&y?x+","+y:x||y,m=((P.get(z)||0)+u*v)%p;if(m)P.set(z,m);else P.delete(z);}return P;};
const one=new Map([["",1]]);
let checks=0;
for(const p of [2,3,5])for(let e=1;e<=5;e++)for(let d=1;d<=4;d++){
 const M=p**e,D=diff(V,U,M),X=diff(U,new Map,M);
 let v=0,z=d;while(z%p===0){v++;z/=p;}
 const j=p**Math.max(0,v-e+1);
 const rho=p!==2?j:e<=v+1?6*j:e===v+2?4:e===v+3?2:1;
 const H=8+rho;let t=one;for(let i=0;i<d;i++)t=prod(t,X,M,H);
 if(low(diff(prod(D,t,M,H),prod(t,D,M,H),M))!==H)throw Error([p,e,d,H]);
 checks++;
}
return checks;
}
console.log(replay());
```
