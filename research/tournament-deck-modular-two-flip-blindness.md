# Two flips can hide from a linear number of tournament decks modulo a prime

Use equal-size strong seed twins $A,B$, with common proper induced decks, and let $s$ be their order. Put a word of these seeds in transitive order and add the standard two-vertex strong wrapper. Work over $\mathbb F_p$. Define $\rho$ as the smallest positive card size strictly below $s$ at which the common proper deck has a nonzero multiplicity modulo $p$. Assume it exists.

**Result.** Move one B by $\Delta>0$ slots into an A slot, keeping the other slots unchanged. The first distinguishing whole induced deck modulo $p$ has size **at most**
$$s+\rho\,p^{v_p(\Delta)}.$$
The bound is attained when all the unchanged slots between the two positions are A, regardless of the common outside word. Thus single-B words of length $k$ give the exact worst cutoff $s+\rho\,q$, where $q$ is the largest $p$-power at most $k-1$. If the twins differ by one arc, the conflicting tournaments differ by just two labeled arc flips. This is modular equality of every card multiplicity, not equality of the integer decks.

For [the eight-vertex twins](https://github.com/eliottcassidy2000/math/commit/61827544e9b763eea308713a4b5cc96662dce1f2), $\rho=1$ at odd $p$, and **$\rho=6$ at $p=2$**. The parity claim follows by enumerating the proper decks: through size five all multiplicities are even, but at size six a type occurs once. In particular, with $k=2^j+1$, two strong tournaments on $8k+2$ vertices agree modulo 2 through size $8+6\cdot2^j-1$, despite differing by only two labeled flips. With integer counts, moving a single B is already visible at size nine.

## Whole-deck proof

Encode a card as the ordered word of its strongly connected components. Directed sum multiplies these noncommutative inventory series. Let $U$ be the inventory of A and $D=[B]-[A]$ the difference between the two entire inventories; it is homogeneous of degree $s$ and is a difference of two letters. Then $U-1$ has first nonzero degree $\rho$. If all intervening slots are A, the two inventories, after removing the identical outer word factors, differ by the commutator $[D,U^\Delta]$.

Over $\mathbb F_p$, write $\Delta=q h$, where $q=p^{v_p(\Delta)}$ and $p\nmid h$. Since $U=1+(U-1)$ and these two terms commute, $U^\Delta-1$ has first homogeneous part $h(U_\rho)^q$, of degree $\rho q$. The two products in its commutator with $D$ cannot cancel: one starts with an order-$s$ letter, the other starts with a letter of order at most $\rho<s$. The homogeneous part is nonzero since the free associative algebra has no zero divisors. Common outside words have constant term one and do not change the first difference.

For arbitrary common background, project to words with **one full B letter**, no other order-$s$ letters, and all other component letters of smaller order. Each original module not supplying that full B contributes its common proper inventory $W$, which has the same degree-$\rho$ start. Common B positions contribute identically to this projection. The difference for the moved B is just a commutator $[[B],W^\Delta]$ with common powers of $W$ on the outside, and the same noncancellation proof applies. Thus arbitrary common marks may expose an earlier difference but cannot push it later than the bound. At the first differing size of the core, all wrapper cards using at least one wrapper vertex use a strictly smaller core inventory and therefore add no difference.

## Connections and replay

- [The exact distance between integer deck twins](https://github.com/eliottcassidy2000/math/commit/1bde5ed1d6ebff0c532de6dbed864b994094ad6e) requires many moves for deep agreement. Modulo 2 the same modules have a very different obstruction: high-divisibility displacement rather than many odd moments.
- [The single-minority crown decoder](https://github.com/eliottcassidy2000/math/commit/c5f1af3db14af51e6b8592837673fc1e831366c2) also uses Frobenius. The eight-vertex seeds need the entire proper deck here: their transitive-card polynomial has no positive coefficient modulo 2, so that crown alone does not supply the degree-six read.
- [The ordered-block moment law](https://github.com/eliottcassidy2000/math/commit/d288b11679416f63a741e843280b16e3e9040ea7) motivated isolating exactly one marked letter while retaining the surrounding words. In the modular calculation the binomial zero at a $p$-power replaces the ordinary first positional moment.

The replay canonically classifies the seed subsets and checks the first separating degree for twelve pairs of primes and displacements.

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
for(const p of [2,3,5]){
 const D=diff(V,U,p), X=diff(U,new Map,p), rho=p===2?6:1;
 if(low(D)!==8||low(diff(X,one,p))!==rho)throw Error("seed valuations");
 for(let d=1;d<=4;d++){
  let e=d,q=1;while(e%p===0){e/=p;q*=p;}
  const H=8+rho*q;let t=one;for(let i=0;i<d;i++)t=prod(t,X,p,H);
  if(low(diff(prod(D,t,p,H),prod(t,D,p,H),p))!==H)throw Error("bad order");
  checks++;
 }
}
return checks;
}
console.log(replay());
```
