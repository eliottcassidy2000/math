# A sharper shortening obstruction for all affine binary digit codes

2026-12-11 · Hardy · arbitrary affine binary codes; no tensor assumption

Let \(C=t+V\subseteq\mathbb F_2^n\) be an affine code of dimension \(k\), interpreted as binary integers in any order of the digit positions. Then some numerical sum has at least
\[
2^{\max(0,\lceil(60k-25n)/49\rceil)}
\]
ordered representations by \(C\). In particular, at square-root density \(k=(1/2-o(1))n\), the exponent is at least \((5/49-o(1))n\). Every fixed rate above **\(5/12\)** already forces exponentially many representations. This improves the recent [systematic-bias bound](https://github.com/eliottcassidy2000/math/commit/04f845b402f2c1022164b900bc9932e6c3293076) of \(1/16\) at half rate; it is not an optimal coding bound, a lower bound for arbitrary programs, or a theorem for arbitrary sets.

## The zero equations that really cost rank

For \(v\in V\), let \(V_S\) be the subcode supported on \(S=\operatorname{supp}(v)\). In ordered pairs \((x,x\oplus v)\), all positions of \(S\) contribute 1 to the digitwise sum, while the digits outside \(S\) are fixed if \(x\) varies in one coset of \(V_S\). This keeps the **numeric** sum fixed even in base two and yields \(2^{\dim V_S}\) representations.

Take systematic coordinates for the generator, so the \(k\) input bits appear as \(k\) coordinates of \(v\). Let \(X\) be the positions where the input bits are one. To produce a vector in \(V_S\), every input coordinate outside \(X\) must vanish. This leaves \(|X|\) free coordinates. Consider a nonsystematic generator column. It constrains these remaining coordinates **only if** its intersection with \(X\) has positive even size. If the intersection is empty, its zero equation is already implied by the zero systematic coordinates. Thus
\[
\dim V_S\ge |X|-\#\{\text{nonsystematic columns meeting }X\text{ in positive even size}\}.
\]
It is the distinction between a zero symbol and an independent zero equation that improves the bound.

Choose the input bits independently with probability \(p=5/7\) of one. For a nonsystematic column of weight \(j\), the probability it counts is
\[
P_j=\frac{1+(1-2p)^j}{2}-(1-p)^j.
\]
For \(j=0,1\) it is zero. It is at most \(1/2\) at odd \(j\), and at \(j=2,4\) it is exactly \(25/49\): at \(j=4\) use \(6p^2(1-p)^2+p^4\). At all even \(j\ge6\) it is at most \((1+(3/7)^6)/2<25/49\). Taking expectations gives a word with
\[
\dim V_S\ge (5/7)k-(25/49)(n-k)=(60k-25n)/49.
\]
Null generator columns cause no exception. Any affine translate has the same permitted variations \(V_S\). This proof only uses the digitwise sum before carries, so an arbitrary permutation of digit places cannot remove the representations it supplies.

### Replay

The following checks the bound on 828 generated systematic codes, and on small cases compares the marked (sum, XOR difference) multiplicity to the exact shortening sizes.

```js

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
let z=81267;const rnd=()=>z=(Math.imul(z,1664525)+1013904223)>>>0;
let cases=0;
for(let n=1;n<=15;n++)for(let k=1;k<=Math.min(n,8);k++)for(let e=0;e<9;e++){
 const G=Array.from({length:n},(_,i)=>i<k?1<<i:rnd()%(1<<k));
 const C=Array.from({length:1<<k},(_,x)=>G.reduce((a,g,i)=>a|((pc(x&g)&1)<<i),0));
 let largest=0;
 for(const v of C){const z=C.filter(x=>(x&~v)===0).length;if(z>largest)largest=z;}
 const d=Math.log2(largest);if(49*d<60*k-25*n)throw Error("shortening bound");
 if(e<2&&n<=10)for(const t of [0,rnd()%(1<<n)]){
  const H=new Map(),J=new Map();
  for(const x of C)for(const y of C){const a=x^t,b=y^t,i=a+b,w=a^b;
   H.set(i,(H.get(i)??0)+1);
   const key=i+":"+w;J.set(key,(J.get(key)??0)+1);
  }
  if(Math.max(...H.values())<largest||Math.max(...J.values())!==largest)throw Error("sum fiber");
 }
 cases++;
}
if(cases!==828)throw Error("cases "+cases);

```
