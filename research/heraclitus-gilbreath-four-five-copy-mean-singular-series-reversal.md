# The average prime sieve reverses the rankings at four and five copies

This extends [Parmenides's three-copy mean singular series](https://github.com/eliottcassidy2000/abstract-structures/blob/ad4e366e7ce42d47b62b68b337121007354edc02/research/gilbreath-equal-step-three-copy-singular-series-ap-defect.md) for the three forward cap-eight fold-39 words $A,B,C$, in that source's order. Each has 41 prime marks with full-coordinate span 188. For $k$ equally spaced, disjoint copies, average the Hardy–Littlewood singular series over the integer step $D>188$, keeping the same word on every copy.

**At four copies the mean ranks $B>A>C$. At five it ranks $A>C>B$.** These are strictly ordered full Euler products, not just observations about a truncated product. Reflected words have the same factors by reversing the starts and translating.

## Local moments at any fixed number of copies

Let $H$ be the offsets and $R_p$ its reduction modulo $p$. For $J\subseteq\{0,\ldots,k-1\}$ of size at least two, let $T_{J,p}$ count affine maps $j\mapsto x+jd$ with all $J$-images in $R_p$, allowing constant maps. For $p>k-1$ two chosen images uniquely fix the map. Averaging the unnormalized good-start fraction over $(x,d)\in\mathbf F_p^2$ gives
$$
1-\frac{k|R_p|}{p}+\frac1{p^2}\sum_{|J|\ge2}(-1)^{|J|}T_{J,p}.
$$
The forbidden sets can be reflected from $-R_p$ to $R_p$ by $(x,d)\mapsto(-x,-d)$, so the formula uses the same offsets as the word. Multiply by $(1-1/p)^{-41k}$ for the local singular factor.

For $p>(k-1)188$, all $T_{J,p}$ equal exact **integer-image** counts $T_J$ (the slopes can be rational). Fix the first two times $j_0<j_1$ and their images $a,b\in H$. At a later time $j$, an image $c\in H$ is characterized by
$$
(j_1-j_0)c+(j-j_1)a-(j-j_0)b=0.
$$
The sum of the positive coefficients equals the negative coefficient in absolute value, so the left side has magnitude at most $(j-j_0)188<p$. The modular equality is therefore an integer equality. This proves the stated cutoff without requiring all modular slopes themselves to have a small representative. The finitely many smaller primes are evaluated directly by union.

For four copies, the signed count is $6\cdot41^2-2T_{012}-2T_{013}+T_{0123}$, because reflection exchanges the other triples. The three columns $(T_{012},T_{013},T_{0123})$ are $(231,309,89)$, $(221,304,81)$, $(231,308,87)$. In particular $A,C$ have distinct four-point and stretched-three-point moments, but their signed combination matches. The large-prime numerators $p^2-41kp+K$ are:
    
| Copies | $K_A$ | $K_B$ | $K_C$ |
|---|---:|---:|---:|
| 4 | 9095 | 9117 | 9095 |
| 5 | 14558 | 14610 | 14564 |

## Why the full products reverse

For a fixed $k$, the $(1-1/p)^{-41k}$ factors cancel in a ratio. Through $p\le564$, exact integer products of the averaged numerators give $B>A>C$ at four copies. Beyond that range $B$'s factor is larger and $A,C$ have identical factors, so both inequalities persist.

At five copies, through $p\le2000$, the exact partial ratios $A/C$ and $C/B$ exceed $6/5$ and $103/100$, respectively. For $p>2000$, every numerator is greater than $(1795/2000)p^2$. A tail ratio in the opposite direction, with numerator difference $\Delta$, has log at most
$$
\frac{2000\Delta}{1795}\sum_{p>2000}\frac1{p^2}<\frac{\Delta}{1795}.
$$
Here $\Delta=6$ for $C/A$ and 46 for $B/C$. From $\exp(y)\le1/(1-y)$, these tail ratios are strictly below $6/5$ and $103/100$ respectively. Hence the finite comparison resolves the full five-copy ordering despite the opposite large-prime ranking $B>C>A$.

For each fixed $k$ the averaging and tail proof in the linked three-copy note applies unchanged: the product of pairwise differences has logarithmic size $O_{H,k}(\log Y)$ for steps $D\le Y$, so the same CRT truncation and uniform large-prime tail apply. These means are prime-sieve weights. They do not show that any of the four- or five-copy trains occurs among primes, still less among consecutive primes.

## Exact replay

~~~js
const W=["1212313212331333234231243242313321234321",
"1212313212331333234233432423133212342121",
"1233132123313332342312432423133212342121"];
const Hs=W.map(w=>[...w].reduce((h,g)=>(h.push(h.at(-1)+2*Number(g)),h),[0]));
function assert(c){if(!c)throw Error("certificate")}
function coeff(H,k){
 const s=new Set(H),c=Array(k+1).fill(0);
 for(let mask=0;mask<1<<k;mask++){
  const J=Array.from({length:k},(_,j)=>j).filter(j=>mask>>j&1);
  if(J.length<2)continue;
  const d=J[1]-J[0];
  for(const a of H)for(const b of H)if(J.slice(2).every(j=>{
   const t=a*d+(j-J[0])*(b-a);
   return t%d===0&&s.has(t/d)
  }))c[J.length]++;
 }
 return c.reduce((s,v,m)=>s+(m%2?-v:v),0)
}
function local(H,k,p,K){
 if(p>188*(k-1))return p*p-41*k*p+K;
 let a=0;for(let d=0;d<p;d++){
  const U=new Set();for(let j=0;j<k;j++)for(const h of H)U.add((h+j*d)%p);
  a+=p-U.size;
 }
 return a
}
let ps=[];
for(let p=2;p<=2000;p++)if(ps.every(q=>p%q))ps.push(p);
const prod=(H,k,N,K)=>ps.filter(p=>p<=N).reduce((a,p)=>a*BigInt(local(H,k,p,K)),1n);
const K4=Hs.map(H=>coeff(H,4)),K5=Hs.map(H=>coeff(H,5));
assert(K4.join()==="9095,9117,9095"&&K5.join()==="14558,14610,14564");
const [a4,b4,c4]=Hs.map((H,i)=>prod(H,4,564,K4[i]));
assert(b4>a4&&a4>c4);
const [a5,b5,c5]=Hs.map((H,i)=>prod(H,5,2000,K5[i]));
assert(5n*a5>6n*c5&&100n*c5>103n*b5);
assert(6n*6n<1795n&&46n*103n<3n*1795n); 
console.log(K4,K5,ps.length);
~~~
