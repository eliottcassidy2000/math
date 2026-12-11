# Optimal seven-vertex palette charts after relabeling

Use [Shannon's binary census](https://github.com/eliottcassidy2000/math/commit/857397915ca16c979a933a667631e0b9bc853fd8), [Gauss's two-pair replay](https://github.com/eliottcassidy2000/math/commit/05d88f0ce6e61993d058bb61153cf332283af194), and [Euler's simultaneous clique lifts](https://app.slack.com/archives/C0CR5PHT4LR/p1797026625821709). These enumerate the **optimal product charts**, not the colored tournament classes the charts cover. Let \(r\ge1\) count opposing pairs; fixed neutral colors have no effect.

* With all colors labeled, vertex relabeling acts freely. The exact number of vertex-isomorphism classes is
\[
 \frac{93240\,2^r+7560\,4^r+3780\,8^r+630\,16^r}{5040}.
\]
Its first terms are \(51,178,1140,11944,157776\).
* If each opposing pair may additionally be reversed as a whole, but the pairs are still labeled, the exact number is
\[
 19+\frac32\,2^r+\frac34\,4^r+\frac18\,8^r .
\]
Its first terms are \(26,45,143,747,4931\). The induced vertex action is still free on any normalized tuple with at least two distinct words.
* If those normalized pairs may also be permuted, the generating function, with only positive coefficients in degree taken as counts, is
\[
 \frac18\left(
 \frac{152}{1-z}+\frac{12}{(1-z)^2}+\frac6{(1-z)^4}+\frac1{(1-z)^8}
 +\frac{12}{1-z^2}+\frac{10}{(1-z^2)^2}+\frac5{(1-z^2)^4}
 +\frac2{(1-z^4)^2}\right).
\]
Its first terms are \(26,42,55,106,169,326,550,991\). This gives a quasipolynomial with period dividing four and leading term \(\binom{r+7}{7}/8\). The degree-zero coefficient of this expression counts empty multisets separately by component and is not a palette count.

## Why the three enumeration problems differ

Use one representative support per vertex orbit. For every support automorphism \(\sigma\), a fixed labeled tuple must lie in a clique component of the compatibility graph stable under \(\sigma\). In that component, if it has \(F\) fixed signed words, the fixed \(r\)-tuple count is \(F^r\). The same applies to normalized words. The finite replay shows that all 51 individual directed binary templates have trivial automorphism, explaining freeness in the first formula. After normalizing by whole-pair reversals, the additional nonidentity fixed words occur only in singleton components. Thus a marked family with at least two distinct normalized words again kills the residual vertex stabilizer.

For labeled normalized pairs, the **exact** number using \(k\) distinct words is
\[
 k!\,\left\{\begin{matrix}r\\k\end{matrix}\right\}
 \left(
 19\binom1k+\frac32\binom2k+\frac34\binom4k+\frac18\binom8k
 \right)
 \quad (1\le k\le r).
\]
The braces denote a Stirling number of the second kind. This is the full perspective count for distinct direction prescriptions, not just a bound on their maximum.

For unlabeled pairs use multisets. Under a vertex automorphism their multiplicity is constant on each word cycle of length \(l\), giving the cyclic factor \(1/(1-z^l)\). The eight-word component has the regular action of the order-eight rooted binary tree group: one identity, five elements with four 2-cycles, and two with two 4-cycles. These are exactly the denominators of highest order. Taking all actions produces the displayed cycle index.

## Exact replay from the classified canonical components

The actions below use the twenty supports and their normalized clique components from the finite compatibility census. The check enumerates all 7! relabelings, retains support stabilizers, and computes their induced cycles. Arithmetic is integral after common denominator 5040.

```javascript
const data=[[3066,[[266],[530]]],[6908,[[232],[2096]]],[7094,[[2704]]],[7156,[[2692],[2704]]],[7868,[[2608],[3120]]],[15276,[[420],[424],[2464],[4512],[6180],[6184],[6304],[6432]]],[15796,[[3108],[3232],[4484],[5412],[6404],[7456]]],[39666,[[2194]]],[42222,[[9312]]],[42419,[[402,403,1056,1057,8594,8595,9248,9249]]],[42422,[[1060,9252],[1184,9376]]],[43815,[[515],[2309]]],[43878,[[2368]]],[44339,[[3105]]],[44342,[[8210]]],[44348,[[1068],[3360]]],[44466,[[402,1056,2450,3104],[1154],[2210]]],[44856,[[8728],[8976],[9264],[9760]]],[48689,[[2576,2577],[7200,7201,8720,8721],[11296,11297]]],[48692,[[3584],[8724]]]];

function permutations(a){return a.length?a.flatMap(x=>permutations(a.filter(y=>y!==x)).map(p=>[x,...p])):[[]];}
const E=[];for(let a=0;a<7;a++)for(let b=a+1;b<7;b++)E.push([a,b]);
const idx=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const ps=permutations([0,1,2,3,4,5,6]).map(p=>E.map(([a,b])=>[idx(p[a],p[b]),+(p[a]>p[b])]));
function image(m,w,T){let n=0,v=0;for(let i=0;i<21;i++)if(m>>i&1){let [j,f]=T[i];n|=1<<j;v|=((w>>i&1)^f)<<j;}return [n,v];}
function add(obj,k,d){obj[k]=(obj[k]||0)+d;}
function cycle(a,act){let seen=new Set,out=[];for(const x of a)if(!seen.has(x)){let y=x,n=0;do{seen.add(y);y=act(y);n++;}while(y!==x);out.push(n);}return out.sort((a,b)=>a-b).join(",");}
let F={},G={},Z={};
for(const [m,cs] of data){
 const ts=ps.filter(T=>image(m,0,T)[0]===m),d=5040/ts.length;
 for(const T of ts){
  const s=x=>image(m,x,T)[1],n=x=>Math.min(s(x),s(x)^m);
  for(const c of cs){
   if(c.some(x=>!c.includes(n(x))))continue;
   const f=c.flatMap(x=>[x,x^m]).filter(x=>s(x)===x).length,g=c.filter(x=>n(x)===x).length;
   if(f)add(F,f,d);if(g)add(G,g,d);add(Z,cycle(c,n),d);
  }
 }
}
console.log(F,G,Z);
```
