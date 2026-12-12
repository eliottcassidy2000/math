# Weighted subsequences survive every Thue–Morse regrouping, integrally

This combines the [weighted word dictionary](https://github.com/eliottcassidy2000/math/commit/5b8167dcc9b9fdc0a9cb2314915302e650a6ccce) and the [exact Thue–Morse depth](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808). It also applies to the [eight-vertex proper-deck twins](https://github.com/eliottcassidy2000/math/commit/61827544e9b763eea308713a4b5cc96662dce1f2). The claim is about all weighted subsequences, not just single-mark moments or the crown reads.

Take one of those two seed pairs, with seed size \(s\) and first distinguishing deck of size \(h\). Thus \((s,h)=(5,4)\) or \((8,8)\). Start with seed words \(A_0,B_0=A,B\); recursively set \(A_{d+1}=A_d B_d,\ B_{d+1}=B_d A_d\) as ordered sums. Take any word \(w\) of \(k\) such blocks and wrap it with the existing two global vertices. Its order is \(s2^d k+2\), and all these tournaments still share the same indexed mask law.

**Exact dictionary.** Write \(C_w(u)\) for the number of ordered selections of block slots with pattern \(u\): wildcard \(X\) permits either block, while \(Y\) requires \(B_d\). Give \(X\) weight 1 and \(Y\) weight \(h+d\). If \(r\) is the first weight where two words' counts differ, the first separating tournament deck is precisely size \(r\). In that first layer its integer content, meaning the gcd of all card count differences, is exactly
\[
 \gcd_{\substack{u\text{ of weight }r\\ a=\#X(u),\, b=\#Y(u)}}
 \left((s2^d)^a\big(s^d2^{\binom d2}\big)^b
       (C_w(u)-C_{w'}(u))\right).
\]
In particular this gives the exact first-layer precision for every prime, even when several wildcard/mark patterns appear in one layer.

## Proof

Let \(D\) encode all subsets as a series in strong-component words, and \(x\) be its singleton letter. The multiplication rule for ordered sums gives the substitution \(X\mapsto D(A_d)-1,\ Y\mapsto D(B_d)-D(A_d)\) in \(\prod_i (1+X+1_{w_i=B_d}Y)\). The first homogeneous image of \(X\) is \(s2^dx\). The first homogeneous image of \(Y\), after removing the scalar \(s^d2^{\binom d2}\), is an iterated commutator with \(x\) of the original first deck difference. This follows by subtracting the two orders of multiplication at each step; the constant cancels and the first nonconstant term is precisely one singleton.

For the five-vertex pair, keep only the singleton and the strong four \(Q\) in that homogeneous layer. The original mark projects to \(\pm(Q+x^4)\); for \(d=0\) use the integral triangular change \(Q\mapsto Q-x^4\), and for \(d>0\) the \(x^4\) part already commutes away. For the eight-vertex pair, keep the singleton and either full seed, called \(Q\). The original mark projects to \(\pm Q\), because their entire proper decks coincide. In either case the normalized leading comparison projects, up to sign, to \(\operatorname{ad}(x)^d Q\), with lex-leading word \(x^dQ\) of coefficient \(\pm1\) when \(x>Q\).

Now \(\{x,x^dQ\}\) is uniquely decipherable. Each \(Q\) consumes exactly the \(d\) singleton letters immediately to its left in that coded word; all remaining singletons were wildcards. Thus distinct patterns of the same weight have distinct lex-leading words. Products preserve this leading-word rule: the words being compared inside each factor have the same positive weight, so a strict comparison cannot be a proper-prefix comparison. The absolute pivot coefficients are 1 after taking out the displayed scalars. Eliminate these leading words in descending order: the projected coefficient vector has exactly the same gcd as the vector of scalar-multiplied pattern differences. The full homogeneous image is an integral multiplewise linear combination of the same scaled pattern differences; conversely its projection and the integral triangular change cannot reduce divisibility. So the full vector has exactly that same gcd. A nonzero first pattern layer cannot disappear or be contaminated by higher layers. Adding wrapper vertices does not change it, since any card using one sees a strictly lower core order.

The replay uses the universal normalized algebra (putting \(s=1\) and a primitive mark of weight 4); it independently checks the depth and the gcd on 600 pairs up to block recursion depth four. The proof supplies the exact integer scalars and both seed cases.

```js

const W=s=>[...s].reduce((r,c)=>r+(c==="x"?1:4),0),M=13;
const mono=(...a)=>new Map(a.map(s=>[s,1n]));
function add(a,b,sign=1n){const c=new Map(a);for(const [w,n] of b)c.set(w,(c.get(w)||0n)+sign*n);return new Map([...c].filter(t=>t[1]));}
function mul(a,b){const c=new Map;for(const [u,n]of a)for(const [v,m]of b)if(W(u+v)<=M)c.set(u+v,(c.get(u+v)||0n)+n*m);return c;}
function D(s,a,b){return [...s].reduce((z,c)=>mul(z,c==="0"?a:b),mono("")); }
function g(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
let count=0,seed=640817;
function rand(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed;}
let A=mono("","x"),B=mono("","x","y");
for(let d=0;d<=4;d++){
 for(let t=0;t<120;t++){
  const u=(rand()&127).toString(2).padStart(7,"0"),v=(rand()&127).toString(2).padStart(7,"0");
  const src=add(D(u,mono("","x"),mono("","x","y")),D(v,mono("","x"),mono("","x","y")),-1n);
  const dst=add(D(u,A,B),D(v,A,B),-1n);
  const wd=s=>W(s)+d*[...s].filter(c=>c==="y").length;
  const r=Math.min(...[...src.keys()].map(wd)),s=Math.min(...[...dst.keys()].map(W));
  if(r!==s)throw Error("depth");
  let want=0n,got=0n;
  for(const [w,n] of src)if(wd(w)===r){
   const b=[...w].filter(c=>c==="y").length,a=w.length-b;
   want=g(want,n*2n**BigInt(d*a+d*(d-1)/2*b));
  }
  for(const [w,n] of dst)if(W(w)===r)got=g(got,n);
  if(got!==want)throw Error("content");count++;
 }
 [A,B]=[mul(A,B),mul(B,A)];
}
console.log(count);
```
