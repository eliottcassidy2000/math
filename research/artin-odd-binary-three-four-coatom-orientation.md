# Exact orientations for three or four skew Artin coatom axes

The [intermediate-field coatom theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5ad715fc49a3e589da76956ea32d28c148fe337c/sources/artin-intermediate-field-coatom-erasure-exact-threshold.md) reduces joint ambiguity to one sign choice per skew axis. Here is the exact sign optimization for three and four specified **odd binary axes**, meaning the coefficient-field Galois image is full modulo each of those primes. This includes rational factors. Other axes need not be active; Jensen shows extra active axes cannot improve the minimum for the prescribed set. This is an equal-rank local collision threshold, without exact-order restrictions.

On the specified axes the optimal rank is the minimum of (m E(S)_+) for (S=sum_i arepsilon_i(p_i B_i-1)), where (B_i) are independent Bernoulli variables of means (1/p_i). The reduction to these unit moves is the cited theorem. Statements about optimal signs below are among these moves (up to reversal of all signs); no classification of all equal-cost larger moves or all fibers is claimed.

## Three: isolate the middle prime

For p<q<r the minimum rank is
```
(m/(pqr)) (r−1)(2pq−p−q+1).
```
Give the middle prime q the opposite sign from p and r. Isolating r ties exactly if r≥p+q−1; isolating p is strictly worse. At m=105 the first simultaneous rational move costs **138**, versus the **47** in the fully split complex model.

Proof: If s has the lone negative sign, i and j are the other two primes. Conditioning on its Bernoulli event gives the cost in units m/(pqr):
```
(s−1)(2ij−i−j+1)
 +(j−1)(i−s−1)_+ +(i−1)(j−s−1)_+ +(i+j−s−1)_+.
```
Inserting s=p,q,r gives the q baseline, the strictly positive extra ((q-p-1)(r-1)) for p, and the extra ((p+q-r-1)_+) for r. Putting all signs equal costs (3(p-1)(q-1)(r-1)); subtracting the q baseline leaves ((pq-2p-2q+2)(r-1)>0).

## Four: alternate the signs along the ordered primes

For p<q<r<s, use positives {p,r} and negatives {q,s}. The exact minimum rank in units m/(pqrs) is
```
2pqrs − p(rs−r−s+2qr−q+qs+1) + (q−1)(p+r−s)_+.
```
The pairing {p,s}|{q,r} ties exactly when s−r≥q; the noncrossing pairing {p,q}|{r,s} and all unbalanced sign counts are strictly worse. At m=1155 this costs **1770**.

For balanced signs write S=X−Y, with X,Y independent sums of the two uncentered prime-Bernoulli variables in each pair. Both means are 2, so the cost is 2pqrs−pqrs E min(X,Y). A pair a<b has positive values a,b,a+b with weights b−1,a−1,1 before dividing by ab. This nine-term minimum sum yields the formula and the following exact gaps from the alternating choice, with t=s−r and d=q−p:
```
nested:      p(q−t−1) − (q−1)(p−t)_+ + (p−1)(t−q)_+ + (t−d)_+;
noncrossing: p(s−1)(r−q−1) − (q−1)(p+r−s)_+
                                      +(s−1)(p+q−r)_+ +(r−1)(p+q−s)_+.
```
The first gap is zero for t≥q. For t≤p it is (t(d-1)+(t-d)_+>0). For p<t<q the first term is nonnegative; if it is zero, t=q−1 and the last term is p−1. The second gap is positive because its first term is at least p(s−1) and the single negative term has magnitude at most p(q−1).

For one negative axis d, conditioning on its Bernoulli event gives a lower bound by adding the no-event contribution
`(d−1)[abc+2(a−1)(b−1)(c−1)]`
and just those event contributions known nonnegative from the ordered primes alone: singletons above d, and subsets of size at least two whose largest prime is above d. For all same signs, (4\prod(p_i-1)) is already a lower bound (only the all-zero Bernoulli event was used). The short polynomial certificate below shows these five lower bounds exceed even the alternating cost with its hinge enlarged to ((q−1)(p−2)). It substitutes p=3+a, q=5+a+b, r=7+a+b+c, s=9+a+b+c+d and verifies nonnegative coefficients and a positive constant. Thus it is a uniform comparison, not a bounded prime sweep.

```js

const one={z:1}, V=x=>({[x]:1});const add=(a,b)=>{let c={...a};for(let k in b){c[k]=(c[k]??0)+b[k];if(!c[k])delete c[k];}return c;};const sub=(a,b)=>add(a,Object.fromEntries(Object.entries(b).map(([k,n])=>[k,-n])));const mul=(a,b)=>{let o={};for(let j in a)for(let k in b){let w=[...j.replace('z','')+k.replace('z','')].sort().join('')||'z';o=add(o,{[w]:a[j]*b[k]});}return o;};const pp=(x)=>sub(V(x),one);
function pairs(s){
 const [a,b,c,d]=s;let V1=[a,b,a+b],V2=[c,d,c+d];let W1=[pp(b),pp(a),one],W2=[pp(d),pp(c),one],sum={},R=[];
 
 function less(x,y){let t=Math.max(x.length,y.length),a=x.padStart(t,' '),b=y.padStart(t,' ');return [...a].every((z,i)=>z<=b[i]);}
 for(let i=0;i<3;i++)for(let j=0;j<3;j++){
  let x=V1[i],y=V2[j], w=mul(W1[i],W2[j]);
  if(less(x,y)||less(y,x)){const u=less(x,y)?x:y;sum=add(sum,mul(w,[...u].map(V).reduce(add,{})));}
  else{const u=x;sum=add(sum,mul(w,[...u].map(V).reduce(add,{})));R.push([x,y,w]);}
 }
 return [sum,R];
}
function odd(s){
 const [a,b,c,d]=s;let arr=[a,b,c],o=mul(pp(d),add(mul(mul(V(a),V(b)),V(c)),mul({z:2},mul(mul(pp(a),pp(b)),pp(c)))));let R=[];
 for(let S=1;S<8;S++){let x=arr.filter((_,i)=>S>>i&1).join(""), w=arr.filter((_,i)=>!(S>>i&1)).map(pp).reduce(mul,one);
 if(x.length===1&&x>d||x.length>=2&&x.at(-1)>=d){o=add(o,mul(w,sub([...x].map(V).reduce(add,{}),add(V(d),{z:2}))));}
 else if(x.at(-1)<d&&x.length>1)R.push([x,d,w]);}
 return [o,R];
}
const base=mul({z:2},mul(mul(V('p'),V('q')),mul(V('r'),V('s'))));const B=pairs('prqs'); const baseB=sub(base,B[0]); 

const pgs={p:add({z:3},V('a')),q:add({z:5},add(V('a'),V('b'))),r:add({z:7},add(add(V('a'),V('b')),V('c'))),s:add({z:9},add(add(add(V('a'),V('b')),V('c')),V('d')))};
function expand(o){let sum={};for(let k in o){let w={z:o[k]};for(const c of k)if(c!=='z')w=mul(w,pgs[c]);sum=add(sum,w);}return [sum,Object.entries(sum).filter(x=>x[1]<0)];}
const all=mul({z:4},['p','q','r','s'].map(pp).reduce(mul,one));

const H=mul(pp('q'),sub(V('p'),{z:2}));
for(const [s,want] of [["qrsp",308],["prsq",212],["pqsr",188],["pqrs",188],["all",116]]){
 const cost=s==="all"?all:odd(s)[0];
 const [a,b]=expand(sub(sub(cost,baseB),H));
 if(b.length||a.z!==want)throw Error("nonnegative gap");
}

```

This is a first-rank optimization of the *signed joint* cost; a largest fiber or a one-axis collision still answers a different question.
