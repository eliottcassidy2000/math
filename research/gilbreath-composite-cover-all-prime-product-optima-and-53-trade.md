# All-prime composite-cover optima: the closer collar needs 53 to save modulus

The [bounded-bank product census](https://github.com/eliottcassidy2000/math/blob/fe5c66bf3e926b213bfa0fcafd9e2a3b5cabc572/research/gilbreath-smallest-composite-cover-modulus-versus-prime-cutoff.md) leaves open whether primes beyond the tested banks can improve the modulus. They can. For **B followed by A at spacing 192**, replace 11 and 17 in the previously optimal bank through 43 by **53**. The exact unrestricted minimum is
```
3,707,948,398,815,570 = 43# · 53/(11·17).
```
An attaining residue is **1,839,109,557,843,217** modulo that product. Its strike phases keep all marked endpoints unstruck and force every required hole composite on sufficiently large lifts. It says nothing about actual primality of the endpoints.

The other nine bounded-bank minima are globally optimal with no prime cap. In particular A then B at spacing 228 keeps its full primorial through 41, and the two width-13 cases that omitted 11 keep exactly 59#/11. The **least maximum prime** for the close order is still 43, from the earlier cutoff proof; the least-product certificate instead pays for 53. The modulus decreases by a factor of 187/53.

## Eliminate the entire infinite tail of primes

Write E for the marked offsets, H for the still-uncovered holes after the fixed 2/3 phase, and D for the span of their union. At each used prime there is one struck residue, forbidden to contain any endpoint. For **every prime p>D**, offsets are pairwise distinct modulo p. Such a prime can strike exactly one chosen hole, and that hole can be chosen arbitrarily without striking an endpoint. After a set of small-prime choices, if h holes remain, their exact cheapest finish using only primes greater than D is the product of the first h primes greater than D. No matching problem remains in that suffix: any bijection from the h holes to the h primes works. Thus no solution needs a prime beyond the first |H| above D.

The computation explores all p≤D, either omitting it or choosing one of its allowed nondominated strike sets. It finishes at the exact singleton product. To prune, for each remaining prime keep its best strike cardinality and calculate the least product able to pay for the remaining number of holes *as if* those capacities did not overlap. This relaxation cannot overcharge. At the same remaining prime index and uncovered set, a higher product already spent cannot help. The incumbent upper bound in each row is certified by the previous replay, except that the closer order improves it here.

This is the [single-charge cover](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-by-single-charge-compression.md) perspective with a different tail: eliminating the singleton primes is exact before making the cardinality relaxation. The [factorial bridge counts](https://github.com/eliottcassidy2000/math/blob/64f873bd43cb54e208a71e5ea8427cc52dabc521/research/gilbreath-wheel-forced-bridge-counts-by-coverage-compression.md) count the bijections rather than minimize their product. The [cap-22 next-wheel audit](https://github.com/eliottcassidy2000/math/blob/d26e93084ad658a9830930e87913328550ad630c/research/gilbreath-cap22-next-wheel-exact-horizons-and-actual-prime-audit.md) deliberately uses a different endpoint test: an admissible prefix and a certificate making the skipped sites composite answer different questions.

## Exact replay

The gap word is in units of six after an initial gap four. In paired rows only the two collar interiors need coverage.

```js
function data(w){
 let E=[0,4];for(const a of w)E.push(E.at(-1)+6*Number(a));
 let H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 return {E,H};
}
const W=["1121221112111","1121222121112","1212212211122","1221112111221","2211122122121","22111212","1212221","1222121"];
function join(w,x,d){let a=data(w),b=data(x);return{E:[...a.E,...b.E.map(z=>z+d)],H:[...a.H,...b.H.map(z=>z+d)]}}
const dat=[...W.map(data),join(W[6],W[7],228),join(W[7],W[6],192)];
const expected=["614889782588491410","174796395468564785370","614889782588491410","13082761331670030","174796395468564785370","200560490130","200560490130","200560490130","304250263527210","13082761331670030"];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const all=[];for(let p=2;p<2000;p++)if(all.every(q=>p%q))all.push(p);
function global(E,H,upper){
 let choice=null,best=BigInt(upper)/6n,calls=0;
 const span=Math.max(...E)-Math.min(...E),m=H.length;
 const G=all.filter(p=>p>=5&&p<=span).map(p=>{
  const bad=new Set(E.map(z=>z%p)),S=new Map();
  H.forEach((h,j)=>{const r=h%p;if(!bad.has(r))S.set(r,(S.get(r)??0)|(1<<j));});
  const opts=[...S].filter(([r,s])=>![...S.values()].some(t=>t!==s&&(s&t)===s)).sort((a,b)=>pc(b[1])-pc(a[1]));
  return {p,b:BigInt(p),opts,cap:Math.max(0,...opts.map(a=>pc(a[1])))};
 }).filter(g=>g.cap).sort((a,b)=>Math.log(a.p)/a.cap-Math.log(b.p)/b.cap);
 const large=all.filter(p=>p>span).slice(0,m),val=[1n]; if(large.length!==m)throw Error('prime bank bound');for(const p of large)val.push(val.at(-1)*BigInt(p));
 const lower=Array(G.length+1);lower[G.length]=val;
 for(let i=G.length-1;i>=0;i--){const {b,cap}=G[i],L=lower[i+1];lower[i]=L.map((v,h)=>{const z=b*L[Math.max(0,h-cap)];return z<v?z:v});}
 const memo=G.map(()=>new Map()),sel=[];
 function go(i,k,c){
  if(c*lower[i][pc(k)]>=best)return;
  if(++calls>6000000)throw Error("budget");
  if(i===G.length||!k){const v=c*val[pc(k)];if(v<best){best=v;choice=sel.slice();let j=0;H.forEach((h,t)=>{if(k>>t&1){const p=large[j++];choice.push([p,h%p]);}})}return;}
  const old=memo[i].get(k);if(old!==undefined&&old<=c)return;memo[i].set(k,c);
  const {p,b,opts}=G[i],selSet=new Set();
  for(const [r,s] of opts){const hit=k&s;if(!hit||selSet.has(hit))continue;selSet.add(hit);sel.push([p,r]);go(i+1,k&~s,c*b);sel.pop();}
  go(i+1,k,c);
 }
go(0,(1<<m)-1,1n);return{cost:String(6n*best),choice,calls,span,m};
}
for(let i=0;i<dat.length;i++){
 const {E,H}=dat[i],r=global(E,H,expected[i]),want=i===9?"3707948398815570":expected[i];
 if(r.cost!==want)throw Error("global minimum "+i);
 if(i===9){
  const x=1839109557843217n;
  const check=r.choice;
  if(!check||check.some(([p,t])=>E.some(e=>e%p===t))||
     H.some(h=>!check.some(([p,t])=>h%p===t))||
     check.reduce((m,[p])=>m*BigInt(p),6n)!==BigInt(want)||
     x%6n!==1n||check.some(([p,t])=>(x+BigInt(t))%BigInt(p)!==0n))
    throw Error("new CRT witness");
 }
}
```
