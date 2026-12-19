# Global four-read optimum on the five-leaf unequal-depth broadcast tree

[Euler's example](https://github.com/eliottcassidy2000/math/blob/429b33ffeb6e7fb473c6353574e92992e60b9d87/research/euler-broadcast-four-reads-unequal-paths.md) has a fair root with two depth-two sibling pairs and a depth-three singleton C. Here all edge correlations are the same ρ, with 0≤ρ≤1. **Euler's policy is globally Bayes-optimal among all adaptive four-leaf policies at every ρ**, not merely better than the fixed bank or optimized within its own class.

The optimum success is
```
1/2 + (3ρ² − ρ⁴ + ρ⁵ − ρ⁷)/4.
```
It strictly beats every fixed bank for 0<ρ<1. The best fixed bank switches at ρ₀+2ρ₀³=1, giving the exact optimal adaptive advantage
```
ρ⁵(1−ρ²)/4                   when ρ≤ρ₀,
ρ²(1−ρ²)(1−ρ)/8              when ρ≥ρ₀.
```
The lower branch increases up to ρ₀; the upper branch decreases after ρ₀, since its interior maximum is at (√41−1)/10<ρ₀. Thus the [previous maximum for Euler's policy](https://github.com/eliottcassidy2000/math/blob/d854ce2f158bf8e75bb6914559b65eaeadf8ba12/research/tree-broadcast-four-read-unequal-path-gain-optimum.md) is a global optimum on this homogeneous-edge tree.

For a fixed bank using C, condition on the one full sibling pair. When that pair agrees its reliability is M=ρ²/p, with p=(1+ρ²)/2. The singleton reliabilities are L=ρ² and c=ρ³. Relative to the bank with both full pairs, that C-bank gains only when its two singletons are united against the agreed pair and are stronger. Its gain is max(0,p[c(1−ML)−(M−L)]/4), or max(0,ρ²(1−ρ²)(2ρ³+ρ−1)/8). When the full pair disagrees, L≥c, and the best fixed decision is unchanged. This yields the fixed-bank switch.

## A short exact certificate over the whole interval

For a particular five-sign configuration, conditional on root h, multiply the two factors 1+ρ²[h(x+y)+xy] for the sibling pairs and the factor 1+hρ³c for C. Divide by 32 to obtain the joint conditional probability. Let W be the difference of the two numerator weights for each configuration. A policy and terminal guesses define a polynomial: sum each terminal pattern's W with the sign of its guess. Its Bayes success is 1/2 plus that polynomial divided by 128.

The recursion below keeps every polynomial not certified dominated. Terminal guesses contribute both signs, and a query chooses two subpolicies independently on its two outcomes. Domination uses componentwise comparison of the degree-seven Bernstein coefficients, scaled by 105: all Bernstein basis functions are nonnegative on [0,1]. No sample points or rounded signs are used. Remarkably no state retains more than two polynomials and the root retains just one. The final check verifies that Euler's actual query policy attains the same polynomial, using the same sign certificate on each terminal transcript.

```js
const z=Array(8).fill(0), add=(a,b)=>a.map((x,i)=>x+b[i]);
const mul=(a,b)=>a.reduce((o,x,i)=>{b.forEach((y,j)=>o[i+j]+=x*y);return o;},z.slice());
const bits=i=>Array.from({length:5},(_,j)=>(i>>j)&1);
const W=Array.from({length:32},(_,i)=>{
 const [x,y,v,w,c]=bits(i).map(b=>2*b-1);
 const p=h=>mul(mul([1,0,h*(x+y)+x*y],[1,0,h*(v+w)+v*w]).slice(0,5),[1,0,0,h*c]);
 const a=p(1),b=p(-1);return a.map((x,j)=>x-b[j]);
});
const C=(n,k)=>k===0?1:n<k?0:C(n-1,k-1)+C(n-1,k);
const bar=p=>Array.from({length:8},(_,j)=>p.reduce((s,x,i)=>s+x*C(j,i)*(105/C(7,i)),0));
const dom=(p,q)=>p.every((x,i)=>x>=q[i]);
const neg=p=>p.map(x=>-x), M=new Map();
function keep(S,p){
 const b=bar(p);
 if(S.some(q=>dom(q.b,b)))return;
 for(let i=S.length-1;i>=0;i--)if(dom(b,S[i].b))S.splice(i,1);
 S.push({p,b});
}
function F(m,v,d){
 const k=m+32*v+1024*d;
 if(M.has(k))return M.get(k);
 const S=[];
 if(!d){
  const p=W.reduce((a,w,i)=>(i&m)===v?add(a,w):a,z);
  keep(S,p);keep(S,neg(p));
 }else for(let q=1;q<32;q*=2)if(!(m&q))
  for(const a of F(m|q,v,d-1))for(const b of F(m|q,v|q,d-1))
   keep(S,add(a.p,b.p));
 M.set(k,S);return S;
}
const best=F(0,0,4), wanted="0,0,96,0,-32,32,0,-32";
if(best.length!==1 || String(best[0].p)!==wanted ||
   Math.max(...[...M.values()].map(S=>S.length))!==2)throw Error("optimum");
const groups=new Map();
for(let i=0;i<32;i++){
 const [a,b,c,d,e]=bits(i);
 const k=(a===c?[0,a,c,b,d]:[1,a,c,e,a===e?b:d]).join();
 groups.set(k,add(groups.get(k)||z,W[i]));
}
let score=z;
for(const p of groups.values()){
 if(dom(bar(p),z))score=add(score,p);
 else if(dom(z,bar(p)))score=add(score,neg(p));
 else throw Error("terminal sign");
}
if(String(score)!==wanted)throw Error("named policy");
```

The proof concerns these five leaves and homogeneous symmetric edge correlations. It does not establish optimality for arbitrary unequal branches, nor change the equal-path impossibility theorem.
