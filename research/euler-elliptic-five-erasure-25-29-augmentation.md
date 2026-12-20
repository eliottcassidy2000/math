# Five erasures: explicit 29-lane augmentation

With the [computer-assisted 24-lane optimum for four erasures](https://github.com/eliottcassidy2000/math/blob/cc9b6ff14d807d8b2e576a1049ef19e32e971ca3/research/shannon-elliptic-four-erasure-exact-24-two-port-lift.md), the next unrestricted interval is **25–29**. The lower bound is monotonic under deleting a lane: any five-erasure bank punctures to a four-erasure bank.

For the upper bound retain the 24-lane witness and its named basis. List every named row i and competitor u with exactly five outside bits. There are 258 ordered constraints: 26 for two rows, 28 for two, and 30 for five. A new column a covers one such constraint exactly when a_i=0 and u dot a=1. Existing outside distances cannot decrease. Thus a finite set cover of these tight constraints suffices, not a fresh code search. Choosing the available column covering the most remaining constraints (ties by least mask) gives **96, 153, 259, 268, 22**. The extended distance is eight, and the minimum named outside distance is six.

```js
const C=[274,417,262,280,288,448,128,9,18,40,80,37,75,98,196,81,46,5,2,152,160,132,17,332];
const p=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const words=Q=>Array.from({length:512},(_,u)=>Q.reduce((m,x,j)=>m|((p(u&x)%2)<<j),0));
const V=words(C), F=[];
for(let i=0;i<9;i++)for(let u=1;u<512;u++)if(u!==(1<<i)&&p(V[u]&~V[1<<i])===5)F.push([1<<i,u]);
if(F.length!==258)throw Error("tight constraints");
const A=[96,153,259,268,22];
if(F.some(([i,u])=>!A.some(a=>!(a&i)&&(p(a&u)%2))))throw Error("coverage");
const Q=C.concat(A),W=words(Q);
if(new Set(Q).size!==29||Q.includes(0)||Math.min(...W.slice(1).map(p))!==8)throw Error("ambient");
for(let i=0;i<9;i++)for(let u=1;u<512;u++)if(u!==(1<<i)&&p(W[u]&~W[1<<i])<6)throw Error("outside");
```

This provides a usable five-erasure bank, not a sharp minimum or a rank test.
