# Period 37: unlabel both frames, independently at every edge

The [two perfect sheet gauges](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md) are exchanged by Frobenius. A priori one could lose location by forgetting which gauge produced which answer. In fact we can forget that identity *independently at every edge*, not just exchange the two whole frames. An edge keeps its pencil color and the ordinary integer sum of its two sign bits (0, 1 or 2). The resulting unordered bag recovers every signed simple quadrilateral in the original naming. This is an equivariant report: Frobenius transports the colors and leaves the ternary value on each transported edge unchanged.

Write (g=70844,h=105457), normalizing both at vertex 18, and (d=g\mathbin{\mathrm{XOR}}h=36685). For an edge (uv), the mixed answer 1 means exactly that (uv) crosses the cut of (d); otherwise 0 and 2 preserve the common sign. This is precisely the three-state comparison (equal on sheet 0, differ, equal on sheet 1), with no choice of gauge in the report. In a two-candidate color fiber, sort the four distinct colors and let (x,y) be the two sign vectors of the first candidate, (a,b) those of the second. The ternary mismatch mask is
[
 ((x\oplus y)\oplus(a\oplus b))\;\lor\;((x\land y)\oplus(a\land b)).
]
Each coordinate encodes the sum losslessly via (disagreement, both one). Thus only the 486 ambiguous color bags need checking, of which none have zero mismatch. There are 108, 288, 90 at ternary distances 1, 2, 3 respectively.

The cut mask alone settles 360 of the 486 fibers. In the other 126, there is always a shared noncrossing color on which the common sign differs. This gives a decomposition into a cut probe and a sign probe used only when needed. Alternatively, after the color bag, one adaptively selected ternary color probe suffices (and is sometimes necessary); any fixed choice of color ranks needs all four ranks, since exactly 24, 30, 30, 24 fibers differ only at ranks 1, 2, 3, 4 respectively. A pooled ternary value is not a claim of one physical bit read.

For the gluing analogy, this separates a fixed frame, which does not exist here under Frobenius, from a decodable invariant measurement on a transported pair of frames, which does. No averaging or invariant-basis assumption is needed. This is an auxiliary clock theorem, not a theorem about consecutive primes or existence of the absolute shtuka.

## Exact replay (JavaScript)

The field pencil uses the original [field certificate](https://github.com/eliottcassidy2000/math/commit/35dc82992bdc584e1b274030b123fc946877355f) and [signed color construction](https://github.com/eliottcassidy2000/math/blob/b2c9d5aa08d2b32ddc49b43bf29a32684c2317f6/research/gilbreath-37-clock-antipodal-color-switches-and-three-42-prisms.md).

```js
const q=1<<18;
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function pw(u,n){let v=[1,0];while(n){if(n&1)v=M(v,u);u=M(u,u);n>>=1}return v}
let t=Array.from({length:37},(_,i)=>pw([217303,134320],i)[1]);
let gen=pw([2,0],1533)[0], ix=new Map(Array.from({length:171},(_,i)=>[pw([gen,0],i)[0],i]));
let C={};for(let i=1;i<=18;i++)for(let j=i+1;j<=18;j++){let inv=pw([m(t[i],t[j]),0],q-2)[0];C[i*32+j]=[j-i,i+j].map(k=>ix.get(pw([m(t[k],inv),0],511)[0]))}
const p=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1};
let D=new Map();for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)for(let d=c+1;d<=18;d++)for(let v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]]){let e=v.map((x,i)=>[x,v[(i+1)%4]].sort((x,y)=>x-y));for(let s=0;s<16;s++){let A=e.map(([x,y],i)=>[C[x*32+y][s>>i&1],(1<<(x-1))^(1<<(y-1)),s>>i&1]).sort((x,y)=>x[0]-y[0]);let k=A.map(x=>x[0]).join();if(!D.has(k))D.set(k,[]);D.get(k).push(A)}}
const B=[...D.values()].filter(x=>x.length>1);
const R=(A,g)=>A.reduce((s,[,m,b],i)=>s|((p(m&g)^b)<<i),0);
const F=g=>{let h=0;for(let i=1;i<=18;i++){let j=2*i;h|=((g>>(i-1)&1)^(j>18?1:0))<<(Math.min(j,37-j)-1)}return h&(1<<17)?h^((1<<18)-1):h};
const sig=(A,gs)=>gs.map(g=>R(A,g)).sort((a,b)=>a-b).join();
const bad=gs=>B.filter(([A,Z])=>sig(A,gs)===sig(Z,gs)).length;
const pairs=B.filter(([A,Z])=>sig(A,[70844,105457])===sig(Z,[70844,105457]));

const H={}, U={};let collisions=0;
for(const [A,Z] of B) {
 const x=R(A,70844),y=R(A,105457),a=R(Z,70844),b=R(Z,105457);
 const cut=x^y, other=a^b, d=(cut^other)|((x&y)^(a&b));
 H[d]=(H[d]||0)+1;if(cut===other)U[d]=(U[d]||0)+1;
 if(sig(A,[70844,105457])===sig(Z,[70844,105457]))collisions++;
}
const must=(v)=>{if(!v)throw Error("certificate mismatch")};
must(B.length===486&&D.size===146394&&B.every(z=>z.length===2&&new Set(z[0].map(row=>row[0])).size===4));
must(collisions===0&&!H[0]);
must([H[1],H[2],H[4],H[8]].join()==="24,30,30,24");
must(Object.values(U).reduce((s,n)=>s+n,0)===126);
must(F(70844)===105457&&F(105457)===70844);
console.log({H,U,collisions});

```
