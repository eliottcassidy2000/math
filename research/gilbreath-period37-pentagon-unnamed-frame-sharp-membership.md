# Period 37: the unnamed two-frame pentagon needs a vertex sidecar

The [best single-frame pentagon bags](https://github.com/eliottcassidy2000/abstract-structures/blob/1357d6be325ee9d5cbc0b4b3881502ab7c07979f/research/gilbreath-period37-pentagon-location-gauge-floor.md) have 315 collisions. Unlike [quadrilaterals](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md), pentagons cannot be completely decoded by the ternary sign sums from the two Frobenius-swapped frames. But the two-frame read has an exact repair using just named vertex memberships.

Of 3,290,112 signed simple pentagons, the agreement-flag bag leaves 4,482 two-candidate fibers; the ternary sum bag leaves 252; and 108 still collide if the two whole signed bags are kept but the ordering of the frames is forgotten. For five distinct colors the pair of whole bags determines the ternary bag, so the last count can be checked on the ternary collisions. The 96,336 pentagons with repeated colors are checked separately: none collide in the whole-bag model. The replay also verifies that all 252 ternary-collision pairs have different vertex supports, so clean feedback can resolve each with one extra read. For fixed banks, the exact budgets for zero faults, one erasure, and one wrong membership are **6, 9, 12**. Example optimal masks are 1613, 5095, 21503 (the low bit is vertex 1).

The enumeration uses exact 50-bit packed keys for sorted color-sign pairs, below the 53-bit exact-integer threshold. Locate all duplicate ternary keys, replay their candidates, and retain the symmetric differences of supports (126 distinct masks). The exact lower and upper bounds come from requiring every mask to be hit 1, 2 or 3 times. Change the main loop to kinds 0–2 to obtain the gauge-only, ternary, and agreement-only fiber counts; the detailed replay is for kind 1 only. This is an auxiliary-clock calculation, not a claim about prime gaps.

```js
const q=1<<18;
function m(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&q)a^=262273}return c}
function M([a,b],[c,d]){let t=m(b,d);return [m(a,c)^m(t,2048),m(a,d)^m(b,c)^t]}
function pw(u,n){let v=[1,0];while(n){if(n&1)v=M(v,u);u=M(u,u);n>>=1}return v}
let t=Array.from({length:37},(_,i)=>pw([217303,134320],i)[1]);
let gen=pw([2,0],1533)[0], ix=new Map(Array.from({length:171},(_,i)=>[pw([gen,0],i)[0],i]));
let C={};for(let i=1;i<=18;i++)for(let j=i+1;j<=18;j++){let inv=pw([m(t[i],t[j]),0],q-2)[0];C[i*32+j]=[j-i,i+j].map(k=>ix.get(pw([m(t[k],inv),0],511)[0]))}
const p=x=>{x^=x>>>16;x^=x>>>8;x^=x>>>4;return (0x6996>>>(x&15))&1};

const F=[70844,105457], colors=[],edges=[];
for(let a=1;a<=18;a++)for(let b=a+1;b<=18;b++)for(let c=b+1;c<=18;c++)for(let d=c+1;d<=18;d++)for(let e=d+1;e<=18;e++){
 const V=[b,c,d,e];
 for(let i of V)for(let j of V)if(j!==i)for(let k of V)if(k!==i&&k!==j){
  const l=b+c+d+e-i-j-k;if(i>l)continue;
  const w=[a,i,j,k,l],E=w.map((x,r)=>[Math.min(x,w[(r+1)%5]),Math.max(x,w[(r+1)%5])]);
  edges.push(E.map(([x,y])=>[(1<<(x-1))|(1<<(y-1)),...C[x*32+y]]));
 }
}
const N=edges.length*32, tab=new Float64Array(N);
for(let kind=1;kind<2;kind++){
 let at=0;
 for(let P of edges)for(let s=0;s<32;s++){
  let W=P.map(([m,c0,c1],i)=>{
   let b=s>>i&1,c=b?c1:c0,x=b^p(F[0]&m),y=b^p(F[1]&m);
   return c*4+(kind===0?x:kind===1?x+y:x^y)
  }).sort((a,b)=>a-b);
  tab[at++]=W.reduce((x,w)=>x*1024+w,0);
 }
 tab.sort();let H={},n=1;for(let i=1;i<=N;i++)if(i<N&&tab[i]===tab[i-1])n++;else{H[n]=(H[n]||0)+1;n=1}
 console.log({kind,N,H}); if(kind!==1)continue;let D=new Map();for(let i=1;i<N;i++)if(tab[i]===tab[i-1])D.set(tab[i],[]);
for(let P of edges)for(let s=0;s<32;s++){
 let W=P.map(([m,c0,c1],i)=>{let b=s>>i&1;return [b?c1:c0,b^p(F[0]&m),b^p(F[1]&m)]}).sort((a,b)=>a[0]-b[0]||a[1]+a[2]-b[1]-b[2]);
 let k=W.reduce((x,[c,a,b])=>x*1024+4*c+a+b,0);
 if(D.has(k)) {
 let a=W.map(x=>x[1]).join(''),b=W.map(x=>x[2]).join('');
 D.get(k).push([P.reduce((x,e)=>x|e[0],0),[a,b].sort().join(' '),new Set(W.map(x=>x[0])).size]);
 }
}
let U=new Set(), anon=0, zero=0, repeated=0;for(let [a,b] of D.values()){U.add(a[0]^b[0]);anon+=+(a[1]===b[1]);zero+=+(a[0]===b[0]);repeated+=+(a[2]<5)}
const wt=m=>m.toString(2).replace(/0/g,'').length;
let costs=[];if(!zero)for(let d=1;d<=3;d++){let k=19,w;for(let m=1;m<1<<18;m++)if(wt(m)<k&&[...U].every(x=>wt(x&m)>=d)){k=wt(m);w=m}costs.push([k,w])}
if(anon!==108||zero||repeated||U.size!==126||costs.map(x=>x[0]).join()!=="6,9,12")throw Error("certificate mismatch"); console.log({anon,zero,repeated,U:U.size,costs});
}

```

### Repeated-color check

Use the same setup through `edges`, before the first `const N`, and append:

```js
const M0=new Map();let n=0;
for(let P of edges)for(let s=0;s<32;s++){
 let W=P.map(([m,c0,c1],i)=>{let b=s>>i&1;return [b?c1:c0,b^p(F[0]&m),b^p(F[1]&m)]});
 let c=W.map(x=>x[0]).sort((a,b)=>a-b);if(c.every((x,i)=>i===0||x!==c[i-1]))continue;
 let xy=[1,2].map(i=>W.map(x=>2*x[0]+x[i]).sort((a,b)=>a-b).reduce((a,b)=>512*a+b,0)).sort((a,b)=>a-b).join(" ");
 M0.set(xy,(M0.get(xy)||0)+1);n++;
}
if(n!==96336||M0.size!==n)throw Error('repeated-color verification failed');

```
