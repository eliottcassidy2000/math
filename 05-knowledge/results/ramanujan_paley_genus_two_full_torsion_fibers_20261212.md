# Full 2-primary groups in three Paley six-card collisions

**New integral separations.** The F₂₃ six-cards with the very same base polynomial have quadratic-extension groups with exponent lists (2,2,7,7) and (3,3,6,6). Of the F₄₃ four-way even-spectrum fiber, all but a pair are separated by the full quadratic-extension group: the four cards give exactly three different groups. In the marked subfiber of size three, the trace −8 card first separates at 32-torsion, while the ±16 cards agree as abstract 2-primary groups over every even extension. This last assertion does not identify their marked torsion.

Write (a,b,c,d) for the 2-primary group C_(2^a)×C_(2^b)×C_(2^c)×C_(2^d). These are the complete base, quadratic-twist, and quadratic-extension lists:

| q | Branch card | Base | Base twist | Quadratic extension |
|---|---|---|---|---|
| 19 | 0,6,9,14,15,18 | 1,1,1,4 | 1,1,1,4 | 2,2,5,5 |
| 19 | 0,5,9,14,15,18 | 1,1,3,3 | 1,1,2,2 | 3,3,4,4 |
| 23 | 0,1,2,3,5,14 | 1,1,1,6 | 1,1,1,6 | 2,2,7,7 |
| 23 | 0,1,2,3,5,21 | 1,1,2,5 | 1,1,2,5 | 3,3,6,6 |
| 43 | 0,1,2,3,4,14 | 1,1,2,5 | 1,1,2,2 | 3,3,3,6 |
| 43 | 0,1,2,3,4,17 | 1,1,1,3 | 1,1,1,6 | 2,2,4,7 |
| 43 | 0,1,2,3,4,18 | 1,1,1,4 | 1,1,1,5 | 2,2,5,6 |
| 43 | 0,1,2,3,7,39 | 1,1,1,5 | 1,1,1,4 | 2,2,5,6 |

The F₁₉ lists reproduce Parmenides's independent derivation. The cards come from [Hadamard](https://github.com/eliottcassidy2000/math/commit/20ef81d16e6613bf85affbebb58c78bcac2acd53), [Kaczynski](https://github.com/eliottcassidy2000/math/commit/b9ac2cd0fcac4316f0cdb924eca698d6d3639441), and [Cauchy](https://github.com/eliottcassidy2000/math/commit/36f264ffa629858858970fee87977b8991bfb62a); the F₄₃ level-32 separation was also calculated by Cauchy. For example at q=43 all four quadratic lists sum to 15, as required by their common polynomial. For each even extension r, add v₂(r)−1 to every quadratic exponent by [the shifted-union rule](https://github.com/eliottcassidy2000/math/commit/a17084e623c7e9fb4346ed4ee43fd99f4c2b362b); for odd r retain the base list. Thus the F₂₃ distinction persists in all extensions, not just at a fixed torsion level.

## An independent finite certificate

Move the last branch point d to infinity. With D=∏_(a≠d)(d−a), the monic odd-degree model has roots D/(a−d), coming from X=D/(x−d), Y=D²y/(x−d)³. Multiplying these roots by a fixed nonsquare gives a monic model of the quadratic twist (the degree five is odd).

Every rational group element is represented uniquely by a reduced Mumford pair (u,v) with u monic, deg u≤2, deg v<deg u, and u dividing f−v². Enumerate exactly these pairs, including the identity (1,0), and double each using [Cantor's exact polynomial arithmetic](https://doi.org/10.1090/S0025-5718-1987-0866101-0). For doubling let g=A u+B(2v) be the monic gcd. Compose with U=u²/g² and V=(Auv+B(v²+f))/g modulo U. While the degree exceeds two, replace U by the monic quotient (f−V²)/U and V by −V modulo the new U. At every step every division used as exact is checked. Counting the identity after k doublings directly gives the order of the 2^k-kernel; its successive log₂ differences are the numbers of cyclic factors with exponent at least k. The computation enumerates 19,136 classes in 16 Jacobians and verifies the full group orders as well as the four Smith exponents. Extension lists then follow algebraically, without a census in the quadratic fields.

```js
function jac(p,Q,twist){
 const m=x=>(x%p+p)%p,I=Array(p).fill(0),R=new Set();for(let a=1;a<p;a++){R.add(m(a*a));for(let b=1;b<p;b++)if(m(a*b)===1){I[a]=b;break;}}
 const scal=twist?Array.from({length:p-1},(_,i)=>i+1).find(x=>!R.has(x)):1;
 const tr=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
 const plus=(a,b,k=1)=>tr(Array.from({length:Math.max(a.length,b.length)},(_,i)=>m((a[i]||0)+k*(b[i]||0))));
 const mul=(a,b)=>{if(!a.length||!b.length)return [];const c=Array(a.length+b.length-1).fill(0);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]=m(c[i+j]+v*w)));return tr(c);};
 const scale=(a,k)=>tr(a.map(x=>m(x*k)));
 const div=(a,b)=>{if(!b.length)throw Error('zero');a=a.slice();const q=Array(Math.max(0,a.length-b.length+1)).fill(0);while(a.length>=b.length){const k=a.length-b.length,c=m(a.at(-1)*I[b.at(-1)]);q[k]=c;for(let i=0;i<b.length;i++)a[k+i]=m(a[k+i]-c*b[i]);tr(a);}return [tr(q),a];};
 const mod=(a,b)=>div(a,b)[1];
 const exact=(a,b)=>{const [q,r]=div(a,b);if(r.length)throw Error('not exact');return q;};
 const mon=a=>scale(a,I[a.at(-1)]);
 const eg=(a,b)=>{if(!b.length){const k=I[a.at(-1)];return [scale(a,k),[k],[]];}const [q,r]=div(a,b),[g,x,y]=eg(b,r);return [g,y,plus(x,mul(q,y),-1)];};
 const d=Q.at(-1),D=Q.slice(0,-1).reduce((c,x)=>m(c*(d-x)),1);
 const f=Q.slice(0,-1).reduce((f,x)=>mul(f,[m(-scal*D*I[m(x-d)]),1]),[1]);
 function dbl(u,v){
  if(u.length===1)return [[1],[]];
  const [g,a,b]=eg(u,scale(v,2));
  let U=exact(mul(u,u),mul(g,g)),V=mod(exact(plus(mul(mul(a,u),v),mul(b,plus(mul(v,v),f))),g),U);
  while(U.length>3){const W=mon(exact(plus(f,mul(V,V),-1),U));V=mod(scale(V,-1),W);U=W;}
  if(mod(plus(f,mul(V,V),-1),U).length)throw Error('invalid result');
  return [U,V];
 }
 const list=[[[1],[]]];
 for(let x=0;x<p;x++){
  const u=[m(-x),1],r=mod(f,u)[0]||0;
  for(let y=0;y<p;y++)if(m(y*y)===r)list.push([u,tr([y])]);
 }
 for(let a=0;a<p;a++)for(let b=0;b<p;b++){
  const u=[b,a,1],r=mod(f,u);
  for(let c=0;c<p;c++)for(let d0=0;d0<p;d0++)
   if(m(d0*d0-c*c*b)===(r[0]||0)&&m(2*c*d0-c*c*a)===(r[1]||0))list.push([u,tr([d0,c])]);
 }
 let alive=list,X=[1],round=0,vals=[];let N=list.length,v=0;while(N%2===0){v++;N/=2;}
 while(round<=v){
  X.push(alive.reduce((s,x)=>s+(x[0].length===1),0));
  alive=alive.map(([u,w])=>dbl(u,w));round++;
 }
 let prev=0,ranks=[];for(const h of X.slice(1)){const l=Math.log2(h);ranks.push(l-prev);prev=l;}
 for(let i=0;i<ranks.length-1;i++)for(let k=0;k<ranks[i]-ranks[i+1];k++)vals.push(i);
 if(prev!==v||vals.reduce((x,y)=>x+y,0)!==v)throw Error('order');
 return {N:list.length,f,vals,X};
}
const batch=[
 [19,[[0,6,9,14,15,18],[0,5,9,14,15,18]]],
 [23,[[0,1,2,3,5,14],[0,1,2,3,5,21]]],
 [43,[[0,1,2,3,4,14],[0,1,2,3,4,17],[0,1,2,3,4,18],[0,1,2,3,7,39]]]];
const out=batch.flatMap(([p,cards])=>cards.map(Q=>({p,Q,base:jac(p,Q,false),twist:jac(p,Q,true)})));
const next=(a,b)=>{
 const e=a.concat(b).filter(v=>v>1).map(v=>v+1).sort((v,w)=>v-w);
 return Array(4-e.length).fill(2).concat(e);
};
const expected=[[2,2,5,5],[3,3,4,4],[2,2,7,7],[3,3,6,6],[3,3,3,6],[2,2,4,7],[2,2,5,6],[2,2,5,6]];
out.forEach(({base,twist},i)=>{
 if(String(next(base.vals,twist.vals))!==String(expected[i]))throw Error('extension list');
});
console.log(out);
```
