# Two Choudhry quintet seeds: exact pin optimization

Keeping the same five free sites on each side, up to a common translation and positive integral dilation, need not keep the original end gaps or endpoint. The exact minimum strict widths-eight half-spans with one apex equal to 1 and the other different are:

| Free seed (normalized combined minimum 0) | Unrestricted | Jointly prime-admissible |
| --- | ---: | ---: |
| [(5,30,232,312,385) vs (0,37,225,320,382)](https://github.com/eliottcassidy2000/math/blob/5a0bfcce360cd2bde7133ce97cef3352b564e368/research/gilbreath-width-eight-choudhry-unit-apex-span-727.md) | **487**, apices 1 and 15 | **1393**, apices 1 and 49 |
| [(16,21,266,565,600) vs (0,40,261,581,586)](https://github.com/eliottcassidy2000/math/blob/051c2466e24ac3f7d30fce6e0f8642d8c84695d1/research/gilbreath-width-eight-choudhry-unit-apex-span-1883.md) | **1089**, apices 11 and 1 | **3259**, apices 31 and 1 |

The first seed previously had exhibited upper bounds 727 and 2179. These minima are over pins and integer dilations of each named seed only, not over all ideal quintet pairs. No actual consecutive-prime windows are asserted.

The minimum unscaled and minimum admissible boards of the first seed are, respectively:
```
0 17  30  55 257 337 410  484  487
0 17  25  62 250 345 407  484  487

0  1  75 150 756 996 1215 1249 1393
0  1  60 171 735 1020 1206 1249 1393
```
For the bottom pair the joint residue counts after doubling offsets are 1,2,4,6,7,7,9 at 2,3,5,7,11,13,17. Higher primes cannot be filled by the at most 14 distinct marks. For the second seed the counts at the admissible minimum, in the same order, are 1,2,4,5,10,9,11.

## Why the search is complete

Denote the common first gap, distance from the first pin to the combined free minimum, distance from the combined free maximum to the penultimate pin, and last gap by positive integers a,b,c,d. With scaled free width C the total is a+b+C+c+d. The four internal gaps of each quintet are fixed. The six central gaps therefore depend only on b,c, which can be enumerated up to the span bound. The internal strict comparisons are unchanged by attaching the end gaps, so unequal or tied internal tapes are rejected.

When adding an end gap x, the new boundary is a recursion x_(j+1)=|x_j−r_j|, where r_j are read from the old boundary. On an integer interval where the tapes share all comparisons seen so far, the two live boundary values have a common slope s=±1, with separate constants u,v. The next tests are the signs of s x+u−r_j and s x+v−r'_j. For each common choice of sign, intersect the interval with two linear inequalities. This drops the zeros and updates the shared slope and the two constants. For a left attachment the orientation of both signs is reversed, which does not change the equality test.

First apply this exact interval procedure to a, and try all its surviving integer choices. Then apply it to d; on each surviving interval at most two d values can give either apex 1. The wheel removes candidates whose union fills an odd prime class. The first four powers remain equal because the seed moments agree and the translation, scale, and pins are common. A direct final forward fold checks both tapes and apices.

The unscaled minima are smaller than twice their free widths, so all larger integral dilations are too wide. For the admissible minima, every nonmultiple of 3 is excluded even before adding pins because each free quintet alone covers mod 3. The displayed minima are smaller than six times their free widths. Hence only dilation 3 can compete with them. Reflections of whole boards preserve span and give the same optimization by reflecting the pins back.

## Exact replay

~~~js
function optimize(u,v,k,H,wheel){
const U=u.map(x=>k*x),V=v.map(x=>k*x),W=[3,5,7,11,13,17],C=Math.max(U.at(-1),V.at(-1));
const dif=a=>a.slice(1).map((z,i)=>z-a[i]),UI=dif(U),VI=dif(V),ur=C-U.at(-1),vr=C-V.at(-1);
function tape(g){let mask=0,L=[],R=[];while(g.length){L.push(g[0]);R.push(g.at(-1));const d=[];for(let j=1;j<g.length;j++){const t=g[j]-g[j-1];if(!t)return null;mask=mask*2+(t>0);d.push(Math.abs(t));}g=d;}return [mask,L,R];}
function ok(g,h){return g&&h&&g[0]===h[0];}
function edges(LA,LB,H){
 let I=H>=1?[[1,H,1,0,0]]:[];
 for(let j=0;j<LA.length;j++){
  const J=[];for(const [l,h,s,a,b] of I){
   const p=LA[j]-a,q=LB[j]-b;
   for(const t of [-1,1]){
    const lo=s*t===1?Math.max(l,Math.max(t*p,t*q)+1):l;
    const hi=s*t===-1?Math.min(h,Math.min(-t*p,-t*q)-1):h;
    if(lo<=hi)J.push([lo,hi,s*t,t*(a-LA[j]),t*(b-LB[j])]);
   }
  }I=J;if(!I.length)break;
 }return I;
}
let bs=[],cs=[],best=H+1,out=[],counters=[0,0,0];
for(let b=1;b+C+3<=H;b++){const A=[b+U[0],...UI],B=[b+V[0],...VI];if(ok(tape(A),tape(B)))bs.push([b,A,B]);}
for(let c=1;c+C+3<=H;c++)if(ok(tape([...UI,c+ur]),tape([...VI,c+vr])))cs.push(c);
for(const [b,A0,B0] of bs)for(const c of cs){if(b+c+C+2>Math.min(H,best))break;
 const A=[...A0,c+ur],B=[...B0,c+vr],X=tape(A),Y=tape(B);if(!ok(X,Y))continue;counters[0]++;
 for(const [l,h] of edges(X[1],Y[1],Math.min(H,best)-b-c-C-1))for(let a=l;a<=h;a++){
   counters[1]++;
   const U1=tape([a,...A]),V1=tape([a,...B]);if(!ok(U1,V1))throw Error("bad prepend");
   const j=a+b,y=j+C+c;
   const x=[0,a,...U.map(z=>j+z),y],z=[0,a,...V.map(z=>j+z),y];
   if(wheel&&W.some(p=>new Set([...x,...z].map(i=>i%p)).size===p))continue;
   for(const [dl,dh,s,u,v] of edges(U1[2],V1[2],Math.min(best,H)-y)){
     if(u===v)continue;
     for(const d of new Set([s*(1-u),s*(1-v)])){if(d<dl||d>dh||y+d>Math.min(best,H))continue;
       if(wheel&&W.some(p=>new Set([...x,...z,y+d].map(i=>i%p)).size===p))continue;
       const E=tape([a,...A,d]),F=tape([a,...B,d]);if(!ok(E,F)||E[1].at(-1)!==s*d+u||F[1].at(-1)!==s*d+v)throw Error("bad append");
       counters[2]++;
       if(y+d<best){best=y+d;out=[];}out.push([[...x,y+d],[...z,y+d],s*d+u,s*d+v]);
     }
   }
 }
}return {best,out,bs:bs.length,cs:cs.length,counters};
}
const examples=[
 [[5,30,232,312,385],[0,37,225,320,382],1,727,false,487,1],
 [[5,30,232,312,385],[0,37,225,320,382],3,2179,true,1393,1],
 [[16,21,266,565,600],[0,40,261,581,586],1,1883,false,1089,3],
 [[16,21,266,565,600],[0,40,261,581,586],3,5647,true,3259,1]
];
for(const [U,V,k,H,w,expected,n] of examples){
 const z=optimize(U,V,k,H,w);
 if(z.best!==expected||z.out.length!==n)throw Error(JSON.stringify(z));
 for(const [a,b] of z.out)for(let j=1n;j<=4n;j++){
   const m=x=>x.reduce((s,v)=>s+BigInt(v)**j,0n);
   if(m(a)!==m(b))throw Error("moment");
 }
 console.log(z);
}
~~~
