# Induced rainbow C12: the largest prime gap must be at least 144

The [projected-shore exclusion](https://github.com/eliottcassidy2000/math/blob/024bb47a1215ecf90f291e4fae78fe989b3c9fed/research/gilbreath-induced-ten-cycle-prime-sieve-and-twelve-site-bound.md) rules out all half-gap caps through 66. The next five levels can be tested with only two new middle gaps. The exact replay excludes both, so an induced rainbow twelve-site guard cycle on consecutive odd primes needs an ordinary gap of at least **144**. No occurrence at 144 is asserted.

## Why only two new shells?

The odd guards and the mod-3 wheel fix the mod-six class of each shore. Translate the leftmost site to zero. Each within-shore gap is a multiple of six, and a gap between the last left and first right sites is 1 or 5 mod 6. In particular if the half-gap cap is at most 71, every within-shore gap is at most 66. The only cases not handled by the previous exclusion have middle gap exactly 67 or exactly 71. A length-12 consecutive odd-prime window touching 3 must start at 3; its odd-slot span is 19 and does not contain twelve eligible distinct prime labels, so it does not evade the wheel argument.

Write L for the last left site and R for the internal span of the right shore. Reversing allows R≤L. When the middle gap is C, the first right site is forced at y₀=L+C and the right endpoint is H=y₀+R. The midpoint must lie strictly between the shores, so R>L−C. Also R is a multiple of six and at least 30. This replaces the earlier scan over all middle gaps with a single forced first column for each (L,R). At each allowed right site the induced condition requires exactly two eligible edges to the fixed left shore. Keep their two prime labels when projecting that right column to an edge. The projected C₆ must be connected and degree two, with all original labels distinct, and the twelve positions must still pass the full odd wheel.

| Forced middle half-gap | Projected banks with both endpoint columns and enough interior columns | Interior insertions | Full-wheel cycles |
|---:|---:|---:|---:|
| 67 | 85427 | 20276 | 0 |
| 71 | 89220 | 25112 | 0 |

The early bank count is taken before requiring endpoint-label compatibility. The replay does not assign primality to any selected site and cannot establish an actual occurrence.

```js
function solve(C){
 const k=6, Cint=6*Math.floor(C/6), minGap=6, U=2*(k-1)*Cint+C, pr=new Uint8Array(U+1);pr.fill(1,2);
 for(let p=2;p*p<=U;p++)if(pr[p])for(let q=p*p;q<=U;q+=p)pr[q]=0;
 let V=[0],found=[],B=0,T=0;
 const Q=[3,5,7,11];
 function visit(){
 const L=V[5],y0=L+C, mL=1<<5;
 for(let R=Math.max(6*(k-1),L-C+1);R<=L;R++){
 if(R%6)continue;
 const H=y0+R,h=H>>1;if(H%6!==1&&H%6!==5)continue;
 const cols=[];function col(y){let g=0,ls=[],ds=[];for(let i=0;i<6;i++){let d=y-V[i];if(d>h&&pr[d]){ls.push(i);ds.push(d);if(++g>2)return null;}}return g===2?[y,ls[0],ls[1],ds[0],ds[1]]:null;}
 const start=col(y0),end=col(H);if(!start||!end)continue;
 for(let y=y0+6;y<H;y+=6){let c=col(y);if(c)cols.push(c);}
 if(cols.length<4)continue;B++;
 const D=new Uint8Array(6),E=new Uint8Array(6),used=new Uint8Array(U+1),cur=[start];
 function add([y,a,b,d,e],plus){D[a]+=plus;D[b]+=plus;E[a]^=1<<b;E[b]^=1<<a;used[d]=plus===1;used[e]=plus===1;}
 function ok([y,a,b,d,e]){return D[a]<2&&D[b]<2&&!(E[a]>>b&1)&&!used[d]&&!used[e];}
 add(start,1);if(!ok(end))continue;add(end,1);
 for(let i=0;i<6;i++)if(!D[i]&&!cols.some(c=>i===c[1]||i===c[2])){cur.length=0;break;}if(!cur.length)continue;
 function dfs(i,left,Y){if(!left){
 if(H-Y>Cint||D.some(x=>x!==2))return;
 let mask=1;for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(mask>>j&1)mask|=E[j];
 if(mask!==63)return;
 const W=[...V,...cur.map(x=>x[0]),H];if(Q.some(q=>new Set(W.map(x=>x%q)).size===q))return;
 found.push({H,V:W,g:W.slice(1).map((y,i)=>y-W[i])});return;}
 for(;i<=cols.length-left;i++){const c=cols[i],z=c[0];if(z-Y>Cint)break;if(H-z>left*Cint||!ok(c))continue;T++;add(c,1);cur.push(c);dfs(i+1,left-1,z);cur.pop();add(c,-1);}
 }
 dfs(0,4,y0);
 }
 }
 function l(){if(V.length===6){visit();return;}for(let g=minGap;g<=Cint;g+=6){V.push(V.at(-1)+g);l();V.pop();}}
 l();return {C,B,T,found};
}
for (const [C,B,T] of [[67,85427,20276],[71,89220,25112]]) {
  const z=solve(C);
  if(z.B!==B||z.T!==T||z.found.length) throw Error(JSON.stringify(z));
}
```
