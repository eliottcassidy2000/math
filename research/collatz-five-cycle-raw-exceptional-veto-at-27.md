# The exceptional maps through wrap 31 do not give a raw pentagon

This raises the [raw five-cycle lower bound](https://github.com/eliottcassidy2000/math/blob/93a95d2d13092d5a8350636e3149ef62d67aeebe/research/collatz-isolated-five-cycle-fourteen-wraps-raw-gap.md) to **at least 32 wraps** on both rails; the pure flip-support threshold remains 14. The distinction is the same as in the [calibrated triangle](https://github.com/eliottcassidy2000/math/blob/764d7f21f1f09a764c366660fbb81601e966686f/research/collatz-fixed-gap-triangle-exact-eighteen-and-twenty-six-wraps.md) and [named 30-wrap bank](https://github.com/eliottcassidy2000/math/blob/9544811bb9439706a318a8e4f99478322c616055/research/collatz-30-wrap-named-support-raw-eight-fixed.md). No product or root-congruence filter is needed for this negative result.

In centered units n=5(m+σ)/1536, plus-rail relations are affine maps n→(a n−c)/b with c=(5D+51(a−b))/1536 and D=a m−b m' in (−12a,12b), D≡297(a−b) mod1536. Include the inverse of every map. The minus rail negates c (and uses σ=9/5). A fixed edge signature that does not compose to the identity can close at at most one root value, so those finitely many signatures are irrelevant to sufficiently large orders. Four nonidentity vertices on the same affine path must be distinct as affine functions. Capped slopes cannot cross distinct rational wrap phases for sufficiently large roots, uniformly over these finite templates.

For an exceptional walk with five steps, rotate it to begin with an exceptional map. Try its first three maps and look up the inverse of their composite in a table of two-step composites. At caps 27, 28, 29, and 30 there are respectively 1,128, 4,700, 22,978, and 55,468 distinct rooted exceptional affine sequences after re-rooting at the minimum leading order. At 31 there are 95,972 exceptional sequences and still no raw survivor. The purely centered census also finds no witness through 31 by running the earlier centered routine at 31 (121,094 centered sequences before exact support checks). For the exceptional sequences, split each exact scaled phase at every strip endpoint. On each open interval, the active-pair histories flip and all others do not. Quotient parity before the lower wrap is j−1 and after it is j; at a nonintegral phase use its floor. Require the silent bits to be constant after a row complement, then require the *same* five baseline choices to finish every row. No sequence passes this test on either rail. At the cap slope the test permits offsets up to the cap computed from the chosen root, which can only over-admit if a different site with the same leading slope lies lower on the reflected rail.

```js
const W=31,g=(a,b)=>b?g(b,a%b):Math.abs(a);
const N=(a,b,d)=>{const k=g(g(a,b),d);return[a/k,b/k,d/k]};
const A=([a,b,d],[p,q,c])=>N(a*p,b*q,p*d+c*b);
const T=new Map(),pair=new Map(),out=new Map();
for(let j=2;j<=W;j++)for(let i=1;i<j;i++){const r=(j-i)*297%1536;for(const d of [r,r-1536])if(-12*j<d&&d<12*i){const c=(5*d+51*(j-i))/1536;for(const t of [N(j,i,-c),N(i,j,c)])T.set(t.join(),t);}}
const ts=[...T.values()];
for(const t of ts)for(const s of ts){const z=A(t,s).join(),v=pair.get(z)||[];v.push(t);pair.set(z,v);}
for(const e of ts.filter(t=>t[2]))for(const v of ts)for(const w of ts){
 const x=A(e,v),y=A(x,w),key=N(y[1],y[0],-y[2]).join();
 for(const t of pair.get(key)||[]){const s=[[1,1,0],e,x,y,A(y,t)];if(new Set(s.map(a=>a.join())).size!==5)continue;
  const z=s.slice().sort(([a,b,d],[p,q,c])=>a*q-p*b||d*q-c*b)[0];
  if(s.some(([a,b,d])=>a*z[1]>(W+1)*b*z[0]))continue;
  const u=s.map(([a,b,d])=>N(a*z[1],b*z[0],d*z[0]-a*z[2]));out.set(u.map(a=>a.join()).join(';'),u);
 }}
function scan(zz,sign){
 const den=zz.reduce((d,[a,b])=>d*b/g(d,b),1),s=sign===1?51:9,bkt=new Map(),want=[3,6,12,24,17];
 for(let i=0;i<5;i++)for(let j=1;j<=W;j++){const [a,b,d]=zz[i],x=j*a*den/b;if(x>(W+1)*den)continue;
  const low=j*(1536*sign*d*den/b-s*den),v=bkt.get(x)||[];v.push([low,low+60*j*den,i,j]);bkt.set(x,v);}
 const menu=want.map(()=>[]);
 for(const [x,v] of bkt){const ep=[...new Set(v.flatMap(e=>e.slice(0,2)))].sort((a,b)=>a-b);
  for(let j=0;j+1<ep.length;j++){const l=ep[j],h=Math.min(ep[j+1],x===(W+1)*den?-s*x:Infinity);if(l>=h)continue;
   const mask=v.filter(e=>e[0]<=l&&l<e[1]).reduce((m,e)=>m|1<<e[2],0),i=want.indexOf(mask);if(i<0)continue;
   let P=0;for(let k=0;k<5;k++){const [a,b]=zz[k],t=v.find(e=>e[2]===k),q=t?t[3]-(l<t[0]?1:0):Math.floor(x/(a*den/b));P|=(q&1)<<k;}
   const silent=P&(31^mask);if(silent===0||silent===(31^mask))menu[i].push(P^(silent?31:0));
  }}
 return Array.from({length:32},(_,f)=>f).some(f=>menu.every((a,i)=>a.includes(f&want[i])));
}
if(out.size!==95972)throw Error(out.size);
for(const z of out.values())for(const sign of [1,-1])if(scan(z,sign))throw Error([z,sign]);
```
