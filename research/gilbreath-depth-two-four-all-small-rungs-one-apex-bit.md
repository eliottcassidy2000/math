# Exact depth-2/4 minima on the early rungs and one apex valuation test

The [large-rung span theorem](https://github.com/eliottcassidy2000/math/blob/9b867db7c8881d1317ad2333a179b05414e611b4/research/gilbreath-depth-two-four-exact-span-and-shared-zero.md) starts at s=12. Its span law actually holds from **s=4**, and the first three rungs have a separate exact plateau. For q=2^s the values below are combined **half-spans**; multiply by two for physical span.

| s | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|
| before the prime sieve | 52 | 52 | 60 | 90 | 162 | 306 | 594 |
| jointly admissible | 82 | 82 | 82 | 90 | 177 | 324 | 606 |
| minimizing tapes with physical bridge sites | 16 | 16 | 16 | 2 | 3 | 6 | 1 |

The same two oriented collapsed tapes attain 82 for q=2,4,8: their transfer is already 8. One orientation is (3,6,18,6,4), bridge 8, then (3,6,10,14,4). Each allows every subset of bridge offsets {3,5,6}, and no other subdivision. From s=4 onward the unsieved minimum is **9q/2+18**. The admissible minimum is 9q/2 plus the large-rung corrections (18,33,30,39,18,33,36,30,18,35,30,30) indexed by s mod 12. Large physical multiplicities have the separate [period-sixty replay](https://github.com/eliottcassidy2000/math/blob/32fd59121032a940cc4ec38016b957587771c4fc/research/gilbreath-depth-two-four-physical-minimizers-period-sixty.md).

## The shared zero collapses the valuation triangle to one test

Use the notation r=q/4 and B for the constant in b=r+B. In the forced shared-zero shape take
```
A = (a,r+B,7r+B,r+B,e)
B' = (a,r+B,3r+B,5r+B,e).
```
The structural part of the large-rung proof forces these shapes below 9q/2+39 for **q>234**: its tight numerical comparison is 5q/4+39/2<4q/3, and the transfer-2q exclusion also holds there. The two windows have the required distinct first drops exactly in this small box when B≥a+1 and the valuation test below passes. Under the cap all three fixed marks are at most 19. In particular their absolute differences, and |2B−a−e|, are smaller than r when q≥256.

All top, depth-one, depth-two and depth-three valuations agree automatically. For example the two outer depth-two entries are (5r−(B−a),5r−B+e) and (r−(B−a),3r+B−e). The two middle entries are exactly zero. Multiples of r have odd coefficients when a residual difference vanishes; otherwise the common signed residual selects the valuation. The apex entries are |e−a| and 2r+2B−a−e. Thus the exact remaining test is simply

    v₂(e−a) ≤ v₂(B−a).

Here v₂(0)=∞. Indeed the apex comparison is between the valuations of h=e−a and 2(B−a)−h; these agree exactly when v₂(h)<v₂(2(B−a)). The case 2(B−a)=h cannot pass, since the second apex then has valuation v₂(2r)>v₂(h). This rules out e=a and hence shared-gap gluing. A translate with a=1,B=2,e=2 gives the unsieved equality; smaller integer cost 6B+2a+2e is impossible. For the sieve, enumerate the symbolic profiles in the excess-39 box with this one test. Their collapsed sieve has period 60; its minimizing span values repeat every 12 phases, including 8–11. The four rungs s=4–7 already agree by the direct search.

## Finite exact replay for all small rungs

In the binary-control search let D be any positive multiple of q. Every candidate has half-span at least 2D+a+b+2(x+y+e): the possible overlap subtracts at most a+b from the combined lengths (shifts one and two were excluded by the preceding overlap theorem). The replay keeps each actual ordering and bridge. It filters depth-two and depth-four candidates before it varies e, because the first three left cells are independent of e. Each minimized collapsed bridge is then subdivided explicitly. This concerns local admissibility, not actual consecutive-prime occurrence.

```js
const finite=(q,max)=>{
function v(x){return x===0?99:31-Math.clz32(x&-x)}
function steady(a,b,c,d){const p=b-a,u=Math.abs(c-b),z=Math.abs(d-c),L=Math.abs(u-p);if(L<p)return L>0?2:-1;const H=Math.abs(L-Math.abs(z-u));if(H<L)return -1;return 4}
function tri(a){let out=[],u=[],i=0;while(a.length){let n=a[0];if(!i&&u.length&&n<u.at(-1))i=u.length;u.push(n);out.push(...a.map(v));a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}return [out.join(),i,u[i]]}
let best=[max+1,max+1],W=[[],[]],hits=0,boxes=0;
const mod=[3,5,7,11];const ok=P=>mod.every(p=>{let M=1,x=0;for(let t of P){x=(x+t)%p;M|=1<<x}return M!==(1<<p)-1});
function put(P,X,Y,d){
 let w=P.reduce((a,b)=>a+b,0);if(w>best[1])return;
 const C={P,X,Y,d};for(let i=0;i<2;i++){if(w>best[i]||i&&!ok(P))continue;if(w<best[i]){best[i]=w;W[i]=[]}W[i].push(C)}
}
for(let D=q;2*D+9<=max;D+=q)
for(let a=1;2*D+3*a+6<=Math.min(max,best[1]);a++)
for(let b=2*a;2*D+a+b+6<=Math.min(max,best[1]);b++)
for(let x=1;2*D+a+b+2*x+4<=Math.min(max,best[1]);x++)
for(let y=1;2*D+a+b+2*(x+y+1)<=Math.min(max,best[1]);y++){
 const l=steady(a,b,D+x,y),r=steady(a,b,x,D+y);if(l*r!==8)continue;boxes++;
 for(let e=1;2*D+a+b+2*(x+y+e)<=Math.min(max,best[1]);e++){
  const A=[a,b,D+x,y,e],B=[a,b,x,D+y,e],[z,i,u]=tri(A),[w,j,t]=tri(B);
  if(z!==w||i*j!==8||!u||!t)continue;hits++;
  if(y===a&&e===b)put([...A,...B.slice(2)],A,B,3);
  if(D+y===a&&e===b)put([...B,...A.slice(2)],B,A,3);
  for(const [X,Y] of [[A,B],[B,A]]){
   if(e===a)put([...X,...Y.slice(1)],X,Y,4);put([...X,...Y],X,Y,5);
   const g=best[1]-2*(D+a+b+x+y+e);
   for(let j=1;j<=g;j++)put([...X,j,...Y],X,Y,6);
  }
 }
}
return {q,best,boxes,hits,W:W.map(x=>x.slice(0,10)),n:W.map(x=>x.length)};
};
const wanted=[[2,52,82,16],[4,52,82,16],[8,60,82,16],[16,90,90,2],[32,162,177,3],[64,306,324,6],[128,594,606,1]];
for(const [q,a,b,c] of wanted){
 const r=finite(q,q<=8?100:5*q+60);let total=0;
 for(const W of r.W[1]){
  let x=0,P=[0,...W.P.map(j=>x+=j)],g=W.d===6?W.P[5]:0;
  for(let m=0;m<1<<Math.max(0,g-1);m++){
   let T=P.slice();for(let j=1;j<g;j++)if(m>>(j-1)&1)T.push(P[5]+j);
   if([3,5,7,11,13,17,19].every(p=>p>T.length||new Set(T.map(x=>x%p)).size<p))total++;
  }
 }
 if([...r.best,total].join()!==[a,b,c].join())throw Error(q);
}
const wide=s=>{
const H=39,v=x=>!x?99:31-Math.clz32(Math.abs(x)&-Math.abs(x));
const mod=(x,p)=>(x%p+p)%p;
const pass=(P)=>[3,5,7,11,13,17,19,23,29,31,37,41].every(p=>{
 if(P.length<p)return true;let R=1;for(let i=0;i<s-2;i++)R=R*2%p;
 return new Set(P.map(([a,b])=>mod(a*R+b,p))).size<p;
});
let best=H+1,ans=[];
for(let a=1;a<=H;a++)for(let B=a+1;6*B+2*a+2<=H;B++)for(let e=1;6*B+2*a+2*e<=H;e++){
 if(v(e-a)>v(B-a))continue;
 const X=[[0,a],[1,B],[7,B],[1,B],[0,e]],Y=[[0,a],[1,B],[3,B],[5,B],[0,e]],base=6*B+2*a+2*e;
 for(let r=0;r<2;r++)for(let g=0;g+base<=Math.min(best,H);g++){
  const S=r?Y:X,T=r?X:Y,L=[...S,...(g?[[0,g]]:[]),...T],P=[[0,0]];
  for(const [u,w] of L){const a=P.at(-1);P.push([u+a[0],w+a[1]])}
  if(!pass(P))continue;
  if(g+base<best){best=g+base;ans=[]}
  let n=0,bridge=[];
  for(let mask=0;mask<1<<Math.max(0,g-1);mask++){
   const E=[];for(let j=1;j<g;j++)if(mask>>(j-1)&1)E.push(j);
   if(pass(P.concat(E.map(z=>[P[5][0],P[5][1]+z])))){n++;bridge.push(E)}
  }
  ans.push([a,B,e,r,g,n,bridge]);
 }
}
return {s,best,ans,n:ans.reduce((x,a)=>x+a[5],0)};
};
const H=[18,33,30,39,18,33,36,30,18,35,30,30];
for(let s=8;s<68;s++)if(wide(s).best!==H[s%12])throw Error("stable "+s);
```
