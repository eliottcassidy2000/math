# One additional signed carry retains the actual Rule 126 column

For the public single-cell Rule 126 orbit, the [17-state crossing counter](https://github.com/eliottcassidy2000/math/blob/a72340d1900124f7318f8bc5ef25eff2063ff287/research/heraclitus-rule126-cross-reset-triples-total-recurrence.md) sums all columns. A single extra subtraction carry makes it a column-resolved reader in one pass through the block bits. It can retain the lag and the previous reset address at the same time.

In the [three-mask coordinates](https://github.com/eliottcassidy2000/math/blob/086dbc7bac32b09943665342e642a7c8f45ca3b3/research/rule126-cross-reset-triples-exact-lag-counts.md) the named column is x=L−1−u+y, where y=2s+epsilon and L=2^m. Thus its low m bits are those of y−u−1. Start an extra signed carry at −1. At each digit compute c+y_i−u_i, emit its low bit as x_i, and retain its floor division by two. The carry can take only −1 and 0, and its terminal value must be −1 to give the actual column in [0,L), not a wrapped lift. In the product with the original counter only 19 states are reachable. The lag bit is already input h_i, and the earlier backward offset bit is the low bit of the original v carry plus h_i−u_i. Filtering on any combination of these output labels costs only a constant-size transition per dyadic level. It also permits unranking witnesses by suffix counts: order the eight input triples at each step and use the marked continuation counts to select the next one. The full input word recovers u,h,y, hence all three times and the original column.

This is a finite-state refinement, not a claimed bijection with colored domino tilings. The total tiling recurrence does not by itself retain a column. For example at width eight the column totals at x=4,5,6,7 are 1,4,3,3; reflecting the column alone does not preserve the full counts. The replay checks 21,844 named column–lag pairs through width 128, plus all column totals through width 256. This is about the fixed public Rule 126 orbit only.

```js
function bylag(L,h) {
 let total=0;
 for(let u=Math.ceil((h-1)/2);u<=Math.min(h-1,L-1-h);u++)
 for(let e=0;e<2;e++)
 for(let s=0;2*s+e<=2*u+1-h;s++)
 if (!(s&~u) && !((s+((h+e)>>1))&~(u+h)) &&
     !((h-1-u)&(s+((L-h+e)>>1)))) total++;
 return total;
}
// state: carries of w=u+h, v=h-u-1, k=2u+1-h-y,
// p=h+y, q=y-h; previous bits u,w,v; flag for low digit.
const first=[0,-1,1,0,0,0,0,0,1];
const states=[first], key=a=>a.join(","), ids=new Map([[key(first),0]]), adj=[];
function good(a){return a[0]===0&&a[1]===0&&a[2]+a[5]>=0&&(a[3]&~a[6])===0&&a[7]===0;}
function step(a,u,h,y){
 const [W,V,K,P,Q,U,bw,bv,init]=a;
 const w=W+u+h, v=V+h-u, k=K+(U)-h-y, p=P+h+y,q=Q+y-h;
 if(!init&&((y&~U)||((p&1)&~bw)||((q&1)&bv)))return null;
 return [w>>1,v>>1,k>>1,p>>1,q>>1,u,w&1,v&1,0];
}
for(let i=0;i<states.length;i++){
 let A=[];for(let z=0;z<8;z++){
  let b=step(states[i],z>>2,(z>>1)&1,z&1);if(!b)continue;
  let k=key(b);if(!ids.has(k)){ids.set(k,states.length);states.push(b);}
  A.push(ids.get(k));
 }adj.push(A);
}
function atColumn(m,x,lag=null){
 let D=new Map([["0,-1",1n]]);
 for(let j=0;j<m;j++){
  let E=new Map;
  const X=(x>>j)&1;
  for(const [k,w] of D){const [i,c]=k.split(",").map(Number);
   for(let z=0;z<8;z++){
    const u=z>>2,h=(z>>1)&1,y=z&1;
    if(lag!==null&&h!==((lag>>j)&1))continue;
    const cp=c+y-u;
    if((cp&1)!==X)continue;
    const b=step(states[i],u,h,y);
    if(!b)continue;
    const j2=ids.get(key(b))+","+(cp>>1);
    E.set(j2,(E.get(j2)||0n)+w);
   }
  }D=E;
 }
 let ans=0n;for(const [k,w] of D){const [i,c]=k.split(",").map(Number);if(c===-1&&good(states[i]))ans+=w;}return ans;
}
let M=0;
for(let L=2;L<=256;L*=2){
 const S=Array.from({length:L},()=>Array(L).fill(0));
 for(let h=1;h<L;h++)for(let u=Math.ceil((h-1)/2);u<=Math.min(h-1,L-1-h);u++)
 for(let e=0;e<2;e++)for(let s=0;2*s+e<=2*u+1-h;s++)
 if(!(s&~u)&&!((s+((h+e)>>1))&~(u+h))&&!((h-1-u)&(s+((L-h+e)>>1)))){
  S[L-1-u+2*s+e][h]++;
 }
 const log=Math.log2(L);
 for(let x=0;x<L;x++){
  if(atColumn(log,x)!==BigInt(S[x].reduce((a,b)=>a+b)))throw Error([L,x]);
  if(L<=128)for(let h=0;h<L;h++){
   if(atColumn(log,x,h)!==BigInt(S[x][h]))throw Error([L,x,h]);M++;
  }
 }
}
console.log({M});
```
