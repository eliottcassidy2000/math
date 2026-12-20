# Actual prime census at the repeated-cap gate

For consecutive odd primes above 3 and below 200 million, scan near-top half-gap cones of attained cap H divisible by 3, with 6≤H≤60. In the branch containing H,H,1 or its reversal, **no near-top apex beat the cycle-walk endpoint ceiling**. This is an exact bounded search, not an all-start theorem. In particular the repeated-cap branch occurs on real prime blocks: at cap 15 it reaches depth nine with apex 13, and at cap 18 it reaches depth six with apex 16. The latter is distinct from the known depth-seven *cycle* witness.

| H | Named gate occurrences | Containing windows | Apex H−2 windows | Greatest depth | Ties | First start at greatest depth |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 10789 | 35951 | 3241 | 7 | 7 | 229,693 |
| 9 | 7964 | 61799 | 1427 | 9 | 2 | 7,870,619 |
| 12 | 3650 | 61012 | 599 | 8 | 1 | 143,070,569 |
| 15 | 2156 | 90718 | 302 | 9 | 1 | 132,298,961 |
| 18 | 394 | 35220 | 26 | 6 | 2 | 65,393,137 |
| 21 | 325 | 63780 | 14 | 3 | 14 | 8,897,687 |
| 24 | 190 | 103983 | 1 | 4 | 1 | 70,648,507 |

In total there were 25,598 gates, 1,178,877 distinct containing windows and 5,610 apex hits. No cap 27 through 60 gave a hit. At cap 15 the unique deepest witness is the half-gap tape `1,15,15,15,14,13,11,7,14,3` from 132,298,961 to 132,299,177. It has exactly one step with endpoint distance one on the left, so its balanced endpoint score is one.

## Exact scope and method

The [mod-three gate theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/f0d40dfe0c828532ea45c77bcdd9302c7d374c05/abstract-concepts/gilbreath-near-top-zero-mod-three-repeat-cap-gate.md) reduces the full near-top case at these caps to one isolated 2 among cap entries (endpoint score zero), a nearest-neighbor cycle walk, or the branch searched here. For the cycle, a contributing Lucas seam forces the smaller endpoint distance to be at most n−B, where B is the largest power of two at most n−1: a seam at submask i leaves at most i and n−i steps for the two endpoint distances. This argument works even if the lift winds around the finite cycle (cyclic distance only decreases); hence the ceiling tested is min(n−B,floor(H/2)). The absence of larger values in the searched residual branch makes that inequality hold for all near-top cones in the stated finite box.

Each window goes to its **leftmost** gate of the matching H, avoiding duplicate counting when multiple repeated-cap triples occur. Extend left and right only while gaps stay at most H; every containing window automatically attains H. Build the last edge of the adjacent-difference triangle on each append, so all lengths are tested using the original integer heights. The prime sieve supplies actual adjacency independently of the offset model. This calculation is not a proof at untested start values or caps.

```js
function scanRepeat(X,C){
 const a=new Uint8Array((X>>1)+1);
 for(let p=3;p*p<=X;p+=2)if(!a[p>>1])for(let j=p*p;j<=X;j+=2*p)a[j>>1]=1;
 let P=[];for(let j=5;j<=X;j+=2)if(!a[j>>1])P.push(j);
 const g=new Int32Array(P.length-1);
 for(let i=0;i<g.length;i++)g[i]=(P[i+1]-P[i])/2;
 const S=Array.from({length:C+1},()=>({gates:0,trials:0,hits:0,n:0,ties:0,ex:null,overs:0,example:null}));
 const prev=new Int32Array(C+1).fill(-1),buf=new Int32Array(2048);
 for(let k=0;k+2<g.length;k++){
   const H=g[k+1];if(H<6||H>C||H%3||!((g[k]===H&&g[k+2]===1)||(g[k]===1&&g[k+2]===H)))continue;
   const st=S[H];st.gates++;
   let l=k,r=k+2;
   while(l>prev[H]+1&&g[l-1]<=H)l--;
   while(r+1<g.length&&g[r+1]<=H)r++;
   if(r-l>=buf.length)throw Error("increase buffer");
   for(let i=l;i<=k;i++){
      for(let j=i;j<=r;j++){
         let z=g[j],n=j-i;
         for(let h=0;h<n;h++){const old=buf[h];buf[h]=z;z=Math.abs(z-old);}
         buf[n]=z;
         if(j<k+2)continue;
         st.trials++;
         if(z!==H-2)continue;
         st.hits++;
         const s=Math.min(g[i],H-g[i],g[j],H-g[j]);
         const ceiling=Math.min(n-2**(31-Math.clz32(n-1)),H>>1);
         const receipt=()=>({n,s,start:P[i],end:P[j+1],gaps:Array.from(g.slice(i,j+1)),ceiling});
         if(n>st.n){st.n=n;st.ties=0;st.ex=receipt();}
         if(n===st.n)st.ties++;
         if(s>ceiling){
            st.overs++;
            if(!st.example||n>st.example.n)st.example=receipt();
         }
      }
   }
   prev[H]=k;
 }
 return {X,C,table:S.flatMap((st,H)=>H>=6&&H%3===0?[{H,...st}]:[])};
}
const z=scanRepeat(200000000,60),S=k=>z.table.reduce((a,b)=>a+b[k],0);
if([S("gates"),S("trials"),S("hits"),S("overs")].join()!=="25598,1178877,5610,0")throw Error("census");
for(const s of z.table)if(s.ex){
 let a=s.ex.gaps;
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==s.H-2)throw Error("independent witness fold");
}
```
