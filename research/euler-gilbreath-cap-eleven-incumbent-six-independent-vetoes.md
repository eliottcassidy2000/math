# Six later primes independently veto the cap-eleven incumbent segment

The [wheel-through-29 replay](https://github.com/eliottcassidy2000/math/commit/8cb47486848f53fa2409613e7e7f612dc0d632ac) exhibits a cap-eleven lane-zero maximum of 151 in segment [15854,17207], under omissions (14,14,19) at primes (19,23,29). On this **one segment and phase**, none of the primes 31,37,41,43,47,53 permits length 151. Their exact refined maxima and maximizing omissions are:

| New prime | Maximum | Omissions attaining it |
|---:|---:|---|
| 31 | 132 | 24 |
| 37 | 148 | 32 |
| 41 | 146 | 23 |
| 43 | 149 | 26 |
| 47 | 149 | 41 |
| 53 | 149 | 6,15,40 |

Prime 59 is different: it preserves 151, but only under omitted residue 38. The six vetoes are **individual**. No joint refinement can restore a path destroyed by one of them. Conversely the 59 witness says nothing about whether this or another maximum survives other primes. This is not a claim that these results lower the *global* wheel ceiling, since other maximizer segments or parent phases may exist.

The useful next search rule is to use 31 first on branches with the same physical constraints, not to refine the smallest loss first. In this segment its 19-transition margin is substantially larger than that of any other prime in the table. The test retains the incidence of the best paths rather than only their length. The [maximum-path omission ledger](https://github.com/eliottcassidy2000/math/commit/407b23dc798c15efd5415d566933da07040765dc) can do the zero-versus-positive loss decision in one marked pass; the following scalar replay also prices the actual losses.

```js
function laneDP(H,l,r,good){
 const K=H+1,S=3*K*K, rows=Array.from({length:K},()=>({
   a:new Int32Array(S).fill(-1),b:new Int32Array(S).fill(-1),label:new Int32Array(S).fill(-1)
 }));
 const best=[0,0,0], link=new Int32Array(r-l+1);
 for(let i=l;i<=r;i++)if(good(i)){
   for(let c=1;c<=H&&i-c>=l;c++)if(good(i-c))link[i-l]|=1<<c;
 }
 for(let i=l;i<=r;i++){
   const row=rows[i%K];row.a.fill(-1);row.b.fill(-1);row.label.fill(-1);
   for(let C=link[i-l];C;C&=C-1){const c=31-Math.clz32(C&-C), j=i-c, old=rows[j%K];
    for(let B=link[j-l];B;B&=B-1){const b=31-Math.clz32(B&-B), k=j-b;
     for(let A=link[k-l];A;A&=A-1){const a=31-Math.clz32(A&-A);
      const y=Math.abs(Math.abs(a-b)-Math.abs(b-c)),m=y%3,key=3*(a*K+b)+m;
      const z=1+(old.label[key]===y?old.b[key]:old.a[key]),q=3*(b*K+c)+m;
      if(z>best[m])best[m]=z;
      if(row.label[q]===y){if(z>row.a[q])row.a[q]=z;}
      else if(z>row.a[q]){row.b[q]=row.a[q];row.a[q]=z;row.label[q]=y;}
      else if(z>row.b[q])row.b[q]=z;
     }
    }
   }
 }
 return best;
}
const H=11,l=15854,r=17207;
const g=i=>[3,5,7,11,13,17].every(p=>i%p)&&i%19!==14&&i%23!==14&&i%29!==19;
if(laneDP(H,l,r,g)[0]!==151)throw Error("incumbent");
for(const [p,max,opts] of [[31,132,"24"],[37,148,"32"],[41,146,"23"],[43,149,"26"],[47,149,"41"],[53,149,"6,15,40"],[59,151,"38"]]){
 const A=Array.from({length:p},(_,u)=>laneDP(H,l,r,i=>g(i)&&i%p!==u)[0]);
 if(Math.max(...A)!==max||A.flatMap((v,i)=>v===max?[i]:[]).join()!==opts)throw Error([p,A]);
}
```
