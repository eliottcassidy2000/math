# A sharp difference between mod 5 and mod 7: upgrading already-read bits

Continue [the trusted span, one wrong comparison audit](https://github.com/eliottcassidy2000/math/blob/5e2e497cbd02f3900a3875a0412154dde26a4404/research/gilbreath-wrong-sign-span-mod5-mod7-fresh-faults.md) at width seven, cap 14, at most two ordinary gaps above 8. Banks are universal fixed sets of second-bit cells. Distance d corrects a further t lies and e erasures when d=2t+e+1. The question is whether banks optimal at different distances can be nested, so previous reads are never wasted when uncertainty increases.

| Trusted half-span modulus | Optimal sizes at distances 1, 2, 3 | Number of optimal banks | Full nested chain? |
|---|---|---|---|
| 5 | 4, 7, 10 | 3, 11, 2 | No, even the first and last cannot nest |
| 7 | 4, 7, 9 | 22, 136, 2 | Yes |

At mod 5 any optimal four-cell bank needs **at least eleven total reads** to reach distance three without discarding old reads; the three individual minima are 11, 11, 12 in the enumeration below, up to order. Eleven can be achieved even while passing through an optimal seven-cell bank at distance two. Row-major masks are 135266433, 135270535, 135467463. At mod 7 the masks 4165, 135367, 151783 are a full nested optimal chain. Thus **7 is the smallest modulus admitting a nested universal optimum through these three distances**: below 5 or at 6 the full second-bit plane cannot reach distance three, while 5 has the strict upgrade penalty. These fixed optimization statements are exact on the wheel, not a claim of sharpness over actual prime windows alone.

## Replay

A pair with different first-hit labels and true direction logs at distance at most two can share a reported one-error log. With trusted parity and span congruence, the fixed second-bit constraint is exactly d reads from that pair's disagreement mask. The search takes any unmet constraint and branches over choosing its remaining demand from its currently unused bits. Every extension of the current bank must contain at least one of those subsets; pruning when it exceeds the best total keeps all equality cases. Once the optimal banks are known, actual mask containment decides whether previously made reads can be reused at the next optimum.

```js
function obs(row){
 let p=0,z=0,s=[],i=0,d=0,hit=-1;
 while(row.length){if(d&&hit<0&&row[0]>1)hit=d; for(const x of row){p|=(x&1)<<i;z|=((x>>1)&1)<<i++;} const a=row.slice(1).map((v,i)=>v-row[i]);s.push(...a.map(Math.sign));row=a.map(Math.abs);d++;}
 return {p,z,s,hit};}
const groups=new Map(),seen=new Set();
function go(x,w,k){if(w.length===7){let key=w.join('');if(seen.has(key))return;seen.add(key);let v={key,...obs(w)};if(!groups.has(v.p))groups.set(v.p,[]);groups.get(v.p).push(v);return;}
for(let h=1;h<=7;h++){let j=k+(h>4),y=x+2*h;if(j<=2&&y%3&&y%5&&y%7)go(y,[...w,h],j);}}
for(let x=1;x<105;x++)if(x%3&&x%5&&x%7)go(x,[],0);
function pc(x){let n=0;while(x){x&=x-1;n++;}return n;}
let hist={},pairs=[];for(const g of groups.values())for(let j=1;j<g.length;j++)for(let i=0;i<j;i++){let a=g[i],b=g[j];if(a.hit===b.hit)continue;let ds=a.s.flatMap((v,i)=>v===b.s[i]?[]:[i]);if(ds.length>2)continue;let n=pc(a.z^b.z);hist[ds.length+','+n]=(hist[ds.length+','+n]??0)+1;pairs.push({a:a.key,b:b.key,ds,n,mask:a.z^b.z,l:[a.hit,b.hit]});}


const sum=w=>[...w].reduce((n,x)=>n+Number(x),0);
function masks(m){return [...new Set(pairs.filter(x=>(sum(x.a)-sum(x.b))%m===0).map(x=>x.mask))];}
function banks(as,dist){
 let best=28,out=new Set([(1<<28)-1]),seen=new Set();
 function go(M){
   let k=pc(M);if(k>best||seen.has(M))return;seen.add(M);
   let A=0,D=0,C=1e9;for(const a of as){const d=dist-pc(a&M);if(d<=0)continue;
   const b=a&~M,n=pc(b);if(n<d||k+d>best)return;let cc=1;for(let j=0;j<d;j++)cc=cc*(n-j)/(j+1);
   if(cc<C){C=cc;A=b;D=d;}}
   if(!D){if(k<best){best=k;out.clear();}out.add(M);return;}
   function get(a,d,u){if(!d){go(M|u);return;}while(pc(a)>=d){const b=a&-a;a^=b;get(a,d-1,u|b);}}
   get(A,D,0);
 }
 go(0);return {best,all:[...out]};
}

for(const m of [5,7]){
 const b=[1,2,3].map(d=>banks(masks(m),d)),[A,B,C]=b.map(y=>y.all);
 const firstToLast=A.map(a=>Math.min(...C.map(c=>pc(a|c)))).sort((x,y)=>x-y);
 let best=28, witness;
 for(const a of A)for(const b of B)if((a&b)===a)for(const c of C)if(pc(b|c)<best){
   best=pc(b|c);witness=[a,b,b|c];
 }
 console.log(m,b.map(x=>[x.best,x.all.length]),firstToLast,best,witness);
 if(m===5&&(JSON.stringify(firstToLast)!=='[11,11,12]'||best!==11))throw Error('mod 5');
 if(m===7&&best!==9)throw Error('mod 7');
}
```

The contrast is an information-allocation phenomenon, not a proof about the prime-2 wall.
