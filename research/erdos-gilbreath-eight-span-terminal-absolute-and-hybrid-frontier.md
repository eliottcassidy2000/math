# Terminal eight-gap safety: the exact absolute/prime-screen frontier

[Cauchy's all-intermediate calculation](https://github.com/eliottcassidy2000/math/blob/f8190270b757181a8fa5a8a5eb8622f37e0286eb/research/cauchy-gilbreath-eight-span-thirty-absolute-composite-guards.md) needs 30 named composite exclusions. Requiring **only the eighth bottom** to be binary gives a different exact frontier on the same startup panel (45 actual starting primes, with the observed eight-gap span). One global prime screen rejects marked multiples except the prime itself; one absolute exclusion rejects a named composite at any rank.

| Allowed whole-prime screens | Fewest absolute exclusions | Number of optimal banks if the final endpoint is capped | If pinned |
|---:|---:|---:|---:|
| 0 | 19 | 240 | 360 |
| 1 | 4 | 4 | 4 |
| 2 | 0 | 1 | 1 |

For the zero-screen row, the same eight absolute guards occur in *every* optimal bank in either model: **25, 57, 65, 69, 85, 91, 105, 111**. Only 25 is forced without optimizing the number of guards. An optimal bank valid in both models is
```
9 15 25 27 35 39 49 51 57 65 69 77 85 91 105 111 115 123 183
```

For the one-screen row the prime must be **3**. The four optimal absolute banks exclude **25, 49, 77**, together with one of **115, 119, 121, 125**. After screening 3, the exact seven residual clauses are the same with or without pinning:
```
{25}
{49,55} {35,49}
{65,77} {77,85}
{115,119,121,125,133} {115,119,121,125,161}
```
They exhibit the four disjoint guard slots directly. The cost under prime 5 is eight absolute guards, under 7 it is ten, and under any other prime at least fifteen. The two-screen row is the [unique smallest terminal wheel {3,5}](https://github.com/eliottcassidy2000/math/blob/b6ab1329db0eb267ba80bd9fc6a7a211be45372a/research/erdos-gilbreath-eight-span-unique-wheel-terminal-classification.md).

## Replay

The following enumerates literal old-edge folds and records composite endpoint sets at bad terminal leaves; arithmetic conditions on unmarked interior sites are never used. Replacing a set by a proper subset makes its constraint stronger, so inclusion-minimal sets preserve the optimization. A forced composite has a singleton clause. In contrast, a composite in all *optimal* banks need not be forced separately. The memoized recurrence branches on any unhit clause, then enumerates precisely the branches that preserve the optimal cost.

```js
const spf=Array(300).fill(0),P=[];
for(let d=2;d<300;d++)if(!spf[d]){
 if(d>2)P.push(d);
 for(let j=d*d;j<300;j+=d)if(!spf[j])spf[j]=d;
}
function factors(n){const a=new Set();while(n>1){const p=spf[n]||n;a.add(p);n/=p;}return [...a];}
function step(E,x){return [x,...E.map(y=>x=Math.abs(x-y))];}
const bags=[new Map(),new Map()];let E=[];
for(let r=0;r<45;r++){
 const p=P[r],b=P[r+8],n=(b-p)/2;
 if(r)E=step(E,(p-P[r-1])/2);
 const Ch=Array.from({length:9},()=>new Int16Array(E.length+9)),sel=new Int16Array(8);
 Ch[0].set(E);
 function rec(k,h,last){
   const d=Ch[k],v=Ch[k+1],len=E.length+k;
   for(let i=h;i<=n-(8-k);i++){
     let t=i+1-last;v[0]=t;
     for(let z=0;z<len;z++){t=Math.abs(t-d[z]);v[z+1]=t;}
     sel[k]=p+2*i+2;
     if(k<7)rec(k+1,i+1,i+1);
     else if(t>1){
       const a=Array.from(sel).filter(x=>spf[x]);
       if(!a.length)throw Error("all-prime terminal failure");
       const key=a.join(",");bags[0].set(key,a);
       if(i===n-1)bags[1].set(key,a);
     }
   }
 }
 rec(0,0,0);
}
function reduced(H){
 const a=[];
 for(const x of H.slice().sort((a,b)=>a.length-b.length))
   if(!a.some(y=>y.every(z=>x.includes(z))))a.push(x);
 return a;
}
function solve(H,keep){
 const idx=[...new Set(H.flat())].sort((a,b)=>a-b);
 const M=H.map(e=>e.reduce((s,x)=>s|(1n<<BigInt(idx.indexOf(x))),0n));
 const memo=new Map();
 function min(L){
   if(!L.length)return 0;
   const key=L.join(",");if(memo.has(key))return memo.get(key);
   let best=Infinity;
   for(let u=L[0];u;u&=u-1n){const b=u&-u;best=Math.min(best,1+min(L.filter(e=>!(e&b))));}
   memo.set(key,best);return best;
 }
 const n=min(M),A=new Set();
 function enumerate(L,S){
   if(!L.length){A.add(S);return;}
   const d=min(L);
   for(let u=L[0];u;u&=u-1n){
     const b=u&-u,R=L.filter(e=>!(e&b));
     if(min(R)===d-1)enumerate(R,S|b);
   }
 }
 if(keep)enumerate(M,0n);
 return [n,[...A].map(S=>idx.filter((_,i)=>(S>>BigInt(i))&1n))];
}
for(let i=0;i<2;i++){
 const A=reduced([...bags[i].values()]),[n,banks]=solve(A,true);
 const common=banks[0].filter(x=>banks.every(y=>y.includes(x)));
 if(n!==19||banks.length!==[240,360][i]||A.length!==[133,126][i]||
    common.join()!=="25,57,65,69,85,91,105,111")throw Error("absolute");
 const Q=[...new Set(A.flatMap(c=>c.flatMap(factors)))];
 const after=q=>A.filter(c=>!c.some(x=>x%q===0));
 const opts=Q.map(q=>[q,solve(after(q),false)[0]]).sort((a,b)=>a[1]-b[1]);
 const [m,hy]=solve(after(3),true);
 if(m!==4||hy.length!==4||opts[0].join()!=="3,4"||opts[1].join()!=="5,8")throw Error("hybrid");
}
```

The result applies to the last bottom of the finite eight-append startup test only. In particular the 19 absolute guards do not replace the 30 guards when all intermediate bottoms are required.
