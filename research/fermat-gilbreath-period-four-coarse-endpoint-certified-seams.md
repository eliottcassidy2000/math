# Coarse bands certify every observed unit period-four seam through 20 million

The [period-four prime seam](https://github.com/eliottcassidy2000/math/blob/f1aefb17d5c273ec9960bcd1c2b35014482ddc54/research/euler-gilbreath-period-four-dyadic-receipts.md) found sixteen ten-gap and three eleven-gap unit-apex windows with a strict period-four interior and both ends changed. This note checks how much of those certificates survives forgetting the exact gap heights **and forgetting that the relaxed completions are periodic**.

For each of the nineteen actual windows, keep its two endpoint primes and independently replace each half-gap by its parity and four-wide band (1 and 2 exact). Enumerate every legal completion whose sum matches the endpoint span. Test the reconstructed named prime positions for divisibility at the indicated odd primes.

| Retained restrictions | Windows certified to have apex 1 on all completions |
|---|---:|
| Bands, parity, exact endpoints | 8 of 19 |
| Also wheel through 47 | 17 of 19 |
| Also the two individual tests at 229 and 1259 | 19 of 19 |

Thus the exact cyclic relation is useful to *find* local certificates, but it is not needed as a premise to *verify* these nineteen unit heights. The endpoints impose one genuinely joint equation; applying every band separately without it is not the same certificate. The two extra moduli have explicit jobs:

- At 19,565,393, both false completions propose 19,565,531 = 229 × 85,439. The wheel through 47 leaves support {1,3,5}; adding 229 removes both false heights.
- At 7,562,777, the remaining false height 3 uses half-gaps (12,1,5,7,2,1,5,7,2,4), *still with an exactly periodic core*. It proposes 7,562,813 = 1259 × 6007 and would skip the actual prime 7,562,809. The wheel through 47 leaves {1,3}. Either the named composite rejection or the verified skipped prime resolves it.
- At 192,547–192,629, the two endpoints already suffice: all twenty band completions of the required span yield 1, even without checking their implied prime positions.

These are finite local interior cones. They do not establish a frequent supply of periodic windows, much less indefinite renewal at the prime-2 wall.

## A phase ceiling for the exact-period search

Write the period as four positive half-gaps, with sum T and starting offsets B={0,a,a+b,a+b+c}. If q is an odd prime not dividing T, then in the coordinates obtained by multiplying offsets by T^(-1) mod q, each full additional period advances the whole forbidden bank one tick. The union of R translates B+j (0≤j<R) fills the q-circle exactly when R reaches the largest successive cyclic gap of the transformed B. This is a fast finite upper bound: n=4R−1 gaps already contain those R×4 positions, and partial periods can be checked directly. For a finite word of n gaps, primes q>n+1 never cover all residues (and the even-prime wheel is harmless for doubled offsets).

For exact period four and half-gaps at most 16, the longest all-wheel admissible core is **20 gaps**. The two oriented words attaining 20 start (7,9,5,9) and (9,5,9,7); each of their cyclic interiors dies by row four. More broadly, admissible cores of length 8 can take ten rows to die, but those of length at least 9 take at most eight. In particular every core of length ≥9 in this search class dies before its two ends meet. The largest length actually realized on primes is not asserted. The finite wheel upper bound is an upper bound on prime windows only beyond the small-prime equality exceptions.

### Independent replay
```js

const N=2e7,F=new Uint8Array(N+1),P=[];
for(let p=3;p<=N;p+=2)if(!F[p]){P.push(p);for(let j=p*p;j<=N;j+=p+p)F[j]=1}
const G=Uint16Array.from(P.slice(1),(p,i)=>(p-P[i])/2),cases=[];
const gval=a=>{a=a.slice();for(let n=a.length-1;n;n--)for(let i=0;i<n;i++)a[i]=Math.abs(a[i+1]-a[i]);return a[0]};
const box=x=>{if(x<3)return[x];const l=3+4*Math.floor((x-3)/4)+((x-3)&1);return[l,l+2];};
const ap=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
for(let n=10;n<=11;n++)for(let i=0;i+n<=G.length;i++){
 let v=Array.from(G.subarray(i,i+n)),w=v.slice(1,5);
 if(w[0]===w[2]&&w[1]===w[3]||v[0]===w[3]||v.at(-1)===w[(n-2)%4])continue;
 if(v.slice(1,-1).some((x,j)=>x!==w[j%4])||gval(v)!==1)continue;
 const B=v.map(box),m=[];let x=P[i],y=P[i+n];
 function scan(t,L,s,good){if(t===n){if(s===y)m.push([gval(L),good,L.slice()]);return;}
 for(const g of B[t])if(s+2*g<=y){L.push(g);scan(t+1,L,s+2*g,good&&ap.every(q=>(s+2*g)%q!==0||(s+2*g)===q));L.pop();}}
 scan(0,[],x,true);const M=m.filter(z=>z[1]);let masks=[], changed=v.filter(z=>z>=3).length;
 for(let p=0;p<=ap.length;p++){
  const T=m.filter(z=>{let r=x;return z[2].every(v=>{r+=2*v;return ap.slice(0,p).every(q=>r%q!==0||r===q);});});
  if(T.every(z=>z[0]===1)){masks=[ap[p-1]??1,T.length];break;}
 }
 cases.push({x,y,v,changed,raw:m.length,poss:M.length,out:[...new Set(M.map(z=>z[0]))],min:masks});
}

if(cases.length!==19||cases.filter(z=>z.min[0]===1).length!==8||cases.filter(z=>z.out.length===1).length!==17)throw Error("census");
for(const a of cases.filter(a=>a.out.length>1)){
 const B=a.v.map(box), qs=[...ap,229,1259],out=new Set();
 function walk(k,p,t){if(k===B.length){if(p===a.y)out.add(gval(t));return;}
 for(const g of B[k]){const x=p+2*g;if(x<=a.y&&qs.every(q=>x%q!==0||x===q))walk(k+1,x,[...t,g]);}}
 walk(0,a.x,[]);if([...out].join()!=="1")throw Error("extra wheel");
}
return cases;
```
```js

const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1};
const Q=Array.from({length:120},(_,i)=>i).filter(p=>p>2&&prime(p));
function adm(w,n){const z=[0];for(let i=0;i<n;i++)z.push(z.at(-1)+w[i%4]);
 for(const p of Q){if(p>n+1)break;let s=0n;for(const x of z)s|=1n<<BigInt(x%p);if(s===(1n<<BigInt(p))-1n)return false;}return true;}
function fence(w){const T=w.reduce((s,x)=>s+x,0),A=[0,w[0],w[0]+w[1],T-w[3]];
 for(const p of Q){const k=T%p;
 if(!k){if(new Set(A.map(x=>x%p)).size===p)return 0;continue;}
 let x=1;while(k*x%p!==1)x++;let B=[...new Set(A.map(y=>(y%p)*x%p))].sort((a,b)=>a-b);
 let g=0;for(let i=0;i<B.length;i++)g=Math.max(g,(B[(i+1)%B.length]+(i===B.length-1?p:0))-B[i]);
 return 4*g-1; // number of matched gaps is strictly below 4g
 }
 throw Error("no p");
}

const H=16;const by=Array.from({length:30},()=>({n:0,t:0,x:null}));let long=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++)for(let d=1;d<=H;d++){
 const w=[a,b,c,d];if(a===c&&b===d)continue;let m=fence(w);
 while(m>=8&&!adm(w,m))m--;
 if(m<8)continue;
 let v=w,t=0;while(v.some(Boolean)){v=v.map((x,j)=>Math.abs(x-v[(j+1)%4]));t++;}
 if(m>=18)long.push([m,t,w]);
 for(let n=8;n<=m;n++){const o=by[n];o.n++;if(t>o.t){o.t=t;o.x=w;}}
}
if(by[20].n!==2||by[20].t!==4||by[21].n||by[8].t!==10||by.slice(9).some(z=>z.t>8))throw Error("wheel census");
return {by:by.slice(8,22),long};
```
