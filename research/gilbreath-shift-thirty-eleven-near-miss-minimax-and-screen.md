# Shift-30 cap-29 wheels scored against all eleven certified near misses

The [earlier targeted comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/96f5d33672a3f272e0867521b532e6ef6dba5f43/abstract-concepts/gilbreath-shift-thirty-common-near-miss-minimax-wheel.md) scored cap-29 wheels on the first four eleven-endpoint near misses. The [exact 300.3-billion scan](https://github.com/eliottcassidy2000/math/blob/89f419a0c882e5d4caf69bb517000101aef7e62f/research/gilbreath-shift-thirty-exact-eleven-twelve-endpoint-scan-300-billion.md) supplies eleven such starts. On all eleven, the smallest possible worst count is **14**, and the smallest total is **124**. Those goals pick different progressions. Both optima below are unique with the secondary criterion shown.

| Objective, with the other measure breaking ties | Start modulo 6,469,693,230 | Counts across the eleven masks | Maximum | Sum |
|:--|--:|:--|--:|--:|
| Minimize maximum, then sum | 6,458,298,169 | 14,13,12,13,10,8,10,10,9,13,14 | 14 | 126 |
| Minimize sum, then maximum | 3,558,090,859 | 13,15,10,12,11,8,11,9,10,12,13 | 15 | 124 |
| Earlier four-mask minimax, smallest tied start | 4,535,951,743 | 12,12,12,11,17,12,5,13,21,18,11 | 21 | 144 |
| Earlier four-mask minimum sum | 5,590,947,013 | 7,8,16,12,15,16,9,8,13,11,14 | 16 | 129 |

The other tied four-mask minimax start, 5,428,323,223, also reaches maximum 21 when evaluated on all eleven. So the worst-mask score of 12 on the small catalogue did not transfer: its two minimizing progressions both rise to 21. The all-mask minimax drops that to 14, at the cost of allowing a worse first-four maximum.

I also tested indices 0 through 1,999,999 in the two new progressions. At primes through 10,000, respectively 55 and 50 candidates survive. The later strong base-two tests give counts (29,12,4,1,0) and (26,12,5,3,1,0) by successive endpoints; neither progression gives eleven prime endpoints in that scan. Rejection by a strong probable-prime test is a proof of compositeness; no unverified passing hit was counted. The targets were prime locations in earlier windows, not independent samples of primes from the new progressions.

## Exact scoring replay

The target starts in order are 476684419, 2076675049, 12358070173, 13768675369, 34457342473, 36045725983, 80826121279, 136206964909, 152444302333, 237069151873, 282895404079. For each, take the unmarked prime offsets strictly below 670. The enumeration lists every allowed residue at each prime through 29, and CRT makes their product a bijection to 820,800 physical starts. Bitmasks below merely store the locations left uncovered. Numbers in the CRT calculation are exact JavaScript integers.

```js
const E=[0,60,124,198,274,334,430,490,550,610,670],Q=[2,3,5,7,11,13,17,19,23,29];
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24);};
const T=[[40,78,112,144,162,168,180,220,232,304,312,352,354,360,388,408,418,420,424,480,502,514,522,624,648],[10,30,64,78,82,114,120,144,180,184,220,238,250,252,280,294,324,340,372,414,424,444,514,522,544,568,582,592,600,642,652],[94,138,150,184,190,204,208,220,226,246,276,336,340,346,366,378,390,414,456,480,484,504,516,520,568,570,576,600,616,660],[4,12,30,70,102,138,180,190,192,298,378,390,394,400,414,418,444,504,520,522,544,562,564,568,600,634,658],[114,154,184,204,228,250,256,264,280,294,298,336,340,346,358,364,366,376,378,388,406,420,498,514,556,586,666],[28,36,40,70,100,114,204,210,226,256,268,288,304,324,340,364,388,406,466,486,534,564],[10,18,28,30,82,88,102,144,184,268,364,414,418,432,442,444,520,562,642,648],[58,64,120,138,144,184,252,288,312,324,390,400,402,408,420,444,514,592,600,604,624,658],[4,10,30,58,156,180,246,316,376,396,400,420,448,466,498,516,540,570,586,604,618,628,648],[24,36,108,136,180,204,234,256,264,276,288,324,340,354,388,448,514,528,544,586,606,630,640,646,658],[40,52,54,58,88,100,120,138,162,184,192,228,238,312,324,378,502,508,532,534,540,562,598,604,652,654]], D=[];
let M=1;
for(const p of Q){
 const a=[];for(let r=0;r<p;r++)if(E.every(e=>(r+e)%p))a.push([r,T.map(H=>H.reduce((m,e,j)=>(r+e)%p?m:m|(1<<j),0))]);
 let inv=1;while(M*inv%p!==1)inv++;D.push([p,M,inv,a]);M*=p;
}
const best=new Map(), mod=(a,p)=>(a%p+p)%p;let total=0;
function add(k,s,b,r,A){const old=best.get(k);if(!old||s<old.s||s===old.s&&b<old.b)best.set(k,{s,b,n:1,r,A});else if(s===old.s&&b===old.b){old.n++;if(r<old.r){old.r=r;old.A=A}}}
function walk(i,r,X){
 if(i===D.length){
  total++;const A=X.map(pc), B=A.slice(0,4);
  let sum=A.reduce((x,y)=>x+y,0), max=Math.max(...A),s=B.reduce((x,y)=>x+y,0),m=Math.max(...B);
  add("allMax",max,sum,r,A);add("allSum",sum,max,r,A);add("firstMax",m,s,r,A);add("firstSum",s,m,r,A);return;
 }
 const[p,M,inv,V]=D[i];for(const [b,Y]of V)walk(i+1,r+M*mod((b-r)*inv,p),X.map((x,j)=>x&~Y[j]));
}
walk(0,0,T.map(h=>(2**h.length-1)|0));
console.log({M,total,best:Object.fromEntries(best)});
```

## The two bounded progression scans

```js
const R=[6458298169n,3558090859n],M=6469693230n,E=[0,60,124,198,274,334,430,490,550,610,670],T=2000000;
const P=[];for(let p=2;p<=10000;p++)if(P.every(q=>q*q>p||p%q))P.push(p);
const md=(a,p)=>(a%p+p)%p;
const inv=(a,p)=>{let b=1,e=p-2;for(;e;e>>=1,a=(a*a)%p)if(e&1)b=(a*b)%p;return b;};
const plus=n=>{if(n%2n===0n)return n===2n;let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++}let r=1n,a=2n;for(;d;d>>=1n,a=a*a%n)if(d&1n)r=r*a%n;if(r===1n||r===n-1n)return true;for(let j=1;j<s;j++){r=r*r%n;if(r===n-1n)return true}return false};
const out=[];
for(const r of R){
 let B=new Uint8Array(T),seen=0,counts=E.map(()=>0),hits=[];
 for(const p of P)if(p>29){
  const u=inv(Number(M%BigInt(p)),p),w=Number(r%BigInt(p));
  for(const e of E)for(let k=md(-u*(w+e),p);k<T;k+=p)B[k]=1;
 }
 for(let k=0;k<T;k++)if(!B[k]){
  seen++;const S=r+M*BigInt(k);let i=0;
  for(;i<E.length;i++){if(!plus(S+BigInt(E[i])))break;counts[i]++;}
  if(i===E.length)hits.push(S.toString());
 }
 out.push({r:r.toString(),seen,counts,hits});
}
console.log(out);
```
