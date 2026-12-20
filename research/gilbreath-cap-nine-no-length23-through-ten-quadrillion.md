# The cap-nine depth-three ceiling drops to 22 through 10^16

For starts above 41 and through 10^16, no cap-nine fixed-residue run in the depth-three half-gap difference row has **23 positive multiples of three**. This lowers the finite ceiling to 22, without asserting that 22 occurs. The [preceding 10^17 scan](https://github.com/eliottcassidy2000/math/blob/02f8c3fa2e43273cf63a0e5d2d2b45d32ea38b6f/research/gilbreath-cap-nine-no-length24-through-100-quadrillion.md) excludes length 24 in a larger interval, not length 23.

The [1155 recurrence](https://github.com/eliottcassidy2000/math/blob/0607e2f2d45eb4d8c2e4bf117a3935f379616d65/research/weil-gilbreath-cap-nine-no-length24-through-quadrillion.md) gives 188 marked words in lane zero; 116 are inadmissible at 13. The other two lanes have ceilings 9 and 6. Translate the remaining 72 masks into the common progression coordinate k of N+2310k and group at 25 common sites, as in the [length-23 multiplicity analysis](https://github.com/eliottcassidy2000/math/blob/cf91e2d555b94398cf6804130466dd338a22ff31/research/gilbreath-length23-mask-multiplicity-nonmonotone-exponents.md). There are 13,209,860 group phases after the wheel through 41; four singleton groups do not reach that wheel. Two-prime stripes at 43 and 47 leave **243,601,109 marked starts** in (10007,10^16]. Every mark is excluded by a selected-site divisor at most **2069**; three passed 1291. A direct ordinary prime sieve through 20,000 handles starts up to 10007: every possible length-23 cap-nine window starting there ends by 10475, and even the full 20,000 scan has no run longer than four.

| Group | Starts after 43 and 47 | Pass 1291 | Largest least blocker |
| ---: | ---: | ---: | ---: |
| 0 | 58,105,679 | 1 | 1789 |
| 1 | 0 | 0 | 0 |
| 2 | 23,223,672 | 1 | 1823 |
| 3 | 10,638,599 | 0 | 1019 |
| 4 | 14,920,035 | 0 | 829 |
| 5 | 0 | 0 | 0 |
| 6 | 0 | 0 | 0 |
| 7 | 14,917,462 | 0 | 1091 |
| 8 | 10,638,336 | 1 | 2069 |
| 9 | 23,221,347 | 0 | 1153 |
| 10 | 0 | 0 | 0 |
| 11 | 14,916,681 | 0 | 919 |
| 12 | 58,101,019 | 0 | 1097 |
| 13 | 14,918,279 | 0 | 1291 |

The new cutoff witness is start 1217835158077751, phase 838, word `37815181518762678487848762`. No selected site has a smaller prime divisor; its selected site 1217835158077801 = 2069 × 588610516229. This cutoff is sharp for the selected-site sieve only.

## Standalone replay

The first step backtracks the exact marked wheel, the second performs the bounded-index stripe scan from the [length-24 architecture](https://github.com/eliottcassidy2000/math/blob/02f8c3fa2e43273cf63a0e5d2d2b45d32ea38b6f/research/gilbreath-cap-nine-no-length24-through-100-quadrillion.md), and the last checks the short prefix. Prime divisibility is only used at starts above the generated prime bank. Integer endpoints for the k-index are computed before streaming.

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=9;a++)for(let b=1;b<=9;b++)for(let c=1;c<=9;c++){let d0=D(a,b,c);if(d0%3||!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=9;d++)if(U(u+d)&&D(b,c,d)%3===0&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
function scan(rows,lo,hi,top,onGroup){
const primes=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)primes.push(p);}
const wheel=primes.filter(p=>p<=41), block=primes.filter(p=>p>=53), join=[43,47], J=43*47;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(masks[i].filter(o=>masks[j].includes(o)).length>=25){S.push(j);todo.delete(j);}groups.push(S);}
const out=[];
for(const [gi,S] of groups.entries()){
let all=(1<<S.length)-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint16Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(43),Z47=table(47),via=Array(J);
for(let r=0;r<J;r++){let a=r%43,b=r%47,aa=W%43,ab=W%47;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%43]&~Z47[(b+j*ab)%47];if(v)t.push(j,v);}
  via[r]=Int32Array.from(t);
}
const tab=block.map(table), shift=block.map(p=>Int32Array.from({length:jmax+1},(_,j)=>j*(W%p)%p)),sh=block.map(p=>W%p),phase=new Int32Array(block.length),valid=new Int8Array(block.length);
let max=0,above=0,afterTwo=0,wit=[],live=[];
function pop(x){let c=0;while(x){x&=x-1;c++;}return c;}
for(let i=0;i<A.length;i++){
 const a=A[i], mask=F[i], data=via[a%J];valid.fill(0);
 const low=Math.ceil((lo0-a)/W), high=Math.floor((hi0-a)/W);
 for(let z=0;z<data.length;z+=2){const j=data[z];if(j<low)continue;if(j>high)break;
  let v=mask&data[z+1];if(!v)continue;
  const k=a+j*W;if(j===low||j===high)for(let b=0;b<S.length;b++)if(k<loK[b]||k>hiK[b])v&=~(1<<b);
  if(!v)continue;afterTwo+=pop(v);
  for(let b=0;b<block.length&&v;b++){const p=block[b];if(!valid[b]){valid[b]=1;phase[b]=a%p;}let r=phase[b]+shift[b][j];if(r>=p)r-=p;
   const hit=v&tab[b][r];if(hit){if(p>1291)above+=pop(hit);if(p>max){max=p;const e=31-Math.clz32(hit);wit=[String(2310n*BigInt(k)+BigInt(masks[S[e]][0])),rows[S[e]]];}v^=hit;}}
  if(v)for(let b=0;b<S.length;b++)if(v&(1<<b))live.push([String(2310n*BigInt(k)+BigInt(masks[S[b]][0])),rows[S[b]]]);
 }
}
const r={gi,size:S.length,classes:A.length,W,jmin,jmax,afterTwo,max,above,wit,live};out.push(r);onGroup(r);
}
return out;
}
function small(N){
 const comp=new Uint8Array(N+1);for(let p=2;p*p<=N;p++)if(!comp[p])for(let j=p*p;j<=N;j+=p)comp[j]=1;
 const P=[];for(let n=3;n<=N;n+=2)if(!comp[n])P.push(n);
 let max=0,hit=[], run=0,begin=0;const D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));let prev=0;
 for(let j=P.findIndex(p=>p>41);j+4<P.length;j++){
  const a=(P[j+1]-P[j])/2,b=(P[j+2]-P[j+1])/2,c=(P[j+3]-P[j+2])/2,d=(P[j+4]-P[j+3])/2;
  const x=Math.abs(D(a,b,c)-D(b,c,d));
  if(Math.max(a,b,c,d)>9||!x||x%3){run=0;continue;}
  if(!run)begin=j;
  run++;
  if(P[begin]>41&&run>=max){if(run>max){max=run;hit=[];}if(hit.length<20)hit.push([P[begin],P[j+4]]);}
 }
 return [max,hit];
}
const all=catalog(23);
const rows=all.filter(([w])=>{let t=0,S=new Set([0]);for(const g of w){t+=Number(g);S.add(t%13);}return S.size<13;});
if(all.length!==188||rows.length!==72||small(20000)[0]!==4)throw Error("catalog/short prefix");
const r=scan(rows,10008n,10000000000000000n,10007,()=>{});
const got=r.map(z=>[z.gi,z.afterTwo,z.above,z.max,z.live.length]);
const want=[[0,58105679,1,1789,0],[1,0,0,0,0],[2,23223672,1,1823,0],[3,10638599,0,1019,0],[4,14920035,0,829,0],[5,0,0,0,0],[6,0,0,0,0],[7,14917462,0,1091,0],[8,10638336,1,2069,0],[9,23221347,0,1153,0],[10,0,0,0,0],[11,14916681,0,919,0],[12,58101019,0,1097,0],[13,14918279,0,1291,0]];
if(JSON.stringify(got)!==JSON.stringify(want)||r[8].wit[0]!=="1217835158077751")
 throw Error("length-23 stripe replay");
```

This is a finite interior run exclusion. It tests selected sites only, does not establish attainment of 22, and does not treat the prime-2 wall or solve Gilbreath's conjecture.
