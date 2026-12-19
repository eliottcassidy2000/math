# A mod-5 span tag is enough to correct one wrong direction and one fresh bit

Width seven, ordinary gap cap 14, at most two gaps above 8. Trust the full parity tape and one half-span residue. Permit one erroneous ternary direction report, and ask for the first positive hot depth at the left boundary. Unlike the [no-span third-bit repair](https://github.com/eliottcassidy2000/math/blob/c913b106d2a64ff5a5abecd35767b3a19218b19d/research/gilbreath-width-seven-one-wrong-sign-sharp-boundary-bit.md), the fresh reads are allowed one additional lie (or two erasures).

A trusted **half-span modulo 5** allows the first-hot label to be recovered with **three transcript-selected second bits**, chosen together before their answers. No third bits are required. This is the smallest modulus on the wheel model achieving that extra-fault guarantee. Modulo 7 also works. For a bank chosen before the transcript, the exact wheel prices are **ten** bits at modulo 5 and **nine** at modulo 7. The fixed lower bounds are only on the wheel.

The reason is a distance-three comparison of all unlike-label pairs. With no span tag there are 983 relevant pairs at sign distance at most two. The following gives the number remaining and the smallest second-bit distance (half-span mod 1 means no tag):

    modulus     1    2    3    4     5    6    7     8    9   10
    pairs     983  983  219  405   108  219   85   111   85  108
    distance    0    0    1    0     3    1    3     3    3    3

At moduli 5 and 7, every mixed reported transcript has **three cells each separating all its unlike labels**. There are respectively 221 and 171 mixed transcripts. The six closest pairs at modulus 7 all have second-bit disagreement mask 193 (row-major, starting at depth zero). The pair 4354323 and 6354321 has equal exact half-span and occurs on actual consecutive primes at [1,155,929 and 21,957,961](https://github.com/eliottcassidy2000/math/blob/9f4144f6f61118937118434d7cd1e8b4d6297b1b/research/gilbreath-width-seven-wrong-sign-three-real-prime-labels.md). Their direction logs can give the same report. Their margins exclude two fresh reads even with feedback, and exclude correcting two fresh lies even with the full second-bit bank. They therefore certify the optimal three-read price on actual primes, not just the wheel.

## Replay

Wheel generation follows Shannon's proof; here masks are filtered by the retained half-span before testing distance.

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

const sum=w=>[...w].reduce((n,x)=>n+Number(x),0);
const pairs=[];
for(const g of groups.values())for(let i=0;i<g.length;i++)for(let j=0;j<i;j++){
 const a=g[i],b=g[j];
 if(a.hit!==b.hit && a.s.filter((s,k)=>s!==b.s[k]).length<=2)
  pairs.push([sum(a.key)-sum(b.key),a.z^b.z]);
}
if(pairs.length!==983)throw Error('pairs');
for(let m=1;m<=10;m++){
 const a=pairs.filter(([d])=>d%m===0);console.log(m,a.length,Math.min(...a.map(x=>pc(x[1]))));
}
function fixed(as){
 let best=28, bank=(1<<28)-1;
 const seen=new Set();
 function dfs(M){
  if(pc(M)>=best||seen.has(M))return;seen.add(M);
  let A=0,D=0,C=1e9;
  for(const a of as){const d=3-pc(a&M);if(d<=0)continue;
   const b=a&~M,n=pc(b);let c=1;for(let j=0;j<d;j++)c=c*(n-j)/(j+1);
   if(c<C){C=c;A=b;D=d;}}
  if(!D){best=pc(M);bank=M;return;}
  function take(a,d,u){if(!d){dfs(M|u);return;}while(pc(a)>=d){const b=a&-a;a^=b;take(a,d-1,u|b);}}
  take(A,D,0);
 }
 dfs(0);return [best,bank];
}
for(const m of [5,7]){
 const H=new Map();
 for(const g of groups.values())for(const a of g){
  const s=a.s.map(x=>x+1).join(''),r=sum(a.key)%m;
  for(let i=-1;i<21;i++)for(let t=0;t<(i<0?1:3);t++){
   if(i>=0&&s[i]==t)continue;
   const key=[a.p,r,i<0?s:s.slice(0,i)+t+s.slice(i+1)].join('/');
   const q=H.get(key)||[];q.push(a);H.set(key,q);
  }
 }
 let mixed=0;
 for(const g of H.values()){
  let k=(1<<28)-1,on=false;
  for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)if(g[i].hit!==g[j].hit){k &= g[i].z^g[j].z;on=true;}
  if(on){if(pc(k)<3)throw Error('selected');mixed++;}
 }
 const [k,B]=fixed([...new Set(pairs.filter(([d])=>d%m===0).map(x=>x[1]))]);
 if(k!==(m===5?10:9)||mixed!==(m===5?221:171))throw Error('census');
 console.log(m,mixed,k,B);
}
```

This strengthens the finite audit with truthful span, not the separate noisy-span model with truthful signs and not Gilbreath at prime 2.
