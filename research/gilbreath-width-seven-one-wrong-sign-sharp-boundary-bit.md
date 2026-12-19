# One wrong direction: a sharp two-read boundary repair

Same model as [the trusted width-seven audit](https://github.com/eliottcassidy2000/math/blob/80c54380b199be62451eae97c1683c97c26d820a/research/heraclitus-gilbreath-width-seven-personalized-fault-budget.md): consecutive primes starting above 7, seven ordinary gaps at most 14 and at most two above 8. Take the iterated absolute-difference triangle of the half-gaps. The target is the first positive depth on the left wall having value greater than 1, or no hit. This time the full parity tape is trusted, but one of the 21 reported comparison signs (including ties) may be replaced by another sign. There is no trusted span, and subsequent reads are truthful.

**Exact result.** Even all 28 second bits can fail. Allow also the third bit of the first top half-gap. Then exactly **two** transcript-selected reads suffice in the worst case, even if selected together. A fixed bank needs exactly six on the wheel model; this last lower bound is not asserted on actual primes.

### Actual-prime obstructions

Starts 2423 and 167071 give half-gap words `7236432` and `3236432`. Their first-hit depths are 1 and 3. Entire parity and second-bit tapes are identical. Exactly two comparison signs differ, so a common report is one substitution from each. The extra top-left third bit separates them.

For a sharp two-read lower bound, starts 3513581, 7342163, 10171081 give `1323453`, `7323451`, `3323453`. They have one shared parity tape and the comparison report `102220011120112012021` is within one substitution of each (encode −,tie,+ by 0,1,2). The first two hit at depth 1 and the third never hits. The first-versus-third and second-versus-third disagreement masks in the 29 allowed bits are 129 and 392572992. Their intersection is empty, so no single allowed read separates both. This is an actual consecutive-prime lower bound, not just a three-label count.

### Finite universal upper bound

Every actual word occurs in the 3·5·7 wheel. Exhaust the 10,146 distinct positive half-gap words from that wheel. Group by full parity, then place each word into its truthful sign class and every one-coordinate sign substitution class. For each reported transcript, form the disagreement mask of each pair with unequal labels. A bank works exactly when it hits every mask. Choose a bit from the smallest outstanding mask and remove the masks it hits; exhaustive branching gives the exact optimum, including for the fixed bank obtained by combining masks across transcripts. There are 2,948 reported classes requiring one read, and 18 requiring two. Across all pairs with sign distance at most two, 36 unequal-label pairs have identical second bits; in every case the first top half-gaps differ by four and the third bit separates them. The fixed bank mask is 340787203 in row-major order (third bit at index 28).

This is a translated finite cone, not the prime-2 wall or a proof of Gilbreath. It complements [Euler's three-label example with a trusted span trit](https://github.com/eliottcassidy2000/math/blob/6c7f941829b7a779e3d7cb7649ed8257f1080740/research/gilbreath-width-seven-one-wrong-sign-three-labels.md), which has different trusted inputs.

### Exact JavaScript replay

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
const B=1<<28, transcripts=new Map();
for(const g of groups.values())for(const v of g){
 const key=v.s.map(x=>x+1).join(''),bv=(+v.key[0]&4)?B:0;
 for(let i=-1;i<21;i++)for(let d=0;d<(i<0?1:3);d++){
  if(i>=0&&key[i]==d)continue;
  const t=i<0?key:key.slice(0,i)+d+key.slice(i+1),u=v.p+'_'+t;
  if(!transcripts.has(u))transcripts.set(u,[]);
  transcripts.get(u).push({key:v.key,y:v.z|bv,h:v.hit});
 }
}
function hits(xs){
 if(!xs.length)return 0;
 const m=Math.min(...xs.map(pc));let a=xs.find(x=>pc(x)===m),best=99;
 while(a){const b=a&-a;a^=b;best=Math.min(best,1+hits(xs.filter(x=>!(x&b))));}
 return best;
}
const zero=pairs.filter(x=>!x.n);
if(seen.size!==10146||pairs.length!==983||zero.length!==36||
   !zero.every(x=>((+x.a[0]^+x.b[0])&4)!==0))throw Error('pair census');
let tally=[0,0,0];
for(const g of transcripts.values()){
 let xs=[];for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)
   if(g[i].h!==g[j].h)xs.push(g[i].y^g[j].y);
 const k=hits(xs);if(k>2)throw Error('upper bound');tally[k]++;
}
if(tally[1]!==2948||tally[2]!==18)throw Error('bank histogram');
const masks=[...new Set(pairs.map(p=>p.mask|((+p.a[0]^+p.b[0])&4?B:0)))];
const sorted=masks.sort((a,b)=>pc(a)-pc(b));
const minimal=sorted.filter((a,i)=>!sorted.slice(0,i).some(b=>(a&b)===b));
if(hits(minimal)!==6||!minimal.every(x=>x&340787203))throw Error('fixed bank');
function cert(p,w){
 const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
 if(!prime(p)||p<=7)throw Error('start');
 for(const c of w){const q=p+2*Number(c);
  for(let n=p+1;n<q;n++)if(prime(n))throw Error('interloper');
  if(!prime(q))throw Error('endpoint');p=q;
 }
 return obs([...w].map(Number));
}
const a=cert(2423,'7236432'), b=cert(167071,'3236432');
if(a.p!==b.p||a.z!==b.z||a.hit!==1||b.hit!==3||
  a.s.filter((s,i)=>s!==b.s[i]).length!==2)throw Error('actual alias');
const ws=['1323453','7323451','3323453'];
const v=[3513581,7342163,10171081].map((p,i)=>cert(p,ws[i]));
let report='102220011120112012021';
if(v.some(x=>x.p!==124137323||x.s.filter((d,i)=>d+1!=report[i]).length>1))throw Error('actual noisy fiber');
const y=v.map((x,i)=>x.z|((+ws[i][0]&4)?B:0));
if(v.map(x=>x.hit).join()!=='1,1,-1'||((y[0]^y[2])&(y[1]^y[2])))throw Error('two-read lower bound');

```
