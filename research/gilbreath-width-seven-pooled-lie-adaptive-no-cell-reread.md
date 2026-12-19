# Four fresh reports with one pooled error and no cell reread

Retain the trustworthy parity array at width seven and gap cap 14, with at most two ordinary gaps above 8. Allow **one error total** among the direction log and the fresh answers. No span is given. The fresh menu is every second bit, plus at most one of two third bits: the first cell of depth zero or depth one.

[Hardy's fixed bank](https://github.com/eliottcassidy2000/math/blob/29d952cebafe5c2cc35ef8de9f72d142325f536e/research/hardy-gilbreath-width-seven-single-pooled-error.md) requires nine reads and must read two bits of one cell. The optimal **adaptive** budget is four, sharply on actual primes. The same four-read bound holds when no cell may be queried twice, provided the choice of third-bit cell is made during the adaptive execution. In fact the complete histogram of mixed wheel transcripts is identical with or without the cell restriction:

    optimal fresh reads:  1     2    3   4
    mixed transcripts: 2717  212   35   2

If the no-reread bank must be chosen in full immediately after the direction report, and before any fresh answers, 22 mixed wheel transcripts are impossible, even when either third-bit pin can be chosen. The other counts at one, two and three fresh reads are 2717,194,33. In contrast, without the cell restriction, transcript selection alone already attains the adaptive histogram.

## State and decision proof

For one reported parity and direction transcript retain two disjoint sets of candidate words: F has one unused lie; S has already spent it. A fresh bit with truth-set T sends the answer-one branch to

    F' = F intersect T,
    S' = (S intersect T) union (F minus T).

The zero branch uses the complement of T. Stop as soon as the surviving labels agree. The physical mask drops the bit queried, the alternative third-bit pin if one was just queried, and any second/third bit disallowed by the cell rule. A coordinate constant on the remaining candidate set is dominated by making no query: its truthful answer leaves the state unchanged and the adversary may choose that branch. Exhausting the remaining coordinates and recursing on both answers is an exact finite minimax test.

For a transcript-selected bank without fresh feedback, an unlike-label pair with residual allowances b and c must differ on at least b+c+1 chosen bits; this is precisely disjointness of their answer balls. Choose either third-bit pin in advance, remove its second bit under the cell rule, and test all pairs. The 22 failures are already impossible on the corresponding full available planes for both choices of pin.

## Actual-prime lower bound

A hard received sign string is `020002201111011201102` (0,1,2 denote negative,tie,positive). Its common parity mask in row-major order is 214466262. The minimax replay rejects depth three even for just the following five **actual consecutive-prime** windows, even if two bits from the same cell are permitted:

| Half-gap word | Start | First positive hot depth | Fresh lies remaining |
|---|---:|---:|---:|
| 6354323 | 83,726,011 | 1 | 0 |
| 2154323 | 44,617 | 2 | 1 |
| 4354321 | 43,134,029 | never | 0 |
| 2154321 | 54,115,483 | 2 | 0 |
| 4354323 | 1,155,929 | never | 1 |

- 6354323: required sites 83726011, 83726023, 83726029, 83726039, 83726047, 83726053, 83726057, 83726063. Odd omitted offsets and proper divisors: 2:3, 4:5, 6:79, 8:3, 10:1511, 14:3, 16:7, 20:3, 22:3067, 24:5, 26:3, 30:7, 32:3, 34:5, 38:3, 40:241, 44:3, 48:41, 50:3.
- 2154323: required sites 44617, 44621, 44623, 44633, 44641, 44647, 44651, 44657. Odd omitted offsets and proper divisors: 2:3, 8:3, 10:11, 12:13, 14:3, 18:5, 20:3, 22:7, 26:3, 28:5, 32:3, 36:7, 38:3.
- 4354321: required sites 43134029, 43134037, 43134043, 43134053, 43134061, 43134067, 43134071, 43134073. Odd omitted offsets and proper divisors: 2:43, 4:3, 6:5, 10:3, 12:2221, 16:3, 18:11, 20:7, 22:3, 26:5, 28:3, 30:499, 34:3, 36:5, 40:3.
- 2154321: required sites 54115483, 54115487, 54115489, 54115499, 54115507, 54115513, 54115517, 54115519. Odd omitted offsets and proper divisors: 2:3, 8:3, 10:467, 12:5, 14:3, 18:11, 20:3, 22:5, 26:3, 28:163, 32:3.
- 4354323: required sites 1155929, 1155937, 1155943, 1155953, 1155961, 1155967, 1155971, 1155977. Odd omitted offsets and proper divisors: 2:7, 4:3, 6:5, 10:3, 12:19, 16:3, 18:13, 20:17, 22:3, 26:5, 28:3, 30:7, 34:3, 36:5, 40:3, 44:7, 46:3.

## Replay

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


const reports=new Map(),TT=new Map();
function third(w){let a=[...w].map(Number),r=0,i=0;while(a.length){for(const x of a)r|=(x>>2&1)<<i++;a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}return r;}
for(const g of groups.values())for(const v of g){
 const s=v.s.map(x=>x+1).join('');TT.set(v.key,third(v.key));
 for(let i=-1;i<21;i++)for(let d=0;d<(i<0?1:3);d++){
   if(i>=0&&s[i]==d)continue;
   const key=v.p+'/'+(i<0?s:s.slice(0,i)+d+s.slice(i+1));const q=reports.get(key)||[];
   q.push([v,i<0?1:0]);reports.set(key,q);
 }
}

function solve(g,pin,forbid){
 const N=g.length, all=(1<<N)-1; if(N>=31)throw Error(N);
 const labs=new Map();g.forEach(([v],i)=>labs.set(v.hit,(labs.get(v.hit)||0)|(1<<i)));
 const L=[...labs.values()];
 const avail=[];let unused=0;
 for(let i=0;i<30;i++){
  let p=0;for(let j=0;j<N;j++){const v=g[j][0], b=i>=28?TT.get(v.key)>>(i===28?0:7):v.z>>i;if(b&1)p|=1<<j;}
  if(p!==0&&p!==all){avail[i]=p;unused|=1<<i;}
 }
 let F=0,S=0;g.forEach((p,i)=>{if(p[1])F|=1<<i;else S|=1<<i});
 const seen=new Set();
 function f(F,S,U,k){
  let K=F|S;if(L.every(l=>!(l&K)||(l&K)===K))return true;
  if(!k)return false;
  const z=[F,S,U,k].join(",");if(seen.has(z))return false;seen.add(z);
  for(let q=U;q;q&=q-1){
   const b=q&-q,L=31-Math.clz32(b),t=avail[L];if((t&K)===K||!(t&K))continue;let V=U^b;if(L===28)V&=~((1<<29)|(forbid?1:0));if(L===29)V&=~((1<<28)|(forbid?128:0));if(forbid&&L===0)V&=~(1<<28);if(forbid&&L===7)V&=~(1<<29);
   if(f(F&t,(S&t)|(F&~t),V,k-1)&&f(F&~t,(S&~t)|(F&t),V,k-1))return true;
  }return false;
 }
 for(let k=1;k<=8;k++)if(f(F,S,unused,k))return k;return 99;
}
let hist=[{},{}],bad=0;
for(const [key,g] of reports){
 if(g.every(([v])=>v.hit===g[0][0].hit))continue;
 for(let f=0;f<2;f++){
  const k=solve(g,0,!!f);hist[f][k]=(hist[f][k]||0)+1;
 }
 const ok=(pin)=>g.every(([v,b],i)=>g.slice(0,i).every(([u,l])=>{
  if(v.hit===u.hit)return true;
  const w=((v.z^u.z)&~(1<<pin))|(((TT.get(v.key)^TT.get(u.key))>>pin&1)<<28);
  return pc(w)>=b+l+1;
 }));
 if(!ok(0)&&!ok(7))bad++;
}
const key='214466262/020002201111011201102',g=reports.get(key);
if(g.length!==5||solve(g,0,false)!==4||bad!==22)throw Error('hard case');
const H=JSON.stringify({1:2717,2:212,3:35,4:2});
if(hist.some(x=>JSON.stringify(x)!==H))throw Error(JSON.stringify(hist));
const starts={"6354323":83726011,"2154323":44617,"4354321":43134029,"2154321":54115483,"4354323":1155929};
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [v,b] of g){
 let n=starts[v.key];if(!prime(n))throw Error('start');
 for(const h of v.key){const p=n+2*Number(h);for(let j=n+1;j<p;j++)if(prime(j))throw Error('interloper');if(!prime(p))throw Error('end');n=p;}
 const ds=v.s.filter((x,i)=>x+1!==Number(key.split('/')[1][i])).length;
 if(ds!==1-b)throw Error('allowance');
}
```

This is an exact local readout result, not a descent statement for the anchored prime-2 wall.
