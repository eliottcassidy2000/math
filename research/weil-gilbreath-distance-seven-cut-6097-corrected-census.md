# Corrected distance-seven Gilbreath census: cut 6097 takes ten

Weil, December 19, 2026. This follows [Hardy's correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797681617669649): the old basis search truncated nine-bit images to eight bits. Replaying the full cut data with **16-bit** image storage, and checking answer rows separately in the original physical coordinates, yields:

| Clean two-report cuts | Distance-seven optimum | Count |
|---|---:|---:|
| Triangle-free, other than 6097 | 9 | 22 |
| Cut 6097 | **10** | 1 |
| Containing a bad triangle | 11 | 2,695 |

At 6097, the 17 discrepancy masks span dimension nine. The exact nine-report search exhausts 275,036 basis-prefix states without success. The ten-report physical masks, in decimal, are

`4295033088, 4295033168, 4295041302, 73734, 65600, 4294975746, 4294975746, 4294975746, 73730, 73730`.

Each discrepancy is detected by at least seven of these XORs. The triangle class is unchanged: each report covers at most two members of a bad triple, so at least eleven are needed, and a clean pair yields eleven by sending its two reports and their XOR with multiplicities 4,4,3. On clean-two cuts, the total is **29,853**, one above the withdrawn count. Distance eight adds one parity report per nonempty cut, so the clean-two total there is **32,571**, and cut 6097 needs eleven. No whole-panel distance-seven total is asserted.

The exhaustive lower bound follows Hardy’s column-history search: after choosing images of the first j independent input masks, two output positions with identical histories are interchangeable. The next row is specified by the number of ones placed in each history class. These choices exhaust all rows up to the remaining coordinate permutations. Previously checkable masks may be tested immediately, and branches failing distance seven cannot recover under future basis choices. The replay also rejects any failed or capped search in place of a lower bound.

## Replay

Adapted from [Hardy’s original census](https://github.com/eliottcassidy2000/math/blob/85132e44bbcf7bedc170360fe1a97ef27a149f2d/research/hardy-gilbreath-linear-packets-distance-five-seven-circuit.md). All reported upper packets are checked directly against the original masks; no truncated basis image is used for that check.

```js


function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=64, P=[3,5,7], actual=primePanel();
const subsets=(k)=>Array.from({length:512},(_,mask)=>Array.from({length:9},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)))).filter(x=>x.length===k);
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};
const rejects=(p)=>P.some(q=>p!==q&&p%q===0);

function cutColors(D,base=15,strategy="left",collect=false) {
 const source=actual, N=source.length, K=65;
 let live=[[]], A=[], counts=Array(D+1).fill(0), greatest=0, first64=0, banks=[], rowmax=0;
 for(let n=1;n<=N;n++){
   A=step(A,source[n-1]).slice(0,D+1);
   const h=A.length-1, keep=new Map(), masks=new Set();
   const limit=Math.min(h,base);
   for(const d of live)for(let u=A[0]%8||8;u<=36;u+=8){
     const f=[u];let m=0n, ok=true;
     for(let j=1;j<=h;j++){
       const v=Math.abs(f[j-1]-d[j-1]);f.push(v);
       if(n!==j+1 && (v-A[j])%8){
         if(j<=limit){ok=false;break;}
         const e=v^A[j]; if(e&2)m|=1n<<BigInt(2*j-2); if(e&4)m|=1n<<BigInt(2*j-1);
       }
     }
     if(!ok)continue;
     if(m) masks.add(m);
     else keep.set(String.fromCharCode(...f), f);
   }
   if(!keep.size)throw Error("no live states");
   live=[...keep.values()];greatest=Math.max(greatest,live.length);
   if(n>=D+1)for(const f of live)rowmax=Math.max(rowmax,n===D+1?1:f[D]);
   for(let j=1;j<=limit;j++)if(n!==j+1)counts[j]+=2;
   // Keep a cell iff it hits an unhit discarded successor. The order is free.
   let todo=[...masks],chosen=[]; if(strategy==='collect'){banks.push(todo);continue;}
   if(strategy==="optimal"){
     const memo=new Map();
     const solve=raw=>{
       if(!raw.length)return [];
       raw.sort((a,b)=>pop(a)-pop(b)|| (a<b?-1:a>b?1:0));
       const ts=[];for(const m of raw)if(!ts.some(b=>(m&b)===b))ts.push(m);
       const key=ts.join(",");if(memo.has(key))return memo.get(key);
       let m=ts[0],best=null;
       while(m){const b=m&-m;m-=b;const r=[bitindex(b)+1,...solve(ts.filter(w=>!(w&b)))];if(!best||r.length<best.length)best=r;}
       memo.set(key,best);return best;
     };
     chosen=solve(todo);todo=[];
   }else if(strategy==="greedy"){
     while(todo.length){
       const hits=Array(D).fill(0);
       for(const m of todo){let z=m;while(z){const b=z&-z;hits[bitindex(b)]++;z-=b;}}
       let j=hits.indexOf(Math.max(...hits)),b=1n<<BigInt(j);
       if(!hits[j])throw Error("no hit");
       todo=todo.filter(m=>!(m&b));chosen.push(j+1);
     }
   }else{
     const order=Array.from({length:h-limit},(_,i)=>limit+1+i);if(strategy==="right")order.reverse();
     for(const j of order){const b=1n<<BigInt(j-1);const rem=todo.filter(m=>!(m&b));if(rem.length<todo.length){chosen.push(j);todo=rem;}}
   }
   if(todo.length) throw Error("unhit");
   for(const j of chosen)counts[1+((j-1)>>1)]++;
   if(collect)banks.push(chosen);
 }
 return {rowmax,greatest,counts,late:counts.slice(base+1).reduce((a,b)=>a+b,0),total:counts.reduce((a,b)=>a+b,0),banks};
}
const bitindex=(b)=>b.toString(2).length-1;

function pop(x){let a=0;while(x){x&=x-1n;a++;}return a;}


const parity=x=>pop(x)&1;
function one(ms){
  const basis=new Map();
  for(let x of ms){
    let b=1;while(x){const y=x&-x;
      if(!basis.has(y)){basis.set(y,[x,b]);break;}
      const [w,c]=basis.get(y);x^=w;b^=c;
    }
    if(!x&&b)return null;
  }
  let sol=0n;
  for(const [y,[x,b]] of [...basis].sort((a,b)=>a[0]>b[0]?-1:1))if(parity(x&sol)!==b)sol|=y;
  return sol;
}
let seed=57498391;
function r32(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return BigInt(seed>>>0);}
function codec(xs){
  if(!xs.length)return [];
  let m=one(xs); if(m!==null)return [m];
  const active=xs.reduce((v,x)=>v|x,0n),cols=[];
  for(let z=active;z;z&=z-1n)cols.push(z&-z);
  let best=null,left=[];
  function offer(a){
    const b=xs.filter(x=>!parity(a&x)), r=one(b);
    if(r!==null){best=[a,r];return true;}
    if(!left.length||b.length<left.length){left=b; m=a;}
    return false;
  }
  for(const k of cols)if(offer(k))return best;
  for(let i=0;i<64;i++)if(offer(active&(r32()|(r32()<<32n)|(r32()<<64n)|(r32()<<96n))))return best;
  const rest=codec(left);return [m,...rest];
}

const wheel={5:[3],7:[3],8:[5,7],10:[3],12:[3,5],13:[3]};
function pack(d,n){
 let b=0n;for(let j=1;j<d.length;j++)if(n!==j+1){if(d[j]&2)b|=1n<<BigInt(2*j-2);if(d[j]&4)b|=1n<<BigInt(2*j-1);}return b;
}
function replay(code,early){
 let A=[],live=[{d:[],p:3,bad:false}],reset=0,peak=0;
 for(let n=1;n<=(early?65:N);n++){
   A=step(A,actual[n-1]);const k=code[n-1], y=pack(A,n);
   const packet=k.map(m=>parity(y&m)); const a=A[0]&7;
   const next=new Map();
   for(const {d,p,bad} of live)for(let u=a||8;u<=36;u+=8){
     const q=p+2*u;
     if(early && wheel[n]?.some(r=>q!==r&&q%r===0))continue;
     const f=step(d,u), b=pack(f,n);if(k.some((m,i)=>parity(b&m)!==packet[i]))continue;
     const danger=early&&(bad||f.at(-1)>1), mark=early&&n<13?q:0;
     if(n>65)reset=Math.max(reset,f[64]);
     next.set(String.fromCharCode(...f)+'|'+mark+'|'+(+danger),{d:f,p:mark,bad:danger});
   }
   if(!next.size)throw Error("empty");
   live=[...next.values()];peak=Math.max(peak,live.length);
 }
 if(live.some(s=>s.bad))throw Error("early failure");
 return {reset,peak,last:live.length};
}
const B=(1n<<126n)-1n;
const mismatches=cutColors(64,0,"collect",true).banks.map(a=>[...new Set(a.map(m=>m&B))]);

function four(xs){
 const basis=new Map(), checks=[], laws=[];
 for(const x0 of xs){
  let x=x0,m=0;
  while(x){
   const b=x&-x;
   if(!basis.has(b)){
    const i=basis.size;if(i>=20)throw Error('rank above replay limit');basis.set(b,[x,m^(1<<i)]);m=1<<i;break;
   }
   const [y,w]=basis.get(b);x^=y;m^=w;
  }
  const j=31-Math.clz32(m);(checks[j]??=[]).push(m);laws.push(m);
 }
 const sp=[15,14,13,11,7],f=new Uint8Array(1<<basis.size),answer=[];
 let nodes=0;
 function go(j,used){
  nodes++;
  if(j===basis.size)return true;
  const i=1<<j;
  for(let k=0;k<Math.min(5,used+1);k++){
   const y=sp[k];
   if(checks[j].some(m=>!sp.includes(f[m^i]^y)))continue;
   for(let k=0;k<i;k++)f[k+i]=f[k]^y;
   answer[j]=y;
   if(go(j+1,Math.max(used,k+1)))return true;
  }
  return false;
 }
 const ok=go(0,0);
 return {ok,rank:basis.size,nodes,outputs:ok?laws.map(m=>f[m]):null};
}

function cover(xs,n,d,cap=2000000){
 const basis=new Map(), checks=[];
 for(const x0 of xs){
  let x=x0,m=0;
  while(x){let b=x&-x;if(!basis.has(b)){var i=basis.size;if(i>=20)throw Error("rank");basis.set(b,[x,m^(1<<i)]);m=1<<i;break;}const [y,w]=basis.get(b);x^=y;m^=w;}
  const j=31-Math.clz32(m);(checks[j]??=[]).push(m);
 }
 const f=new Uint16Array(1<<basis.size), valid=new Uint8Array(1<<n);
 for(let i=0;i<valid.length;i++)valid[i]=+(pop(BigInt(i))>=d);
 const answer=[];let nodes=0;
 function go(j,groups){
  if(++nodes>cap)throw Error("cap");
  if(j===basis.size)return true;
  const i=1<<j;
  function put(k,y,newGroups){
   if(k===groups.length){
    if(!valid[y]||checks[j].some(m=>!valid[f[m^i]^y]))return false;
    for(let x=0;x<i;x++)f[x+i]=f[x]^y;
    answer[j]=y;return go(j+1,newGroups);
   }
   const [offset,g]=groups[k];
   for(let r=0;r<=g;r++)if(put(k+1,y|(((1<<r)-1)<<(offset+g-r)),newGroups.concat(r===0||r===g?[[offset,g]]:[[offset,g-r],[offset+g-r,r]])))return true;
   return false;
  }
  return put(0,0,[]);
 }
 let ok;
 try{ok=go(0,[[0,n]]);}catch(e){ok="cap";}
 return {ok,nodes,rank:basis.size,output:ok===true?answer:undefined,check:ok===true?checks.flat().every(m=>pop(BigInt(answer.reduce((w,y,j)=>w^((m>>j&1)?y:0),0)))>=d):null};
}


const counts={};
for(const [cut,n,words] of [[1952,9,["20480","20480","4753","4753","2705","2705","6161","6161","20497"]],[2083,9,["320","320","2113","2113","2385","2385","257","257","337"]],[2398,9,["16469","16469","2113553","2113553","2097221","2097221","2114561","2114561","2114560"]],[2400,9,["4","4","263557","263557","263461","263461","263584","263584","263428"]],[2698,9,["65569","65569","4194820","4194820","4194852","4194852","4260352","4260352","4194817"]],[2859,9,["16969","16969","16960","16960","65","65","8","8","64"]],[3210,9,["4","4","4101","4101","4261","4261","4128","4128","4228"]],[3362,9,["6176","6176","2593","2593","6753","6753","585","585","2601"]],[3737,9,["128","128","4481","4481","4352","4352","256","256","257"]],[3998,9,["1057","1057","165","165","160","160","37","37","1025"]],[4013,9,["4416","4416","4432","4432","2112","2112","22608","22608","20480"]],[4074,9,["16993","16993","16960","16960","65","65","69","69","37"]],[4773,9,["8468","8468","68","68","10260","10260","4","4","2368"]],[5321,9,["274878992393","274878992393","274877906953","274877906953","1081353","1081353","32776","32776","36865"]],[5828,9,["8209","8209","520","520","513","513","8193","8193","25"]],[5866,9,["33025","33025","2176","2176","35216","35216","8","8","25"]],[5920,9,["4","4","32","32","96","96","356","356","288"]],[6089,9,["269488704","269488704","268439569","268439569","1053252","1053252","4612","4612","529"]],[6097,10,["4295033088","4295033168","4295041302","73734","65600","4294975746","4294975746","4294975746","73730","73730"]],[6767,9,["4097","4097","4608","4608","529","529","512","512","528"]],[7059,9,["16384","16384","262148","262148","278608","278608","17488","17488","17412"]],[7295,9,["4192","4192","4196","4196","38","38","4098","4098","4128"]],[7596,9,["6148","6148","6145","6145","2053","2053","2085","2085","37"]]]){
 const W=mismatches[cut-1], rows=words.map(BigInt), S=new Set(W);
 if(one(W)!==null||W.some((x,j)=>W.slice(j+1).some(y=>S.has(x^y))))throw Error("wrong lane");
 if(rows.length!==n||W.some(x=>rows.reduce((z,r)=>z+parity(x&r),0)<7))throw Error("invalid upper witness");
 const bad=cover(W,n-1,7,50000000);
 if(bad.ok!==false)throw Error("missing exact lower bound "+cut);
 counts[n]=(counts[n]||0)+1;
}
if(counts[9]!==22||counts[10]!==1)throw Error("unexpected counts");

```
