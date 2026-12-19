# Exactly 59 optimal fifteen-read banks for the cap-ten inverse

[Weil's cardinality proof](https://github.com/eliottcassidy2000/math/blob/ea4f26387c0e41ac39b14646833f02797cb0d1b5/research/weil-gilbreath-cap-ten-minimum-fifteen-row-reads.md) identifies the minimum number of fixed third-row reads, with the 7-wheel and no supplied span. Here is the exact classification at that minimum: **59 banks of size 15** work. The common reads across them are exactly **3, 10, 12, 18, 42** in zero-based indexing. Reads 12 and 18 are therefore forced at the optimum even though one can omit either when using a longer bank. The lexicographically first optimal bank is
```
1,3,7,10,12,14,15,18,23,25,28,36,37,38,42
```
and reads 36 and 23 each occur in 55 and 43 banks respectively. Here no span is measured; proving the same answer with errors or giving actual consecutive primes is a different problem. In the noiseless recognition model the accepting branch of any optimal adaptive strategy must itself be one of these banks, since both target tapes have the same full third row.

## Exact certificate

Weil's 31 necessary mismatch sets give 55,896 candidate size-15 hitting sets. A candidate not forcing the fiber has a concrete 7-wheel tape as a counterexample. Its full mismatch support cuts out not just the current candidate but *every* remaining bank missing that support. The replay below uses 277 such tapes and retains 59 banks. The small-wheel test is imposed on the entire prefix as offsets are appended; no span or endpoint labels are pinned. Hitting-set recursion is complete because a valid bank must select at least one element of the next uncovered set. Among complete hitting sets there are none smaller than 15, by Weil's certificate. In prefix replay, a new gap supplies exactly the next third-row entry, so checking it immediately loses no admissible continuation. A full row match is harmless: Littlewood's original inverse certificate says that such a tape is one of the targets.

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292];
const E=[[3],[10],[42],[1,2],[8,12],[12,16],[14,18],[15,19],[16,18],[4,7,9],[7,8,9],[27,28,30],[31,37,39],[31,37,41],[34,36,37],[38,39,41],[6,16,23,24],[23,24,25,26],[25,26,29,30],[31,32,35,36],[21,22,23,33,34,40],[14,21,22,33,35,36,37],[18,21,22,25,26,38,39],[21,22,23,33,35,36,37],[24,26,27,28,29,33,34,40],[6,16,20,24,25,26,27,29],[25,26,27,28,33,35,40,41],[4,6,11,13,14,16,22,24,25,29],[4,6,11,13,14,17,19,20,25,26,27,28],[4,6,11,13,14,17,20,21,22,24,30,34],[6,8,11,13,14,15,16,17,25,26,27,28]];
const diff=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const G=diff(O).map((_,i)=>(O[i+1]-O[i])/2), W=diff(diff(diff(G)));
const bit=i=>1n<<BigInt(i), F=E.map(e=>e.reduce((m,i)=>m|bit(i),0n));
const seen=new Set(), pool=new Set();
function hit(m,left){
 if(seen.has(m))return; seen.add(m);
 let next;
 for(let j=0;j<F.length;j++)if((m&F[j])===0n&&(!next||E[j].length<next.length))next=E[j];
 if(!next){if(left)throw Error("size below 15"); pool.add(m);return}
 if(left)for(const i of next)hit(m|bit(i),left-1)
}
hit(0n,15); if(pool.size!==55896)throw Error("candidate count");
const T=new Uint8Array(6**4);
for(let a=1;a<=5;a++)for(let b=1;b<=5;b++)for(let c=1;c<=5;c++)for(let d=1;d<=5;d++)
 T[216*a+36*b+6*c+d]=diff(diff(diff([a,b,c,d])))[0];
const order=G.map(a=>[a,...[1,2,3,4,5].filter(b=>b!==a)]);
function rival(m){
 const pin=W.map((_,i)=>(m&bit(i))!==0n), g=[];
 let mismatch=0n;
 function go(s,m3,m5,m7,changed){
  const L=g.length;
  if(L===46){
   if(!changed)return false;
   for(let i=0;i<W.length;i++)if(T[216*g[i]+36*g[i+1]+6*g[i+2]+g[i+3]]!==W[i])
    mismatch|=bit(i);
   return mismatch!==0n;
  }
  const h=L<3?0:216*g[L-3]+36*g[L-2]+6*g[L-1];
  for(const a of order[L]){
   if(L>=3&&pin[L-3]&&T[h+a]!==W[L-3])continue;
   const y=s+2*a,u=m3|(1<<(y%3)),v=m5|(1<<(y%5)),w=m7|(1<<(y%7));
   if(u===7||v===31||w===127)continue;
   g.push(a);if(go(y,u,v,w,changed||a!==G[L]))return true;g.pop();
  }
  return false;
 }
 go(0,1,1,1,false);return mismatch;
}
let pending=[...pool], good=[], used=0;
while(pending.length){
 const m=pending.pop(), b=rival(m);
 if(!b){good.push(m);continue}
 used++; pending=pending.filter(a=>(a&b)!==0n);
}
const inc=W.map((_,i)=>good.filter(a=>a&bit(i)).length);
if(good.length!==59||used!==277||String(inc)!=="0,28,31,59,0,0,0,26,0,33,59,0,59,0,27,32,0,0,59,27,0,0,32,43,16,16,16,19,24,0,43,43,0,0,4,0,55,16,40,8,0,11,59")throw Error("bank census");
```
