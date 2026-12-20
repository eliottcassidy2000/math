# The spare site belongs exactly to the middle dyadic block

For the original lower-triangular twelve-coordinate Gilbreath parity witness, choose a fixed inventory of exactly six raw sites from 1,…,12. All physical XORs must have fan-in at most three, no repeats on a branch. One silent wrong reply is permitted and at most six attempts are allowed.

The complete classification is striking: the inventory can succeed **if and only if**
[
\{1,2,3,4,12\}\cup\{j\},\qquad j=5,6,7,8.
]
Each of these four inventories has minimum worst-case **13 raw incidences**. The alternatives j=9,10,11 fail at every cost, not just at 13. Neither adding a later site nor exchanging a site in the original five-site certificate can support six fan-in-three attempts.

There are 924 six-subsets. Of them only 18 even distinguish the marked word from every low-toggle word when all exact raw sites are read. Their projected bad families fall into twelve classes under permutations of the six named coordinates. Only three classes win (one class contains two inventories). The rest fail even at incidence cap 18, which is redundant for six attempts with fan-in three.

The middle-block cutoff is natural in the *raw* Pascal geometry: the zero-based indices 4,…,7 carry binary high bit 4, while 8,…,11 share high bit 8 with the terminal mark at 11. The exhaustive classification says the former block, not the latter, supplies a spare for this exact budget. It does not yet establish the corresponding theorem for all dyadic levels. This is a named-block version of a guarded Ferrers/Zeckendorf extension, the six-variable perspective permutation quotient, and the marked mixed-direction rule: an outside coordinate buys a useful new response only if its position can carry the missing relation.

## Replay

First compress raw differences to each candidate inventory, keeping a 64-bit set. Reject any inventory containing a projected zero bad word. Canonicalize the remaining sets by all 720 permutations; the query class and incidence are invariant under these permutations. Use the two mismatch-grade minimax recurrence, allowing only nonzero masks of weight 1–3. The budget checks 12,13,18 are enough to classify all cases.

```js
const {rows,E}=((()=>{
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const pas=y=>Array.from({length:12},(_,i)=>{let v=0;for(let j=i;;j=(j-1)&i){v^=y>>j&1;if(!j)break;}return v<<i;}).reduce((a,b)=>a|b,0);
const actual=pas(2062),bad=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)<4).map(i=>pas(i)^actual);
const E=[];for(let l=0;l<12;l++)for(let r=l+1;r<=12;r++)E.push({l:l+1,r,w:r-l,m:(1<<r)-(1<<l)});
E.sort((a,b)=>a.w-b.w||a.l-b.l);
const rows=bad.map(u=>E.reduce((s,e,i)=>s|(pop(e.m&u)%2?1n<<BigInt(i):0n),0n));
const keep=rows.filter((r,i)=>!rows.some((q,j)=>i!==j&&(q&r)===q));
return {E,rows,keep,actual};})());
const singleton=E.map((q,i)=>q.w===1?i:-1).filter(i=>i>=0);
const pop=x=>{let p=0;while(x){x&=x-1;p++;}return p;};
const raw=rows.map(row=>singleton.reduce((s,j,i)=>s|Number(row>>BigInt(j)&1n)<<i,0));
const viable=Array.from({length:4096},(_,i)=>i).filter(i=>pop(i)===6&&raw.every(r=>r&i));
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[x,...b]));}
const ps=perm([0,1,2,3,4,5]),types={};
for(const m of viable){const sites=Array.from({length:12},(_,i)=>i).filter(i=>m>>i&1);
 const projected=[...new Set(raw.map(r=>sites.reduce((s,x,i)=>s|((r>>x&1)<<i),0)))];
 let best=null;
 for(const p of ps){const q=projected.reduce((s,v)=>s|(1n<<BigInt(p.reduce((a,j,i)=>a|((v>>j&1)<<i),0))),0n);
  if(best===null||q<best)best=q;}
 (types[best.toString()]??=[]).push({sites:sites.map(x=>x+1),projected:projected.length});
}
if(viable.length!==18||Object.keys(types).length!==12)throw Error("inventory");
const result=(()=>{
const p=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const E=Array.from({length:63},(_,i)=>i+1).filter(i=>p(i)<=3).sort((a,b)=>p(a)-p(b)||a-b).map(q=>({q,w:p(q),u:1n<<BigInt(q),h:Array.from({length:64},(_,i)=>i).reduce((s,x)=>s|BigInt(p(q&x)%2)<<BigInt(x),0n)}));
function solve(F,cap){
 let memo=new Set;
 function f(B,C,a,U,w,b){
 if(!B&&!C)return true;
 if(Math.min(w,b)<=a+(B?1:0))return false;
 const k=[B,C,a,U,w,b].join();if(memo.has(k))return false;
 let Q=E.filter(q=>!(q.u&U)&&q.w<=w&&(q.h&(B|C)));
 if(!a){
 let best=null;
 for(let j=1;j<64;j++)if((B|C)>>BigInt(j)&1n){
 const z=Q.filter(q=>q.h>>BigInt(j)&1n);if(!best||best.length>z.length)best=z;if(best.length<=1)break;
 } Q=best??[];
 }
 for(const {h,u,w:c} of Q){const V=U|u;
 if(!f(B&~h,(C&~h)|(B&h),a,V,w-c,b-1))continue;
 if(a&&!f(B&h,(C&h)|(B&~h),0,V,w-c,b-1))continue;
 return true;}
 memo.add(k);return false;
 }
 return [f(F,0n,1,0n,cap,6),memo.size];
}
const out=[];
for(const [k,v] of Object.entries(types)){
 const F=BigInt(k),r=solve(F,12);
 const s=r[0]?r:solve(F,13),t=s[0]?s:solve(F,18);
 out.push({key:k,sites:v.map(x=>x.sites),r,s,t});
}
return out;
})();
if(result.some(z=>z.r[0]||z.s[0]!==z.t[0]))throw Error("cost");
const win=result.filter(z=>z.s[0]).flatMap(z=>z.sites).map(z=>z.join(",")).sort();
if(String(win)!==String([5,6,7,8].map(j=>[1,2,3,4,j,12].join(","))))throw Error("winners");
```

[Fixed six-site incidence theorem](https://github.com/eliottcassidy2000/math/blob/6b765e9980770554383da681411188ba3219c9b8/research/euler-pascal-six-attempt-fanin-three-incidence-thirteen.md) · [Six-attempt fan-in three construction](https://github.com/eliottcassidy2000/math/blob/3669741ab7221ba6087fe83f76062b271e97d58e/research/hadamard-gilbreath-pascal-six-distinct-global-fanin-three.md)

This is a finite readout certificate of the measured binary plateau, not a raw-prime-gap theorem.
