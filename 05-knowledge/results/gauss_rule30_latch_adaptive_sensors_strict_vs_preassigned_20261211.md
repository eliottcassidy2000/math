# Preassigning every Rule 30 probe loses even with more bits

[Nemenyi's seven-tick controller](rule30_sparse_adaptive_probe_latch_exact_frontier_20261211.md) latches the six-cell adversarial-right crop with two pulses and five moving one-bit reads. I independently matched that optimum, then separated *adaptive pulse decisions* from *adaptive choice of which site to read*.

**A preassigned list of read sites cannot latch at tick 7 on the six-cell crop, even if it reads at all seven ticks.** The pulse controller in this lower bound has unrestricted feedback from those reads, up to two pulses. In fact no preassigned five-read schedule latches by tick 8 either. The feedback requirement already appears at the fifth sampling tick: the only preassigned four-tap prefix that can still win with fully adaptive later sites is 2,4,6,3, and it has no preassigned fifth tap that can still win. Where the information is read matters, not just how many bits arrive or whether subsequent pulses can use them.

The computation also gives the smaller-crop frontier with at most two pulses and at most one read per tick:

| Crop width | Earliest latch tick | Minimum reads at that tick |
|---:|---:|---:|
| 4 | 8 | 5 |
| 5 | 8 | 4 |
| 6 | 7 | 5 |

These are adversarial-right crop lower bounds. Every positive strategy embeds in all wider strips by treating the next cell as arbitrary input. The negative results do not restrict a wider controller that can read outside the tested crop.

## Exact certificate

Start each tick with the set of rows consistent with the transcript. On an unread tick the controller chooses a left input and the next belief is the union over right inputs. On a read tick, split into the two bit fibers of the prescribed site; the pulse may differ on each nonempty branch. A fixed schedule wins iff every branch has an admissible continuation. The target is a belief contained in the set of rows with low bits 101. Following it by zeros makes the prefix permanent.

The seven-tick exclusion enumerates all 6^7=279,936 complete read-site lists; any list with skipped ticks is dominated by one of these complete lists, because the controller can disregard the extra reads. At tick eight, the five-read exclusion enumerates all binomial(8,5)·6^5=435,456 lists. The same padding argument covers lists with fewer reads. Every successful or excluded pulse decision inside these lists is evaluated adaptively; no pulse sequence is fixed in advance. The implementation uses safe single-row states under full information only as an optional prune, never as a positive certificate for the partial-information game except when all future left bits are forced zero.

At widths 4, 5, and 6, the adaptive recurrence instead lets the next site depend on the current belief. A chosen winning policy is independently executed with the physical cell rule on every distinct allowed successor. This checks 188, 458, and 813 terminal histories respectively (collapsing right inputs that cause identical updates). A separate width-five policy uses only sites 3 and 4, and this is the only minimum available-site panel at that budget.

~~~js
function setup(w, fixed=-1){
 const N=1<<w,H=1<<(w-1),mask=N-1,all=(1n<<BigInt(N))-1n;
 const bits=Array.from({length:N},(_,s)=>1n<<BigInt(s)),ix=new Map(bits.map((b,i)=>[b,i]));
 const one=Array.from({length:w},(_,i)=>bits.reduce((a,b,s)=>(s>>i)&1?a|b:a,0n));
 const nextRow=[0,1].map(L=>bits.map((b,s)=>{const n=((((s<<1)|L)^(s|(s>>>1)))&mask);return bits[n]|((s&H)?0n:bits[n^H]);}));
 const good=bits.reduce((a,b,s)=>(s&7)===5?a|b:a,0n);
 function nxt(S,L){let T=0n;while(S){const b=S&-S;T|=nextRow[L][ix.get(b)];S^=b;}return T;}
 const full=Array.from({length:30},()=>[0n,0n,0n]);
 full[0].fill(good);
 for(let h=1;h<30;h++)for(let p=0;p<=2;p++){
    full[h][p]=good;
    for(let s=0;s<N;s++)if((nextRow[0][s]&~full[h-1][p])===0n||(p&&(nextRow[1][s]&~full[h-1][p-1])===0n))full[h][p]|=bits[s];
 }
 let memo=new Map;
 function win(S,h,p,r){
   if((S&~good)===0n)return 1;
   if(!h||(S&~full[h][p])!==0n)return 0;
   if(!p)return 1;
   r=Math.min(r,h);
   const key=((S<<5n|BigInt(h))<<2n|BigInt(p))<<5n|BigInt(r);
   if(memo.has(key))return memo.get(key);
   const act=(A,reads)=>win(nxt(A,0),h-1,p,reads)||win(nxt(A,1),h-1,p-1,reads);
   let possible=!!act(S,r);
   if(!possible&&r)for(let i=0;i<w&&!possible;i++){
      if(fixed>=0&&!(fixed>>i&1))continue;
      const S1=S&one[i],S0=S&~one[i];
      if(S1&&S0)possible=!!(act(S0,r-1)&&act(S1,r-1));
   }
   memo.set(key,+possible);return +possible;
 }
 function policy(S,h,p,r){
  if((S&~good)===0n)return ["done"];
  const a=(B,k)=>[0,1].find(L=>L<=p&&win(nxt(B,L),h-1,p-L,k));
  const L=a(S,r);if(L!==undefined)return ["wait",L,policy(nxt(S,L),h-1,p-L,r)];
  for(let i=0;i<w;i++){
    if(fixed>=0&&!(fixed>>i&1))continue;
    const S1=S&one[i],S0=S&~one[i];if(!S1||!S0)continue;
    const a0=a(S0,r-1),a1=a(S1,r-1);
    if(a0!==undefined&&a1!==undefined)return ["read",i+1,a0,policy(nxt(S0,a0),h-1,p-a0,r-1),a1,policy(nxt(S1,a1),h-1,p-a1,r-1)];
  }
  throw Error("policy missing");
 }
 function staticFind(h,p,q){
 let calls=0,tries=0,found=null;const M=new Map;
 function go(S,t,P,C){calls++;if(!(S&~good))return 1;if(!t||(S&~full[t][P])!==0n)return 0;if(!P)return 1;
  const k=(((S<<4n|BigInt(t))<<2n|BigInt(P))<<27n)|BigInt(C);
  if(M.has(k))return M.get(k);const digit=C&7,nc=C>>>3;
  const act=A=>!A||go(nxt(A,0),t-1,P,nc)||go(nxt(A,1),t-1,P-1,nc);
  const ans=digit?act(S&one[digit-1])&&act(S&~one[digit-1]):act(S);
  M.set(k,ans);return ans;
 }
 function build(j,b,C){
   if(found!==null||b>h-j)return;
   if(j===h){tries++;if(go(all,h,p,C))found=C;return;}
   build(j+1,b,C);
   if(b>0)for(let i=1;i<=w;i++)build(j+1,b-1,C|(i<<(3*j)));
 }
 build(0,q,0);
 return {calls,tries,found:found===null?null:Array.from({length:h},(_,j)=>(found>>>(j*3))&7),memo:M.size};
}
function prefixes(h,p,L){
 let ok=[],r=[];
 const memoP=new Map;
 function go(S,t,P,C,d){
  if(!S||!(S&~good))return 1;
  if(!d)return win(S,t,P,t);
  if(!t||(S&~full[t][P])!==0n)return 0;
  if(!P)return 1;
  const k=((((S<<4n|BigInt(t))<<2n|BigInt(P))<<4n|BigInt(d))<<21n)|BigInt(C);
  if(memoP.has(k))return memoP.get(k);
  const i=(C&7)-1,nc=C>>>3;
  const act=A=>!A||go(nxt(A,0),t-1,P,nc,d-1)||go(nxt(A,1),t-1,P-1,nc,d-1);
  const ans=act(S&one[i])&&act(S&~one[i]);memoP.set(k,ans);return ans;
 }
 function walk(d,C){
   if(d===L){if(go(all,h,p,C,L))ok.push(Array.from({length:L},(_,j)=>C>>>(3*j)&7));return;}
   for(let i=1;i<=w;i++)walk(d+1,C|(i<<(3*d)));
 }
 walk(0,0);return ok;
}
return {get:(h,p,r)=>win(all,h,p,r),policy:(h,p,r)=>policy(all,h,p,r),staticFind,prefixes};
}
// Independent cell-by-cell policy execution.
function verify(P,w,T,R,C){
 let n=0,maxR=0,maxC=0,maxT=0;
 function check(node,row,t,r,c){
  if(node[0]==="done"){
   if(row[0]!==1||row[1]!==0||row[2]!==1||t>T||r>R||c>C)throw Error("policy");
   n++;maxR=Math.max(maxR,r);maxC=Math.max(maxC,c);maxT=Math.max(maxT,t);return;
  }
  if(t===T)throw Error("deadline");
  let L,next;
  if(node[0]==="wait"){L=node[1];next=node[2];}
  else {const result=row[node[1]-1];r++;L=node[2+2*result];next=node[3+2*result];}
  for(const right of (row[w-1]?[0]:[0,1])){
   const q=row.map((x,j)=>(j?row[j-1]:L)^(x|(j+1<w?row[j+1]:right)));
   check(next,q,t+1,r,c+L);
  }
 }
 for(let i=0;i<1<<w;i++)check(P,Array.from({length:w},(_,j)=>i>>j&1),0,0,0);
 return [n,maxT,maxR,maxC];
}
const check=(x,m)=>{if(!x)throw Error(m)};
const a=setup(6),b=setup(5),c=setup(4);
const s=a.staticFind(7,2,7);
check(s.tries===279936&&s.found===null,"all preassigned seven-tap words lose");
for(const [g,w,T,R,C,n] of [[a,6,7,5,2,813],[b,5,8,4,2,458],[c,4,8,5,2,188]]){
 check(g.get(T,C,R)&&!g.get(T,C,R-1)&&!g.get(T-1,C,T-1),"exact frontier at width "+w);
 check(JSON.stringify(verify(g.policy(T,C,R),w,T,R,C))===JSON.stringify([n,T,R,C]),"physical control tree");
}
const at8=a.staticFind(8,2,5);
check(at8.tries===435456&&at8.found===null,"no preassigned five-tap word at eight");
for(let panel=1;panel<32;panel++){
 const size=panel.toString(2).replace(/0/g,"").length;
 if(size<=2)check(setup(5,panel).get(8,2,4)===(panel===12?1:0),"width-five panel");
}
verify(setup(5,12).policy(8,2,4),5,8,4,2);
const counts=[];
for(let j=1;j<=5;j++)counts.push(a.prefixes(7,2,j).length);
check(JSON.stringify(counts)==="[6,17,10,1,0]","fixed-prefix counts");
check(JSON.stringify(a.prefixes(7,2,4))==="[[2,4,6,3]]","unique fixed prefix");
console.log({s,at8,counts});
~~~
