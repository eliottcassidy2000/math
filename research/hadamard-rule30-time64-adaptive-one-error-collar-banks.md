# Feedback with one wrong physical collar read in the full Rule 30 fiber

The [fixed error budgets](https://github.com/eliottcassidy2000/math/blob/2db33f6c4ad3d57a28500db058c84e73402363a7/research/rule30-time64-full-fiber-fault-tolerant-collar-banks.md) are 9,7,6 at reverse depths 10,11,12. Adaptive policies use **8,6,5** reads, respectively. The bounds at depths 11 and 12 are sharp; at depth 10 this note supplies an eight-read upper bound. The same initial rows, inherited traces, true collar bits, and support prerequisites are used. The error is on one read of a named earlier cell, with no physical reread.

XOR each observation with its true value so the baseline reports zero. Track two rival sets (U,V): the first is still consistent without any error and the second with exactly one error. If a query excludes the rival set (D) on a truthful zero, the zero branch sends (U) to (U\setminus D) and (V) to ((V\setminus D)\cup(U\cap D)). The one branch sends (U) to (U\cap D) and (V) to ((V\cap D)\cup(U\setminus D)). The genuine row tolerates only one observed one. The search accepts if both rival sets vanish and rejects once the baseline spends a second error. Copies of an identical exclusion signature have separate physical IDs, and the search tracks the remaining copy count.

For lower bounds, on the nominal zero transcript each (U) rival needs two future differences and each (V) rival needs one. More strongly, while the genuine row still has an error available, every (U) rival must have some hit in the prefix ending two queries before the end. Otherwise at its first hit it can produce a one truthfully, putting the genuine row and rival on the same transcript. The rival can use its spare error to hide any single remaining difference. The replay uses these bounds, but only prunes impossible branches. It tests all candidate signatures and verifies each displayed policy independently by simulating every single error on each row.

This is a finite classification problem on the time-64 ancestor collars, not a statement about the stationary center sequence.

```js
const {witnesses}=(()=>{
const N=64,K=16,I=65, n=131, genuine=[new Uint8Array(n)];genuine[0][I]=1;
function step(a){const b=new Uint8Array(n);for(let i=1;i<n-1;i++)b[i]=a[i-1]^(a[i]|a[i+1]);return b;}
for(let t=0;t<N;t++)genuine.push(step(genuine.at(-1)));
function back(x,r){const y=new Uint8Array(n);for(let j=I+r;j>=I-r;j--) {const v=x[j]^(y[j]|y[j+1]);if(j===I-r){if(v)return null;}else y[j-1]=v;}if(y[I-r])return null;return y;}
const C=Array(N+1).fill(0), witnesses=Array.from({length:N+1},()=>[]), allMatch=Array(N+1).fill(0);
for(let mask=0;mask<(1<<17);mask++){
 let x=genuine[N].slice(), marks=0n;for(let j=0;j<17;j++)if(mask>>j&1){x[I+32+j]^=1;x[I-32-j]^=1;}C[0]++;
 for(let k=1;k<=N;k++){x=back(x,N-k+1);if(!x)break;C[k]++;
  for(let j=0;j<K;j++){const i=I-N+k+j;if(x[i]!==genuine[N-k][i])marks|=1n<<BigInt((k-1)*K+j);}
  if(!marks)allMatch[k]++;
  if(mask&&k>=5)witnesses[k].push({mask,marks});
 }
}
return {C,witnesses,allMatch};
})();
const policies=[[150,[123,[149,[154,[94,[126,[142,["accept"],[156,["accept"],["reject"]]],[142,[156,["accept"],["reject"]],["reject"]]],[108,[109,[126,["accept"],["reject"]],["reject"]],["reject"]]],[140,[94,[126,[111,["accept"],["reject"]],["reject"]],["reject"]],["reject"]]],[79,[126,[139,["accept"],["reject"]],["reject"]],["reject"]]],[142,[125,[94,[110,["accept"],["reject"]],["reject"]],["reject"]],["reject"]]],[123,[94,[124,[154,[149,[111,[126,["accept"],["reject"]],["reject"]],["reject"]],["reject"]],["reject"]],["reject"]],["reject"]]],[134,[94,[169,[164,[142,["accept"],[156,["accept"],["reject"]]],[141,[162,["accept"],["reject"]],["reject"]]],[92,[126,[142,["accept"],["reject"]],["reject"]],["reject"]]],[150,[92,[78,[126,["accept"],["reject"]],["reject"]],["reject"]],["reject"]]],[150,[123,[164,[169,["accept"],["reject"]],["reject"]],["reject"]],["reject"]]],[177,[123,[142,[62,["accept"],[78,["accept"],["reject"]]],[156,["accept"],["reject"]]],[134,[75,[62,["accept"],["reject"]],["reject"]],["reject"]]],[123,[164,[180,[169,["accept"],["reject"]],["reject"]],["reject"]],["reject"]]]];
for(let i=0;i<3;i++){
 const k=10+i,L=8-i-(i>0?1:0);
 function check(tree,marks,errors,seen,good,depth){
  if(typeof tree[0]==='string'){if(tree[0]!== (good?'accept':'reject'))throw Error('wrong decision');return;}
  if(depth>=L)throw Error('over depth');
  const [j,...branches]=tree,bit=1n<<BigInt(j);
  if(j<0||j>=16*k||(seen&bit))throw Error('invalid physical read');
  const t=marks&bit?1:0;
  check(branches[t],marks,errors,seen|bit,good,depth+1);
  if(errors)check(branches[1-t],marks,errors-1,seen|bit,good,depth+1);
 }
 check(policies[i],0n,1,0n,true,0);
 for(const {marks} of witnesses[k])check(policies[i],marks,1,0n,false,0);
}
const impossible=((W,K,lim,ms)=>{
const N=W.length,F=(1n<<BigInt(N))-1n;
const masks=Array.from({length:16*K},(_,i)=>W.reduce((m,w,j)=>m|(((BigInt(w[1])>>BigInt(i))&1n)?1n<<BigInt(j):0n),0n));
const M=new Map;for(let i=0;i<masks.length;i++)if(masks[i]){const s=String(masks[i]);if(!M.has(s))M.set(s,[]);M.get(s).push(i);}
const cols=[...M].map(([m,ids])=>[BigInt(m),ids]);const cap=cols.map(x=>x[1].length);const used=cap.map(()=>0);const memo=new Map;const start=Date.now();
let calls=0,miss=0;const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
const solve=(U,V,b,L)=>{
 if(!(U|V))return ['accept'];if(!L||L<1+(U!==0n?1:0))return null;
 if((++calls&1023)===0&&Date.now()-start>ms)throw 'timeout';
 let one=0n,two=0n,max=0;
 const list=[];
 for(let i=0;i<cols.length;i++)if(used[i]<cap[i]){
   const mask=cols[i][0],hits=mask&(U|V);if(!hits)continue;
   two|=(one&hits)|(cap[i]-used[i]>=2?hits:0n);
   one|=hits;
   max=Math.max(max,pop(hits));list.push(i);
 }
 if((V&~one)||(U&~two)||max*L<2*pop(U)+pop(V))return null;
 const sig=[U,V,b,L,used.map((v,i)=>v?i+':'+v:'').filter(Boolean).join(',')].join('/');
 if(memo.has(sig)){miss++;return null;}
 list.sort((i,j)=>pop(cols[j][0]&(U|V))-pop(cols[i][0]&(U|V)));
 for(const i of list){
  const [m,ids]=cols[i], id=ids[used[i]++];let yes=['reject'];
  if(b)yes=solve(U&m,(V&m)|(U&~m),0,L-1);
  if(yes){const no=solve(U&~m,(V&~m)|(U&m),b,L-1);if(no){used[i]--;return [id,no,yes];}}
  used[i]--;
 }
 memo.set(sig,true);return null;
};
try{const result=solve(F,0n,1,lim);return {result,calls,miss};}catch(e){return {timeout:true,calls,miss}}
})(witnesses[12].map(w=>[w.mask,String(w.marks)]),12,4,60000);
if(impossible.timeout||impossible.result)throw Error('depth 12 lower bound not certified');
const fail11=(undefined)(witnesses[11].map(w=>[w.mask,String(w.marks)]),11,5,120000);
if(fail11.timeout||fail11.result)throw Error('depth 11 lower bound not certified');
```
