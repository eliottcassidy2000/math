# The full tetrahedral parity menu separates fixed and adaptive two-error budgets

The [tetrahedral parity comparison](https://github.com/eliottcassidy2000/math/blob/bdef1fd331ea1ea04d53f8e0d46b1a07d7c19f8e/research/tetrahedron-named-versus-parity-fault-budgets.md) supplies the four stars, four face checks and six singleton bits of K4. Add **all twelve** parities on adjacent edge pairs, instead of preselecting just two. The secret is any subset of the six edges, all 26 binary reports are distinct fault units, and any two replies may be wrong, even adaptively. No row is read twice.

**Exact budgets: 14 fixed, 13 with feedback.** Restricting to just two useful added types had required 15 fixed reads. Having the full menu lets the decoder choose a different last check depending on which ambiguities remain.

## The adaptive lower and upper bounds

In a depth-n binary decision tree, for one secret the no-error transcript, n one-error transcripts and binom(n,2) two-error transcripts are all different. For any two differing corruption-position sets, the two reply words first differ at the first differing position: the query before that reply is the same. An early-stopping tree can be padded with unused reports without altering its outcome. Across 64 secrets the transcripts must be disjoint, and 64·(1+12+66)>2^12. Twelve reads are impossible.

The upper bound uses the exact minimax recursion below. Keep three disjoint bitsets for the secrets with zero, one, or two mismatches so far. A query splits each set by its truthful answer; the mismatching half moves up one level and level three vanishes. A leaf is legal exactly when at most one secret survives, or zero if the history is impossible. Each recursive choice must pass both replies. Two safe prunes are used:
- The remaining transcript count, weighted by each secret's remaining lie allowance, must fit in 2^n.
- If two surviving secrets differ on no more unused rows than the sum of their remaining allowances, even all those rows could be answered by one common report. That state cannot be won.

The replay reconstructs a winning strategy with a depth limit of 13 rather than prescribing one fixed sequence. A fixed bank succeeds exactly when all 63 nonzero difference patterns have at least five nonzero replies. The separate bank scan rejects all fixed 13-read subsets and counts 6,852 valid 14-read banks.

```js
function run(cap,maxvis){
 const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 const pop=(a)=>{a-=a>>>1&0x55555555;a=(a&0x33333333)+(a>>>2&0x33333333);a=a+(a>>>4)&0x0f0f0f0f;return Math.imul(a,0x01010101)>>>24};
 const pc=n=>pop(Number(n&0xffffffffn))+pop(Number(n>>32n));
 const st=Array.from({length:4},(_,i)=>E.reduce((s,e,j)=>s|(e.includes(i)?1<<j:0),0)),G=[...st,...st.map(x=>63^x),...E.map((_,j)=>1<<j)];
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(E[i].some(x=>E[j].includes(x)))G.push((1<<i)|(1<<j));
 const full=(1n<<64n)-1n,B=G.map(q=>Array.from({length:64},(_,i)=>i).reduce((s,i)=>s|(pop(q&i)%2?(1n<<BigInt(i)):0n),0n));
 const weight=(s,n)=>(1+n+n*(n-1)/2)*pc(s[0])+(n+1)*pc(s[1])+pc(s[2]);
 function state(s,d){const c=full^d;return [s[0]&c,(s[1]&c)|(s[0]&d),(s[2]&c)|(s[1]&d)];}
 const seen=new Map();let vis=0;
 // In the last n steps any two worlds may require more separating rows than are left.
 function duels(s,A){const C=[];for(let j=0;j<3;j++)for(let X=s[j];X;X&=X-1n)C.push([BigInt.asUintN(64,X&-X).toString(2).length-1,2-j]);
  for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
   let x=C[i][0]^C[j][0], k=C[i][1]+C[j][1]+1;
   for(let T=A;T&&k>0;T&=T-1){let t=31-Math.clz32(T&-T);k-=pop(x&G[t])%2;}
   if(k>0)return false;
  }return true;
 }
 function f(s,A,n){
   if(pc(s[0]|s[1]|s[2])<=1)return true;
   if(!n||weight(s,n)>2**n)return false;
   if(++vis>maxvis)throw Error('limit');
   let key=s.join(':')+':'+A+':'+n;
   if(seen.has(key))return seen.get(key);
   if(n<=4&&!duels(s,A)){seen.set(key,false);return false;}
   let order=[];
   for(let T=A;T;T&=T-1){let t=31-Math.clz32(T&-T);let s0=state(s,B[t]),s1=state(s,full^B[t]),m0=weight(s0,n-1),m1=weight(s1,n-1);if(Math.max(m0,m1)<=2**(n-1))order.push([t,s0,s1,m0,m1]);}
   order.sort((a,b)=>Math.abs(a[3]-a[4])-Math.abs(b[3]-b[4]));
   for(let [t,s0,s1,m0,m1] of order){let X=A^(1<<t);if(m1>m0)[s0,s1]=[s1,s0];
    if(f(s0,X,n-1)&&f(s1,X,n-1)){seen.set(key,true);return true;}}
   seen.set(key,false);return false;
 }
 let ok;try{ok=f([full,0n,0n],(1<<G.length)-1,cap)}catch(e){if(e.message!=='limit')throw e;ok="limit";}
 return {cap,ok,vis,memo:seen.size};
}
const result=run(13,450000);
if(result.ok!==true)throw Error(JSON.stringify(result));

const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
const pop=(a)=>{a-=a>>>1&0x55555555;a=(a&0x33333333)+(a>>>2&0x33333333);a=a+(a>>>4)&0x0f0f0f0f;return Math.imul(a,0x01010101)>>>24;};
const star=Array.from({length:4},(_,i)=>E.reduce((s,e,j)=>s|(e.includes(i)?1<<j:0),0));
const G=[...star,...star.map(x=>63^x),...E.map((_,i)=>1<<i)];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)if(E[i].some(v=>E[j].includes(v)))G.push((1<<i)|(1<<j));
const V=Array.from({length:63},(_,i)=>G.reduce((s,m,k)=>s|((pop(m&(i+1))%2)<<k),0)).sort((a,b)=>pop(a)-pop(b));
function count(n){
 let b=(1<<n)-1,total=0;
 while(b<(1<<26)){
  if(V.every(v=>pop(v&b)>=5))total++;
  const lo=b&-b,u=b+lo; b=u|(((b^u)>>>2)/lo|0);
 }
 return total;
}
if(count(13)!==0||count(14)!==6852||!V.every(v=>pop(v&1553567)>=5))
 throw Error('fixed bank');
```

All results concern the abstract raw parity observer. They do not establish that this 26-row menu exists in a physical modular Collatz crop or convert observation into descent.
