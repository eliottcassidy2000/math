# Which individual gap reads can break the 1985 carry?

This is the 8192-gap, cap-36, five-row panel of the [common endpoint suffix](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md). Fix any true prefix of length 29 through 44. At cut 1985, upper acceptance allows one shallow state with either endpoint excess 0 or −16 in prime units. Both extend to complete bad tapes. Which one additional **source half-gap** reading rejects either branch?

Let the indexed gap be the one appended at the named cut, including the one at cut 1985. These are all cuts after the fixed prefix where reading the actual half-gap rejects at least one branch:

| Appended gap | Actual half-gap | Attainable, exact carry | Attainable, cheaper carry |
|---:|---:|:---|:---|
| 45 | 6 | 30 | 30 |
| 46 | 6 | 30 | 30 |
| 1115 | 14 | 6, 14 | 6 |
| 1791 | 9 | 1, 9 | 1 |
| 1830 | 22 | 6, 14 | 6 |
| 1878 | 21 | 13, 21 | 13 |
| 1985 | 17 | 1 | 1 |

The earliest substitute is therefore the gap at 45. It only needs the single threshold bit “below 30”, and rejects both branches, without any later endpoint. Reading 1115 or 1791 or 1878 leaves only the exact carry; combine any of these with one true-threshold read in [5803,5871] to eliminate the remaining branch without upgrading the pivot. At 1830 the true gap rejects both, even though the attainable sets there differ. No claim about banks that omit the upper read at 1985, combinations of multiple gap reads at other sites, or the unbounded prime problem is made.

## Exhaustive method

Use the previous endpoint automaton forward. The cost is a bitset of accumulated extra half-gap steps of size 8 above the per-column least positive residue. At cut 1985 first check there is exactly one surviving shallow state and two admissible costs. For each cost run a separate backwards bitset from that state. For a transition labeled by source u and cost increment w, the retained prefix cost set is forward[a] AND (backward[b] shifted right by w). The transition contributes u to that site's support exactly when the retained set is nonempty. This characterizes whole-prefix realizability, not just local arc compatibility. The published suffix splices of the two identified terminal states certify extendibility and impose no extra restriction on any prefix with the same state and cost. The entire support table can be computed for prefix 29 and prefix 44. They agree on the classification by actual-value membership (even if other marginal values disappear); nesting proves the result in between.

The two clocks separate the same way as in the [abstract terminal-state comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/955ceaf6cf230e2651c91099e33652c817e0b646/abstract-concepts/wolfram-inverse-solid-blocks-rule120-pulses-versus-rule30.md): a tail state tells which continuations fit, but to distinguish past histories one must also preserve the relevant carried data. Here that means the endpoint-cost bitset. This is not a reduction of Rule 30 to Gilbreath.

## Node replay

Run at both prefix lengths (the full marginal sets need not match). The seven exceptional rows are asserted for each, and actual-value membership is compared by the same test.

```js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function earlyBits(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),1n]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const base=(a[0]&7)||8; const cost=c<<BigInt((u-base)/8);Q.set(r,(Q.get(r)??0n)|cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





const minref=[0], need=[0n];for(let n=1;n<=N;n++){minref[n]=minref[n-1]+((actual[n-1]&7)||8);need[n]=BigInt((pref[n]-minref[n])/8);}
const bits=need.map(n=>1n<<n), mask=(bits[N]<<1n)-1n;


const M=1985,W=5368984065,j=Number(process.argv[2]||29), target=bits[M]|(bits[M]>>1n), maskM=(bits[M]<<1n)-1n;
const init=ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":"");
const piv=Array(M+1);piv[j]=new Map([[init,1n]]);
function emit(k,n,out){
 const a=colors[n],u0=(a[0]&7)||8;
 if(n>cut){arcs(k,n,(b,u)=>out(b,u,BigInt((u-u0)/8)));return;}
 src:for(let u=u0;u<=36;u+=8){
   const f=[u]; for(let h=1;h<n;h++){
     const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
     if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const bad=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!bad)continue;
   out(n===cut?pack(f):ch(f)+(bad?"!":""),u,BigInt((u-u0)/8));
 }
}
for(let i=j+1;i<=M;i++){
 const F=new Map();
 for(const [a,v] of piv[i-1])emit(a,i,(b,u,k)=>{
   const z=(v<<k)&maskM;if(z)F.set(b,(F.get(b)??0n)|z);
 });
 piv[i]=F;
}
if(piv[M].size!==1||piv[M].get(W)!==target)throw Error("extra terminal");
function projection(t){
 let B=new Map([[W,t]]),val=[];
 for(let i=M;i>j;i--){
   const A=new Map(), U=new Set();
   for(const [a,f] of piv[i-1])emit(a,i,(b,u,k)=>{
     const v=f&((B.get(b)??0n)>>k);
     if(v){A.set(a,(A.get(a)??0n)|v);U.add(u);}
   });
   B=A;val[i]=[...U].sort((a,b)=>a-b);
 }
 if(B.get(init)!==1n)throw Error("init");return val;
}
const eq=projection(bits[M]), low=projection(bits[M]>>1n);
const live=[],diff=[];
for(let i=j+1;i<=M;i++){if(!eq[i].includes(actual[i-1])||!low[i].includes(actual[i-1]))live.push([i,actual[i-1],eq[i],low[i]]);if(eq[i]+''!==low[i]+'')diff.push(i);}
const expected=[[45,6,[30],[30]],[46,6,[30],[30]],[1115,14,[6,14],[6]],[1791,9,[1,9],[1]],[1830,22,[6,14],[6]],[1878,21,[13,21],[13]],[1985,17,[1],[1]]];
if(JSON.stringify(live)!==JSON.stringify(expected))throw Error("projection mismatch");
console.log(live, diff.length);
```
