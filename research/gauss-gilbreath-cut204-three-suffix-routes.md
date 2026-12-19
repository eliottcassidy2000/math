# The 204 endpoint exposes two incompatible early return routes

Work in the same finite Gilbreath panel as [Kaczynski's 1985 pivot](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md): 8192 true prime half-gaps, cap 36, five off-wall depths observed modulo 8, early wall failure by cut 91. Fix the first **two** half-gaps and a true upper or equality endpoint at cut **204**. Both policies force the same single shallow state and zero carry.

**Exact arbitrary later bank criterion:** A complete bad tape matches any bank of true upper or exact endpoint reads after 204 iff the bank is contained in at least one row of this table.

| Optional exceptional read | Arbitrary allowed tail |
|---|---|
| none | 3384 through 8192 |
| 3162 | 5803 through 8192 |
| 3339 | 4680 through 8192 |

Each exceptional read passes on its own, but the two cannot coexist. Either exceptional read is also incompatible with 3384. Thus the reported absence of suffix synergy for the 1985 carry does not generalize to a different middle read, even with all endpoint thresholds equal to truth and no slack. This is not a competing theorem about 1985.

**Certificate.** Track reachable shallow states with an exact bitset of possible cumulative half-gap sums relative to the cumulative least positive representatives. On appending a half-gap, shift by the excess over its least representative divided by eight. This sum coordinate never decreases. Every bank considered is constrained at its last observed cut by the true sum (or below); any larger cumulative sum than the panel's final true sum in this coordinate can be discarded forever. For pointwise eligibility after the last mandatory observation, discard stored states without an unobserved full shallow suffix by backwards reachability. This yields the three allowed tails in the table and no others; at 3162 and 3339 a true upper pass already forces equality. Plain joint forward filtering eliminates their conjunction. For sufficiency a single bad tape per row agrees with every exact endpoint in that row: the shallow state joins truth at cuts 3390, 5804, and 4686 respectively. Appending the actual suffix preserves the early bad witness and every later exact endpoint.

The cutoff 5803 can therefore appear at two different depths of observation: from 1985's cheaper carry directly, or from the 204 branch distinguished by 3162. The 3339 branch instead enters the common tail 1123 cuts earlier. This is a finite compatibility classification, not a proof of the infinite Gilbreath conjecture.

Three connections: [the early tolerance branches](https://github.com/eliottcassidy2000/math/commit/9a86317e32e5ff29c5d91729d74f2d96b4b1fc81) distinguish merging states from settling accumulated cost; [the fixed true-prefix witness versus separate observations](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) suggests recording which contacts coexist; [the Farey orbit diamond](https://github.com/eliottcassidy2000/math/blob/a138dc94f1f64c02d886020dc1fab56f6b9628ea/01-canon/theorems/THM-3035-level-two-farey-anharmonic-quartic-s3-orbit-diamond.md) suggests reconstructing a common lift rather than treating marginal observations as independent.

## Sharp late-only noise budget with the 204 endpoint trusted

For any bank of distinct later addresses, write a,b for the number of reads at 3162 and 3339, i,j for the number in [3384,4679] and [4680,5802], and z for the number outside the individually admissible set. The exact minimum number of misses by a complete bad tape is

    z + min(a+b, b+i+j, a+i).

Every tape's matches lie in one of the three rows of the classification, giving the lower bound. The three maximal matching witnesses attain it. In particular, with only individually inconclusive addresses, three reports are necessary and sufficient to survive a flagged erasure. The earliest bank is {3162,3339,3384}; no bank before 3384 has two guaranteed misses, because each exceptional address has its own passing tape. One wrong, unflagged report cannot be corrected with any distinct bank of individually inconclusive addresses: the no-exception route can miss at most two. These are late report faults, not faults on the trusted 204 endpoint.

## Node replay

~~~js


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


function carryAt(j,m){
 let P=earlyBits(j).P;
 for(let n=cut+1;n<=m;n++){
  let Q=new Map(); const u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{const z=(v<<BigInt((u-u0)/8))&(n===m?((bits[m]<<1n)-1n):mask);if(z)Q.set(b,(Q.get(b)??0n)|z);});P=Q;
 }return [...P.entries()].map(([a,b])=>[a,b===bits[m]]);
}

function profile(force){
 let P=new Map([[274689,bits[204]]]),s=[];
 for(let n=205;n<=N;n++){const Q=new Map(),u0=(actual[n-1]&7)||8;
 for(const [a,v] of P)arcs(a,n,(b,u)=>{let z=(v<<BigInt((u-u0)/8))&mask;if(force.includes(n))z&=(bits[n]<<1n)-1n;if(z)Q.set(b,(Q.get(b)??0n)|z);});
 P=Q;s[n]=P;
 }
 let R=new Set(P.keys()),eq=[],up=[],neg=[],states={};
 for(let n=N;n>=205;n--){
 let x=0n;for(const a of R)x|=s[n].get(a);
 if(x&bits[n])eq.push(n);if(x&((bits[n]<<1n)-1n))up.push(n);if(x&(bits[n]-1n))neg.push(n);
 if([3162,3339,3384].includes(n))states[n]=[...R].filter(a=>s[n].get(a)&((bits[n]<<1n)-1n));
 const Q=new Set();if(n>205)for(const a of s[n-1].keys())arcs(a,n,b=>{if(R.has(b))Q.add(a);});
 // Correct feasibility only after last forced observation. Before it, must track actual accumulated sums.
 R=Q;
 }
 const intervals=I=>{let o=[];for(const x of I){let p=o.at(-1);if(p&&x===p[1]+1)p[1]=x;else o.push([x,x]);}return o;};
 const f=a=>intervals(a.reverse().filter(n=>n>=Math.max(205,...force)));
 return {force,eq:f(eq),up:f(up),neg:f(neg),states};
}

function join(mark,tail) {
 let P=new Map([[274689,bits[204]]]);
 for(let n=205;n<=N;n++){
  const Q=new Map(),u0=(actual[n-1]&7)||8;
  for(const [a,v] of P)arcs(a,n,(b,u)=>{const z=(v<<BigInt((u-u0)/8))&(n===mark||n>=tail?bits[n]:mask);if(z)Q.set(b,(Q.get(b)??0n)|z);});
  P=Q;
  if(n>=tail&&((P.get(pack(colors[n]))??0n)&bits[n]))return n;
 }return 0;
}
const cases=[[],[3162],[3339],[3162,3339]].map(profile);
const expected=[[[3162,3162],[3339,3339],[3384,8192]],[[3162,3162],[5803,8192]],[[3339,3339],[4680,8192]],[]];
const joins=[[0,3384],[3162,5803],[3339,4680]].map(([m,t])=>join(m,t));
if(JSON.stringify(carryAt(2,204))!=="[[274689,true]]"||
   JSON.stringify(cases.map(c=>c.eq))!==JSON.stringify(expected)||
   JSON.stringify(cases.map(c=>c.up))!==JSON.stringify(expected)||
   JSON.stringify(joins)!=="[3390,5804,4686]")throw Error("endpoint compatibility");
console.log({expected,joins});

~~~
