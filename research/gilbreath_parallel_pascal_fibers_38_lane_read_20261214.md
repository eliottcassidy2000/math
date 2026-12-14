# Parallel Pascal fibers pay 35 actual late drivers using 38 raw lanes

The [47-cell Boolean-mask optimum](https://github.com/eliottcassidy2000/math/blob/953c89913674222c1a57023d94d56c5257331b16/research/heraclitus_gilbreath_boolean_pascal_47_no_young_chart_20261214.md) requires reading individual output bits. Keep the same prime 84,047 and same late block, but change the readout: we only need **at least 35 paid drivers**, not their identities. A parity of four can certify one paid driver without locating it. This lowers the calibrated raw read from 752 to **608 prime-label bits**. No new late-suffix or old-wall assumption is made.

Write b_v for a lane parity and y_u=⊕_(v⊆u)b_v for the 512 late readouts. Fix a nonempty set S of address bits. For each u disjoint from S use the fiber of addresses u∪T with T⊆S. Its parity satisfies

    ⊕_(T⊆S) y_(u∪T) = ⊕_(v⊆u) b_(v∪S).

A raw lane involving only S-indices E⊊S is repeated 2^(|S|−|E|) times on the left and cancels. Only the upper S-rail survives. Fibers at distinct bases u are disjoint, so 35 odd fibers certify at least 35 paid output positions. The proof is valid for **all** unread-label completions, including arbitrary labels off the upper rail; it is not a heuristic based on the observed signs.

For S={3,5} (zero-based bit indices, mask 40), the exact search finds 35 odd four-vertex fibers whose derivative support is a 38-lane ideal of the remaining seven bits. Each lane is made of 16 independent raw label positions, for 38·16=608. In the same calibration those guaranteed drivers contribute 70. The separately verified historical cap 72, late suffix deficit 2, and old unit wall are inherited unchanged from the linked fixture. The lower read cost does not make this an all-depth certificate.

## Scoped optimality

For fixed S and a chosen list of odd fibers, the full raw support is exactly the union of their derivative supports from the displayed identity; with free unknown inputs, omitting any lane in that union cannot certify all those specific parities. Project onto the bits outside S, and apply the unpaid-ancestor search of the original 47-cell proof to the derivative word. Asking for 35 odd fibers with ≤41 lanes means ≤6 unpaid ancestors. There are 129 nonempty masks of sizes one to three. Larger masks have at most 32 fibers and cannot certify 35 this way. At budget 41, only masks 40 and 256 pass, with exact costs 38 and 41. Thus 38 is optimal among one-direction families of parallel coordinate fibers certified by their odd parity. It is not a lower bound for mixed directions, nonlinear certificates, or recovery of all individual paid cells.

The geometry is a local transfer rather than a smaller Young diagram: replace a paid cell by an invariant on each disjoint square, then use the same Boolean ideal optimizer on the derivative.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];

const cut=(u,j)=>((u>>j)&1)?-1:u;
function best(row,need){
const L=row.length;

const bits=Array.from({length:L},(_,i)=>1n<<BigInt(i));
const count=x=>{let c=0;while(x){x&=x-1n;c++;}return c;};
const anc=bits.map((_,u)=>{let m=0n;for(let v=u;;v=(v-1)&u){if(!row[v])m|=bits[v];if(!v)break;}return m;});
const source=bits.map((_,u)=>u).filter(u=>row[u]);
function solve(limit){
 let nodes=0;
 function go(owned,denied,space){
  nodes++;
  const used=count(owned);if(used>limit)return null;
  const live=[],fund=[];
  for(const u of space){const a=anc[u];if(a&denied)continue;const rest=a&~owned;
   if(!rest)fund.push(u);else if(count(rest)<=limit-used)live.push([u,rest]);}
  if(fund.length>=need)return fund.sort((a,b)=>a-b).slice(0,need);
  if(fund.length+live.length<need)return null;
  const payments=fund.concat(live.map(([u])=>u)), freq=new Uint16Array(L);
  for(const [,a] of live)for(let m=a;m;m&=m-1n){
   const l=m&-m;
   // exact address of a one-hot bit
   const i=l.toString(2).length-1;freq[i]++;
  }
  let j=0;for(let i=1;i<L;i++)if(freq[i]>freq[j])j=i;
  const yes=go(owned|anc[j],denied,payments);
  return yes??go(owned,denied|bits[j],payments);
 }
 const witness=go(0n,0n,source);
 if(!witness)return {nodes};
 let zero=0n;for(const u of witness)zero|=anc[u];
 const selected=bits.flatMap((b,i)=>(b&zero)||witness.includes(i)?[i]:[]);
 for(const u of selected)for(let v=u;;v=(v-1)&u){if(!selected.includes(v))throw Error("closure");if(!v)break;}
 return {nodes,cost:selected.length,witness,selected};
}

let best=null;
for(let k=0;k<=6;k++){
 const a=solve(k);
 if(a.witness){best={...a,k};break;}
}
return best;
}

const countBits=m=>{let z=0;for(;m;m&=m-1)z++;return z;};
const reduced=[];let tested=0;
for(let S=1;S<L;S++){
 if(countBits(S)>3)continue;tested++;
 const ids=[],rs=[];
 for(let u=0;u<L;u++)if(!(u&S)){
  ids.push(u);
  let x=0;for(let t=S;;t=(t-1)&S){x^=row[u|t];if(!t)break;}
  rs.push(x);
 }
 if(rs.reduce((a,b)=>a+b,0)<35)continue;
 const o=best(rs,35);
 if(o?.witness){
  const selected=o.selected.map(u=>ids[u]|S);
  const good=o.witness.map(u=>ids[u]);
  const Q=new Set(selected);
  for(const u of good){
   let val=0;for(let v=u;;v=(v-1)&u){if(!Q.has(v|S))throw Error("missing raw lane");val^=lane[v|S];if(!v)break;}
   if(val!==1)throw Error("subcube parity");
  }
  reduced.push({S,cost:o.cost,selected,good});
 }
}
if(tested!==129||reduced.map(o=>o.S+":"+o.cost).join()!=="40:38,256:41")throw Error("parallel-fiber frontier");
console.log({tested,reduced});

```
