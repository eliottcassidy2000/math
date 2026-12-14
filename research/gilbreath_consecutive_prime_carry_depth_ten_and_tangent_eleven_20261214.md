# Consecutive-prime carry aliases at depth ten and tangent eleven

Extend the [depth-eight modular alias](./gilbreath_actual_prime_overlap_delayed_carry_depth_eight_20261214.md) while keeping the identical exact right tape. A search below \(40{,}000{,}000\) found a **strict opposite-sign split first at depth ten**, and an equality-versus-strict split first at **depth eleven**, both on actual consecutive-prime windows agreeing positionwise mod 12. These are translated finite windows, not the Gilbreath boundary at prime 2.

| First comparison mismatch | Prime starts | Left half-gaps | Cumulative driver before / at the last step | Apices |
|---:|---|---|---|---|
| 9 | 4,685,843 and 14,608,271 | 13, 19 | 11 / 18 | 5, 1 |
| 10 | 13,176,571 and 37,316,047 | 8, 20 | 7 / 9 | 1, 11 |
| 11 | 11,395,751 and 39,684,839 | 10, 16 | 9 / 10 | 0, 6 |

The common right-edge drivers are respectively
\[
 (2,5,1,1,0,0,1,1,7),\quad
 (1,1,0,1,0,1,1,1,1,2),\quad
 (3,1,1,1,0,0,2,0,1,0,1).
\]
Both left tracks fall strictly at every comparison before the indicated depth. The last outputs are \(|x-B_d|,|y-B_d|\) for seeds \(x,y\) and cumulative breakpoint \(B_d\). At depth ten the seeds straddle it. At eleven the smaller seed equals it, so the changed comparison is a tangent, not a straddle. The apex residues are **still identical mod 6** (0 and 6), even though the integer heights differ. The full diagrams in the earlier rows agree in residue, and their comparison signs coincide; the right side remains integer-identical throughout. Thus parity misses the local integer distinction even if read exactly.

## Reproducible census and certificates

The search used all 2,433,653 odd primes below forty million. For each \(m=2,3,5,6,12,30\) and \(d=8,\ldots,12\), the join records the exact \(d\)-entry right tape, the first prime modulo \(2m\), and the first half-gap modulo \(m\). It requires distinct seeds and first sign mismatch at \(d\), including a zero-versus-strict mismatch. Rolling hashes route candidates only; exact tape entries and congruences are compared. Each unordered pair can appear only when the later-prime packet is joined. At \(m=6\) the counts across those five depths are \(18,2,1,1,0\); no depth-nine through twelve matches were found at \(m=12,30\) under these restrictions. This is a bounded census, not a depth obstruction outside the bank.

The small replay checks each prime list by trial division and the full signs and residues directly. The atlas's prime equality endpoint rule separates tangent from straddle; the marked-lift fiber explains the use of an exact right tape rather than pooled residues; the finite address-width card keeps exact parity reconstruction distinct from height recovery. No conditional prime-tuple assumption is used for these fixtures.

~~~js
const W=[{"d":9,"lo":4685843,"hi":14608271,"low":[4685843,4685869,4685873,4685887,4685893,4685903,4685911,4685917,4685921,4685927,4685953],"high":[14608271,14608309,14608313,14608327,14608333,14608343,14608351,14608357,14608361,14608367,14608393],"prev":11,"thresh":18,"apices":[5,1],"allFall":true},{"d":10,"lo":13176571,"hi":37316047,"low":[13176571,13176587,13176589,13176593,13176599,13176601,13176607,13176617,13176629,13176637,13176641,13176659],"high":[37316047,37316087,37316089,37316093,37316099,37316101,37316107,37316117,37316129,37316137,37316141,37316159],"prev":7,"thresh":9,"apices":[1,11],"allFall":true},{"d":11,"lo":11395751,"hi":39684839,"low":[11395751,11395771,11395777,11395781,11395789,11395793,11395799,11395807,11395823,11395843,11395847,11395849,11395861],"high":[39684839,39684871,39684877,39684881,39684889,39684893,39684899,39684907,39684923,39684943,39684947,39684949,39684961],"prev":9,"thresh":10,"apices":[0,6],"allFall":false}];
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const fold=r=>{const rows=[r],signs=[];while(r.length>1){const a=r.slice(1).map((v,i)=>v-r[i]);signs.push(a.map(Math.sign));r=a.map(Math.abs);rows.push(r);}return {rows,signs};};
for(const w of W){
 for(const p of [w.low,w.high]){
  const actual=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))actual.push(n);
  if(String(actual)!==String(p))throw Error("not consecutive");
 }
 if(w.low.some((p,i)=>(p-w.high[i])%12))throw Error("prime labels");
 const [a,b]=[w.low,w.high].map(p=>fold(p.slice(1).map((v,i)=>(v-p[i])/2)));
 if(String(a.rows[0].slice(1))!==String(b.rows[0].slice(1)))throw Error("different right tape");
 if(a.signs.slice(0,-1).some((r,i)=>String(r)!==String(b.signs[i])))throw Error("early split");
 if(a.signs.at(-1)[0]===b.signs.at(-1)[0])throw Error("missing final split");
 for(let i=0;i<w.d;i++)if(a.rows[i].some((v,j)=>(v-b.rows[i][j])%6))throw Error("early residue");
 if(String([a.rows.at(-1)[0],b.rows.at(-1)[0]])!==String(w.apices))throw Error("wrong apex");
}
~~~

### Full census (Node.js)

~~~js
function scan(N=40000000,D=[8,9,10,11,12],M=[2,3,5,6,12,30]){
const b=new Uint8Array((N>>1)+1),ps=[];for(let p=3;p*p<=N;p+=2)if(!b[p>>1])for(let j=p*p;j<=N;j+=2*p)b[j>>1]=1;
for(let p=3;p<=N;p+=2)if(!b[p>>1])ps.push(p);
const P=Int32Array.from(ps),g=Uint16Array.from(ps.slice(1),(x,i)=>(x-ps[i])/2), results=[];const max=D.at(-1);
const base=1664525, hash=new Uint32Array(g.length+1), pow=new Uint32Array(max+1);pow[0]=1;
for(let i=1;i<pow.length;i++)pow[i]=Math.imul(pow[i-1],base);
for(let i=0;i<g.length;i++)hash[i+1]=(Math.imul(hash[i],base)+g[i])>>>0;
let size=1;while(size<g.length*2)size*=2;
const H=new Uint32Array(size),L=new Int32Array(size),t=new Uint16Array(max);
function exact(i,j,d){for(let k=1;k<=d;k++)if(g[i+k]!==g[j+k])return false;return true;}
function thresh(i,d){let pre=0;for(let k=0;k<d;k++)t[k]=g[i+1+k];for(let k=d;k>1;k--){pre+=t[0];for(let j=0;j<k-1;j++)t[j]=Math.abs(t[j+1]-t[j]);}return [pre,pre+t[0]];}
for(const m of M)for(const d of D){L.fill(0);let best=null,number=0,maxdiff=0;
 for(let i=0;i+d<g.length;i++){
  const x=g[i], h0=(hash[i+d+1]-Math.imul(hash[i+1],pow[d]))>>>0;
  const h=Math.imul(h0^Math.imul(P[i]%(2*m),0x45d9f3b)^Math.imul(x%m,0x119de1f3),0x77a6d9bd)>>>0;
  let j=h&(size-1);
  while(L[j]){const k=L[j]-1;if(H[j]===h&&x!==g[k]&&(x-g[k])%m===0&&(P[i]-P[k])%(2*m)===0&&exact(i,k,d)){
     const [lo,hi]=x<g[k]?[i,k]:[k,i],[p,q]=thresh(i,d);
     let a=g[lo],b=g[hi],k0=0,first=null;for(let k2=0;k2<d;k2++)t[k2]=g[lo+1+k2];for(let k2=d;k2>0;k2--){const x=t[0];if(Math.sign(a-x)!==Math.sign(b-x)&&first===null)first=k0+1;a=Math.abs(a-x);b=Math.abs(b-x);k0++;for(let z=0;z<k2-1;z++)t[z]=Math.abs(t[z+1]-t[z]);}if(first===d){
       let record={lo:P[lo],hi:P[hi],low:Array.from(P.slice(lo,lo+d+2)),high:Array.from(P.slice(hi,hi+d+2)),prev:p,thresh:q,apices:[a,b],allFall:p<g[lo]&&g[lo]<q&&q<g[hi]};
       number++;if(!best||Math.max(P[lo],P[hi])<Math.max(best.lo,best.hi))best=record;
       maxdiff=Math.max(maxdiff,Math.abs(record.apices[0]-record.apices[1]));
     }
   }j=(j+1)&(size-1);
  }
  L[j]=i+1;H[j]=h;
 }
 results.push({m,d,number,best,maxdiff});
}
return {N,primeCount:P.length,results};}
console.log(JSON.stringify(scan()));
~~~
