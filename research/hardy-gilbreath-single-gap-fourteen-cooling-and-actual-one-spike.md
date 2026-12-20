# A single gap of 14 still cools height four by depth 21

This extends [Lagrange's one-gap-of-12 theorem](https://github.com/eliottcassidy2000/math/blob/04839b1928a44fbf14825568fecf59c176e8b920/research/lagrange-gilbreath-single-gap-twelve-height-four-cooling.md). Divide consecutive odd-prime gaps by two, then take iterated absolute differences. Suppose all raw gaps are at most 10 except **at most one gap of 14** (no gap of 12 is permitted in this version). At every depth ≥21 the apex is at most 3. The cutoff is sharp for all-prime admissible words. Unlike the gap-12 extremizers, the gap-14 extremizers need not put the large gap near an end.

## From integer cooling to four residue tests

Above prime 3, the second row is ≤4. The only allowed triples with second difference ≥5 are (1,1,7), (2,1,7), (2,2,7) and their reversals. Each exhausts mod 3 in its four marked partial sums. All subsequent rows therefore also have cap 4.

For an apex of 4, its full second-row subcone must contain only 0 and 4, with at least one 4. This is the extremal-palette principle: a maximum child comes from opposing parents 0 and 4; from that known pair, walking across the row propagates membership in {0,4} because each difference is 0 or 4. Repeat toward the base. Since the first difference row lies in [0,6] and all its adjacent differences are 0 or 4, this row lies in {l,l+4} for one l in {0,1,2}. Thus the original word is a walk on the alphabet {1,2,3,4,5,7} with steps having absolute differences l or l+4, and with at most one letter 7. Keep the named walk and its running sums, not just the comparison parity.

The screens 3,5,7,11 kill every such 22-gap walk. The surviving word counts at length 21 in the three families are (0,8,0), of which four reach 4. Screening all odd primes through 31 leaves two oriented extremizers, one the reverse of the other:

    121272123454543234323
    323432345454321272121

Both span 126. The 7 is at zero-based position 4 or 16, i.e. four gaps from the closer end. Larger primes cannot be covered by the 22 marked sites, and the ordinary offsets are all even, so these are fully admissible. They are not asserted to be consecutive-prime blocks. Prefix infeasibility at 22 gaps rules out every longer walk. Starts at odd primes ≤11 are checked on the initial prime segment through 211, whose gap 199→211 terminates any trial window.

Each of the four tests is indispensable for this cutoff in the admissibility model. The following 22-gap height-four words pass all primes except the indicated one (all have exactly one 7):

| Omit prime | Word |
|---:|---|
| 3 | 1212721234545432343232 |
| 5 | 1212345432343234543272 |
| 7 | 1212721234545432343212 |
| 11 | 1212721234545432345454 |

The distinction between the narrow threshold theorem and an unrestricted spike is material: [a sufficiently large single gap can keep unbounded height at depth 63 in the admissibility model](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3a424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md).

## Actual consecutive-prime comparison through 10^9

The scan includes all eligible substrings ending at or below 10^9, not windows starting there and ending later. The second and third cases require exactly one specified exceptional gap.

| Gap restrictions | Last depth at height 3 | First attaining interval | Last depth at height 4 | First attaining interval |
|---|---:|---|---:|---|
| All ≤10 | 10 | 21,557–21,617 | none at depth ≥2 | — |
| One 12, others ≤10 | 12 | 244,778,069–244,778,147 | 12 | 244,778,071–244,778,153 |
| One 14, others ≤10 | 11 | 28,023,517–28,023,587 | 9 | 28,023,529–28,023,587 |

At the last depth reported, the five counts in table order are 2,1,1,1,2. All first intervals were independently trial-divided at every integer in the span, and then replayed as literal triangles. In particular the gap-12 height-four word is 5456121234323 and the gap-14 word is 2721234323. The pure cap-five comparison does not include height 4 at depth one. These are bounded actual observations, not a uniform height-three ceiling.

## Exact replay

Wheel compiler and fixed-depth exclusion:
```js

const P=[3,5,7,11,13,17,19,23,29,31];
const D=w=>{let a=w.slice();while(a.length>1)a=a.slice(1).map((y,j)=>Math.abs(y-a[j]));return a[0]};
function comp(Q,lo){
 let S=[{w:[],u:0,used:false,m:Q.map(()=>1)}],rows=[],win=[];
 for(let n=1;S.length&&n<=70;n++){
  const T=[];
  for(const {w,u,used,m} of S)for(const g of [1,2,3,4,5,7]){
   if(g===7&&used)continue;
   if(w.length&&![lo,lo+4].includes(Math.abs(g-w.at(-1))))continue;
   const v=u+g,f=Q.map((p,i)=>m[i]|(1<<(v%p)));
   if(f.some((z,i)=>z===((2**Q[i]-1)|0)))continue;
   T.push({w:[...w,g],u:v,used:used||g===7,m:f});
  }
  const H=T.filter(z=>D(z.w)===4);rows.push([n,T.length,H.length]);
  if(H.length)win=H.map(z=>[z.w.join(""),2*z.u,z.w.indexOf(7)]);
  S=T;
 }
 return {rows,win};
}

const low=P.slice(0,4);
const C=[0,1,2].map(l=>comp(low,l));
if(C.some(z=>z.rows.at(-1)[0]>22)||C[1].rows.at(-2).join()!=="21,8,4")throw Error("height cap");
if(comp(P,1).win.map(x=>x[0]).join()!=="121272123454543234323,323432345454321272121")throw Error("sharpness");
for(const [p,w] of [[3,"1212721234545432343232"],[5,"1212345432343234543272"],[7,"1212721234545432343212"],[11,"1212721234545432345454"]]){
 const a=[...w].map(Number),h=[0];for(const g of a)h.push(h.at(-1)+g);
 if(D(a)!==4||a.filter(x=>x===7).length!==1||P.some(q=>(new Set(h.map(t=>t%q)).size===q)!==(q===p)))throw Error("omission");
}
const is=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>1};
const small=Array.from({length:209},(_,i)=>i+3).filter(is);
for(let i=0;small[i]<=11;i++){let w=[],seen=0;for(let j=i+1;j<small.length;j++){let g=(small[j]-small[j-1])/2;if(g===6||g>7||g===7&&seen)break;seen+=+(g===7);w.push(g);if(w.length>=22&&D(w)>3)throw Error("early start");}}
```

The streaming actual-prime scan updates right-edge apices. Array index d holds the depth-d apex of the final d+1 gaps. At each new gap stop before a forbidden gap or a second exception. The old shorter right-edge apex and the newly computed shorter apex are exactly the two parents. This reads every eligible window without building the entire global triangle.

```js

function scan(N,W=1<<20){
 const P=[];for(let p=3;p*p<=N;p+=2)if(!P.some(d=>d*d<=p&&p%d===0))P.push(p);
 const s=new Uint8Array(W),a=new Uint8Array(512),ring=new Int32Array(512);
 const S=Object.fromEntries([5,6,7].map(k=>[k,Array.from({length:8},()=>({d:-1,h:0,count:0,start:null,end:null,inside:-1}))]));
 let pi=1,prev=0,len=0,exc=-1,exval=0;
 for(let L=3;L<=N;L+=2*W){
  const H=Math.min(N,L+2*(W-1)),T=((H-L)>>1)+1;s.fill(0,0,T);
  for(const p of P){if(p*p>H)break;let x=Math.max(p*p,Math.ceil(L/p)*p);if(!(x&1))x+=p;for(let i=(x-L)>>1;i<T;i+=p)s[i]=1}
  for(let i=0;i<T;i++)if(!s[i]){
   const x=L+2*i,idx=pi;pi++;ring[idx&511]=x;
   if(prev){
    const g=(x-prev)/2;
    if(g>7){len=0;exc=-1}
    else {
     len++;
     if(g>5){if(exc>=0)len=Math.min(len,idx-exc);exc=idx;exval=g}
     if(len>=512)throw Error("ring overflow");
     let t=g;
     for(let d=0;d<len;d++){
      const v=a[d];a[d]=t;
      if(d>=2&&t>=3){
       const flagged=exc>=idx-d,k=flagged?exval:5;
       const z=S[k][t];if(d>z.d){z.d=d;z.h=t;z.count=0;z.start=ring[(idx-d-1)&511];z.end=x}
       if(d===z.d)z.count++;
       if(flagged&&idx-exc>=2&&exc-(idx-d)>=2)z.inside=Math.max(z.inside,d);
      }
      t=Math.abs(t-v);
     }
    }
   }
   prev=x;
  }
 }
 return {pi,last:prev,rows:Object.fromEntries(Object.entries(S).map(([k,a])=>[k,a.filter(z=>z.d>=0)]))};
}

const r=scan(1e9);
if(JSON.stringify(r)!==JSON.stringify({"pi":50847534,"last":999999937,"rows":{"5":[{"d":10,"h":3,"count":2,"start":21557,"end":21617,"inside":-1}],"6":[{"d":12,"h":3,"count":1,"start":244778069,"end":244778147,"inside":12},{"d":12,"h":4,"count":1,"start":244778071,"end":244778153,"inside":12}],"7":[{"d":11,"h":3,"count":1,"start":28023517,"end":28023587,"inside":11},{"d":9,"h":4,"count":2,"start":28023529,"end":28023587,"inside":7}]}}))throw Error(JSON.stringify(r));
```

**Implication for the leading 1.** These profiles give genuine cooling of high interior cells even after a local spike, but height 3 is still allowed. A first-wall proof needs an extra certified subtraction or cancellation at the named approach to the wall, not simply this cutoff.
