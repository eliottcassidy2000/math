# Adaptive mixed-fault reads on the 64 Gilbreath wheel motifs

Follow [Fermat’s 64-motif exact codebook](https://github.com/eliottcassidy2000/math/blob/f23f411edcdc2566bde25afbe0523eaf2a05ddec/research/fermat-gilbreath-sixty-four-motif-prime-read-budget.md). The trusted input is the number of marked endpoints. At a queried prime p>5, the answer is the exact number of occupied residue classes. A wrong report may be any integer; an erasure is indicated to the observer. No prime can be queried twice. The target is the named motif, not occurrence of a prime packet. The [certified nine-prime shift-12 packet](https://github.com/eliottcassidy2000/math/blob/904c9f00dded623b3d4065adef0a610fad82ec97/research/gilbreath-shift-twelve-eight-gap-unconditional-sharp-witness.md) illustrates the separate endpoint and interior tests; this decoder makes no primality assertion.

| Wrong reports | Located erasures | Universal fixed reads (prime cap) | Fixed after hearing count (prime cap) | Feedback reads (prime cap) |
|---:|---:|---:|---:|---:|
| 0 | 0 | 3 (23) | 2 (23) | 2 (23) |
| 0 | 1 | 5 (31) | 4 (31) | 3 (37) |
| 0 | 2 | 6 (71) | 5 (37) | 4 (53) |
| 1 | 0 | 6 (71) | 5 (37) | 5 (37) |
| 1 | 1 | 8 (89) | 7 (53) | **6 (43)** |
| 2 | 0 | 11 (89) | 9 (71) | **8 (71)** |

Each displayed cap is minimized **at the displayed optimum depth**, not independently. In particular pure erasure feedback saves one read at the price of a larger prime, whereas one wrong report plus one erasure is cheaper with feedback on both measures. With two wrong reports, even after allowing the fixed bank to depend on the trusted count, feedback saves one read. The full nonadaptive prime bank cannot correct three errors, and neither can feedback: a pair at full distance five can follow a shared transcript even if every surviving distinguishing prime is asked.

## Exact recurrence

Track disjoint candidate sets S_j with exactly j mismatches so far, the unused primes, and the remaining number of erasures. An ordinary answer with matching set M changes S_j to (S_j∩M)∪(S_(j−1)\M), with S_(−1) empty. All numerical answers outside the alphabet give the same special branch M=∅. A marked erasure preserves S_j, consumes that prime, and spends an erasure. A query works only if every possible continuation succeeds. This recurrence generates a strategy as well as excluding shallower strategies.

The only early exclusion in the adaptive test is pairwise: for two surviving candidates in S_i and S_j, if the number of differing unused primes (capped by remaining reads) is at most 2e−i−j+s, their distinguishing reports can all be covered by the two individual remaining mismatch budgets and the common erasure budget. At each adaptive question the adversary gives a shared answer, consuming one of those budgets only on a distinguishing prime. This proves the prune even for feedback. A globally constant prime supplies no information: an adversary can always return its known true answer without spending a fault, so it does not change a minimum. All nonconstant primes occur in the pinned finite inventory. For fixed reads the distance threshold is 2e+s+1; the branch search finds an unused prime that helps a currently unfilled pair.

There is no inferred bijection to the 64 tournament tilings. A bare six-bit coordinate cube would need all six coordinates even without faults, and no no-reread coordinate strategy corrects a wrong bit: adjacent words differ in just one answer. Here multivalued prime coordinates and the trusted count make a different readout.

## Replay

The census is reproduced from the linked source. The added checks test success at each reported optimum, failure one read earlier using the full prime stock, and failure one prime-cap unit lower at that depth.
```js

const E=[[0,3,8,18,29,32,53],[0,6,14,27,41,47,71]],D=[[60,63],[72,75]],ph=[0,3],P=[];
for(let q=2;q<=220;q++)if(P.every(p=>q%p))P.push(q);
const mod=(a,p)=>(a%p+p)%p;
const clash=([a,h],[b,k])=>k-h<D[a][b];
const shape=X=>[...new Set(X.flatMap(([a,h])=>E[a].map(i=>i+h)))].sort((a,b)=>a-b);
const adm=S=>P.filter(p=>p>5&&p<=S.length).every(q=>new Set(S.map(x=>x%q)).size<q);
function extend(R){
 let T=[];for(const [X,S] of R){
   const hmax=Math.max(...X.map(([a,h])=>h+Math.max(...D[a])));
   for(let a=0;a<2;a++)for(let h=X.at(-1)[1]+1;h<hmax;h++)
    if(!mod(h-ph[a]+ph[X[0][0]],15)&&X.some(z=>clash(z,[a,h]))){
     const Y=[...X,[a,h]],U=shape(Y);if(adm(U))T.push([Y,U]);
    }
 }return T;
}
let R=[[[[0,0]],E[0]],[[[1,0]],E[1]]],C=[R];while(R.length&&C.length<12){R=extend(R);C.push(R);}

const X=C.slice(0,5).flat(),w=Math.max(...X.map(([,S])=>S.at(-1)));
const J=P.filter(p=>p>5&&p<=w),A=X.map(([,S])=>[S.length,...J.map(p=>new Set(S.map(h=>h%p)).size)]);
const V=[];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if(A[i][0]===A[j][0])V.push([i,j]);
const B=J.map((p,k)=>[p,V.reduce((s,[i,j],h)=>s|(A[i][k+1]!==A[j][k+1]?1n<<BigInt(h):0n),0n)]).filter(q=>q[1]);
let Q=B;
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n;},F=(1n<<BigInt(V.length))-1n;
const bins=[...new Set(A.map(z=>z[0]))].map(n=>[n,A.map((z,i)=>z[0]===n?i:-1).filter(i=>i>=0)]);
const primes=B.map(z=>z[0]);
function engine(ids,cap,e,s0){
 const K=primes.filter(p=>p<=cap).map(p=>J.indexOf(p)+1),pairs=[],v=ids.map(i=>A[i]),full=(1<<ids.length)-1;
 for(let i=0;i<v.length;i++)for(let j=0;j<i;j++){let dif=0;K.forEach((k,l)=>dif|=(v[i][k]!==v[j][k])<<l);pairs.push([1<<i,1<<j,dif]);}
 const mask=K.map(k=>{let G=new Map;for(let i=0;i<v.length;i++)G.set(v[i][k],(G.get(v[i][k])??0)|(1<<i));return [...G];});
 const pop=t=>{let n=0;while(t){n++;t&=t-1;}return n;};let memo=new Map(),look=0;
 function ok(S,u,h,s) {
  const U=S.reduce((a,b)=>a|b,0);if(pop(U)<=1)return -2;if(!h)return -1;
  const key=u+":"+h+":"+s+":"+S.join(",");if(memo.has(key))return memo.get(key);
  look++;for(const [i,j,d] of pairs)if((U&i)&&(U&j)){
   const x=S.findIndex(x=>x&i),y=S.findIndex(x=>x&j);
   if(Math.min(h,pop(d&u))<=2*e-x-y+s){memo.set(key,-1);return -1;}
  }
  let choices=[];
  for(let p=0;p<K.length;p++)if((u>>p)&1){
   let states=[],seen=new Set;
   for(const [z,m] of [...mask[p],[-99,0]]){let iw=S.map((s,i)=>(s&m)|((i?S[i-1]:0)&~m));const uid=iw.join(",");if(!seen.has(uid)){seen.add(uid);states.push([z,iw]);}}
   const cost=Ss=>Ss.reduce((q,s,j)=>q+(e+1-j)*pop(s),0);
   states.sort((a,b)=>cost(b[1])-cost(a[1]));
   choices.push([p,states,cost(states[0][1])]);
  }
  choices.sort((a,b)=>a[2]-b[2]);
  for(let [p,D] of choices)if(D.every(([,pS])=>ok(pS,u^(1<<p),h-1,s)!==-1)&&(!s||ok(S,u^(1<<p),h-1,s-1)!==-1)){memo.set(key,p);return p;}
  memo.set(key,-1);return -1;
 }
 return {depth:h=>ok([full,...Array(e).fill(0)],-1>>>(32-K.length),h,s0),stats:()=>look,prime:q=>J[K[q]-1]};
}
function test(e,h,cap,s){return bins.map(([n,ids])=>{const en=engine(ids,cap,e,s),q=en.depth(h);return [n,ids.length,q===-2?"free":q<0?"no":en.prime(q),en.stats()];});}
function fixed(ids,d,num,cap){
 if(ids.length<=1)return [];
 const P=primes.filter(p=>p<=cap),M=P.map(p=>J.indexOf(p)+1),pairs=[];
 for(let i=0;i<ids.length;i++)for(let j=0;j<i;j++){
    const b=P.reduce((s,p,k)=>s|((A[ids[i]][M[k]]!==A[ids[j]][M[k]])<<k),0);
    pairs.push(b);
 }
 const pop=t=>{let n=0;for(;t;t&=t-1)n++;return n;}, seen=new Set;
 function rec(u,k){if(seen.has(u))return null;let C=0,lim=100,total=0,G=Array(M.length).fill(0);
 for(const b of pairs){let need=d-pop(b&u);if(need<=0)continue;total+=need;
   const free=b&~u,n=pop(free);if(n<need||k<need){seen.add(u);return null;}
   if(n/need<lim){lim=n/need;C=free;}
   for(let j=0;j<G.length;j++)if(free>>j&1)G[j]++;
 }
 if(!total)return [];
 if(G.slice().sort((a,b)=>b-a).slice(0,k).reduce((a,b)=>a+b,0)<total){seen.add(u);return null;}
 let K=M.flatMap((_,i)=>C>>i&1?[i]:[]).sort((a,b)=>G[b]-G[a]);
 for(const i of K){const r=rec(u|(1<<i),k-1);if(r)return [P[i],...r];}
 seen.add(u);return null;
 }
 return rec(0,num);
}
function exactFixed(e){
 const cols=bins.map(([n,ids])=>{let h=0;while(!fixed(ids,2*e+1,h,220))h++;return [n,h];});
 const worst=Math.max(...cols.map(x=>x[1]));
 const p=primes.find(p=>bins.every(([n,I])=>fixed(I,2*e+1,worst,p)));
 return {cols,worst,p};
}

if(X.length!==64||w!==206||V.length!==143||B.length!==31||bins.length!==17)throw Error("source census");
const suite=[
 // errors, located erasures, chosen fixed depth, smallest cap,
 // adaptive depth, smallest cap at that depth.
 [0,0,2,23,2,23],[0,1,4,31,3,37],[0,2,5,37,4,53],
 [1,0,5,37,5,37],[1,1,7,53,6,43],[2,0,9,71,8,71]
];
for(const [e,s,f,fc,a,ac] of suite){
 const d=2*e+s+1,pass=(h,p)=>test(e,h,p,s).every(t=>t[2]!=="no");
 const fpass=(h,p)=>bins.every(([,I])=>fixed(I,d,h,p)!==null);
 if(!pass(a,ac)||pass(a,ac-1)||pass(a-1,220))throw Error("adaptive "+[e,s]);
 if(!fpass(f,fc)||fpass(f,fc-1)||fpass(f-1,220))throw Error("fixed "+[e,s]);
}

```
