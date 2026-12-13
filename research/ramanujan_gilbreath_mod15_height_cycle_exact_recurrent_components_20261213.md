# Mod 5 splits the Gilbreath height cycle into one large recurrent component and named backtracks

The [mod-three forced cycle](https://github.com/eliottcassidy2000/math/blob/9f5547f5802e0e0e9d1e2edb77d5a1a2ce057846/research/ramanujan_gilbreath_mod3_cycle_fibonacci_seam_salem_growth_20261213.md) reduces the height-(H−1) carrier at H=3k+1 to an even weighted cycle. The [fixed-winding result](https://github.com/eliottcassidy2000/math/commit/c3c68db35937d0238107de66cca62a4f770a5e9d) shows why an unsieved phase group does not describe that carrier once zero prime residues are deleted. The deletion at 5 gives the following exact component theorem for every k, not just a finite census.

## State and exact component theorem

Suppress the mod-three forced vertices g≡2 mod 3, retaining the intermediate height on each collapsed edge. A state (g,s) keeps the nonzero prime residue s mod 5 **after** the normalized gap g was consumed. A directed arc consumes the arriving gap h and also the intermediate gap when there is one, adding 2(v+1) at each physical step and rejecting the arc if any intermediate or terminal residue is zero. The wrap 0↔H consumes exactly one new gap.

Write k=5m+r, 0≤r≤4. The recurrent graph consists of:

- A single large strongly connected component containing (0,3), of size 30m+c_r, where (c_0,c_1,c_2,c_3,c_4)=(3,13,19,26,30).
- A two-cycle (15j+13,4) ↔ (15j+15,1) for each 0≤j<m.
- One extra wrap two-cycle (H,4) ↔ (0,1) if r=4.

Everything else is acyclic. In particular adding five to k adds thirty states in the large component, two in a new backtrack, and eight unrecurrent states. The size counts are on the suppressed mod-three graph, not on its physical one-step expansion.

## A finite composition proof

A bulk block runs from height 15j to height 15(j+1), including both boundary layers; its rules are independent of j. A block has four ports at each end. Order them as L1,L2,L3,L4,R1,R2,R3,R4. The reflexive boundary reachability rows are
```
10000000
01110011
00110011
00110011
00001000
00000100
00110011
00110011
```
The same table is obtained on joining two blocks and forgetting their joined boundary. This can be checked directly with the displayed transition rule, or by the 44- and 84-state replays below. Serial reachability composition is associative, so any positive number of unopened bulk blocks has this table.

For a first, last, or strictly internal block, or for the residual tail, retain that block and replace all other unopened intervals of bulk blocks by this table. This preserves every path between retained vertices: collapse each outside excursion to its entry and exit ports and expand in the reverse direction. Thus membership of each retained vertex in the core containing port phase 3 is invariant within its role. The core indeed joins phase 3 and 4 across every shared boundary by the table. The same substitution preserves whether each **physical arc** is recurrent, since that only asks for a return path between its endpoints. Each arc lies in a single bulk block or in the residual tail including the wrap. For m≥3 the roles are exactly first, last, internal and tail. In counting vertices give each block its left boundary but not its right boundary. The component sizes are then affine in m with internal increment independent of position; the recurrent arcs outside the core are copied with their local labels. The base computations use m≤4 for all five tails: comparison of m=3 and m=4 gives the internal increment, and the local recurrent arcs outside the core form exactly the stated isolated bidirectional pairs. The smaller m have no hidden roles and are checked separately. This is a finite template proof for all k; checking additional long cycles is not an extrapolation of their counts.

## The high and low apex classes still have the same growth

There is a state at height zero inside the large component from which both a wrap and a nonwrap move are legal: use mod-five phase 3 except in class r=3, where phase 4 works. This follows from the same port substitution and the five small labeled cases. Hence arbitrary prefixes ending there admit both final Lucas bits, exactly as in the mod-three proof. Expanding every two-step arc into a directed two-edge path, the Perron rate of the large component controls both outputs. The other recurrent components have rate one. This gives an exact finite spectral algorithm for any cap (positive root of ρ(M(z))=1 with arc weights z or z²), and proves that modulus 5 does not eliminate all arbitrarily long high-apex candidates at **any** cap in the family. It does not apply after imposing larger primes.

For instance at k=1 (raw gap cap ten), the large component has 13 states. Its determinant det(I−M(z)) is
```
1 − 3z⁴ − 4z⁵ − 3z⁶ + 6z⁹ + 7z¹⁰ + 2z¹¹ − z¹⁴ − 2z¹⁵.
```
The first positive zero gives reciprocal growth in (1.5365,1.5366), below the mod-three rate 2cos(π/7). For k=2,3,4,5 the certified intervals are respectively (1.3700,1.3701), (1.3595,1.3596), (1.5005,1.5006), and (1.3718,1.3719). These verify finite phase effects, **not** five distinct limiting rates as k tends to infinity.

## Replay

The boundary tables are exact reachability. Growth intervals use integer positive-vector inequalities after clearing denominators. Also compare the archived [marked Pell trace](https://github.com/eliottcassidy2000/math/blob/cc192c4c97251063e385af95bc2dc38e3a9eee07/05-knowledge/results/ramanujan_decimal_pell_trace_20261207/README.md): a scalar return and the retained phase are different observations; that number-theoretic identity is not used in the component proof.

```js
function graph(k,p=5){
 const H=3*k+1,X=Array.from({length:H+1},(_,i)=>i).filter(i=>i%3!==2),n=X.length;
 const A=Array.from({length:n*(p-1)},()=>[]);
 for(let i=0;i<n;i++)for(let r=1;r<p;r++)for(const d of [-1,1]){
  const j=(i+d+n)%n, wrap=Math.abs(i-j)>1,g=X[i],h=X[j];
  const len=wrap?1:Math.abs(g-h), mids=len===1?[h]:[(g+h)/2,h];
  let s=r;for(const u of mids){s=(s+2*(u+1))%p;if(!s)break;}
  if(s)A[i*(p-1)+r-1].push([j*(p-1)+s-1,len]);
 }
 return A;
}
function comps(A){
 const n=A.length,R=Array.from({length:n},()=>[]);
 A.forEach((a,i)=>a.forEach(([j])=>R[j].push(i)));
 const S=new Uint8Array(n),L=[];function visit(i){if(S[i])return;S[i]=1;for(const [j] of A[i])visit(j);L.push(i);}
 for(let i=0;i<n;i++)visit(i);S.fill(0);const Y=[];
 function collect(i,L){if(S[i])return;S[i]=1;L.push(i);for(const j of R[i])collect(j,L);}
 for(const i of L.reverse())if(!S[i]){const z=[];collect(i,z);if(z.length>1||A[i].some(([j])=>j===i))Y.push(z);}
 return Y;
}
function line(L,p=5,wrap=false){
 const X=Array.from({length:L+1},(_,i)=>i).filter(i=>i%3!==2),n=X.length;
 const A=Array.from({length:n*(p-1)},()=>[]);
 for(let i=0;i<n;i++)for(let r=1;r<p;r++)for(const d of [-1,1]){
  if(!wrap&&(i+d<0||i+d>=n))continue;
  const j=(i+d+n)%n, w=Math.abs(i-j)>1,g=X[i],h=X[j];
  const len=w?1:Math.abs(g-h), mids=len===1?[h]:[(g+h)/2,h];
  let s=r;for(const u of mids){s=(s+2*(u+1))%p;if(!s)break;}
  if(s)A[i*(p-1)+r-1].push([j*(p-1)+s-1,len]);
 }return [X,A];
}
function reach(A,s){const S=new Set([s]),Q=[s];for(let i=0;i<Q.length;i++)for(const [j] of A[Q[i]])if(!S.has(j)){S.add(j);Q.push(j);}return S;}
function sig(L){
 const [X,A]=line(L),ports=[0,1,2,3,A.length-4,A.length-3,A.length-2,A.length-1];
 const R=A.map((_,i)=>reach(A,i)),S=ports.map(i=>ports.map(j=>+R[i].has(j)).join(""));
 const classes={};for(let i=0;i<A.length;i++){
   const a=ports.map(j=>+R[j].has(i)).join(""),b=ports.map(j=>+R[i].has(j)).join("");
   const t=a+":"+b;classes[t]=(classes[t]||0)+1;
 }
 return {L,S,classes};
}const table=["10000000","01110011","00110011","00110011","00001000","00000100","00110011","00110011"];
if(sig(15).S.join()!==table.join()||sig(30).S.join()!==table.join())throw Error("port relations");
let checks=0;
function profile(k){
 const H=3*k+1,[X,A]=line(H,5,true),cs=comps(A),I=cs.find(c=>c.includes(2)),r=k%5,m=(k-r)/5;
 const size=[3,13,19,26,30][r];if(!I||I.length!==30*m+size)throw [k,"size"];
 const expected=[];
 for(let j=0;15*j+15<=H;j++)expected.push([(X.indexOf(15*j+13)*4+3),X.indexOf(15*j+15)*4]);
 if(r===4)expected.push([(X.indexOf(H)*4+3),0]);
 const canon=a=>a.slice().sort((x,y)=>x-y).join(":");
 if(cs.filter(c=>c!==I).map(canon).sort().join()!==expected.map(canon).sort().join())throw [k,"cycles"];
 const f=r===3?3:2;if(!I.includes(f)||A[f].length!==2)throw [k,"Lucas"];
 return [A,I];
}
for(let k=1;k<=24;k++){profile(k);checks++;}
function sign(A,C,u,v){
 // trial growth u/v, so weights at z=v/u are vu and v^2 after scaling by u^2.
 const U=BigInt(u),V=BigInt(v),diag=U*U,G=[0n,V*U,V*V],Z=new Map(C.map((x,i)=>[x,i]));
 const B=C.map(i=>A[i].filter(([j])=>Z.has(j)).map(([j,d])=>[Z.get(j),G[d]]));
 let w=B.map(()=>1n);
 for(let i=0;i<=1000;i++){
   const t=B.map(a=>a.reduce((x,[j,g])=>x+g*w[j],0n));
   if(t.every((v,j)=>v>diag*w[j]))return 1;
   if(t.every((v,j)=>v<diag*w[j]))return -1;
   w=t.map((v,j)=>v+diag*w[j]);
 }
 return 0;
}
const lower=[15365,13700,13595,15005,13718];
for(let i=0;i<5;i++){
 const [A,C]=profile(i+1),a=lower[i];
 if(sign(A,C,a,10000)!==1||sign(A,C,a+1,10000)!==-1)throw [i,a];
 checks+=2;
}
console.log(checks);
function detSmall(A,C){
 const n=C.length,I=new Map(C.map((x,i)=>[x,i]));
 const rows=C.map((i,k)=>[[k,0,1],...A[i].filter(([j])=>I.has(j)).map(([j,d])=>[I.get(j),d,-1])]);
 const masks=Array(1<<n), cnt=new Uint8Array(1<<n);masks[0]=[1];
 for(let m=1;m<1<<n;m++)cnt[m]=cnt[m&(m-1)]+1;
 for(let m=0;m<(1<<n)-1;m++){
  const p=masks[m];if(!p)continue;
  for(const [j,d,b] of rows[cnt[m]])if(!(m>>j&1)){
   const M=m|1<<j,w=masks[M]??=[];const c=cnt[m>>(j+1)]%2?-b:b;
   for(let f=0;f<p.length;f++)if(p[f])w[f+d]=(w[f+d]??0)+c*p[f];
  }
 }
 return Array.from(masks.at(-1),x=>x??0);
}

const aa=profile(1);
if(detSmall(...aa).join()!=="1,0,0,0,-3,-4,-3,0,0,6,7,2,0,0,-1,-2")throw Error("determinant");
```
