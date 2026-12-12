# The second-height cycle gives sharp cutoffs for gaps 22 and 28

For consecutive odd primes, the normalized Gilbreath apex loses height **9 by depth 65** when all ordinary gaps are at most 22, and loses height **12 by depth 102** when the cap is 28. Both cutoffs are sharp in the residue-admissible model, not known sharp for actual primes. Neither is a binary cutoff.

These are instances of one rule on the cycle of raw gap labels for every half-gap cap \(K\ge5\) with \(K\equiv2\pmod3\). It extends the [all-cap first-height rule](https://github.com/eliottcassidy2000/math/commit/14e6edc9975ecc25d300cc00cf0ca96a7ca88d09) and the [eight-cycle cutoff for cap 16](https://github.com/eliottcassidy2000/math/commit/64b58bf8894f8643756869f4b0fabd748aa9021f).

## General cycle dictionary

The raw half-gaps lie in \([1,K]\). In a block above prime 3, two consecutive gaps of the same nonzero residue modulo 3 are impossible: the three prime sites would fill the three classes. So row 1 cannot contain \(K-2\), because the only pairs at that distance are \((1,K-1)\) and \((2,K)\). Row 1 can reach \(K-1\) only on the pair \((1,K)\). Row 2 cannot reach \(K-1\), since that would pair a maximal row-1 value with zero, repeating 1 or \(K\) in consecutive raw gaps. Hence row 2 is bounded by \(K-2\).

Now a late apex \(K-2\) forces its row-2 ancestors into \(\{0,K-2\}\), with at least one \(K-2\). This is maximum rigidity: all parents of an extreme strip agree modulo the maximum, and a nonzero extreme child forces the parent residue class to contain both endpoints. Thus on row 1, which is bounded by \(K-1\), the only possible two-point alphabets are \(\{0,K-2\}\) and \(\{1,K-1\}\). The first is impossible because row 1 has no \(K-2\). Consequently the raw gaps must be a walk on the literal cycle \(1-2-\cdots-K-1\), where the last edge goes from label \(K\) back to label 1.

Write row 1 as \(1+(K-2)b\), where \(b\) marks crossings of that closing edge in either direction. For a raw word of \(d+1\) gaps, \(d\ge2\), the apex is \(K-2\) if and only if the Pascal read of \(b\) at order \(d-1\) is nonzero. Equivalently, take the XOR of bits at all submasks of \(d-1\). At depths \(d=2^h+1\), only the two endpoint edge marks matter. No stronger claim about apices that are not at this height is needed.

The cycle itself has local arithmetic geometry: if a walk enters a label divisible by 3 and leaves it, it cannot bounce back to the same neighbor. The two nearest nonzero raw residues on a consecutive-prime block must alternate, even with a zero step between them. Thus all internal multiples of 3 are compulsory crossings; reversals can occur in the adjacent nonzero pairs. The explicit wheel calculation imposes this and all other residue conditions without assuming a distribution of the walks.

## Finite exact cutoff

A wheel with a hole longer than the cap produces a finite acyclic walk matrix on (site residue, last gap label). Such a wheel exists for every fixed cap: assign a distinct odd prime to each of \(K\) consecutive half-offsets and solve the CRT so those \(K\) positions are all forbidden. After memoizing the longest suffix in that finite matrix, enumerate the candidate cycle walks and test other primes only up to the number of marked sites. This is an exact search for the residue-model cutoff, not merely a bounded-prime convenience. For actual primes it applies above the sieve primes; at the two specific cutoffs all smaller odd starts are checked directly.

| Ordinary cap | Target depth | Admissible cycle words at preceding depth | Apex hits there | Admissible cycle words at target | Apex hits at target |
|---:|---:|---:|---:|---:|---:|
| 22 | 65 | 28 | 18 | 12 | 0 |
| 28 | 102 | 4 | 4 | 0 | 0 |

For cap 22, the wheel through 17 admits raw lengths at most 92; at depth 65 the 12 fully admissible survivors have six or seven closing edges, but none at either endpoint. The last Pascal read uses exactly those two positions, so the terminal value vanishes. For cap 28, the wheel through 19 admits raw lengths at most 132 and the final admissibility test alone kills the depth-102 chart. These are distinct mechanisms despite using the same cycle rule.

The witness words below use base-36 digits for half-gaps:

    gap 22, depth 64, span 852: 567878789abab121b121b12345678765456789ab1ba9878787876545678787876
    gap 28, depth 101, span 1850: abcdede1e121edcba9878789abcdcba98765456789abcdede1edcba987654321e12123456789abcdedcbcdede1e1edcbcde1ed

## Replay

```js
function make(K,P){
 const W=P.reduce((x,y)=>x*y,1),U=new Uint8Array(W).fill(1);
 for(const p of P)for(let x=(p-1)/2;x<W;x+=p)U[x]=0;
 let max=0,prev=-1,first=-1;
 for(let x=0;x<W;x++)if(U[x]){if(first<0)first=x;if(prev>=0)max=Math.max(max,x-prev);prev=x;}
 max=Math.max(max,first+W-prev);return {W,U,max};
}
function setup(K,P){
 const {W,U,max}=make(K,P);
 if(max<=K)throw Error("wheel hole");
 const memo=new Int16Array((K+1)*W).fill(-1);
 function adj(x,g,f){
  const a=g===1?K:g-1,b=g===K?1:g+1;
  const y=(x+a)%W,z=(x+b)%W;if(U[y])f(y,a);if(U[z])f(z,b);
 }
 function len(x,g){
  const k=x*(K+1)+g;if(memo[k]>=0)return memo[k];
  let n=0;adj(x,g,(y,h)=>n=Math.max(n,1+len(y,h)));return memo[k]=n;
 }
 return {W,U,max,adj,len};
}

function sieveScan(K,P,lo,hi){
 const {W,U,max,adj,len}=setup(K,P);let top=0;
 const ps=[];for(let p=2;p<=hi+1;p++)if(ps.every(q=>p%q))ps.push(p);
 const forbidden=ps.filter(p=>p>P.at(-1));
 const Q=forbidden.filter(p=>p<=31),F=Q.map(p=>2**p-1);
 const tally=Array.from({length:hi+1},()=>({raw:new Set(),high:0,ex:null,seen:0}));
 const add=(B,x)=>{const A=B.map((m,i)=>m|(1<<(x%Q[i])));return A.some((m,i)=>m===F[i])?null:A;};
 const x=[0],w=[],bits=[];
 function go(y,g,B){
  const n=w.length;
  if(n>=lo){
   const d=tally[n],s=w.map(n=>n.toString(36)).join("");
   if(!d.raw.has(s)&&!forbidden.some(p=>p>31&&p<=x.length&&new Set(x.map(v=>v%p)).size===p)){
    d.raw.add(s);if(K===11&&n===66&&(bits[0]||bits.at(-1)))throw Error('endpoint mark');const k=n-2;let b=0;for(let f=k;;f=(f-1)&k){b^=bits[f];if(!f)break;}
    if(b){d.high++;d.ex??=s;}
   }
  }
  if(n===hi)return;
  adj(y,g,(z,h)=>{
   if(n+1+len(z,h)<lo)return;
   const v=x.at(-1)+h,A=add(B,v);if(!A)return;
   x.push(v);w.push(h);bits.push(+(Math.abs(h-g)===K-1));go(z,h,A);bits.pop();w.pop();x.pop();
  });
 }
 for(let a=0;a<W;a++)if(U[a])for(let g=1;g<=K;g++)if(U[(a+g)%W]){
  const y=(a+g)%W,n=1+len(y,g);top=Math.max(top,n);if(n>=lo){x.push(g);w.push(g);go(y,g,add(Q.map(()=>1),g));w.pop();x.pop();}
 }
 return {K,top,max,rows:tally.map(({raw,high,ex},n)=>[n-1,raw.size,high,ex]).filter(x=>x[1])};
}

function literal(w){
 const a=w.slice();for(let k=a.length-1;k;k--)for(let j=0;j<k;j++)a[j]=Math.abs(a[j+1]-a[j]);return a[0];
}
function check(K,P,T,expected,example,span,N){
 const info=sieveScan(K,P,T,T+1);
 if(info.top!==N||JSON.stringify(info.rows.map(r=>r.slice(0,3)))!==JSON.stringify(expected))throw Error("depth census");
 const g=[...example].map(x=>parseInt(x,36)),x=[0];for(const h of g)x.push(x.at(-1)+2*h);
 const ps=[];for(let p=2;p<=2000;p++)if(ps.every(q=>p%q))ps.push(p);
 if(example.length!==T||x.at(-1)!==span||literal(g)!==K-2||ps.some(p=>p<=x.length&&new Set(x.map(y=>y%p)).size===p))throw Error("witness");
 for(let i=1;ps[i]<=T+2;i++){
  const a=ps.slice(i+1,i+T+2).map((y,j)=>(y-ps[i+j])/2);
  if(a.length!==T+1||(Math.max(...a)<=K&&literal(a)>=K-2))throw Error("small prime");
 }
 console.log(info);
}
check(11,[3,5,7,11,13,17],65,[[64,28,18],[65,12,0]],"567878789abab121b121b12345678765456789ab1ba9878787876545678787876",852,92);
check(14,[3,5,7,11,13,17,19],102,[[101,4,4]],"abcdede1e121edcba9878789abcdcba98765456789abcdede1edcba987654321e12123456789abcdedcbcdede1e1edcbcde1ed",1850,132);
```
