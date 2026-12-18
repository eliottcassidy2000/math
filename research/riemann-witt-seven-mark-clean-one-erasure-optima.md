# Seven named points: seven clean quartet reads, nine with one erasure

This closes the first two entries of the [seven-name fixed budget table](https://github.com/eliottcassidy2000/math/blob/5b7d93fe9a364682de44c8804bf262f335875d15/research/riemann-witt-seven-mark-quartet-mixed-fault-table.md). The clean minimum is **7**; the fixed minimum with one flagged erasure is **9**. Both lower bounds use genuine local split trees with all internal edges of unit length, not merely rank deficits. They apply for residue characteristic p≥7. The upper certificates act on the whole rational pair-weight quotient.

## Certificates

The seven-clean bank is `0123 0345 0156 0146 0245 0134 1236`. For one erasure use `0135 2356 0236 0125 0345 1456 0346 1234 1246`. The former has rank 14 modulo 2; the latter keeps rank 14 after each single deletion. Use the row function in the linked mixed-fault replay, for zero and one deletion respectively.

For clean recovery test all C(35,6)=1,623,160 banks. Enumerating the 2,752 unit split trees yields 207,565 distinct difference supports, of which 2,331 are inclusion-minimal. Not one six-quartet bank hits every support. A smaller bank cannot do better since it can be extended to six.

For one erasure, pair-collision coverage forces each pair to be present in at least two quartets, leaving just 30 of the seven-read banks and 840 of the eight-read banks. Every one has a pair of unit trees agreeing after at most one deletion. In fact for the lexicographically listed eight-bank quartets, the first deletion exhibiting a collision has index 0,1,2,3 or 5 with counts 348,204,108,60,120 respectively. A single deletion is sufficient to disprove any such bank.

## Exact lower-bound replay

Orient every split away from name 0. They are compatible iff their subsets are disjoint or nested. On a quartet each separating edge contributes one unit to its chosen 2|2 match; compatibility ensures no competing match. Encode the three possible matches by 1,2,3 and add four for every extra unit of depth. Every enumerated compatible split set is realizable in a residue tree for p≥7. The residue digits may be chosen top-down on a rooted version of that tree, keeping all sibling digits distinct.

```js
const V=[0,1,2,3,4,5,6];
const sub=(a,k)=>k?a.flatMap((x,i)=>sub(a.slice(i+1),k-1).map(t=>[x,...t])):[[]];
const Q=sub(V,4), P=sub(V,2);
function pc(x){x>>>=0;let n=0;while(x){x&=x-1;n++;}return n;}
const spl=Array.from({length:64},(_,i)=>2*i).filter(x=>pc(x)>=2&&pc(x)<=5);
const pro=spl.map(x=>Q.map(q=>{
 const p=q.map(v=>(x>>v)&1);
 return p.reduce((a,b)=>a+b,0)===2?1+p.slice(1).findIndex(y=>y===p[0]):0;
}));
const words=[];
function grow(R,w){
 words.push(w);
 for(let j=0;j<R.length;j++){
   const i=R[j],a=spl[i];
   grow(R.slice(j+1).filter(h=>{let b=spl[h],c=a&b;return !c||c===a||c===b}),
        w.map((c,h)=>pro[i][h]?(c?c+4:pro[i][h]):c));
 }
}
grow(spl.map((_,i)=>i),Array(35).fill(0));
if(words.length!==2752)throw Error("tree census");
const diff=new Set, bits=Q.map((_,i)=>2**i);
for(let j=0;j<words.length;j++)for(let i=0;i<j;i++){
 let mask=0;
 for(let k=0;k<35;k++)if(words[i][k]!==words[j][k])mask+=bits[k];
 diff.add(mask);
}
const ordered=[...diff].map(x=>[x|0,(x/2**32)|0]).sort((a,b)=>pc(a[0])+pc(a[1])-pc(b[0])-pc(b[1]));
const min=[];
for(let [x,y] of ordered)if(!min.some(([a,b])=>(a&x)===a&&(b&y)===b))min.push([x,y]);
if(diff.size!==207565||min.length!==2331)throw Error("support census");
const cover=Q.map(q=>P.reduce((m,[i,j],k)=>q.includes(i)&&q.includes(j)?m|(1<<k):m,0));
function visit(n,start,B,one,two,lo,hi){
 if(!n){
  if(B.length===6){if(min.every(([x,y])=>(x&lo)||(y&hi)))throw Error("clean witness");return;}
  if(two!==2097151)return;
  for(let d=0;d<B.length;d++){
   const seen=new Set;let collision=false;
   for(const w of words){
    let s=0;for(let i=0;i<B.length;i++)if(i!==d)s=16*s+w[B[i]];
    if(seen.has(s)){collision=true;break;}seen.add(s);
   }
   if(collision)return;
  }
  throw Error("erasure witness");
 }
 for(let i=start;i<=35-n;i++){
   B.push(i);
   visit(n-1,i+1,B,one|cover[i],two|(one&cover[i]),i<32?lo|(1<<i):lo,i>=32?hi|(1<<(i-32)):hi);
   B.pop();
 }
}
for(const n of [6,7,8])visit(n,0,[],0,0,0,0);
```

Thus the complete physical budgets, for distances 1 through 10, are **7, 9, 12, 14, 18, 21, 25, 28, 33, 35**. These are fixed local banks, not adaptive budgets or cross-prime gluing.
