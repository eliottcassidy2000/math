# The twenty-tape phase needs exactly eleven adaptive reports for two lies

**FINITE-EXACT.** In [Euler's two-lie bank](https://github.com/eliottcassidy2000/math/blob/4d1dc0b599941a8198baa55318c918bb0a08c6c3/research/euler-gilbreath-full-phase-two-lie-unique-bank.md), allow physical occupancy, indexed half-gaps, and indexed prime offsets; no rereads, two independently faulty reports shared across all three types. The output is either reject or accept with the third label. The exact adaptive worst case is **11**, versus **20** fixed. An optimal tree starts with indexed half-gap 6; it can use only the 20 reports of the unique optimal fixed bank. The ten-read lower bound allows every one of the 24 informative reports. This statement **does not** include the additional indexed chords from the [one-lie secant study](https://github.com/eliottcassidy2000/math/blob/c3a138015f4dd1fe15be73f33473d038a942c65f/research/gauss-gilbreath-full-phase-secant-budget-frontier.md).

## Exact minimax recurrence

The three disjoint state masks `a, b, c` track exact mismatch counts zero, one and two. An answer with fiber `F` sends them to
[
 (a\cap F, (a\setminus F)\cup(b\cap F), (b\setminus F)\cup(c\cap F)).
]
Test all live answer fibers and the empty fiber. A state with just one possible output wins. For a live pair with different outputs and remaining allowances (s,t), a common transcript can survive any strategy with at most (s+t) steps, or fewer than (s+t+1) unread differences. On a differing query spend one side's allowance and on a coincident query spend neither. Thus either condition certifies a losing state. Queries constant on the live tapes can be skipped by simulating their truthful branch. Two queries with identical live partitions are equivalent by swapping their roles in all subsequent reads (answer names carry no mathematical information beyond the fiber). Neither pruning step restricts the decision-tree class.

The search below tests depths 10 and 11 with and without the fixed-bank restriction. With the given branch order, it processes 43,776 and 2,770 states at full depth 10 and 11, or 37,555 and 2,768 restricted to the fixed bank. A successful existential choice, tested on every response, gives a decision policy by replaying the recurrence at each state. Losing states are cached by unread reports, mismatch sets, and remaining depth. A failure at depth 10 excludes every shorter policy by monotonicity.

## Replay

Use the definition of `hy` before `function solve` from [Gauss's one-lie replay](https://github.com/eliottcassidy2000/math/blob/16260b975b89cf86b2d3edd3b756a10019b5ce32/research/gauss-gilbreath-full-phase-hybrid-one-lie.md), with a host `text = console.log` if needed.
```js
function query(K,Hmin,Hmax){
const Q=["O","G","P"].flatMap(k=>hy[k].map(([i,...v])=>[k+i,v])),m=Q.length,U=(1<<20)-1,V=(1<<m)-1;
const mask=Q.map(([_,v])=>[...new Set(v)].map(x=>v.reduce((a,w,i)=>w===x?a|1<<i:a,0)));
const labels=[...new Set(A.map(x=>x.y))].map(y=>A.reduce((v,a,i)=>a.y===y?v|1<<i:v,0)),pairs=[];
for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)if(A[i].y!==A[j].y)pairs.push([1<<i,1<<j,Q.reduce((s,[_,v],k)=>v[i]!==v[j]?s|1<<k:s,0)]);
const pop=x=>{x-= (x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
for(let H=Hmin;H<=Hmax;H++){
 let mm=Array.from({length:H},()=>new Set()),n=0,first=null;
 function go(a,b,c,R,h){
  let l=a|b|c;if(labels.some(x=>(l&~x)===0))return true;
  if(!h)return false;
  for(const [i,j,d] of pairs)if((l&i)&&(l&j)){
   let cost=1+((a&i)?2:(b&i)?1:0)+((a&j)?2:(b&j)?1:0);if(cost>h||pop(d&R)<cost)return false;
  }
  const key=(BigInt(R)<<60n)|(BigInt(a)<<40n)|(BigInt(b)<<20n)|BigInt(c);
  if(mm[h-1].has(key))return false;n++;
  let todo=R,C=[],uniq=new Set(),wa=h*h+2*h+2,wb=2*h+1;
  while(todo){let bit=todo&-todo;todo^=bit;let j=31-Math.clz32(bit),X=mask[j].map(x=>x&l).filter(Boolean).sort((x,y)=>x-y);
   if(X.length<2)continue;const p=X.join(',');if(uniq.has(p))continue;uniq.add(p);
   let S=[...X,0].map(x=>[a&x,(a&~x)|(b&x),(b&~x)|(c&x)]).filter(z=>z.some(Boolean)).map(([a,b,c])=>[a,b,c,wa*pop(a)+wb*pop(b)+pop(c)]);
   S.sort((x,y)=>y[3]-x[3]);
   C.push([bit,S,S.reduce((r,s)=>r+s[3]*s[3],0),j]);}
  C.sort((a,b)=>a[2]-b[2]);
  for(const [bit,S,_,j] of C)if(S.every(([x,y,z])=>go(x,y,z,R^bit,h-1))){if(h===H)first=Q[j][0];return true;}
  mm[h-1].add(key);return false;
 }
 const ok=go(U,0,0,K===1?V:K,H);text({H,ok,n,first,m});if(ok)break;
}}

query(1,10,11);
const Q=["O","G","P"].flatMap(k=>hy[k].map(([i,...v])=>[k+i,v]));
const permitted="O6 O10 O18 O22 O36 O40 O42 O46 G1 G2 G3 G4 G5 G6 G7 P2 P3 P4 P6 P7".split(" ");
query(Q.reduce((b,[q],i)=>permitted.includes(q)?b|(1<<i):b,0),10,11);
```
This is a finite diagnostic budget, not an assumption that every tape occurs on consecutive primes.
