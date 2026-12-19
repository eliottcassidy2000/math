# Four entry reads resolve the nine cap-three Gilbreath wall cells

The [mod-2 borrow calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/f2f6ab8518ba196157975b4d217138161c1d6a54/abstract-concepts/gilbreath-colored-high-bit-rule90-antipodal-borrows.md) leaves 43 unresolved borrow incidences on the wall after the first 8,192 prime half-gaps enter cap three. They need not be read independently. The parity tape and **four values at the entry row** suffice for the nine walls in that band. Four is necessary against arbitrary capped lifts of the given parity row, even if all other entry values are available.

## Odd lineage and equal-color forks

Write a in {0,1,2,3} as p+2h. The child parity is p_L XOR p_R. If the parents have equal parity, child high bit is h_L XOR h_R. Otherwise, let o name the odd parent and v the even parent. Directly from the four pairs of possible values,
```
h_child = h_o (1−h_v).
```
An odd hot cell (value 3) therefore requires a hot odd parent. It has one named candidate odd ancestor at any earlier row, found using the parity tape alone. In particular a cold odd entry ancestor certifies the whole odd descendant chain cold without reading any sibling high bits. For an even output one may keep both equal-parity parents and certify them cold. Apply these rules backward: at an unequal pair keep just its odd parent; at an equal pair keep both. If every entry source reached at the end is cold, the target is cold. This retains dependence among the ambiguous borrow bits instead of maximally charging each one on the Pascal support. No internal lifted colors are read.

## Exact finite instance

Number rows from the initial half-gap row (depth 0) and columns from the left (column 0). On 8,192 half-gaps ending at prime 84,053, depth 55 has maximum 3. For the wall depths 56–64 the backward sets are respectively
```
{0}; {0,2}; {0,2}; {0,2,4}; {0,2,4}; {0,2,4,6}; {0,2,4,6}; {6}; {6}.
```
The measured entry values at all four named sites are 1. Thus all nine walls lie below 2, with wall parities already fixed by Rule 90. All 43 incidences in the linear source count are resolved by the correlated prediction rather than by direct borrow measurements.

For minimality, the depth-55 wall cone uses ten entry columns, whose exact values are [1,0,1,0,1,0,1,0,0,1]. Change just one of the four named entries from 1 to 3 and keep all other entries unchanged, including outside the cone. The parity tape remains identical at every depth. Each change creates a hot wall: for columns 0,2,4,6 the first failure depths are 56,57,59,61 respectively. Any correct certificate from entry-cell reads and these parities therefore needs all four named reads; the witness works even against adaptive choices on the genuine transcript. The promise is a capped input with fixed parity, not that the alternate lifts must be prime gaps.

~~~js
const K=8192,L=85000,sieve=new Uint8Array(L),p=[];
for(let n=2;n<L&&p.length<K+2;n++)if(!sieve[n]){
  p.push(n);for(let j=n*n;j<L;j+=n)sieve[j]=1;
}
function ck(b,m){if(!b)throw Error(m);}
ck(p.at(-1)===84053,"prime endpoint");
const A=[p.slice(2).map((q,i)=>(q-p[i+1])/2)];
const step=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
while(A.length<=64)A.push(step(A.at(-1)));
ck(Math.max(...A[55])===3,"entry cap");
function sources(t,i){
  if(t===55)return [i];
  if(A[t][i]&1)return sources(t-1,(A[t-1][i]&1)?i:i+1);
  return [...new Set([...sources(t-1,i),...sources(t-1,i+1)])].sort((x,y)=>x-y);
}
const S=Array.from({length:9},(_,i)=>sources(56+i,0));
ck(S.map(x=>x.join()).join(";")==="0;0,2;0,2;0,2,4;0,2,4;0,2,4,6;0,2,4,6;6;6","source sets");
ck(S.flat().every(i=>A[55][i]===1),"cold entry reads");
const T=A[55].slice(0,10);
ck(T.join()==="1,0,1,0,1,0,1,0,0,1","entry cone");
const fail=[];
for(let i of [0,2,4,6]){
 let a=T.slice();a[i]+=2;let t=55;
 do {a=step(a);t++;} while(a.length&&a[0]<2);
 fail.push(t);
}
ck(fail.join()==="56,57,59,61","four indispensable reads");
~~~

This isolates a prime-specific proof obligation rather than discharging it: uniform cap-three entry and control of the parity-selected base ancestors are not known for actual primes. The four-read statement concerns only this finite band, not the full prime-2 wall or Rule 30.
